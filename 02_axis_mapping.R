apply_frozen_scaler <- function(scores, model) {
    scaler <- as.data.table(model$scaler)
    index <- match(colnames(scores), scaler$feature_id)
    if (anyNA(index)) 
        stop("Frozen P5 scaler lacks an external score feature.")
    out <- sweep(scores, 2L, scaler$center[index], "-")
    out <- sweep(out, 2L, scaler$scale[index], "/")
    cap <- as.numeric(model$scaled_score_cap)
    out[out > cap] <- cap
    out[out < -cap] <- -cap
    out
}

weighted_distance_to_nodes <- function(scaled_scores, nodes, feature_ids, weights) {
    x <- scaled_scores[, feature_ids, drop = FALSE]
    reference <- nodes[, feature_ids, drop = FALSE]
    weights <- weights[feature_ids]
    if (anyNA(weights) || any(!is.finite(weights)) || any(weights <= 0)) {
        stop("Frozen P5 weights are missing or invalid.")
    }
    distances <- matrix(NA_real_, nrow = nrow(x), ncol = nrow(reference), dimnames = list(rownames(x), 
        rownames(reference)))
    for (node in seq_len(nrow(reference))) {
        difference <- abs(sweep(x, 2L, reference[node, ], "-"))
        difference[difference > DISTANCE_COMPONENT_CAP] <- DISTANCE_COMPONENT_CAP
        distances[, node] <- rowSums(sweep(difference, 2L, weights, "*"))/sum(weights)
    }
    distances
}

project_to_one_frozen_axis <- function(scaled_scores, nodes, model) {
    spatial_all <- weighted_distance_to_nodes(scaled_scores, nodes, model$spatial_feature_ids, model$spatial_weights)
    position <- max.col(-spatial_all, ties.method = "first")
    row_index <- seq_len(nrow(spatial_all))
    spatial_distance <- spatial_all[cbind(row_index, position)]
    condition_all <- weighted_distance_to_nodes(scaled_scores, nodes, model$condition_core_feature_ids, 
        model$condition_weights)
    condition_distance <- condition_all[cbind(row_index, position)]
    total_distance <- model$spatial_distance_fraction * spatial_distance + (1 - model$spatial_distance_fraction) * 
        condition_distance
    list(projected_position = position, spatial_distance = spatial_distance, condition_distance = condition_distance, 
        total_distance = total_distance)
}

empirical_percentile <- function(x, reference) {
    findInterval(x, sort(reference), all.inside = FALSE)/length(reference)
}

project_to_frozen_p5 <- function(scaled_scores, model) {
    fasting <- project_to_one_frozen_axis(scaled_scores, model$reference_nodes$fasting, model)
    refeeding <- project_to_one_frozen_axis(scaled_scores, model$reference_nodes$refeeding, model)
    fasting_calibrated <- fasting$total_distance/max(model$reference_self_distance_median[["fasting"]], 
        1e-08)
    refeeding_calibrated <- refeeding$total_distance/max(model$reference_self_distance_median[["refeeding"]], 
        1e-08)
    preferred <- ifelse(fasting_calibrated <= refeeding_calibrated, "fasting", "refeeding")
    fasting_percentile <- empirical_percentile(fasting$total_distance, model$reference_self_distance$fasting)
    refeeding_percentile <- empirical_percentile(refeeding$total_distance, model$reference_self_distance$refeeding)
    preferred_position <- ifelse(preferred == "fasting", fasting$projected_position, refeeding$projected_position)
    unexplained_percentile <- ifelse(preferred == "fasting", fasting_percentile, refeeding_percentile)
    preference_log2_ratio <- log2(pmax(refeeding_calibrated, 1e-08)/pmax(fasting_calibrated, 1e-08))
    fasting_center <- model$preference_log2_ratio_center[["fasting"]]
    refeeding_center <- model$preference_log2_ratio_center[["refeeding"]]
    center_span <- fasting_center - refeeding_center
    if (!is.finite(center_span) || center_span <= 1e-08) {
        stop("Frozen P5 preference centres are invalid.")
    }
    reference_coordinate <- (fasting_center - preference_log2_ratio)/center_span
    result <- data.table(cell = rownames(scaled_scores), fasting_projected_bin = sprintf("Z%02d", fasting$projected_position), 
        fasting_projected_position = fasting$projected_position, fasting_projected_axis = (fasting$projected_position - 
            0.5)/10, fasting_spatial_distance = fasting$spatial_distance, fasting_physiology_distance = fasting$condition_distance, 
        fasting_distance_raw = fasting$total_distance, fasting_distance = fasting_calibrated, fasting_fit_score = 1/(1 + 
            fasting_calibrated), fasting_residual_percentile = fasting_percentile, refeeding_projected_bin = sprintf("Z%02d", 
            refeeding$projected_position), refeeding_projected_position = refeeding$projected_position, 
        refeeding_projected_axis = (refeeding$projected_position - 0.5)/10, refeeding_spatial_distance = refeeding$spatial_distance, 
        refeeding_physiology_distance = refeeding$condition_distance, refeeding_distance_raw = refeeding$total_distance, 
        refeeding_distance = refeeding_calibrated, refeeding_fit_score = 1/(1 + refeeding_calibrated), 
        refeeding_residual_percentile = refeeding_percentile, preferred_reference_axis = preferred, reference_preference_margin = abs(fasting_calibrated - 
            refeeding_calibrated), fasting_refeeding_mixture_coordinate = fasting_calibrated/pmax(fasting_calibrated + 
            refeeding_calibrated, 1e-08), fasting_refeeding_preference_log2_ratio = preference_log2_ratio, 
        fasting_refeeding_reference_coordinate = reference_coordinate, preferred_axis_projected_position = preferred_position, 
        preferred_axis_projected_axis = (preferred_position - 0.5)/10, unexplained_distance_to_nearest_axis = pmin(fasting_calibrated, 
            refeeding_calibrated), unexplained_residual_percentile = unexplained_percentile, explained_reference_compatibility = 1 - 
            unexplained_percentile)
    fasting_accepted <- fasting_percentile <= EXPLANATION_REFERENCE_PERCENTILE_CUTOFF
    refeeding_accepted <- refeeding_percentile <= EXPLANATION_REFERENCE_PERCENTILE_CUTOFF
    result[, `:=`(explanation_component, data.table::fcase(!fasting_accepted & !refeeding_accepted, "unexplained", 
        fasting_accepted & !refeeding_accepted, "fasting_axis", !fasting_accepted & refeeding_accepted, 
        "refeeding_axis", preferred_reference_axis == "fasting", "fasting_axis", default = "refeeding_axis"))]
    result[, `:=`(explanation_component, factor(explanation_component, levels = component_levels))]
    result
}

component_levels <- c("fasting_axis", "refeeding_axis", "unexplained")

map_hepatocytes <- function(selected,model) {
  ids <- unique(c(model$spatial_feature_ids,model$condition_core_feature_ids))
  scores <- score_ucell_bundle(selected$counts,model$signatures[ids],
    as.integer(model$UCell_maxRank),'Frozen axis mapping')$scores
  projected <- project_to_frozen_p5(apply_frozen_scaler(scores,model),model)
  merge(selected$metadata,projected,by='cell',sort=FALSE)
}

make_cell_tags <- function(input_cells,lineage_tags,mapped) {
  tags <- data.table(cell_index=input_cells)
  tags[, cell_type := lineage_tags$cell_type[match(cell_index,lineage_tags$cell_index)]]
  tags[is.na(cell_type),cell_type := 'Not_processed']
  if (!nrow(mapped)) {
    tags[, `:=`(axis=NA_character_,bin=NA_character_)]
    return(tags)
  }
  mapping <- mapped[,.(cell_index=cell,
    axis=c(fasting_axis='F',refeeding_axis='R',unexplained='U')[as.character(explanation_component)],
    # F/R use the assigned reference; U uses the nearer reference's spatial bin.
    bin=fcase(explanation_component=='fasting_axis',fasting_projected_bin,
      explanation_component=='refeeding_axis',refeeding_projected_bin,
      preferred_reference_axis=='fasting',fasting_projected_bin,
      default=refeeding_projected_bin))]
  at <- match(tags$cell_index,mapping$cell_index)
  tags[, `:=`(axis=unname(mapping$axis[at]),bin=mapping$bin[at])]
  tags
}
