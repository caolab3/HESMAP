`%||%` <- function(x, y) if (is.null(x)) y else x

message_time <- function(...) {
    message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}

safe_id <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

make_signature_availability <- function(signatures, genes) {
    rbindlist(lapply(names(signatures), function(id) {
        present <- intersect(signatures[[id]], genes)
        data.table(signature = id, n_reference_genes = length(signatures[[id]]), n_present_genes = length(present), 
            fraction_present = length(present)/length(signatures[[id]]), missing_genes = paste(setdiff(signatures[[id]], 
                present), collapse = ";"))
    }))
}

make_lineage_coverage <- function(signature_scores, lineage_to_cell_type) {
    cell_types <- unique(unname(lineage_to_cell_type))
    coverage <- sapply(cell_types, function(cell_type) {
        ids <- names(lineage_to_cell_type)[lineage_to_cell_type == cell_type]
        if (length(ids) == 1L) 
            signature_scores[, ids]
        else {
            apply(signature_scores[, ids, drop = FALSE], 1L, max)
        }
    })
    coverage <- as.matrix(coverage)
    rownames(coverage) <- rownames(signature_scores)
    coverage
}

score_ucell_bundle <- function(counts, signatures, max_rank, label) {
    availability <- make_signature_availability(signatures, rownames(counts))
    if (any(availability$n_present_genes == 0L)) {
        stop(label, " signatures with no present genes: ", paste(availability[n_present_genes == 0L, 
            signature], collapse = ", "))
    }
    message_time(label, " UCell scoring: ", length(signatures), " signatures")
    scored <- UCell::ScoreSignatures_UCell(matrix = counts, features = signatures, maxRank = max_rank, 
        name = "_UCell", assay = "counts", chunk.size = UCELL_CHUNK_SIZE, missing_genes = "skip", BPPARAM = BiocParallel::SerialParam(progressbar = FALSE), 
        ncores = UCELL_NCORES, force.gc = TRUE)
    scored <- as.data.frame(scored, check.names = FALSE)
    expected <- paste0(names(signatures), "_UCell")
    if (!all(expected %in% colnames(scored))) {
        stop(label, " UCell did not return every requested signature.")
    }
    cells <- colnames(counts)
    if (all(cells %in% rownames(scored))) {
        scored <- scored[cells, expected, drop = FALSE]
    }
    else if (nrow(scored) != length(cells)) {
        stop(label, " UCell rows do not match input cells.")
    }
    score_matrix <- as.matrix(scored)
    rownames(score_matrix) <- cells
    colnames(score_matrix) <- names(signatures)
    storage.mode(score_matrix) <- "double"
    list(scores = score_matrix, availability = availability)
}

cluster_seurat_object <- function(object, sample_id, output_dir) {
    method <- CFG$compute$sct_method
    message_time("Sample ", sample_id, ": SCTransform using ", method)
    object <- SCTransform(object, assay = "RNA", new.assay.name = "SCT", vst.flavor = "v2", method = method, 
        variable.features.n = N_VARIABLE_FEATURES, vars.to.regress = NULL, conserve.memory = TRUE, return.only.var.genes = TRUE, 
        seed.use = SEED, verbose = TRUE)
    n_pcs_computed <- min(N_PCS_COMPUTED, ncol(object) - 1L)
    object <- RunPCA(object, assay = "SCT", npcs = n_pcs_computed, seed.use = SEED, verbose = FALSE)
    n_pcs <- min(N_PCS_USED, ncol(Embeddings(object, "pca")))
    k_use <- if (identical(CFG$clustering$neighbor_policy, "fixed")) 
        K_NEIGHBORS
    else min(K_NEIGHBORS, max(5L, floor(sqrt(ncol(object)))))
    object <- FindNeighbors(object, reduction = "pca", dims = seq_len(n_pcs), k.param = k_use, verbose = FALSE)
    diagnostics <- vector("list", length(RESOLUTION_GRID))
    for (i in seq_along(RESOLUTION_GRID)) {
        resolution <- RESOLUTION_GRID[i]
        object <- FindClusters(object, resolution = resolution, algorithm = 1L, random.seed = SEED, verbose = FALSE)
        column <- paste0("P6_res_", formatC(resolution, format = "f", digits = 1))
        object[[column]] <- as.character(Idents(object))
        sizes <- table(object[[column, drop = TRUE]])
        diagnostics[[i]] <- data.table(resolution = resolution, metadata_column = column, n_clusters = length(sizes), 
            largest_cluster_fraction = max(sizes)/sum(sizes), smallest_cluster_n = min(sizes))
    }
    diagnostics <- rbindlist(diagnostics)
    diagnostics[, `:=`(eligible, n_clusters >= MIN_CLUSTERS & n_clusters <= MAX_CLUSTERS & largest_cluster_fraction <= 
        MAX_LARGEST_CLUSTER_FRACTION)]
    if (any(diagnostics$eligible)) {
        eligible_rows <- which(diagnostics$eligible)
        selected_row <- eligible_rows[which.min(abs(diagnostics$resolution[eligible_rows] - TARGET_RESOLUTION))]
    }
    else {
        warning("No resolution met all cluster constraints for sample ", sample_id, "; using resolution closest to ", 
            TARGET_RESOLUTION)
        selected_row <- which.min(abs(diagnostics$resolution - TARGET_RESOLUTION))
    }
    diagnostics[, `:=`(selected, .I == selected_row)]
    selected_column <- diagnostics$metadata_column[selected_row]
    selected_resolution <- diagnostics$resolution[selected_row]
    object$seurat_clusters <- factor(object[[selected_column, drop = TRUE]])
    Idents(object) <- object$seurat_clusters
    object$P6_selected_resolution <- selected_resolution
    object <- RunUMAP(object, reduction = "pca", dims = seq_len(n_pcs), n.neighbors = min(30L, ncol(object) - 
        1L), min.dist = 0.3, seed.use = SEED, verbose = FALSE)
    list(object = object, diagnostics = diagnostics, selected_resolution = selected_resolution, n_pcs = n_pcs, 
        k_neighbors = k_use, sct_method = method)
}

create_qc_shared <- function(counts, sample_info, output_dir) {
    sample_id <- as.character(sample_info$sample_id[[1L]])
    donor <- as.character(sample_info$donor[[1L]])
    donor_display <- as.character(sample_info$donor_display[[1L]])
    treatment <- as.character(sample_info$treatment[[1L]])
    metadata <- data.frame(sample_id = rep(sample_id, ncol(counts)), donor = rep(donor, ncol(counts)), 
        donor_display = rep(donor_display, ncol(counts)), treatment = rep(treatment, ncol(counts)), row.names = colnames(counts), 
        stringsAsFactors = FALSE)
    if (identical(CFG$dataset, "tcdd")) 
        metadata <- data.frame(batch_id = rep(sample_id, ncol(counts)), row.names = colnames(counts), 
            stringsAsFactors = FALSE)
    object <- CreateSeuratObject(counts = counts, assay = "RNA", project = paste0(CFG$input$project_prefix, 
        safe_id(sample_id)), min.cells = 0, min.features = 0, meta.data = metadata)
    object$percent.mt <- PercentageFeatureSet(object, pattern = CFG$input$mitochondrial_pattern)
    upper_features <- as.numeric(quantile(object$nFeature_RNA, UPPER_QUANTILE, names = FALSE, na.rm = TRUE))
    upper_umis <- as.numeric(quantile(object$nCount_RNA, UPPER_QUANTILE, names = FALSE, na.rm = TRUE))
    keep <- object$nFeature_RNA >= MIN_FEATURES & object$nFeature_RNA <= upper_features & object$nCount_RNA >= 
        MIN_UMIS & object$nCount_RNA <= upper_umis & object$percent.mt <= MAX_PERCENT_MT
    qc_table <- data.table(sample_id = sample_id, donor = donor, donor_display = donor_display, treatment = treatment, 
        n_cells_before = ncol(object), n_cells_after = sum(keep), fraction_retained = mean(keep), min_features = MIN_FEATURES, 
        max_features = upper_features, min_umis = MIN_UMIS, max_umis = upper_umis, max_percent_mt = MAX_PERCENT_MT)
    if (identical(CFG$dataset, "tcdd")) 
        qc_table <- qc_table[, .(batch_id = sample_id, dose_label = treatment, n_cells_before, n_cells_after, 
            fraction_retained, min_features, max_features, min_umis, max_umis, max_percent_mt)]
    if (identical(CFG$dataset, "gse223581")) {
        object$qc_total_counts_before_mt_removal <- object$nCount_RNA
        object$qc_detected_genes_before_mt_removal <- object$nFeature_RNA
    }
    before <- as.data.table(object[[]], keep.rownames = "cell")
    before[, `:=`(qc_keep, keep)]
    object <- subset(object, cells = colnames(object)[keep])
    if (ncol(object) < MIN_CELLS_AFTER_QC) {
        stop("Fewer than ", MIN_CELLS_AFTER_QC, " cells remain after QC in sample ", sample_id)
    }
    mt_features <- grep(CFG$input$mitochondrial_pattern, rownames(object), value = TRUE)
    if (length(mt_features) > 0L) {
        object <- subset(object, features = setdiff(rownames(object), mt_features))
    }
    if (identical(CFG$dataset, "gse223581")) {
        non_mt <- SeuratObject::LayerData(object, assay = "RNA", layer = "counts")
        object$nCount_RNA <- as.numeric(Matrix::colSums(non_mt))
        object$nFeature_RNA <- as.numeric(Matrix::colSums(non_mt > 0))
    }
    list(object = object, qc = qc_table)
}

compute_lineage_selection <- function(object, lineage_scores, lineage_to_cell_type) {
    coverage <- make_lineage_coverage(lineage_scores, lineage_to_cell_type)
    cluster <- as.character(object$seurat_clusters)
    names(cluster) <- colnames(object)
    cluster <- cluster[rownames(coverage)]
    coverage_dt <- as.data.table(coverage, keep.rownames = "cell")
    coverage_dt[, `:=`(cluster, cluster[cell])]
    long <- melt(coverage_dt, id.vars = c("cell", "cluster"), variable.name = "cell_type", value.name = "coverage_score")
    if (identical(CFG$dataset, "gse223581")) {
        summary <- long[, .(n_cells = .N, median_score = median(coverage_score), mean_score = mean(coverage_score)), 
            by = .(cluster, cell_type)]
    }
    else {
        summary <- long[, .(n_cells = .N, median_score = median(coverage_score), mean_score = mean(coverage_score), 
            q25_score = as.numeric(quantile(coverage_score, 0.25)), q75_score = as.numeric(quantile(coverage_score, 
                0.75))), by = .(cluster, cell_type)]
    }
    ranked <- copy(summary)
    setorder(ranked, cluster, -median_score, cell_type)
    ranked[, `:=`(lineage_rank, seq_len(.N)), by = cluster]
    top <- ranked[lineage_rank == 1L, .(cluster, top_cell_type = cell_type, top_median_score = median_score)]
    second <- ranked[lineage_rank == 2L, .(cluster, second_cell_type = cell_type, second_median_score = median_score)]
    hep <- summary[cell_type == "Hepatocyte", .(cluster, hepatocyte_median_score = median_score)]
    nonhep <- setdiff(colnames(coverage), "Hepatocyte")
    cell_hep_wins <- coverage[, "Hepatocyte"] >= apply(coverage[, nonhep, drop = FALSE], 1L, max)
    win_dt <- data.table(cluster = cluster[rownames(coverage)], hepatocyte_wins = cell_hep_wins)[, .(cluster_n_cells = .N, 
        hepatocyte_cell_win_fraction = mean(hepatocyte_wins)), by = cluster]
    candidates <- Reduce(function(x, y) merge(x, y, by = "cluster", all = TRUE, sort = FALSE), list(top, 
        second, hep, win_dt))
    candidates[, `:=`(score_margin_over_second, top_median_score - second_median_score)]
    candidates[, `:=`(hepatocyte_selected, top_cell_type == "Hepatocyte" & hepatocyte_cell_win_fraction >= 
        HEPATOCYTE_MIN_CELL_WIN_FRACTION)]
    list(coverage = coverage, cluster = cluster, summary = summary, top = top, candidates = candidates)
}

# Input counts and observation fields are configured for each dataset.
read_h5_field <- function(h5, name) {
  node <- h5[[paste0('obs/', name)]]
  if (inherits(node, 'H5Group')) {
    codes <- as.integer(node[['codes']][])
    values <- as.character(node[['categories']][])
    return(values[codes + 1L])
  }
  values <- node[]
  categories <- paste0('obs/__categories/', name)
  if ((is.integer(values) || is.numeric(values)) && h5$exists(categories))
    return(as.character(h5[[categories]][])[as.integer(values) + 1L])
  as.character(values)
}

open_input <- function(cfg) {
  fields <- cfg$input$metadata
  if (cfg$input$format == 'seurat_rds') {
    source <- readRDS(cfg$input$path)
    counts <- Matrix::drop0(SeuratObject::LayerData(source, assay='RNA', layer='counts'))
    obs <- source[[]]
    cells <- colnames(counts)
    sample_id <- as.character(obs[cells, fields$sample])
    treatment <- as.character(obs[cells, fields$treatment])
    donor <- sub('_S[0-9]+$', '', sample_id)
    metadata <- data.table(cell=cells, sample_id=sample_id, donor=donor,
      treatment=treatment, patient_id=donor)
    rm(source); invisible(gc())
    index <- list(counts=counts, metadata=metadata)
  } else {
    h5 <- hdf5r::H5File$new(cfg$input$path, mode='r')
    cells <- as.character(h5[['obs/_index']][])
    genes <- as.character(h5[['var/_index']][])
    sample_id <- read_h5_field(h5, fields$sample)
    treatment <- read_h5_field(h5, fields$treatment)
    donor <- if (is.null(fields$donor)) rep('',length(cells)) else read_h5_field(h5,fields$donor)
    metadata <- data.table(cell=cells,sample_id=sample_id,donor=donor,treatment=treatment,
      patient_id=donor)
    if (!is.null(cfg$input$dose_by_sample)) {
      metadata[, treatment := as.character(unlist(cfg$input$dose_by_sample)[sample_id])]
    }
    index <- list(path=cfg$input$path, layer=cfg$input$counts_layer, genes=genes,
      indptr=as.numeric(h5[[paste0(cfg$input$counts_layer,'/indptr')]][]),metadata=metadata)
    h5$close_all()
  }
  samples <- unique(index$metadata[,.(sample_id, donor, treatment,patient_id)])
  if (!is.null(cfg$input$sample_order)) {
    samples[, sample_order := match(sample_id,unlist(cfg$input$sample_order))]
    setorder(samples,sample_order)
  } else {
    samples[, treatment_order := match(treatment,unlist(cfg$input$treatment_order))]
    samples[, donor_order := match(donor,unlist(cfg$input$donor_order))]
    setorder(samples,treatment_order,donor_order)
  }
  samples[, donor_display := donor]
  index$samples <- samples
  index
}

read_sample_counts <- function(index,sample_id) {
  rows <- which(index$metadata$sample_id == sample_id)
  if (!is.null(index$counts)) return(index$counts[,rows,drop=FALSE])
  h5 <- hdf5r::H5File$new(index$path,mode='r')
  on.exit(h5$close_all(),add=TRUE)
  matrix <- h5[[index$layer]]
  starts <- c(1L, which(diff(rows)!=1L)+1L)
  stops <- c(starts[-1L]-1L,length(rows))
  blocks <- lapply(seq_along(starts),function(i) {
    selected <- rows[starts[i]:stops[i]]
    first <- min(selected); last <- max(selected)
    offset <- index$indptr[first]
    n <- index$indptr[last+1L]-offset
    read_values <- function(dataset) {
      space<-dataset$get_space()
      space$select_hyperslab(start=as.numeric(offset),count=as.numeric(n))
      dataset$read_low_level(file_space=space)
    }
    Matrix::sparseMatrix(i=as.integer(read_values(matrix[['indices']])),
      p=as.integer(index$indptr[first:(last+1L)]-offset),
      x=as.numeric(read_values(matrix[['data']])),dims=c(length(index$genes),length(selected)),
      dimnames=list(index$genes,index$metadata$cell[selected]),index1=FALSE,repr='C')
  })
  do.call(cbind,blocks)
}

load_lineages <- function(path) {
  panel <- fread(path)
  ids <- unique(panel$signature)
  list(signatures=setNames(lapply(ids,function(id)unique(panel[signature==id,gene])),ids),
    lineage_map=setNames(vapply(ids,function(id)panel[signature==id,cell_type][1L],character(1)),ids))
}

identify_sample_hepatocytes <- function(counts,info,lineages,max_rank) {
  sample_id <- as.character(info$sample_id[[1L]])
  object <- create_qc_shared(counts,info,NULL)$object
  rna <- SeuratObject::LayerData(object,assay='RNA',layer='counts')
  if (isTRUE(CFG$compute$lineage_before_clustering))
    lineage_scores <- score_ucell_bundle(rna,lineages$signatures,max_rank,paste0(sample_id,' lineage'))$scores
  object <- cluster_seurat_object(object,sample_id,NULL)$object
  if (!isTRUE(CFG$compute$lineage_before_clustering))
    lineage_scores <- score_ucell_bundle(rna,lineages$signatures,max_rank,paste0(sample_id,' lineage'))$scores
  selected <- compute_lineage_selection(object,lineage_scores,lineages$lineage_map)
  # Keep all input cells, including cells removed before clustering.
  tags <- data.table(cell_index=colnames(counts),cell_type='QC_filtered')
  cluster_type <- selected$top$top_cell_type[
    match(as.character(object$seurat_clusters),selected$top$cluster)]
  tags[match(colnames(object),cell_index),cell_type := cluster_type]
  clusters <- selected$candidates[hepatocyte_selected==TRUE,cluster]
  cells <- colnames(object)[as.character(object$seurat_clusters) %in% clusters]
  if (!length(cells)) return(list(counts=NULL,metadata=NULL,tags=tags))
  obs <- as.data.table(object[[]],keep.rownames='cell')[match(cells,cell)]
  meta <- data.table(cell=cells,sample_id=sample_id,donor=as.character(info$donor[[1L]]),
    patient_id=as.character(info$patient_id[[1L]]),treatment=as.character(info$treatment[[1L]]),
    seurat_cluster=as.character(obs$seurat_clusters),nFeature_RNA=obs$nFeature_RNA,
    nCount_RNA=obs$nCount_RNA,percent_mito=obs$percent.mt)
  list(counts=rna[,cells,drop=FALSE],metadata=meta,tags=tags)
}
