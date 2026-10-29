#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
flag <- function(name,default=NULL) {
  at<-match(name,args)
  if(is.na(at))default else args[[at+1L]]
}
script<-sub('^--file=','',commandArgs()[grepl('^--file=',commandArgs())][[1L]])
root<-dirname(normalizePath(gsub('~+~',' ',script,fixed=TRUE)))
.libPaths(c(file.path(root,'parameters/library'),.libPaths()))
cfg<-yaml::read_yaml(flag('--config'))
resolve<-function(x)if(grepl('^(/|[A-Za-z]:[/\\\\])',x))x else file.path(root,x)
cfg$input$path<-resolve(flag('--input',cfg$input$path))
cfg$output$path<-resolve(flag('--output',cfg$output$path))
cfg$references<-lapply(cfg$references,resolve)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table)
  library(UCell);library(BiocParallel);library(glmGamPoi)
  if(cfg$input$format!='seurat_rds')library(hdf5r)})
options(stringsAsFactors=FALSE,future.globals.maxSize=16*1024^3)
future::plan('sequential')
do.call(RNGkind,as.list(cfg$compute$rng_kind))
e<-new.env(parent=globalenv())
e$CFG<-cfg
source(file.path(root,'01_hepatocytes.R'),local=e)
source(file.path(root,'02_axis_mapping.R'),local=e)
parameters<-list(SEED=as.integer(cfg$compute$seed),
  MIN_FEATURES=as.integer(cfg$qc$min_features),MIN_UMIS=as.integer(cfg$qc$min_counts),
  UPPER_QUANTILE=cfg$qc$upper_quantile,MAX_PERCENT_MT=as.numeric(cfg$qc$max_percent_mt),
  MIN_CELLS_AFTER_QC=as.integer(cfg$qc$min_cells_after_qc),
  N_VARIABLE_FEATURES=as.integer(cfg$clustering$variable_features),
  N_PCS_COMPUTED=as.integer(cfg$clustering$pcs_computed),N_PCS_USED=as.integer(cfg$clustering$pcs_used),
  K_NEIGHBORS=as.integer(cfg$clustering$k_neighbors),RESOLUTION_GRID=unlist(cfg$clustering$resolution_grid),
  TARGET_RESOLUTION=cfg$clustering$target_resolution,MIN_CLUSTERS=as.integer(cfg$clustering$min_clusters),
  MAX_CLUSTERS=as.integer(cfg$clustering$max_clusters),
  MAX_LARGEST_CLUSTER_FRACTION=cfg$clustering$max_largest_cluster_fraction,
  HEPATOCYTE_MIN_CELL_WIN_FRACTION=cfg$selection$hepatocyte_min_cell_win_fraction,
  UCELL_CHUNK_SIZE=as.integer(cfg$compute$ucell_chunk_size),UCELL_NCORES=as.integer(cfg$compute$ucell_ncores),
  DISTANCE_COMPONENT_CAP=as.numeric(cfg$projection$distance_component_cap),
  EXPLANATION_REFERENCE_PERCENTILE_CUTOFF=cfg$projection$acceptance_percentile)
invisible(list2env(parameters,e))
set.seed(e$SEED)
input<-e$open_input(cfg)
lineages<-e$load_lineages(cfg$references$lineages)
model<-readRDS(cfg$references$model)
samples<-as.character(input$samples$sample_id)
subset_arg<-flag('--samples')
if(!is.null(subset_arg))samples<-samples[samples %in% strsplit(subset_arg,',',fixed=TRUE)[[1L]]]
result<-vector('list',length(samples))
lineage_result<-vector('list',length(samples))
for(i in seq_along(samples)){
  sample_id<-samples[i]
  e$message_time('HESMAP sample ',sample_id,' ',i,'/',length(samples))
  counts<-e$read_sample_counts(input,sample_id)
  selected<-e$identify_sample_hepatocytes(counts,input$samples[sample_id==samples[i]],
    lineages,as.integer(model$UCell_maxRank))
  lineage_result[[i]]<-selected$tags
  if(!is.null(selected$counts))result[[i]]<-e$map_hepatocytes(selected,model)
  rm(counts,selected);invisible(gc())
}
mapped<-rbindlist(result,use.names=TRUE,fill=TRUE)
dir.create(cfg$output$path,recursive=TRUE,showWarnings=FALSE)
fwrite(mapped,file.path(cfg$output$path,'cell_mapping.csv.gz'),compress='gzip',quote=TRUE,na='NA')
tags<-e$make_cell_tags(input$metadata$cell,rbindlist(lineage_result),mapped)
fwrite(tags,file.path(cfg$output$path,'HESMAP_cell_tags.csv'),quote=TRUE,na='NA')
message('HESMAP cell mapping complete: ',nrow(mapped),' hepatocytes.')
