#!/usr/bin/env Rscript
script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][[1L]])
parameters <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
bootstrap <- file.path(parameters, "bootstrap")
dir.create(bootstrap, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(bootstrap, .libPaths()))
if (!requireNamespace("renv", quietly = TRUE))
  install.packages("renv", lib = bootstrap, repos = "https://cloud.r-project.org")
renv::consent(provided = TRUE)
renv::restore(project = parameters, library = file.path(parameters, "library"),
  lockfile = file.path(parameters, "renv.lock"), prompt = FALSE)
