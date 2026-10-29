#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -lt 1 ]; then
  echo 'Usage: bash run_hesmap.sh {emtab11530|tcdd|gse223581|CONFIG.yaml} [--input FILE] [--output DIR]'
  exit 1
fi
config="$1"
shift
repo_root="$(cd "$(dirname "$0")" && pwd)"
cd "$repo_root"
case "$config" in emtab11530|tcdd|gse223581) config="parameters/$config.yaml" ;; esac
export R_LIBS="$repo_root/parameters/library${R_LIBS:+:$R_LIBS}"
if [ "$(uname -s)" = Darwin ]; then
  backend="$(Rscript -e 'cat(yaml::read_yaml(commandArgs(TRUE)[[1L]])$compute$blas)' "$config")"
  r_home="$(R RHOME)"
  if [ "$backend" = accelerate ]; then
    candidate="$r_home/lib/libRblas.vecLib.dylib"
  else
    candidate="$r_home/lib/libRblas.0.dylib"
  fi
  blas_dir="$repo_root/parameters/runtime/$(basename "$config" .yaml)"
  mkdir -p "$blas_dir"
  ln -sf "$candidate" "$blas_dir/libRblas.dylib"
  export R_HOME="$r_home"
  export R_LIBS="$(Rscript -e 'cat(paste(.libPaths(), collapse=":"))')"
  export DYLD_LIBRARY_PATH="$blas_dir${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
  "$r_home/bin/exec/R" --vanilla --slave --file="$repo_root/run_hesmap.R" --args --config "$config" "$@"
else
  Rscript "$repo_root/run_hesmap.R" --config "$config" "$@"
fi
"${HESMAP_PYTHON:-python3}" "$repo_root/03_differential.py" --config "$config" "$@"
