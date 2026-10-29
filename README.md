# HESMAP

HESMAP runs three shared calculations:

1. `01_hepatocytes.R`: sample-level Seurat QC/clustering and lineage UCell scoring to identify hepatocytes.
2. `02_axis_mapping.R`: mapping onto frozen species-matched fasting/refeeding reference axes.
3. `03_differential.py`: cell-level differential effects, consensus difference-in-differences (DiD), complete-ranking GO GSEA, and one combined gene/GO result table.

`run_hesmap.sh` runs the complete workflow. Parameters, literature-derived lineage
gene panels, human/mouse axis models, GO annotations and environment files are
all under `parameters/`. Raw expression data are downloaded separately.

## Environment

Use R 4.5.2 and Python 3.10. R packages are recorded in `parameters/renv.lock`;
Python packages are in `parameters/python_requirements.txt`.

```bash
Rscript parameters/setup.R
python -m pip install -r parameters/python_requirements.txt
```

On macOS, the launcher selects Accelerate for E-MTAB and R reference BLAS for
TCDD/GSE. To use a particular Python installation, set `HESMAP_PYTHON` to its
executable path.

## Download the three inputs

- **E-MTAB-11530:** [processed archive](https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/MTAB/E-MTAB-11530/E-MTAB-11530.processed.2.zip).
  Extract `filtered_joint_scran_normalized_removed_clusters_scRNAseq_10X_precision_toxicology_Harmony_nov21.h5ad`; counts come from `layers/counts`.
- **GSE223581:** [Seurat archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223581/suppl/GSE223581_seurat_objects.tar.gz).
  Extract `seurat_objects/all_lineages.rds`; counts come from `RNA/counts` and retain fractional SoupX correction.
- **TCDD / GSE184506:** [authors' data archive](https://drive.google.com/file/d/11fzDbp0B19Dy47MtD742Jl4Hz2bdSiiq/view?usp=sharing), linked by [scVIDR](https://github.com/BhattacharyaLab/scVIDR#data).
  Extract `nault2021_multiDose.h5ad`; counts come from `X`.

## Run the examples

From the repository directory:

```bash
bash run_hesmap.sh emtab11530 --input /path/to/input.h5ad --output runs/emtab11530
bash run_hesmap.sh tcdd --input /path/to/nault2021_multiDose.h5ad --output runs/tcdd
bash run_hesmap.sh gse223581 --input /path/to/all_lineages.rds --output runs/gse223581
```

Each example uses its YAML file under `parameters/`. Edit or copy a parameter
file to specify input metadata fields, sample/condition order, QC, clustering,
lineage scoring, mapping, control groups, molecular filters and GSEA settings.

Each run produces two final tables:

- `HESMAP_cell_tags.csv`: all input cells, in their original input order.
- `HESMAP_gene_term_results.csv`: significant HESMAP gene/GO results.

`demo_results/<dataset>/` contains these two saved result tables per example.
`cell_mapping.csv.gz` and `_work/` contain intermediate calculations.
The analysis never reads the saved demo tables.
The two final tables are ordinary CSV files and do not need decompression.

