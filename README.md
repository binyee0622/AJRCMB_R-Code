# AJRCMB_R-Code

Analysis code for the COPD multi-omics manuscript (SCI). This repository
contains the R scripts that generate each figure panel together with the small
result tables and the reference objects needed to re-run them.

Large inputs (single-cell objects, GEO series matrices, GTEx eQTL parquet) are
**not** stored here. `scripts/download_inputs.sh` fetches the public ones and
prints where the private ones must be placed.

---

## Layout

```
code/                 R scripts, one folder per figure group
data/derived/         result tables produced by code/figure2a (small)
data/reference/       KEGG mouse gene-set cache used by the GSVA script
results/              final result tables, one folder per figure group
scripts/              helper to fetch the large inputs
docs/                 notes on inputs, outputs and software versions
```

## Figures

| Folder | Panels | What it does |
|---|---|---|
| `code/figure1a-c` | 1a–1c | Neural gene sets in GSE57148, limma differential expression, excitatory/inhibitory balance |
| `code/figure1j-m` | 1j–1m | GTEx lung cis-eQTL → COPD / lung function two-sample MR and coloc |
| `code/figure1n-o` | 1n–1o | GSE76925 probe matrix, UCHL1/GAD1 correlation with FEV1/FVC |
| `code/figure2a` | 2a | Mouse trigeminal ganglion scRNA-seq: QC, integration, clustering, cell-type annotation, UMAP |
| `code/figure2b-c` | 2b–2c | Map2⁺ neuron subset, GSVA against KEGG mouse pathways, heat map and pathway violins |
| `code/figure2g-l` | 2g–2l | Xenium spatial transcriptomics of COPD lung tissue: QC, spatial Louvain clustering, region re-clustering and marker genes |

## Required inputs

See `docs/inputs.md` for the exact file names, where each script expects them
and where to obtain them. In short:

| Script | Input | Size | Source |
|---|---|---|---|
| `figure1a-c/01_EI_neural_pathways_COPD.R` | `GSE57148_COPD_FPKM_Normalized.txt`, `GSE57148_pdata.csv` | 34 MB, 280 KB | GEO GSE57148 |
| `figure1j-m/01_MR_and_coloc.R` | `Lung.v11.eQTLs.signif_pairs.parquet` | 91 MB | GTEx v11 |
| `figure1n-o/01_UCHL1_GAD1_FEV1FVC.R` | `GSE76925_series_matrix.txt.gz`, `GPL10558.annot.gz` | 37 MB, 7 MB | GEO GSE76925 |
| `figure2a/01_preprocess_and_integrate.R` | 10x matrices `Con_8m_NJP/`, `COPD_8m_NJP/` | — | study data |
| `figure2a/02_annotate_and_UMAP.R` | `COPD-8M-NJP.rds` (165 MB) | — | output of `01_preprocess_and_integrate.R` |
| `figure2b-c/01_GSVA_heatmap_violin.R` | `COPD-8M-NJP.rds` | — | same object |
| `figure2g-l/01_xenium_load_qc_cluster.R` | `<sample>_cells.csv.gz`, `_matrix.mtx.gz`, `_barcodes.tsv.gz`, `_features.tsv.gz` | 24–51 MB per section | GEO GSE313006 |
| `figure2g-l/02_redbox_recluster.R` | `sfe_filtered.rds` | — | output of `01_xenium_load_qc_cluster.R` |

`COPD-8M-NJP.rds` is a Seurat object of 7,985 cells and 2,000 integrated
features. It is available from the corresponding author on request; the object
is the direct output of `code/figure2a/01_preprocess_and_integrate.R`, so it can
also be rebuilt from the raw 10x matrices.

## How to run

Each script resolves its own directory, so they can be started from anywhere:

```bash
Rscript code/figure2a/02_annotate_and_UMAP.R
```

`figure2b-c/01_GSVA_heatmap_violin.R` reads all of its settings from a single
`PARAMS` list at the top of the file, including the path to the Seurat object:

```r
PARAMS <- list(
  seurat_rds = "COPD-8M-NJP.rds",   # <- point this at the downloaded object
  ...
)
```

`figure1j-m/01_MR_and_coloc.R` needs an OpenGWAS token:

```bash
export OPENGWAS_JWT="<your token>"
```

The spatial scripts take the section and the region from environment variables:

```bash
XENIUM_SAMPLE=GSM9358872_COPD_TMA2 \
  Rscript code/figure2g-l/01_xenium_load_qc_cluster.R

Rscript code/figure2g-l/02_redbox_recluster.R
```

`01_xenium_load_qc_cluster.R` writes `sfe_filtered.rds`, which
`02_redbox_recluster.R` reads. The region of interest is a rectangle in image
coordinates set at the top of the second script.

## Software

R 4.5.3. Package versions per figure are listed in `docs/software.md`.
The main dependencies are Seurat 5.5.1, limma, GSVA, clusterProfiler,
TwoSampleMR, coloc, SpatialExperiment, scran and ggplot2.

## Results already included

`results/` holds the tables the scripts write, so the numbers in the manuscript
can be checked without re-running anything:

- `results/figure1j-m/` — MR estimates (IVW, MR-Egger, weighted median/mode, Wald ratio), heterogeneity and pleiotropy tests, coloc posterior probabilities
- `results/figure1n-o/` — analysis dataset, correlation results, adjusted models
- `results/figure2b-c/` — limma results, GSVA z-score matrix, STRING interaction table

## Citation

Manuscript under review at *American Journal of Respiratory Cell and Molecular
Biology*. Please cite the paper when using this code.
