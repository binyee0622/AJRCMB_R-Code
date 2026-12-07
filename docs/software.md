# Software

All scripts were run on R 4.5.3 (Ubuntu 24.04). The versions below are the ones
the reported results were produced with.

## Shared

| Package | Version |
|---|---|
| ggplot2 | 4.0.3 |
| dplyr | 1.1.4 |
| data.table | 1.17.8 |
| patchwork | 1.3.1 |
| cowplot | 1.2.0 |
| ggrepel | 0.9.6 |

## code/figure1a-c

| Package | Version |
|---|---|
| limma | 3.64.3 |
| FactoMineR | 2.12 |
| factoextra | 1.0.7 |
| clusterProfiler | 4.16.0 |
| org.Hs.eg.db | 3.21.0 |
| msigdbr | 25.1.0 |
| STRINGdb | 2.18.0 |
| igraph | 2.1.4 |

## code/figure1j-m

| Package | Version |
|---|---|
| TwoSampleMR | 0.6.8 |
| coloc | 5.2.3 |
| ieugwasr | 1.0.1 |
| nanoparquet | 0.4.0 |
| arrow | 21.0.0 |
| jsonlite | 1.8.9 |

## code/figure1n-o

| Package | Version |
|---|---|
| data.table | 1.17.8 |
| limma | 3.64.3 |
| ggplot2 | 4.0.3 |

## code/figure2a

| Package | Version |
|---|---|
| Seurat | 5.5.1 |
| SeuratObject | 5.1.0 |
| harmony | 2.0.5 |
| Matrix | 1.6-5 |

## code/figure2b-c

| Package | Version |
|---|---|
| Seurat | 5.5.1 |
| GSVA | 2.0.3 |
| limma | 3.64.3 |
| ComplexHeatmap | 2.24.0 |
| circlize | 0.4.16 |
| igraph | 2.1.4 |

## code/figure2g-l

| Package | Version |
|---|---|
| SpatialExperiment | 1.18.0 |
| scran | 1.38.1 |
| scater | 1.38.1 |
| scuttle | 1.20.0 |
| bluster | 1.20.0 |
| BiocNeighbors | 2.4.0 |
| BiocParallel | 1.44.0 |
| igraph | 2.3.3 |
| FNN | 1.1.4.1 |
| pheatmap | 1.0.13 |
| data.table | 1.18.4 |
| Matrix | 1.7.6 |

`arrow` is optional: it is only used to read the cell-boundary parquet for
polygon overlays, and the scripts run without it.

## Notes

- `figure2a/02_annotate_and_UMAP.R` needs no Bioconductor packages beyond Seurat.
- `figure2b-c` runs GSVA in parallel forks; set `PARAMS$gsva_workers` to 1 on a
  machine with limited memory.
- Seurat 5 changed the default `RunUMAP` implementation to the R-native uwot with
  a cosine metric. The scripts pass `reduction`, `dims` and `n.neighbors`
  explicitly, so the embedding does not depend on that default.
