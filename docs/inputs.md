# Inputs and outputs

Every script resolves its own directory and reads its inputs from there, so the
files below sit next to the script unless a path is set explicitly.

## code/figure1a-c — Figure 1a–1c

| File | Size | Where to get it |
|---|---|---|
| `GSE57148_COPD_FPKM_Normalized.txt` | 34 MB | GEO GSE57148, FPKM supplementary table |
| `GSE57148_pdata.csv` | 280 KB | sample annotation parsed from the GSE57148 series matrix |

Both paths are set at the top of the script:

```r
EXPR_FILE  <- "GSE57148_COPD_FPKM_Normalized.txt"
PDATA_FILE <- "GSE57148_pdata.csv"
```

The annotation table needs a `disease_state` column (COPD vs control) plus the
covariates `age`, `sex`, `bmi`, `packyears`, `fev1.pp`, `fev1fvc`.

## code/figure1j-m — Figure 1j–1m

| File | Size | Where to get it |
|---|---|---|
| `Lung.v11.eQTLs.signif_pairs.parquet` | 91 MB | GTEx portal, adult GTEx v11 QTL download |
| `hg38ToHg19.over.chain.gz` | 1.2 MB | UCSC liftOver chain |
| OpenGWAS token | — | `export OPENGWAS_JWT=...` (required since May 2024) |

Outcome GWAS (`ukb-d-COPD_EXCL`, `ebi-a-GCST007431`, `ebi-a-GCST007432`) are
pulled through the OpenGWAS API and cached in `output/cache/`. Re-running with
the cache in place avoids spending API quota.

## code/figure1n-o — Figure 1n–1o

| File | Size | Where to get it |
|---|---|---|
| `data/GSE76925_series_matrix.txt.gz` | 37 MB | GEO GSE76925 |
| `data/GPL10558.annot.gz` | 7 MB | GEO platform GPL10558 |

Clinical variables (age, bmi, packyears, fev1.pp, fev1fvc, laa950, perc15, pi10)
are parsed straight from the `!Sample_characteristics_ch1` lines of the series
matrix, so no separate clinical table is needed.

## code/figure2a — Figure 2a

| File | Size | Where to get it |
|---|---|---|
| `Con_8m_NJP/Con_8m_NJP/` | — | 10x Cell Ranger output, control |
| `COPD_8m_NJP/COPD_8m_NJP/` | — | 10x Cell Ranger output, COPD |
| `COPD-8M-NJP.rds` | 165 MB | output of `01_preprocess_and_integrate.R` |

`01_preprocess_and_integrate.R` reads the two Cell Ranger folders and writes
`COPD-8M-NJP.rds`. `02_annotate_and_UMAP.R` reads that object and writes
`output_clean/`.

## code/figure2b-c — Figure 2b–2c

| File | Size | Where to get it |
|---|---|---|
| `COPD-8M-NJP.rds` | 165 MB | same object as above |
| `kegg_mmu_pathways.rds` | 5 KB | included in `data/reference/` |

`kegg_mmu_pathways.rds` is a cached list of 14 KEGG mouse pathways (cytokine
signalling, glutamatergic/GABAergic/cholinergic/dopaminergic/serotonergic
synapse, synaptic vesicle cycle, TRP channel regulation, axon guidance and
related sets). It is committed because the KEGG REST endpoint changes between
releases and the GSVA result depends on the exact gene sets.

Set the object path in the `PARAMS` block:

```r
PARAMS <- list(seurat_rds = "COPD-8M-NJP.rds", ...)
```

## code/figure2g-l — Figure 2g–2l

Xenium spatial transcriptomics, GEO GSE313006. Four COPD TMA sections are
available; the scripts work on one section at a time.

| File | Size | Where to get it |
|---|---|---|
| `<sample>_cells.csv.gz` | 12–18 MB | GEO GSE313006, per-GSM supplementary |
| `<sample>_matrix.mtx.gz` | 24–51 MB | same |
| `<sample>_barcodes.tsv.gz` | 0.9–1.3 MB | same |
| `<sample>_features.tsv.gz` | 4 KB | same |
| `<sample>_cell_boundaries.parquet` | 20–29 MB | same, optional |
| `<sample>_transcripts.parquet` | 181–410 MB | same, not used by these scripts |
| `sfe_filtered.rds` | — | output of `01_xenium_load_qc_cluster.R` |

`<sample>` is `GSM9358871_COPD_TMA1` … `GSM9358874_COPD_TMA4`. The default in
the script is `GSM9358872_COPD_TMA2`, the section the region of interest in
`02_redbox_recluster.R` was annotated on. Change it with `XENIUM_SAMPLE`.

Only the first four files are needed. The morphology images
(`*_morphology.ome.tif.gz`, 14–19 GB each) and the transcripts table are not
used and do not need to be downloaded.

The region of interest in `02_redbox_recluster.R` is a rectangle in image
coordinates:

```r
red_box_x_range <- c(0, 3750)
red_box_y_range <- c(10180, 13000)
```

Adjust these if you analyse a different section or a different region.

## Why the big files are not in the repository

GitHub rejects files above 100 MB and recommends staying under 50 MB. The Seurat
object (165 MB), the GTEx parquet (91 MB) and the Xenium morphology images
(14–19 GB) all exceed that, and this server has no `git-lfs`. They are therefore
fetched or requested separately, and `scripts/download_inputs.sh` automates
everything that is publicly available.
