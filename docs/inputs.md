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

## Why the big files are not in the repository

GitHub rejects files above 100 MB and recommends staying under 50 MB. The Seurat
object (165 MB) and the GTEx parquet (91 MB) both exceed that, and this server
has no `git-lfs`. They are therefore fetched or requested separately, and
`scripts/download_inputs.sh` automates everything that is publicly available.
