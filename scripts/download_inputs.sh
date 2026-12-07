#!/usr/bin/env bash
# =============================================================================
#  Fetch the large input files that are not stored in this repository.
#
#  Usage:  bash scripts/download_inputs.sh [target_dir]
#          target_dir defaults to ./data/raw
#
#  Public files (GEO, GTEx, KEGG) are downloaded directly. Files that cannot be
#  redistributed (the 10x count matrices and the Seurat object) are only
#  reported, with the exact path where the scripts expect them.
# =============================================================================
set -euo pipefail

TARGET="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/raw}"
mkdir -p "$TARGET"
cd "$TARGET"

say() { printf '\n== %s\n' "$*"; }

# ---------------------------------------------------------------- GEO: 1a-c --
say "GSE57148 (figure 1a-c) - FPKM matrix and sample annotation"
if [[ ! -f GSE57148_COPD_FPKM_Normalized.txt ]]; then
  # The FPKM table is a supplementary file of the series
  curl -L --retry 3 -o GSE57148_RAW.tar \
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE57nnn/GSE57148/suppl/GSE57148_RAW.tar"
  tar -xf GSE57148_RAW.tar
  echo "Extracted. The FPKM table is named GSE57148_*FPKM* - rename it to"
  echo "GSE57148_COPD_FPKM_Normalized.txt before running the script."
else
  echo "already present"
fi

if [[ ! -f GSE57148_pdata.csv ]]; then
  curl -L --retry 3 -o GSE57148_series_matrix.txt.gz \
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE57nnn/GSE57148/matrix/GSE57148_series_matrix.txt.gz"
  echo "Sample annotation downloaded. Convert the !Sample_ fields to"
  echo "GSE57148_pdata.csv (one row per GSM, columns disease_state, age, ...)."
else
  echo "already present"
fi

# ---------------------------------------------------------------- GEO: 1n-o --
say "GSE76925 (figure 1n-o) - series matrix and platform annotation"
if [[ ! -f GSE76925_series_matrix.txt.gz ]]; then
  curl -L --retry 3 -o GSE76925_series_matrix.txt.gz \
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76925/matrix/GSE76925_series_matrix.txt.gz"
else
  echo "already present"
fi

if [[ ! -f GPL10558.annot.gz ]]; then
  curl -L --retry 3 -o GPL10558.annot.gz \
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz"
else
  echo "already present"
fi

# -------------------------------------------------------------- GTEx: 1j-m --
say "GTEx v11 lung cis-eQTL (figure 1j-m) - 91 MB parquet"
echo "Download from the GTEx portal (requires accepting the terms):"
echo "  https://gtexportal.org/home/downloads/adult-gtex/qtl"
echo "  file: Lung.v11.eQTLs.signif_pairs.parquet"
echo "Place it in this directory."

say "hg38 -> hg19 chain (figure 1j-m) - liftover"
if [[ ! -f hg38ToHg19.over.chain.gz ]]; then
  curl -L --retry 3 -o hg38ToHg19.over.chain.gz \
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
else
  echo "already present"
fi

# ----------------------------------------------------------- study data: 2a --
say "10x count matrices (figure 2a) - study data, not redistributed"
cat <<'EOF'
The two Cell Ranger output folders are expected next to the script:

  Con_8m_NJP/Con_8m_NJP/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}
  COPD_8m_NJP/COPD_8m_NJP/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}

Request them from the corresponding author, or point the two `dir1` / `dir2`
variables at the top of code/figure2a/01_preprocess_and_integrate.R to your
local copies.
EOF

# ------------------------------------------------- Xenium: figure 2g-l --------
say "GSE313006 Xenium sections (figure 2g-l)"
cat <<'EOF'
Four COPD TMA sections. Only the expression matrix and cell metadata are needed;
the morphology images (14-19 GB each) and the transcripts table are not used.

  <sample>_cells.csv.gz
  <sample>_matrix.mtx.gz
  <sample>_barcodes.tsv.gz
  <sample>_features.tsv.gz
  <sample>_cell_boundaries.parquet   (optional)

Download them from the GEO supplementary files of the GSM you want, e.g.

  https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9358nnn/GSM9358872/suppl/

The scripts default to GSM9358872_COPD_TMA2; override with XENIUM_SAMPLE.
EOF

# --------------------------------------------------------- Seurat object: 2a --
say "COPD-8M-NJP.rds (figure 2a annotation, figure 2b-c GSVA)"
cat <<'EOF'
A 165 MB Seurat object (7,985 cells, 2,000 integrated features). Not stored in
this repository because it exceeds the GitHub file-size limit.

Obtain it from the corresponding author, or rebuild it with

  Rscript code/figure2a/01_preprocess_and_integrate.R

which writes COPD-8M-NJP.rds into its working directory. Then place it in
data/raw/ and set PARAMS$seurat_rds in code/figure2b-c/01_GSVA_heatmap_violin.R
to that path.
EOF

say "Done"
echo "Inputs are in: $TARGET"
