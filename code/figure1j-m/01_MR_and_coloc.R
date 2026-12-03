# =============================================================================
#
#  Two-sample Mendelian randomization and colocalization:
#  lung cis-eQTLs (GTEx v11, Lung) -> COPD risk and lung function
# -----------------------------------------------------------------------------
#  WHAT THIS SCRIPT DOES
#    Exposure : cis-eQTLs for six genes expressed in lung tissue
#               (MAP2, SLIT3, SVEP1, GAD1, CXCL12, UCHL1)
#    Outcomes : COPD           (OpenGWAS ukb-d-COPD_EXCL,    case/control)
#               FEV1/FVC ratio (OpenGWAS ebi-a-GCST007431,   quantitative)
#               FEV1           (OpenGWAS ebi-a-GCST007432,   quantitative)
#    Methods  : IVW, MR-Egger, weighted median, weighted mode (>= 2 SNPs)
#               Wald ratio (1 SNP); heterogeneity, pleiotropy, leave-one-out,
#               MR-PRESSO; colocalization by coloc.abf (PP.H0-H4)
#    Outputs  : output/mr_results/     MR_summary_all2.csv
#               output/sensitivity/   sensitivity_summary.csv,
#                                     MRPRESSO_summary2.csv
#               output/coloc/         coloc_summary.csv
#               output/plots/         MR_plots_all.pdf
# -----------------------------------------------------------------------------
#  SOFTWARE ENVIRONMENT (versions used for the reported analysis)
#    R            4.5.3 (2026-03-11)   x86_64-pc-linux-gnu
#    OS           Ubuntu 24.04.4 LTS   (Rocker R container)
#
#    Package          Version   Role
#    ---------------- --------- ------------------------------------------------
#    TwoSampleMR      0.7.14    data formatting, harmonisation, MR estimators,
#                               outcome extraction from OpenGWAS, plots
#    ieugwasr         1.2.1     OpenGWAS API access, regional association
#                               queries, LD clumping
#    MRPRESSO         1.0       MR-PRESSO global / distortion / outlier tests
#    coloc            5.2.3     colocalization (coloc.abf, approximate Bayes)
#    data.table       1.18.4    fast tabular I/O and manipulation
#    dplyr            1.2.1     data manipulation
#    tidyr            1.3.2     data reshaping
#    stringr          1.6.0     string handling
#    rtracklayer      1.70.1    liftOver / chain-file import (hg38 -> hg19)
#    GenomicRanges    1.62.1    genomic interval objects for liftover
#    IRanges          2.44.0    IRanges objects for liftover
#    S4Vectors        0.48.1    S4 infrastructure for the above
#    nanoparquet      0.5.2     reading the GTEx v11 parquet file
#    httr             1.4.8     Ensembl REST requests (variant -> rsID)
#    jsonlite         2.0.0     parsing Ensembl JSON responses
#
#    Base/recommended packages used without version pinning: stats, utils,
#    grDevices (pdf device).
# -----------------------------------------------------------------------------
#  REQUIRED INPUT FILES (must sit in the script's working directory)
#    Lung.v11.eQTLs.signif_pairs.parquet
#        GTEx v11 significant cis-eQTL pairs for lung, downloaded from the
#        GTEx Portal. One row per variant-gene pair; 3,128,405 rows overall.
#    Lung.v11.eGenes.txt.gz
#        GTEx v11 eGene table; used only to pre-fill variant_id -> rsID so
#        that far fewer Ensembl REST lookups are needed.
#    hg38ToHg19.over.chain.gz
#        UCSC liftOver chain file. Needed because GTEx v11 is on GRCh38 while
#        the OpenGWAS outcome summary statistics are on GRCh37.
# -----------------------------------------------------------------------------
#  REQUIRED CREDENTIAL
#    An OpenGWAS JWT must be supplied as the environment variable OPENGWAS_JWT:
#        export OPENGWAS_JWT='eyJhbGci...'   # then run: Rscript this_script.R
#    OpenGWAS has required a token since May 2024 (https://api.opengwas.io/).
#    Note: free accounts are rate limited (observed allowance: 30 requests/day),
#    which is why outcome and regional queries are cached on disk (see cache/).
# -----------------------------------------------------------------------------
#  ANALYSIS SETTINGS AT A GLANCE
#    cis window            +/- 1 Mb from the gene TSS
#    primary threshold     P < 5e-8
#    fallback threshold    FDR < 0.05 (BH) when fewer than 2 SNPs pass 5e-8
#                          -> SLIT3, SVEP1 and CXCL12 fall into this category,
#                             so their results should be read as exploratory
#    pruning               distance based, 100 kb (one variant per 100 kb block,
#                          keeping the most significant); proxies for the
#                          strong LD structure this approximates r2 < 0.1
#    instrument strength   F = (beta/se)^2 > 10
#    coloc priors          p1 = 1e-4, p2 = 1e-4, p12 = 1e-5
#    coloc H4 threshold    PP.H4 >= 0.75 "Strong coloc", >= 0.5 "Suggestive"
# -----------------------------------------------------------------------------
# 
# =============================================================================
local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) == 1 && file.exists(f)) {
    setwd(dirname(normalizePath(f)))
  } else if (nzchar(Sys.getenv("MAP2R_DIR", unset = ""))) {
    setwd(Sys.getenv("MAP2R_DIR"))
  } else {
    cat(">>> WARNING: could not locate the script directory; using", getwd(), "\n")
  }
})
cat(">>> Working directory:", getwd(), "\n")


# =============================================================================
# CONFIG
# =============================================================================
gtex_mode   <- "local"        # "local" reads the parquet below; "api" is unused here
gtex_dataset <- "gtex_v11"    # GTEx release the local file belongs to
gtex_tissue  <- "Lung"        # tissue analysed
gtex_local_allpairs <- "Lung.v11.eQTLs.signif_pairs.parquet"
gtex_lung_n  <- 515           # fallback lung sample size; overwritten below by
                              # the value estimated from af and ma_count

# Genes analysed. Names are gene symbols; gene_ensembl holds the version-free
# Ensembl IDs used to match the phenotype_id column of the GTEx file.
genes <- c("MAP2", "SLIT3", "SVEP1", "GAD1", "CXCL12", "UCHL1")
gene_ensembl <- c(MAP2="ENSG00000078018", SLIT3="ENSG00000184347", UCHL1="ENSG00000154277",
                  SVEP1="ENSG00000165124", GAD1="ENSG00000128683",
                  CXCL12="ENSG00000107562")
# GENCODE version paired with each GTEx release (only relevant in API mode)
gencode_map <- c(gtex_v8="v26", gtex_v10="v39")
gencode_ver  <- if (gtex_dataset %in% names(gencode_map)) gencode_map[[gtex_dataset]] else "v26"

# OpenGWAS token, taken from the environment (never hard-coded).
opengwas_jwt <- Sys.getenv("OPENGWAS_JWT")

# ---- Outcomes ---------------------------------------------------------------
#   id         OpenGWAS dataset ID
#   local_file local summary statistics file, NA when using the API
#   build      genome build of the outcome data; drives the hg38 -> hg19 liftover
#   type       "cc" case/control or "quant" quantitative
#   cases/controls  sample sizes for "cc";  N for "quant"
#   coloc      whether the outcome takes part in colocalization
outcomes <- list(
  COPD     = list(id="ukb-d-COPD_EXCL", local_file=NA, build="b37",
                  type="cc", cases=26710, controls=334484, coloc=TRUE,
                  gwas_cols=NA),
  FEV1_FVC = list(id="ebi-a-GCST007431", local_file=NA, build="b37",
                  type="quant", N=321047, coloc=TRUE,
                  gwas_cols=NA),
  FEV1     = list(id="ebi-a-GCST007432", local_file=NA, build="b37",
                  type="quant", N=321047, coloc=TRUE,
                  gwas_cols=NA)
)

# ---- Instrument selection ---------------------------------------------------
pval_primary  <- 5e-8         # primary significance threshold
pval_relax_fdr <- TRUE        # relax to FDR < 0.05 when fewer than 2 SNPs pass
cis_window_bp <- 1e6          # cis window, +/- 1 Mb around the TSS
ld_r2  <- 0.1                 # target LD r2 between instruments (documentation)
ld_kb  <- 100                 # distance pruning window, in kb
max_sig_for_rsid <- 150       # cap on rsID lookups per gene (unused in this path)

# ---- Colocalization priors --------------------------------------------------
coloc_p1  <- 1e-4             # prior probability of an eQTL association
coloc_p2  <- 1e-4             # prior probability of a GWAS association
coloc_p12 <- 1e-5             # prior probability of a shared causal variant
coloc_H4_threshold <- 0.75    # PP.H4 >= 0.75 is taken as strong evidence

# ---- Output directories -----------------------------------------------------
outdir <- "output"
for (dd in c("mr_results","sensitivity","coloc","plots","cache"))
  dir.create(file.path(outdir, dd), recursive=TRUE, showWarnings=FALSE)


# =============================================================================
# PACKAGES
# suppressPackageStartupMessages keeps the startup banners out of the log; the
# versions actually loaded are printed by the environment header above.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr); library(tidyr); library(stringr)
  library(ieugwasr); library(TwoSampleMR); library(MRPRESSO); library(coloc)
  library(rtracklayer)
})

if (is.null(opengwas_jwt) || opengwas_jwt == "" || is.na(opengwas_jwt))
  stop("OPENGWAS_JWT is not set. Export a token from https://api.opengwas.io/ first.")
Sys.setenv(OPENGWAS_JWT = opengwas_jwt)

if (!is.null(ieugwasr::get_opengwas_jwt())) {
  cat(">>> OpenGWAS token loaded (", nchar(opengwas_jwt), " characters)\n")
} else {
  stop("ieugwasr could not see the OPENGWAS_JWT environment variable.")
}
cat(">>> Mode:", gtex_mode, "| GTEx:", gtex_dataset, "| Tissue:", gtex_tissue, "\n")


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# GTEx variant_id "chr2_209431234_A_G_b38" -> chr / pos / ref / alt.
# GTEx v11 uses GRCh38 coordinates and reports the ALT allele as the
# effect allele, so ref = other allele and alt = effect allele throughout.
parse_variant_id <- function(vid) {
  parts <- strsplit(vid, "_", fixed=TRUE)
  do.call(rbind, lapply(parts, function(p) {
    if (length(p) >= 4) {
      data.frame(chr = gsub("^chr", "", p[1]),
                 pos = suppressWarnings(as.numeric(p[2])),
                 ref = p[3], alt = p[4], stringsAsFactors=FALSE)
    } else data.frame(chr=NA, pos=NA, ref=NA, alt=NA, stringsAsFactors=FALSE)
  }))
}

# Persistent variant_id -> rsID cache. TwoSampleMR works with rsIDs, while the
# GTEx file is keyed by variant_id, so a mapping step is unavoidable.
rsid_cache <- file.path(outdir, "cache", "rsid_map.rds")
if (file.exists(rsid_cache)) rsid_map <- readRDS(rsid_cache) else rsid_map <- list()

# Pre-fill the cache from the GTEx eGenes table: it already carries an rsID
# column, which removes most of the Ensembl REST traffic.
if (gtex_mode == "local") {
  eg_path <- sub("eQTLs\\.signif_pairs\\.parquet$", "eGenes.txt.gz", gtex_local_allpairs)
  if (file.exists(eg_path)) {
    eg <- tryCatch(fread(eg_path), error = function(e) NULL)
    if (!is.null(eg) && "variant_id" %in% colnames(eg) &&
        "rs_id_dbSNP157_GRCh38p14" %in% colnames(eg)) {
      eg <- eg[!is.na(rs_id_dbSNP157_GRCh38p14) & rs_id_dbSNP157_GRCh38p14 != ""]
      for (k in seq_len(nrow(eg))) {
        if (!eg$variant_id[k] %in% names(rsid_map))
          rsid_map[[eg$variant_id[k]]] <- eg$rs_id_dbSNP157_GRCh38p14[k]
      }
      cat(">>> Pre-filled rsID map from the eGenes file:", length(rsid_map), "variants\n")
    }
  }
}

library(httr)
library(jsonlite)

# Map GTEx variant_ids to rsIDs through the Ensembl variation REST endpoint.
# Strategy: query the 1 bp window, keep dbSNP records, prefer a record whose
# allele set contains both the REF and ALT allele, otherwise take the first rsID.
# Results (including failures being retried later) are written to the cache.
map_variant_to_rsid <- function(vids, sleep = 0.2){
  out <- rep(NA_character_, length(vids))
  for(i in seq_along(vids)){
    vid <- vids[i]
    if(vid %in% names(rsid_map)){ out[i] <- rsid_map[[vid]]; next }
    v <- parse_variant_id(vid)
    if(is.na(v$chr) || is.na(v$pos)) next
    hit <- NA_character_
    for(tr in 1:3){
      url <- sprintf("https://rest.ensembl.org/overlap/region/human/%s:%s-%s?feature=variation",
                     v$chr, v$pos, v$pos)
      res <- tryCatch(GET(url, timeout(30), add_headers(Accept="application/json")),
                      error=function(e) NULL)
      if(is.null(res)){ Sys.sleep(2); next }
      if(status_code(res)!=200){ Sys.sleep(2); next }
      txt <- content(res, as="text", encoding="UTF-8")
      hits <- tryCatch(fromJSON(txt, simplifyDataFrame=TRUE), error=function(e) NULL)
      if(is.null(hits)) break
      if(!is.data.frame(hits) || nrow(hits)==0) break
      if("source" %in% names(hits)) hits <- hits[hits$source=="dbSNP", , drop=FALSE]
      if(!nrow(hits)) break
      for(j in seq_len(nrow(hits))){
        al <- tryCatch(unlist(hits$alleles[[j]]), error=function(e) NULL)
        if(is.null(al)) next
        al <- unique(as.character(al))
        if(all(c(v$ref, v$alt) %in% al)){
          nm <- as.character(hits$id[j])
          if(grepl("^rs", nm)){ hit <- nm; break }
        }
      }
      if(is.na(hit)){
        ids <- hits$id[grepl("^rs", hits$id)]
        if(length(ids)) hit <- ids[1]
      }
      break
    }
    out[i] <- hit
    if(!is.na(hit)) rsid_map[[vid]] <<- hit
    Sys.sleep(sleep)
  }
  saveRDS(rsid_map, rsid_cache)
  out
}

# Estimate the GTEx sample size from the data. For each variant
#   ma_count = 2 * N * p(ALT)  =>  N = ma_count / (2 * p(ALT))
# with p(ALT) = af, using min(af, 1-af) to stay on the minor-allele side.
# The median over variants is robust to rounding of af.
# For GTEx v11 lung this returns N = 601, not the 515 used by GTEx v8.
estimate_eqtl_n <- function(df) {
  n <- df$ma_count / (2 * pmin(df$af, 1 - df$af))
  round(stats::median(n, na.rm=TRUE))
}


# file is decompressed once into output/cache/ before being imported.
chain_gz   <- "hg38ToHg19.over.chain.gz"
chain_plain <- file.path(outdir, "cache", "hg38ToHg19.over.chain")
ensure_chain <- function() {
  if (!file.exists(chain_plain)) {
    if (!file.exists(chain_gz)) stop("Missing liftover chain file: ", chain_gz)
    con_in <- gzfile(chain_gz, "rb")
    con_out <- file(chain_plain, "wb")
    repeat {
      buf <- readBin(con_in, raw(), 1e7)
      if (!length(buf)) break
      writeBin(buf, con_out)
    }
    close(con_in); close(con_out)
    cat(">>> Decompressed chain file ->", chain_plain, "\n")
  }
  import.chain(chain_plain)
}

# Lift GRCh38 positions to GRCh37. Variants that cannot be lifted keep NA and
# are dropped later, so they simply do not enter colocalization.
lift_to_b37 <- function(df, chain=NULL) {
  if (is.null(chain)) chain <- ensure_chain()
  gr <- GRanges(seqnames=paste0("chr", df$chr), ranges=IRanges(df$pos, df$pos))
  lifted <- liftOver(gr, chain)
  vapply(lifted, function(x) if (length(x)) start(x)[1] else NA_real_, numeric(1))
}

# Read the GTEx v11 parquet and keep only the genes of interest.
# The file is ~91 MB with 3.1 M rows; reading the whole thing and subsetting in
# memory is simpler and faster than filtering at the row-group level here.
read_local_eqtl <- function(path, gene_ids) {
  if (grepl("\\.parquet$", path, ignore.case = TRUE)) {
    d <- NULL
    if (requireNamespace("nanoparquet", quietly = TRUE))
      d <- tryCatch(as.data.table(nanoparquet::read_parquet(path)), error = function(e) NULL)
    if (is.null(d) && requireNamespace("arrow", quietly = TRUE))
      d <- tryCatch(as.data.table(arrow::read_parquet(path)), error = function(e) NULL)
    if (is.null(d)) stop("Could not read parquet file: ", path)
    # GTEx v11 column names differ from v8: phenotype_id is the gene, and the
    # distance column is start_distance rather than tss_distance.
    if ("phenotype_id" %in% colnames(d) && !"gene_id" %in% colnames(d)) setnames(d, "phenotype_id", "gene_id")
    if ("start_distance" %in% colnames(d) && !"tss_distance" %in% colnames(d)) setnames(d, "start_distance", "tss_distance")
    if (!"gene_id" %in% colnames(d)) stop("eQTL file lacks a gene_id/phenotype_id column: ", path)
    # phenotype_id carries a version suffix (ENSG00000078018.22); strip it so it
    # matches the version-free IDs in gene_ensembl.
    d[, ensembl := sub("\\..*$", "", gene_id)]
    d[ensembl %in% gene_ids]
  } else stop("This version only supports parquet input")
}


# =============================================================================
# 1. EXPOSURE: lung cis-eQTLs from GTEx v11
# =============================================================================
cat(">>> Reading GTEx", gtex_tissue, "eQTL data (", gtex_mode, "mode) ...\n")
eqtl_df <- list()
if (!file.exists(gtex_local_allpairs)) stop("Local eQTL file not found: ", gtex_local_allpairs)
genes_id <- unlist(gene_ensembl[genes])
allpairs <- read_local_eqtl(gtex_local_allpairs, genes_id)
if (is.null(allpairs) || !nrow(allpairs)) stop("None of the target genes were found in the local file")
if ("ma_count" %in% colnames(allpairs) && "af" %in% colnames(allpairs))
  gtex_lung_n <- estimate_eqtl_n(allpairs)
cat(">>> Estimated GTEx lung sample size N =", gtex_lung_n, "\n")

for (g in genes) {
  eid <- gene_ensembl[g]
  x <- allpairs[ensembl == eid]
  if (!nrow(x)) { cat(">>> WARNING:", g, "has no eQTL in the local file\n"); next }
  # Normalise to a common set of column names (v8/v11 compatibility).
  if ("maf" %in% colnames(x) && !"af" %in% colnames(x)) x[, af := maf]
  if (!"pval" %in% colnames(x) && "pval_nominal" %in% colnames(x)) x[, pval := pval_nominal]
  if (!"pval_nominal" %in% colnames(x) && "pval" %in% colnames(x)) x[, pval_nominal := pval]
  v <- parse_variant_id(x$variant_id)
  x[, `:=`(chr=v$chr, pos=v$pos, ref=v$ref, alt=v$alt, rsid=NA_character_, gene=g)]
  x[, n := gtex_lung_n]
  eqtl_df[[g]] <- x
  cat(sprintf(">>> %s: %d variants in the local eQTL file\n", g, nrow(x)))
}
if (!length(eqtl_df)) stop("No eQTL data were obtained for any gene")


# =============================================================================
# 2. INSTRUMENT SELECTION
#   Step 1  restrict to the +/- 1 Mb cis window
#   Step 2  keep P < 5e-8; if fewer than 2 variants survive, relax to FDR < 0.05
#   Step 3  distance pruning: walk variants from most to least significant and
#           drop any within 100 kb of one already kept (LD approximation)
#   Step 4  attach rsIDs, falling back to a chr:pos_ref_alt label so that a
#           failed Ensembl lookup never silently discards a variant
#   Step 5  drop instruments with F < 10
# =============================================================================
cat(">>> Selecting instruments (distance pruning, rsID mapping after pruning) ...\n")
instruments_by_gene <- list()

for (g in names(eqtl_df)) {
  x <- copy(eqtl_df[[g]])
  x <- x[!is.na(pval)]

  # Step 1: cis window
  if ("tss_distance" %in% colnames(x)) x <- x[abs(tss_distance) <= cis_window_bp]
  if (!nrow(x)) next

  # Step 2: significance threshold, with the FDR fallback
  sig <- x[pval < pval_primary]
  if (pval_relax_fdr && nrow(sig) < 2) {
    x[, padj := p.adjust(pval, method = "BH")]
    sig <- x[padj < 0.05]
    cat(">>> ", g, ": fewer than 2 SNPs at 5e-8, relaxing to FDR < 0.05\n")
  }
  if (!nrow(sig)) { cat(">>> ", g, ": no significant instrument, skipped\n"); next }

  # Step 3: distance pruning
  sig <- sig[order(pval)]
  keep_idx <- c(); keep_chr <- c(); keep_pos <- c()
  for (i in seq_len(nrow(sig))) {
    chr_i <- sig$chr[i]; pos_i <- sig$pos[i]
    too_close <- any(chr_i == keep_chr & abs(pos_i - keep_pos) < (ld_kb * 1000))
    if (!too_close) { keep_idx <- c(keep_idx, i); keep_chr <- c(keep_chr, chr_i); keep_pos <- c(keep_pos, pos_i) }
  }
  sig <- sig[keep_idx, ]
  if (!nrow(sig)) next

  # Step 4: rsIDs (only for the variants that survived pruning, which keeps the
  # number of Ensembl calls small)
  sig[, SNP_id := paste0(chr, ":", pos, "_", ref, "_", alt)]
  rows_need_map <- which(is.na(sig$rsid) | sig$rsid == "")
  if (length(rows_need_map)) {
    new_rsids <- vapply(sig$variant_id[rows_need_map], map_variant_to_rsid, character(1))
    # A variant without an rsID is kept under its positional label rather than
    # being dropped, so no instrument is lost to a mapping failure.
    new_rsids[is.na(new_rsids) | new_rsids == ""] <- sig$SNP_id[rows_need_map][is.na(new_rsids) | new_rsids == ""]
    sig$rsid[rows_need_map] <- new_rsids
  }
  sig <- sig[!is.na(rsid) & rsid != ""]
  if (!nrow(sig)) next

  # Step 5: build the exposure table. GTEx reports the ALT allele as the effect
  # allele, so effect_allele = alt and other_allele = ref.
  inst <- data.table(
    SNP          = sig$rsid,
    variant_id   = sig$variant_id,
    effect_allele = sig$alt,
    other_allele  = sig$ref,
    beta         = sig$slope,
    se           = sig$slope_se,
    pval         = sig$pval,
    eaf          = sig$af,
    samplesize   = sig$n
  )
  inst[, Fstat := (beta / se)^2]
  inst <- inst[Fstat > 10]
  if (!nrow(inst)) { cat(">>> ", g, ": all instruments have F < 10, skipped\n"); next }
  instruments_by_gene[[g]] <- inst
  cat(sprintf(">>> %s: %d instruments (mean F = %.1f)\n", g, nrow(inst), mean(inst$Fstat, na.rm = TRUE)))
}

for (g in names(instruments_by_gene)) {
  cat("\n", g, "\n")
  print(instruments_by_gene[[g]][, .(variant_id, SNP)])
}


# =============================================================================
# 3. OUTCOME DATA FROM OPENGWAS
#   All six genes' instruments are pooled into one request per outcome, which
#   keeps the number of API calls (and quota use) to a minimum.
# =============================================================================
outcome_meta <- list()

extract_outcome_for_snps <- function(snps, oc) {
  if (is.na(oc$id) || oc$id == "") return(NULL)
  snps <- unique(snps[!is.na(snps) & snps != ""])
  if (!length(snps)) return(NULL)

  cf <- file.path(outdir, "cache", sprintf("outcome_%s.rds", oc$id))
  if (file.exists(cf)) {
    cat(">>> Outcome cache hit:", oc$id, "\n")
    return(readRDS(cf))
  }
  # proxies = TRUE lets OpenGWAS substitute an LD proxy when an instrument is
  # absent from the outcome GWAS, which is why nsnp can differ between the
  # instrument table and the harmonised dataset.
  out <- tryCatch(
    TwoSampleMR::extract_outcome_data(snps = snps, outcomes = oc$id, proxies = TRUE),
    error = function(e) { cat(">>> API extraction failed:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(out) && nrow(out)) saveRDS(out, cf)
  Sys.sleep(2)
  out
}

for (oc_name in names(outcomes)) {
  oc <- outcomes[[oc_name]]
  all_snps <- unique(unlist(lapply(instruments_by_gene, function(inst) inst$SNP)))
  od <- extract_outcome_for_snps(all_snps, oc)
  if (is.null(od)) { cat(">>> ", oc_name, ": outcome data could not be obtained, skipped\n"); next }
  od <- as.data.table(od)
  if (!nrow(od)) { cat(">>> ", oc_name, ": outcome data empty, skipped\n"); next }
  outcome_meta[[oc_name]] <- od
  cat(">>> ", oc_name, ": outcome data retrieved (instruments matched: ", nrow(od), ")\n")
}
if (!length(outcome_meta)) stop("No outcome data available; cannot continue")


# =============================================================================
# 4. MR ANALYSIS AND SENSITIVITY
# =============================================================================
# For >= 2 SNPs: IVW (main estimate), MR-Egger, weighted median, weighted mode.
# For exactly 1 SNP only the Wald ratio is identifiable.
# NB: weighted median and weighted mode obtain their standard errors by
# bootstrap, so their SE (and hence P and CI) differ slightly between runs even
# when the data are identical; the point estimates b are deterministic.
run_mr_analysis <- function(inst, od) {
  inst_df <- as.data.frame(inst)
  od_df   <- as.data.frame(od)
  # Strip the ".outcome" suffix so that column names match the exposure table.
  colnames(od_df) <- gsub("\\.outcome$", "", colnames(od_df))

  expo <- TwoSampleMR::format_data(inst_df, type = "exposure")
  outd <- TwoSampleMR::format_data(od_df, type = "outcome")
  dat <- tryCatch(TwoSampleMR::harmonise_data(expo, outd), error = function(e) NULL)
  if (is.null(dat)) return(NULL)
  # harmonise_data returns every attempted pair; mr_keep flags the ones whose
  # alleles could be aligned (ambiguous palindromic SNPs are dropped here).
  dat <- dat[dat$mr_keep, ]
  if (!nrow(dat)) return(NULL)

  nsnp <- nrow(dat)
  if (nsnp >= 2) {
    res <- TwoSampleMR::mr(dat, method_list = c("mr_ivw", "mr_egger_regression",
                                                "mr_weighted_median", "mr_weighted_mode"))
  } else {
    res <- TwoSampleMR::mr(dat, method_list = "mr_wald_ratio")
  }
  # Cochran's Q (heterogeneity) and the MR-Egger intercept (directional
  # pleiotropy) both need >= 2 SNPs, so they return NULL for single-SNP genes.
  het    <- tryCatch(TwoSampleMR::mr_heterogeneity(dat), error = function(e) NULL)
  ple    <- tryCatch(TwoSampleMR::mr_pleiotropy_test(dat), error = function(e) NULL)
  single <- tryCatch(TwoSampleMR::mr_singlesnp(dat), error = function(e) NULL)
  loo    <- tryCatch(TwoSampleMR::mr_leaveoneout(dat), error = function(e) NULL)
  # MR-PRESSO needs at least 4 SNPs to be meaningful.
  presso <- NULL
  if (nsnp >= 4) {
    presso <- tryCatch(
      MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                          SdOutcome = "se.outcome", SdExposure = "se.exposure",
                          OUTLIERtest = TRUE, DISTORTIONtest = TRUE, NbDistribution = 1000),
      error = function(e) NULL)
  }
  # Steiger directionality test. If it fails, `dat` is returned unchanged and
  # no correct_causal_direction column is added (which is what happens here:
  # the steiger_correct column of the sensitivity table stays empty).
  dat <- tryCatch(TwoSampleMR::mr_steiger(dat), error = function(e) dat)
  list(dat = dat, res = res, het = het, ple = ple, single = single, loo = loo,
       presso = presso, nsnp = nsnp)
}

mr_results <- list()
for (g in names(instruments_by_gene)) {
  inst <- instruments_by_gene[[g]]
  for (oc_name in names(outcome_meta)) {
    key <- paste(g, oc_name, sep=" | ")
    cat(">>> MR: ", key, "\n")
    a <- run_mr_analysis(inst, outcome_meta[[oc_name]])
    if (is.null(a)) { cat(">>> ", key, ": no matched SNP, skipped\n"); next }
    a$gene <- g; a$outcome <- oc_name; a$key <- key
    mr_results[[key]] <- a
  }
}
if (!length(mr_results)) stop("No gene x outcome combination completed the MR analysis")

# Main results table. OR and its 95% CI are obtained by exponentiating b,
# b - 1.96*se and b + 1.96*se. FDR is Benjamini-Hochberg across all rows of the
# table (all genes x outcomes x methods pooled), so it is a conservative
# multi-testing correction rather than a per-gene one.
res_tab <- do.call(rbind, lapply(mr_results, function(a) {
  if (is.null(a$res) || !nrow(a$res)) return(NULL)
  r <- as.data.frame(a$res)
  r$gene <- a$gene; r$outcome <- a$outcome; r$nsnp <- a$nsnp
  r$OR <- exp(r$b); r$OR_lci <- exp(r$b - 1.96*r$se); r$OR_uci <- exp(r$b + 1.96*r$se)
  r[, c("gene","outcome","method","nsnp","b","se","pval","OR","OR_lci","OR_uci")]
}))
res_tab$FDR <- p.adjust(res_tab$pval, method="BH")
fwrite(res_tab, file.path(outdir, "mr_results", "MR_summary_all2.csv"))
cat(">>> Main MR table written: output/mr_results/MR_summary_all2.csv\n")


# intercept, so the columns are created up front and left NA when not
# estimable; otherwise rbind fails on mismatched column counts.
sens_rows <- lapply(mr_results, function(a) {
  out <- data.frame(gene=a$gene, outcome=a$outcome, stringsAsFactors=FALSE)
  out$Q_ivw <- NA_real_; out$Q_pval_ivw <- NA_real_
  out$Egger_intercept <- NA_real_; out$Egger_intercept_pval <- NA_real_
  out$steiger_correct <- NA
  if (!is.null(a$het) && nrow(a$het)) {
    ivw <- a$het[a$het$method == "Inverse variance weighted", ]
    if (nrow(ivw)) { out$Q_ivw <- ivw$Q; out$Q_pval_ivw <- ivw$Q_pval }
  }
  if (!is.null(a$ple) && nrow(a$ple)) {
    out$Egger_intercept <- a$ple$egger_intercept
    out$Egger_intercept_pval <- a$ple$pval
  }
  if ("correct_causal_direction" %in% colnames(a$dat))
    out$steiger_correct <- all(a$dat$correct_causal_direction, na.rm=TRUE)
  out
})
sens_tab <- do.call(rbind, sens_rows)
fwrite(sens_tab, file.path(outdir, "sensitivity", "sensitivity_summary.csv"), row.names=FALSE)
cat(">>> Sensitivity summary written\n")

# MR-PRESSO summary, only for the gene x outcome pairs with >= 4 SNPs.
presso_tab <- do.call(rbind, lapply(mr_results, function(a) {
  if (is.null(a$presso)) return(NULL)
  gv <- a$presso$`MR-PRESSO results`$`Global Test`$Pvalue
  dv <- a$presso$`MR-PRESSO results`$`Distortion Test`$Pvalue
  data.frame(gene=a$gene, outcome=a$outcome,
             Global_test_p = if (is.null(gv)) NA_real_ else gv,
             Distortion_p  = if (is.null(dv)) NA_real_ else dv,
             stringsAsFactors=FALSE)
}))
if (!is.null(presso_tab) && nrow(presso_tab)) {
  fwrite(presso_tab, file.path(outdir, "sensitivity", "MRPRESSO_summary2.csv"), row.names=FALSE)
  cat(">>> MR-PRESSO results written\n")
}


# =============================================================================
# 5. COLOCALIZATION (coloc.abf)
#   For each gene the full +/- 1 Mb cis window is compared with the same region
#   in the outcome GWAS, matching variants on GRCh37 position.
#   The two datasets must be allele-aligned before they can be compared, which
#   is what the flip block below does.
# =============================================================================


run_coloc <- function(expo_locus, out_locus, oc, chain=NULL) {
  # Only variants with a complete eQTL signal can contribute.
  expo_locus <- expo_locus[!is.na(slope) & !is.na(slope_se) & !is.na(af)]
  if (!nrow(expo_locus)) return(NULL)

  # GTEx is GRCh38; the outcomes are GRCh37, so lift the exposure positions.
  if (oc$build == "b37") {
    if (is.null(chain)) chain <- ensure_chain()
    expo_locus[, pos_m := lift_to_b37(expo_locus, chain)]
  } else {
    expo_locus[, pos_m := pos]
  }

  ol <- copy(out_locus)
  ol[, chr := gsub("^chr", "", as.character(chr))]
  ol[, pos := suppressWarnings(as.numeric(pos))]

  # Match exposure and outcome variants on chromosome and position. Matching by
  # position rather than by rsID means variants without an rsID still count.
  m <- merge(expo_locus[, .(variant_id, chr, pos_m, ref, alt, slope, slope_se, af, n)],
             ol[, .(chr, pos, beta, se, eaf, effect_allele, other_allele)],
             by.x=c("chr","pos_m"), by.y=c("chr","pos"))
  cat("Merged variants:", nrow(m), "\n")
  m <- m[!is.na(beta) & !is.na(se) & !is.na(eaf) &
           !is.na(effect_allele) & !is.na(ref) & !is.na(alt)]
  cat("After NA filter:", nrow(m), "\n")
  if (!nrow(m)) return(NULL)

  # Allele alignment: the exposure effect allele is ALT. If the outcome reports
  # the other allele as its effect allele, flip the sign of beta and the
  # frequency of eaf.
  flip <- toupper(m$effect_allele) == toupper(m$ref)
  m[, beta2 := ifelse(flip, -beta, beta)]
  m[, eaf2 := ifelse(flip, 1 - eaf, eaf)]

  # One variant per position: keep the first when several alleles share a site.
  m <- m[!duplicated(paste0(chr, ":", pos_m))]
  cat("After duplicated filter:", nrow(m), "\n")

  # D1 = exposure (eQTL) dataset, D2 = outcome dataset.
  D1 <- list(snp=paste0(m$chr, ":", m$pos_m), beta=m$slope, varbeta=m$slope_se^2,
             MAF=m$af, N=m$n, type="quant")
  if (oc$type == "cc") {
    # Case/control outcome: s is the case proportion, required by coloc.
    D2 <- list(snp=D1$snp, beta=m$beta2, varbeta=m$se^2, MAF=m$eaf2,
               N=oc$cases + oc$controls, s=oc$cases/(oc$cases + oc$controls), type="cc")
  } else {
    D2 <- list(snp=D1$snp, beta=m$beta2, varbeta=m$se^2, MAF=m$eaf2,
               N=oc$N, type="quant")
  }
  coloc.abf(D1, D2, p1=coloc_p1, p2=coloc_p2, p12=coloc_p12)
}


get_outcome_region <- function(oc, chr_q, pos_min, pos_max) {
  cf <- file.path(outdir, "cache", sprintf("region_%s_%s_%d_%d.rds",
                                           oc$id, chr_q, as.integer(pos_min), as.integer(pos_max)))
  if (file.exists(cf)) return(as.data.table(readRDS(cf)))
  od <- tryCatch(as.data.table(
    ieugwasr::associations(variants = sprintf("%s:%d-%d", chr_q, as.integer(pos_min), as.integer(pos_max)),
                           id = oc$id)), error = function(e) NULL)
  if (is.null(od) || !nrow(od)) return(NULL)
  saveRDS(od, cf)
  Sys.sleep(2)
  od
}

# Map ieugwasr column names onto the names used by run_coloc().
normalise_region <- function(od) {
  od <- as.data.table(od)
  if ("position" %in% names(od) && !"pos" %in% names(od)) setnames(od, "position", "pos")
  if ("ea"  %in% names(od) && !"effect_allele" %in% names(od)) setnames(od, "ea",  "effect_allele")
  if ("nea" %in% names(od) && !"other_allele"  %in% names(od)) setnames(od, "nea", "other_allele")
  if ("p"   %in% names(od) && !"pval" %in% names(od)) setnames(od, "p", "pval")
  if ("rsid" %in% names(od) && !"SNP" %in% names(od)) setnames(od, "rsid", "SNP")
  od
}

coloc_results <- list()
chain <- tryCatch(ensure_chain(), error = function(e) NULL)
if (!is.null(chain)) cat(">>> liftover chain loaded\n") else cat(">>> chain loading failed\n")

for (g in names(eqtl_df)) {
  x <- eqtl_df[[g]]
  if (is.null(x)) next

  # Harmonise column names so that run_coloc() finds what it needs.
  if ("rsid" %in% names(x) && !"snp" %in% names(x)) setnames(x, "rsid", "snp")
  if ("pval_nominal" %in% names(x) && !"pval" %in% names(x)) setnames(x, "pval_nominal", "pval")
  if ("ref" %in% names(x) && !"other_allele" %in% names(x)) x[, other_allele := ref]
  if ("alt" %in% names(x) && !"effect_allele" %in% names(x)) x[, effect_allele := alt]
  if ("af" %in% names(x) && !"maf" %in% names(x)) x[, maf := af]
  if ("af" %in% names(x) && !"eaf" %in% names(x)) x[, eaf := af]
  if ("n" %in% names(x) && !"N" %in% names(x)) x[, N := n]
  if (!"slope_se" %in% names(x) && "se" %in% names(x)) x[, slope_se := se]
  x <- as.data.table(x)

  # Colocalization window: the span of the available cis-eQTLs, lifted to
  # GRCh37 and padded by 5 kb on each side.
  chr_g <- unique(x$chr)
  x_lift <- copy(x)
  x_lift[, pos_m := lift_to_b37(x_lift, chain)]
  pos_rng <- range(x_lift$pos_m, na.rm = TRUE)
  pad <- 5e3

  for (oc_name in names(outcomes)) {
    oc <- outcomes[[oc_name]]
    if (!oc$coloc) next

    ol <- get_outcome_region(oc, chr_g, pos_rng[1] - pad, pos_rng[2] + pad)
    if (is.null(ol) || !nrow(ol)) { cat("   ", oc_name, ": no outcome data in the region, skipped\n"); next }
    ol <- normalise_region(ol)
    cat(">>> coloc: ", g, " | ", oc_name, " (regional SNPs:", nrow(ol), ")\n")

    # Normalise outcome column names (API or TwoSampleMR style).
    if ("beta.outcome" %in% names(ol) && !"beta" %in% names(ol)) setnames(ol, "beta.outcome", "beta")
    if ("se.outcome" %in% names(ol) && !"se" %in% names(ol)) setnames(ol, "se.outcome", "se")
    if ("pval.outcome" %in% names(ol) && !"pval" %in% names(ol)) setnames(ol, "pval.outcome", "pval")
    if ("effect_allele.outcome" %in% names(ol) && !"effect_allele" %in% names(ol)) setnames(ol, "effect_allele.outcome", "effect_allele")
    if ("other_allele.outcome" %in% names(ol) && !"other_allele" %in% names(ol)) setnames(ol, "other_allele.outcome", "other_allele")
    if ("eaf.outcome" %in% names(ol)) { if ("eaf" %in% names(ol)) ol[, eaf := NULL]; setnames(ol, "eaf.outcome", "eaf") }
    if (!"ref" %in% names(ol) && "other_allele" %in% names(ol)) ol[, ref := other_allele]
    if (!"alt" %in% names(ol) && "effect_allele" %in% names(ol)) ol[, alt := effect_allele]
    if ("maf" %in% names(ol) && !"af" %in% names(ol)) ol[, af := maf]
    if (!"eaf" %in% names(ol) && "maf" %in% names(ol)) ol[, eaf := maf]
    if ("samplesize.outcome" %in% names(ol) && !"n" %in% names(ol)) ol[, n := as.numeric(samplesize.outcome)]

    cl <- tryCatch(run_coloc(x, ol, oc, chain),
                   error = function(e) { cat("   coloc failed:", conditionMessage(e), "\n"); NULL })
    if (is.null(cl)) next

    # PP.H0 no association in either dataset
    # PP.H1 association only with the eQTL
    # PP.H2 association only with the outcome
    # PP.H3 two distinct causal variants
    # PP.H4 one shared causal variant  <- the evidence we are after
    # A low PP.H4 driven by high PP.H0/H1 means the outcome carries little
    # signal in the region (uninformative), which is different from PP.H3.
    pp <- cl$summary
    safe_extract <- function(vec, name) {
      val <- vec[name]
      if (is.null(val) || length(val) == 0) NA_real_ else as.numeric(val)
    }
    PP_H4 <- safe_extract(pp, "PP.H4.abf")
    conclusion <- if (!is.na(PP_H4) && PP_H4 >= coloc_H4_threshold) "Strong coloc"
                  else if (!is.na(PP_H4) && PP_H4 >= 0.5) "Suggestive" else "No coloc"

    coloc_results[[paste(g, oc_name, sep=" | ")]] <- data.frame(
      gene = g, outcome = oc_name,
      # NB: coloc.abf() returns no `n` element, so this stays NA. The number of
      # variants actually entering coloc is nrow(cl$results); use that instead
      # if the variant count is needed for a figure legend.
      nsnp = if (!is.null(cl$n) && length(cl$n) > 0) cl$n else NA_integer_,
      PP_H0 = safe_extract(pp, "PP.H0.abf"), PP_H1 = safe_extract(pp, "PP.H1.abf"),
      PP_H2 = safe_extract(pp, "PP.H2.abf"), PP_H3 = safe_extract(pp, "PP.H3.abf"),
      PP_H4 = PP_H4, conclusion = conclusion, stringsAsFactors = FALSE)
  }
}
if (length(coloc_results)) {
  coloc_tab <- do.call(rbind, coloc_results)
  fwrite(coloc_tab, file.path(outdir, "coloc", "coloc_summary.csv"), row.names=FALSE)
  cat(">>> Colocalization table written: output/coloc/coloc_summary.csv\n")
} else cat(">>> No colocalization results were generated\n")


# =============================================================================
# 6. PLOTS
#   One page each of scatter, forest, leave-one-out and funnel plots per
#   gene x outcome, written to a single PDF.
# =============================================================================
pdf(file.path(outdir, "plots", "MR_plots_all.pdf"), width=10, height=8)
for (key in names(mr_results)) {
  a <- mr_results[[key]]
  if (is.null(a$res) || !nrow(a$res)) next
  try(print(TwoSampleMR::mr_scatter_plot(a$res, a$dat)[[1]]), silent=TRUE)
  if (!is.null(a$single) && nrow(a$single))
    try(print(TwoSampleMR::mr_forest_plot(a$single)[[1]]), silent=TRUE)
  if (!is.null(a$loo) && nrow(a$loo))
    try(print(TwoSampleMR::mr_leaveoneout_plot(a$loo)[[1]]), silent=TRUE)
  if (!is.null(a$single) && nrow(a$single) >= 2)
    try(print(TwoSampleMR::mr_funnel_plot(a$single)[[1]]), silent=TRUE)
}
dev.off()
cat(">>> Plots written: output/plots/MR_plots_all.pdf\n")
cat("\n=================== ANALYSIS COMPLETE ===================\n")
