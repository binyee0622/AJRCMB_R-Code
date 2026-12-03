#!/usr/bin/env Rscript
# =============================================================================
# Figure 2a | preprocessing, integration and clustering of the mouse
#             trigeminal ganglion single-cell atlas
#
# Input  : two 10x Cell Ranger output folders, one per group
# Output : COPD-8M-NJP.rds   (7,985 cells, 2,000 integrated features)
#
# Steps
#   1  read the two count matrices
#   2  QC filtering
#   3  per-sample normalisation and variable features
#   4  anchor-based integration
#   5  scaling, PCA
#   6  UMAP and clustering
#   7  save the object
#
# The object written here is the input of 02_annotate_and_UMAP.R and of
# code/figure2b-c/01_GSVA_heatmap_violin.R.
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
})

## ---- 0. paths ---------------------------------------------------------------
## Resolve paths from the script location; override with the environment
## variables DATA_DIR (the folder holding the two 10x runs) and OUT_DIR.
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 1L) return(dirname(normalizePath(sub("^--file=", "", hit))))
  getwd()
}

fig_dir  <- get_script_dir()
setwd(fig_dir)
data_dir <- Sys.getenv("DATA_DIR", unset = fig_dir)
out_dir  <- Sys.getenv("OUT_DIR",  unset = fig_dir)

## The Cell Ranger folders; the inner folder repeats the run name because that
## is how Cell Ranger writes its output.
dir1 <- file.path(data_dir, "Con_8m_NJP",  "Con_8m_NJP")
dir2 <- file.path(data_dir, "COPD_8m_NJP", "COPD_8m_NJP")
names(dir1) <- "control-8m"
names(dir2) <- "copd-8m"

for (d in c(dir1, dir2)) {
  if (!dir.exists(d)) {
    stop("10x output folder not found: ", d,
         "\nSee docs/inputs.md, or set DATA_DIR to the folder that holds the runs.")
  }
}

set.seed(42)

## ---- 1. read the two count matrices -----------------------------------------
counts1 <- Read10X(data.dir = dir1)
counts2 <- Read10X(data.dir = dir2)

scRNA1 <- CreateSeuratObject(counts1, min.cells = 1)
scRNA2 <- CreateSeuratObject(counts2, min.cells = 1)
rm(counts1, counts2); invisible(gc())

## ---- 2. QC filtering --------------------------------------------------------
scRNA1[["percent.mt"]]  <- PercentageFeatureSet(scRNA1, pattern = "^MT-")
scRNA1[["percent.rbp"]] <- PercentageFeatureSet(scRNA1, pattern = "^RP[SL]")
scRNA2[["percent.mt"]]  <- PercentageFeatureSet(scRNA2, pattern = "^MT-")
scRNA2[["percent.rbp"]] <- PercentageFeatureSet(scRNA2, pattern = "^RP[SL]")

VlnPlot(scRNA1, ncol = 4,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rbp"))
VlnPlot(scRNA2, ncol = 4,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rbp"))

## genes shared by the two runs
message("genes shared by both runs: ",
        sum(rownames(scRNA1) %in% rownames(scRNA2)))

scRNA1 <- subset(scRNA1, subset = nFeature_RNA > 500 & nFeature_RNA < 8000 &
                   percent.mt < 15)
scRNA2 <- subset(scRNA2, subset = nFeature_RNA > 500 & nFeature_RNA < 8000 &
                   percent.mt < 15)
message("cells after QC: control ", ncol(scRNA1), " / copd ", ncol(scRNA2))

## ---- 3. per-sample normalisation and variable features ----------------------
pbmc_list <- list(control = scRNA1, copd = scRNA2)
for (i in seq_along(pbmc_list)) {
  pbmc_list[[i]] <- NormalizeData(pbmc_list[[i]], verbose = FALSE)
  pbmc_list[[i]] <- FindVariableFeatures(pbmc_list[[i]], selection.method = "vst",
                                         nfeatures = 2000, verbose = FALSE)
}

## ---- 4. anchor-based integration --------------------------------------------
pbmc_anchors <- FindIntegrationAnchors(object.list = pbmc_list, dims = 1:30,
                                       verbose = FALSE)
pbmc_seurat  <- IntegrateData(anchorset = pbmc_anchors, dims = 1:30,
                              verbose = FALSE)
rm(pbmc_list, pbmc_anchors); invisible(gc())

## ---- 5. scaling and PCA -----------------------------------------------------
DefaultAssay(pbmc_seurat) <- "integrated"
pbmc_seurat <- ScaleData(pbmc_seurat, verbose = FALSE)
pbmc_seurat <- RunPCA(pbmc_seurat, npcs = 30, verbose = FALSE)

## harmony is loaded above because the original analysis compared a
## harmony-corrected embedding; the published UMAP uses the PCA above.
pbmc_seurat <- RunHarmony(pbmc_seurat, group.by.vars = "orig.ident")

## ---- 6. UMAP and clustering -------------------------------------------------
## n.neighbors / min.dist / spread / seed are fixed so the embedding is
## reproducible and independent of the Seurat default UMAP implementation.
pbmc_seurat <- RunUMAP(pbmc_seurat, reduction = "pca", dims = 1:30,
                       n.neighbors = 30, min.dist = 0.3, spread = 1,
                       seed.use = 42, verbose = FALSE)
pbmc_seurat <- FindNeighbors(pbmc_seurat, reduction = "pca", dims = 1:30,
                             k.param = 10, verbose = FALSE)
pbmc_seurat <- FindClusters(pbmc_seurat, resolution = 0.1, random.seed = 0,
                            verbose = FALSE)

message("clusters: ", length(unique(pbmc_seurat$seurat_clusters)))
print(table(pbmc_seurat$seurat_clusters, pbmc_seurat$orig.ident))

## ---- 7. save ----------------------------------------------------------------
out_rds <- file.path(out_dir, "COPD-8M-NJP.rds")
saveRDS(pbmc_seurat, file = out_rds)
message("written: ", out_rds, "  (", ncol(pbmc_seurat), " cells)")
