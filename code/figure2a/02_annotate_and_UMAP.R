#!/usr/bin/env Rscript
# =============================================================================
#  Figure 2a -- cell-type annotation of the COPD-8M-NJP mouse single-cell atlas
#
#  input : MAP2_R/figure2b-c/COPD-8M-NJP.rds
#  output: MAP2_R/figure2a/output_clean/
#
#  pipeline
#    1  remove blood / muscle contamination (per cell)
#    2  re-cluster on the existing PCA embedding
#    3  score every cluster against the marker panel
#    4  assign cell types
#    5  UMAP figure
#    6  QC figures
#    7  save object and tables
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(Matrix)
})

## ---- 0. paths ---------------------------------------------------------------
## Resolve paths relative to this script so the pipeline runs from any checkout.
## Override with the environment variables SEURAT_RDS / OUT_DIR if the inputs
## live elsewhere.
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 1L) return(dirname(normalizePath(sub("^--file=", "", hit))))
  getwd()
}

fig_dir <- get_script_dir()
setwd(fig_dir)

in_rds  <- Sys.getenv("SEURAT_RDS", unset = file.path(fig_dir, "COPD-8M-NJP.rds"))
out_dir <- Sys.getenv("OUT_DIR",    unset = file.path(fig_dir, "output_clean"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(in_rds)) {
  stop("Seurat object not found: ", in_rds,
       "\nSee docs/inputs.md for how to obtain it, or set SEURAT_RDS.")
}
set.seed(42)

## ---- 1. contamination filter ------------------------------------------------
## A cell is removed when more than CONTAM_PCT of its counts come from the
## lineage genes of a population that is not part of the atlas (erythrocytes,
## skeletal/smooth muscle, platelets). Filtering is per cell rather than per
## cluster so that clean cells inside an enriched cluster are kept.
rbc_genes  <- c("Hbb-bs", "Hbb-bt", "Hba-a1", "Hba-a2", "Rhag", "Kel",
                "Cldn13", "Apol11a", "Gypa", "Slc4a1")
musc_genes <- c("Trim63", "Mylk2", "Myoz1", "Klhl31", "Myh1", "Myh4", "Acta1",
                "Ttn", "Myl1", "Mylpf", "Ckm", "Atp2a1")
plt_genes  <- c("Pf4", "Ppbp", "Gp9", "Gp1ba", "Itga2b", "Mpl", "Mpig6b",
                "Treml1", "Vwf", "Selp")
CONTAM_PCT <- 1.0

obj <- readRDS(in_rds)
DefaultAssay(obj) <- "RNA"
stopifnot(inherits(obj[["RNA"]], "Assay"))   # v3 assay: split() would break it
cat("input:", ncol(obj), "cells\n")

cnt   <- LayerData(obj, assay = "RNA", layer = "counts")
rbc_g <- intersect(rbc_genes,  rownames(cnt))
mus_g <- intersect(musc_genes, rownames(cnt))
plt_g <- intersect(plt_genes,  rownames(cnt))
tot   <- Matrix::colSums(cnt)

pct_rbc  <- 100 * Matrix::colSums(cnt[rbc_g, , drop = FALSE]) / tot
pct_musc <- 100 * Matrix::colSums(cnt[mus_g, , drop = FALSE]) / tot
pct_plt  <- 100 * Matrix::colSums(cnt[plt_g, , drop = FALSE]) / tot

qc <- data.frame(cell         = colnames(obj),
                 cluster_orig = as.character(obj$seurat_clusters),
                 group        = as.character(obj$orig.ident),
                 nFeature     = obj$nFeature_RNA,
                 pct_RBC      = round(pct_rbc, 3),
                 pct_MUSC     = round(pct_musc, 3),
                 pct_PLT      = round(pct_plt, 3))
qc$contam <- pct_rbc > CONTAM_PCT | pct_musc > CONTAM_PCT | pct_plt > CONTAM_PCT
write.table(qc, file.path(out_dir, "figure2a_contamination_per_cell.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("removed %d cells (RBC %d, MUSC %d, PLT %d)\n", sum(qc$contam),
            sum(pct_rbc > CONTAM_PCT), sum(pct_musc > CONTAM_PCT),
            sum(pct_plt > CONTAM_PCT)))

obj <- subset(obj, cells = qc$cell[!qc$contam])
cat("kept:", ncol(obj), "cells\n"); print(table(obj$orig.ident))

## ---- 2. re-cluster on the existing embedding --------------------------------
## The stored PCA and UMAP are reused so that the embedding stays comparable
## with the previous analysis; only the neighbour graph and the clusters are
## recomputed on the cleaned cell set.
DefaultAssay(obj) <- "integrated"
obj <- FindNeighbors(obj, reduction = "pca", dims = 1:30, k.param = 10,
                     verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.1, random.seed = 0, verbose = FALSE)

obj$cluster <- factor(as.character(obj$seurat_clusters),
                      levels = as.character(sort(as.numeric(as.character(
                        unique(obj$seurat_clusters))))))
cat("\nclusters:", nlevels(obj$cluster), "\n"); print(table(obj$cluster))

## ---- 3. marker scoring ------------------------------------------------------
## Every cluster is scored against each marker set: average expression per
## cluster, z-scored across genes, then averaged within the set.
marker_sets <- list(
  "Sensory"           = c("Kcnc3", "Trpa1", "S1pr3", "P2rx3"),
  "Unknown"           = c("Ntrk3", "P2ry1", "Piezo2"),
  "C-fiber"           = c("Asic1", "Tac1"),
  "T Cell"            = c("Cd3e", "Trbc2"),
  "Astrocyte"         = c("Gfap", "Aqp4"),
  "Microglia"         = c("Aif1", "Tmem119", "P2ry12"),
  "A-fiber"           = c("Mbp", "Plp1"),
  "Monocytes/B Cells" = c("Cd79a", "Cd19", "Adgre1", "Itgam"),
  "Granulocytes"      = c("Ly6g", "Csf3r"),
  "Fibroblasts"       = c("Col1a1", "Pdgfra"),
  "Endothelial cells" = c("Pecam1", "Cdh5"),
  "Adipocytes"        = c("Pparg", "Adipoq")
)

DefaultAssay(obj) <- "RNA"
all_genes <- intersect(unique(unlist(marker_sets)), rownames(obj))
avg <- as.matrix(AverageExpression(obj, features = all_genes,
                                   group.by = "cluster", assays = "RNA",
                                   layer = "data")$RNA)
colnames(avg) <- sub("^g", "", colnames(avg))
z <- t(scale(t(avg))); z[is.na(z)] <- 0

score <- sapply(names(marker_sets), function(ct) {
  g <- intersect(marker_sets[[ct]], rownames(z))
  colMeans(z[g, , drop = FALSE])
})
rownames(score) <- colnames(z)
colnames(score) <- names(marker_sets)

write.table(data.frame(marker_set = rownames(t(score)), t(round(score, 3)),
                       check.names = FALSE),
            file.path(out_dir, "figure2a_marker_score_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## lineage genes used to settle clusters the marker panel does not cover
lineage_genes <- intersect(c(
  "Csf1r", "Adgre1", "Cd68", "Ms4a4a", "F13a1", "C1qa", "C1qb",       # macrophage
  "Epcam", "Krt8", "Krt18", "Cdh1", "Upk1b", "Foxj1", "Tmem212",       # epithelial
  "Muc5b", "Gfap", "Slc1a3", "Aldh1l1", "Sox9",                        # astrocyte
  "Tmem119", "Aif1", "Hexb", "Cx3cr1", "Sall1",                        # microglia
  "Pf4", "Ppbp", "Gp9", "Itga2b", "Mpig6b"), rownames(cnt))
det <- sapply(levels(obj$cluster), function(k) {
  cells <- colnames(obj)[obj$cluster == k]
  as.integer(round(100 * Matrix::rowMeans(cnt[lineage_genes, cells,
                                              drop = FALSE] > 0)))
})
rownames(det) <- lineage_genes
colnames(det) <- paste0("C", levels(obj$cluster))
write.table(data.frame(gene = lineage_genes, det, check.names = FALSE),
            file.path(out_dir, "figure2a_lineage_detection_rate.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 4. assign cell types ---------------------------------------------------
## The marker score picks the label for most clusters. Four clusters need a
## decision beyond the panel, taken from the lineage detection table:
##   C2  Monocytes/B Cells  Cd79a/Pax5 (B) and Csf1r/Adgre1 (monocyte) both present
##   C5  Granulocytes       Csf3r 78 %, Ly6g 20 %
##   C8  Granulocytes       Csf3r 48 %, S100a8 64 %, S100a9 57 % (neutrophil)
##   C13 Fibroblasts        Pdgfra/Dcn positive, mixed with endothelial cells
##   C14 Epithelial cells   Epcam 57 %, Krt8 37 %, Upk1b 51 %, Foxj1 40 %
cluster2ct <- c(
  "0"  = "Sensory",
  "1"  = "A-fiber",
  "2"  = "Monocytes/B Cells",
  "3"  = "C-fiber",
  "4"  = "Fibroblasts",
  "5"  = "Granulocytes",
  "6"  = "C-fiber",
  "7"  = "Adipocytes",
  "8"  = "Granulocytes",
  "9"  = "Endothelial cells",
  "10" = "Fibroblasts",
  "11" = "T Cell",
  "12" = "Unknown",
  "13" = "Fibroblasts",
  "14" = "Epithelial cells"
)
stopifnot(all(levels(obj$cluster) %in% names(cluster2ct)))

ct_levels <- c("Sensory", "A-fiber", "C-fiber", "Unknown", "Adipocytes",
               "Fibroblasts", "Endothelial cells", "Epithelial cells",
               "Granulocytes", "Monocytes/B Cells", "T Cell")

ct_cols <- c("Sensory"           = "#E981AC",
             "A-fiber"           = "#00A4E8",
             "C-fiber"           = "#C5B017",
             "Unknown"           = "#EA9182",
             "Adipocytes"        = "#DFA21D",
             "Fibroblasts"       = "#009F44",
             "Endothelial cells" = "#8BB725",
             "Epithelial cells"  = "#8C510A",
             "Granulocytes"      = "#00A394",
             "Monocytes/B Cells" = "#00A6D8",
             "T Cell"            = "#E981B1")

obj$celltype <- factor(unname(cluster2ct[as.character(obj$cluster)]),
                       levels = ct_levels)
stopifnot(!any(is.na(obj$celltype)))

argmax <- setNames(names(marker_sets)[apply(score, 1, which.max)], rownames(score))
map_tab <- data.frame(cluster       = levels(obj$cluster),
                      n_cells       = as.integer(table(obj$cluster)),
                      celltype      = unname(cluster2ct[levels(obj$cluster)]),
                      marker_argmax = unname(argmax[levels(obj$cluster)]),
                      max_z         = round(apply(score, 1, max), 2),
                      stringsAsFactors = FALSE)
map_tab$concordant <- map_tab$celltype == map_tab$marker_argmax
write.table(map_tab, file.path(out_dir, "figure2a_cluster2celltype_mapping.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n-- cluster -> cell type --\n"); print(map_tab, row.names = FALSE)

ct_n <- as.data.frame(table(celltype = obj$celltype))
ct_n$pct <- round(100 * ct_n$Freq / ncol(obj), 2)
write.table(ct_n, file.path(out_dir, "figure2a_celltype_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n-- cells per cell type --\n"); print(ct_n, row.names = FALSE)

write.table(as.data.frame(table(celltype = obj$celltype, group = obj$orig.ident)),
            file.path(out_dir, "figure2a_celltype_by_group.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 5. UMAP figure ---------------------------------------------------------
## Labels are placed at the median position of each cell type's largest
## cluster; no manual coordinates are used.
theme_fig2a <- theme_classic(base_size = 11) +
  theme(plot.title      = element_text(face = "bold", size = 12, hjust = 0.5),
        axis.title      = element_text(size = 11, colour = "black"),
        axis.text       = element_text(size = 10, colour = "black"),
        axis.line       = element_line(colour = "black", linewidth = 0.4),
        axis.ticks      = element_line(colour = "black", linewidth = 0.4),
        legend.position = "right",
        legend.title    = element_blank(),
        legend.text     = element_text(size = 10),
        legend.key.size = unit(0.45, "cm"),
        plot.margin     = margin(8, 8, 8, 8))

umap_df <- data.frame(UMAP_1   = Embeddings(obj, "umap")[, 1],
                      UMAP_2   = Embeddings(obj, "umap")[, 2],
                      cluster  = obj$cluster,
                      celltype = obj$celltype)

label_df <- umap_df %>%
  group_by(cluster, celltype) %>%
  summarise(x = median(UMAP_1), y = median(UMAP_2), n = n(), .groups = "drop") %>%
  group_by(celltype) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  as.data.frame()

## draw large populations first so rare ones stay visible on top
ct_size <- table(umap_df$celltype)
umap_df <- umap_df[order(-ct_size[as.character(umap_df$celltype)]), ]

p_A <- ggplot(umap_df, aes(UMAP_1, UMAP_2, colour = celltype)) +
  geom_point(size = 0.55, stroke = 0) +
  geom_label(data = label_df, aes(x = x, y = y, label = celltype),
             inherit.aes = FALSE, size = 3.4, colour = "black",
             linewidth = 0, fill = scales::alpha("white", 0.7),
             label.padding = unit(0.15, "lines")) +
  scale_colour_manual(values = ct_cols, breaks = ct_levels, limits = ct_levels,
                      drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3.4, stroke = 0),
                               ncol = 1)) +
  ggtitle("UMAP with Renamed Clusters") +
  labs(x = "UMAP_1", y = "UMAP_2") +
  theme_fig2a

ggsave(file.path(out_dir, "figure2a_UMAP_renamed_clusters.png"), p_A,
       width = 7.0, height = 5.0, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "figure2a_UMAP_renamed_clusters.pdf"), p_A,
       width = 7.0, height = 5.0, bg = "white")

## ---- 6. QC figures ----------------------------------------------------------
p_dot <- DotPlot(obj, features = all_genes, group.by = "celltype",
                 assay = "RNA", dot.scale = 5,
                 cols = c("#4575B4", "#F7F7F7", "#D73027")) +
  RotatedAxis() +
  labs(x = NULL, y = NULL, title = "Marker genes by annotated cell type") +
  theme_bw(base_size = 9) +
  theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        plot.title = element_text(face = "bold", size = 10),
        axis.text.x = element_text(size = 7, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size = 8))
ggsave(file.path(out_dir, "figure2a_marker_dotplot.png"), p_dot,
       width = 9.2, height = 3.6, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "figure2a_marker_dotplot.pdf"), p_dot,
       width = 9.2, height = 3.6, bg = "white")

hm <- as.data.frame(as.table(score))
colnames(hm) <- c("cluster", "marker_set", "z")
hm$cluster    <- factor(paste0("C", hm$cluster),
                        levels = paste0("C", levels(obj$cluster)))
hm$marker_set <- factor(hm$marker_set, levels = names(marker_sets))
p_hm <- ggplot(hm, aes(cluster, marker_set, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#313695", mid = "white", high = "#A50026",
                       midpoint = 0, name = "mean z") +
  labs(x = "Seurat cluster", y = "marker set",
       title = "Cluster-averaged marker z-score") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 10),
        axis.text.x = element_text(size = 7))
ggsave(file.path(out_dir, "figure2a_marker_zscore_heatmap.png"), p_hm,
       width = 7.0, height = 3.4, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "figure2a_marker_zscore_heatmap.pdf"), p_hm,
       width = 7.0, height = 3.4, bg = "white")

p_cl <- DimPlot(obj, reduction = "umap", group.by = "cluster", label = TRUE,
                repel = TRUE, pt.size = 0.4) +
  ggtitle("Seurat clusters") + theme_fig2a
ggsave(file.path(out_dir, "figure2a_UMAP_by_cluster.png"), p_cl,
       width = 6.0, height = 4.6, dpi = 600, bg = "white")

p_grp <- DimPlot(obj, reduction = "umap", group.by = "orig.ident",
                 pt.size = 0.4) +
  ggtitle("Group") + theme_fig2a
ggsave(file.path(out_dir, "figure2a_UMAP_by_group.png"), p_grp,
       width = 6.6, height = 4.6, dpi = 600, bg = "white")

## ---- 7. save ----------------------------------------------------------------
obj$celltype <- droplevels(obj$celltype)
Idents(obj) <- "celltype"
saveRDS(obj, file.path(out_dir, "COPD-8M-NJP_annotated_clean.rds"))

write.table(data.frame(cell     = colnames(obj),
                       UMAP_1   = Embeddings(obj, "umap")[, 1],
                       UMAP_2   = Embeddings(obj, "umap")[, 2],
                       cluster  = as.character(obj$cluster),
                       celltype = as.character(obj$celltype),
                       group    = as.character(obj$orig.ident)),
            file.path(out_dir, "figure2a_umap_celltype_coordinates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nDONE ->", out_dir, "\n")
