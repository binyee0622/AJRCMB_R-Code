#!/usr/bin/env Rscript
# =============================================================================
# Figure 2g-l | re-clustering of a tissue region selected in the Xenium section
#
# Input  : sfe_filtered.rds, written by 01_xenium_load_qc_cluster.R
# Output : re-clustered object, per-cluster marker tables, heat map, summaries
#
# Steps
#   1  select the region of interest
#   2  re-cluster the region on its PCA embedding
#   3  marker genes between the new clusters
#   4  heat map and per-cluster tables
#   5  spatial maps of the clusters
#   6  save
#
# The region is a rectangle in image coordinates, which is how the region was
# annotated on the H&E overlay. It is defined once in red_box_* below.
# =============================================================================
suppressPackageStartupMessages({
  library(SpatialExperiment)
  library(scran)
  library(scater)
  library(scuttle)
  library(bluster)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(viridis)
  library(BiocNeighbors)
  library(igraph)
  library(BiocParallel)
})

## ---- 0. paths ---------------------------------------------------------------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 1L) return(dirname(normalizePath(sub("^--file=", "", hit))))
  getwd()
}

fig_dir <- get_script_dir()
setwd(fig_dir)
in_rds  <- Sys.getenv("SFE_RDS", unset = file.path(fig_dir, "output", "sfe_filtered.rds"))
out_dir <- Sys.getenv("OUT_DIR", unset = file.path(fig_dir, "output",
                                                   "redbox_recluster_analysis"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(in_rds)) {
  stop("Input object not found: ", in_rds,
       "\nRun 01_xenium_load_qc_cluster.R first, or set SFE_RDS.")
}

set.seed(123)
sfe_filtered <- readRDS(in_rds)

## ---- 1. region of interest --------------------------------------------------
## Rectangle in image coordinates, taken from the H&E overlay used to annotate
## the region. Adjust for a different section.
red_box_x_range <- c(0, 3750)
red_box_y_range <- c(10180, 13000)

coords <- spatialCoords(sfe_filtered)
in_red_box <- coords[, 1] >= red_box_x_range[1] & coords[, 1] <= red_box_x_range[2] &
              coords[, 2] >= red_box_y_range[1] & coords[, 2] <= red_box_y_range[2]

cat(sprintf("spots in region: %d / %d (%.1f%%)\n", sum(in_red_box),
            ncol(sfe_filtered), 100 * sum(in_red_box) / ncol(sfe_filtered)))
if (sum(in_red_box) == 0) {
  stop("No spots inside the region; check red_box_x_range / red_box_y_range ",
       "against the coordinate range of the section.")
}

sfe_redbox <- sfe_filtered[, in_red_box]

## ---- 2. re-cluster the region -----------------------------------------------
## The subset is re-normalised and re-embedded on its own variable genes, so the
## clusters describe heterogeneity inside the region rather than across the
## whole section.
if (!"PCA" %in% reducedDimNames(sfe_redbox)) {
  dec <- modelGeneVar(sfe_redbox)
  hvg <- getTopHVGs(dec, n = 2000)
  sfe_redbox <- logNormCounts(sfe_redbox)
  sfe_redbox <- runPCA(sfe_redbox, subset_row = hvg, ncomponents = 30)
}

pca_data <- reducedDim(sfe_redbox, "PCA")

redbox_clusters <- clusterRows(
  pca_data,
  NNGraphParam(k = 30, cluster.fun = "louvain",
               BPPARAM = SerialParam())
)
sfe_redbox$redbox_cluster <- factor(redbox_clusters)

cat("\nre-clustered clusters:\n"); print(table(sfe_redbox$redbox_cluster))

redbox_cluster_df <- as.data.frame(table(sfe_redbox$redbox_cluster))
colnames(redbox_cluster_df) <- c("Cluster", "Count")

p_redbox_dist <- ggplot(redbox_cluster_df,
                        aes(x = reorder(Cluster, -Count), y = Count,
                            fill = Cluster)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = Count), vjust = -0.5, size = 3) +
  scale_fill_viridis_d(option = "D") +
  labs(title = "Region: Cluster Distribution (Re-clustered)",
       x = "Cluster", y = "Number of Spots") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        legend.position = "none")
print(p_redbox_dist)
ggsave(file.path(out_dir, "redbox_cluster_distribution.png"), p_redbox_dist,
       width = 8, height = 5, dpi = 300)

## ---- spatial map of the re-clustered region ---------------------------------
## y is flipped so the tissue keeps the orientation of the H&E image.
plot_redbox_clusters <- function(sfe_obj, cluster_col = "redbox_cluster") {
  plot_data <- data.frame(x = spatialCoords(sfe_obj)[, 1],
                          y = -spatialCoords(sfe_obj)[, 2],
                          cluster = factor(sfe_obj[[cluster_col]]))

  n_clusters <- nlevels(plot_data$cluster)
  colors <- if (n_clusters <= 12) {
    brewer.pal(n = max(3, n_clusters), name = "Set3")
  } else {
    colorRampPalette(brewer.pal(12, "Set3"))(n_clusters)
  }

  ggplot(plot_data, aes(x = x, y = y, color = cluster)) +
    geom_point(size = 1.5, alpha = 0.9) +
    scale_color_manual(values = colors, name = "Cluster") +
    geom_rect(aes(xmin = red_box_x_range[1], xmax = red_box_x_range[2],
                  ymin = -red_box_y_range[2], ymax = -red_box_y_range[1]),
              fill = NA, color = "red", linewidth = 1.5, linetype = "dashed") +
    theme_classic() +
    labs(title = "Re-clustered within Region",
         subtitle = paste(n_clusters, "clusters,", nrow(plot_data), "spots"),
         x = "X Coordinate", y = "Y Coordinate (flipped)") +
    coord_fixed() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          legend.position = "right",
          legend.text = element_text(size = 10),
          legend.title = element_text(size = 12, face = "bold"))
}

p_redbox_clusters <- plot_redbox_clusters(sfe_redbox)
print(p_redbox_clusters)
ggsave(file.path(out_dir, "redbox_reclustered.png"), p_redbox_clusters,
       width = 9, height = 8, dpi = 300)

## ---- 3. marker genes between the new clusters -------------------------------
if (!"logcounts" %in% assayNames(sfe_redbox)) {
  sfe_redbox <- logNormCounts(sfe_redbox)
}

cat("\ncomputing marker genes between clusters...\n")
markers <- findMarkers(
  sfe_redbox,
  groups    = sfe_redbox$redbox_cluster,
  test.type = "wilcox",
  direction = "up",
  pval.type = "some",   # at least one group
  min.prop  = 0.1       # expressed in at least 10 % of cells
)

## ---- 4. heat map of the top markers ----------------------------------------
## findMarkers() with pval.type = "some" returns per-group AUC columns plus a
## summary.AUC, so the ranking column has to be resolved rather than assumed.
auc_col <- function(d) {
  cand <- c("summary.AUC", "AUC", grep("^AUC", colnames(d), value = TRUE))
  cand <- cand[cand %in% colnames(d)]
  if (length(cand) == 0) return(NULL)
  cand[1]
}

top_markers_per_cluster <- lapply(names(markers), function(cluster_name) {
  marker_data <- markers[[cluster_name]]
  sig <- marker_data[marker_data$FDR < 0.05, , drop = FALSE]
  if (nrow(sig) == 0) return(character(0))
  ac <- auc_col(sig)
  ord <- if (!is.null(ac)) {
    order(-sig[[ac]])
  } else if ("logFC" %in% colnames(sig)) {
    order(-sig$logFC)
  } else {
    seq_len(nrow(sig))
  }
  rownames(sig)[ord][seq_len(min(10, nrow(sig)))]
})
names(top_markers_per_cluster) <- names(markers)
all_top_markers <- unique(unlist(top_markers_per_cluster))

if (length(all_top_markers) > 0) {
  expr_matrix <- logcounts(sfe_redbox)[all_top_markers, , drop = FALSE]

  annotation_col <- data.frame(Cluster = sfe_redbox$redbox_cluster)
  rownames(annotation_col) <- colnames(expr_matrix)

  cluster_colors <- colorRampPalette(
    brewer.pal(12, "Set3"))(nlevels(sfe_redbox$redbox_cluster))
  names(cluster_colors) <- levels(sfe_redbox$redbox_cluster)

  png(file.path(out_dir, "redbox_marker_heatmap.png"),
      width = 10, height = 12, units = "in", res = 300)
  pheatmap(
    expr_matrix,
    scale             = "row",
    annotation_col    = annotation_col,
    annotation_colors = list(Cluster = cluster_colors),
    show_colnames     = FALSE,
    show_rownames     = TRUE,
    color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    main              = "Top Marker Genes in Region Clusters",
    fontsize_row      = 8,
    cluster_cols      = TRUE,
    clustering_method = "ward.D2"
  )
  dev.off()
}

## ---- 5. per-cluster marker tables -------------------------------------------
cat("\nsaving per-cluster marker tables...\n")
for (cluster_name in names(markers)) {
  cluster_markers <- as.data.frame(markers[[cluster_name]])
  cluster_markers$gene <- rownames(cluster_markers)
  cluster_markers <- cluster_markers[order(cluster_markers$FDR), ]

  write.csv(cluster_markers,
            file.path(out_dir, paste0("cluster_", cluster_name, "_markers.csv")),
            row.names = FALSE)

  sig_markers <- cluster_markers[cluster_markers$FDR < 0.05, , drop = FALSE]
  cat(sprintf("cluster %s: %d markers, %d significant (FDR<0.05)\n",
              cluster_name, nrow(cluster_markers), nrow(sig_markers)))
}

## ---- spatial map per cluster ------------------------------------------------
## One panel per cluster, highlighting where that cluster sits inside the region.
large_clusters <- names(which(table(sfe_redbox$redbox_cluster) > 10))
if (length(large_clusters) > 0) {
  for (cluster_id in large_clusters) {
    plot_data <- data.frame(x = spatialCoords(sfe_redbox)[, 1],
                            y = -spatialCoords(sfe_redbox)[, 2],
                            in_cluster = sfe_redbox$redbox_cluster == cluster_id)

    p <- ggplot(plot_data, aes(x = x, y = y, color = in_cluster)) +
      geom_point(size = 1.2, alpha = 0.8) +
      scale_color_manual(
        values = c("FALSE" = "gray90", "TRUE" = "red"),
        labels = c("FALSE" = "Other", "TRUE" = paste("Cluster", cluster_id))) +
      geom_rect(aes(xmin = red_box_x_range[1], xmax = red_box_x_range[2],
                    ymin = -red_box_y_range[2], ymax = -red_box_y_range[1]),
                fill = NA, color = "blue", linewidth = 1.0, linetype = "dashed") +
      theme_classic() +
      labs(title = paste("Spatial Distribution: Cluster", cluster_id),
           subtitle = paste(sum(plot_data$in_cluster), "spots in region"),
           x = "X Coordinate", y = "Y Coordinate (flipped)") +
      coord_fixed() +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5, size = 10),
            legend.position = "right",
            legend.title = element_blank())

    ggsave(file.path(out_dir, paste0("cluster_", cluster_id, "_spatial.png")),
           p, width = 8, height = 7, dpi = 300)
  }
}

## ---- 6. save ----------------------------------------------------------------
saveRDS(sfe_redbox, file.path(out_dir, "sfe_redbox_reclustered.rds"))
saveRDS(markers,    file.path(out_dir, "redbox_cluster_markers.rds"))

summary_file <- file.path(out_dir, "analysis_summary.txt")
sink(summary_file)
cat("=== region re-clustering summary ===\n\n")
cat("date:", format(Sys.time()), "\n")
cat(sprintf("region: X(%.0f-%.0f), Y(%.0f-%.0f)\n",
            red_box_x_range[1], red_box_x_range[2],
            red_box_y_range[1], red_box_y_range[2]))
cat(sprintf("spots in region: %d / %d (%.1f%%)\n", ncol(sfe_redbox),
            ncol(sfe_filtered),
            100 * ncol(sfe_redbox) / ncol(sfe_filtered)))
cat("clusters:", nlevels(sfe_redbox$redbox_cluster), "\n\n")
cat("spots per cluster:\n"); print(table(sfe_redbox$redbox_cluster))
cat("\nmarker genes:\n")
for (cluster_name in names(markers)) {
  cat(sprintf("  cluster %s: %d significant (FDR<0.05)\n", cluster_name,
              sum(markers[[cluster_name]]$FDR < 0.05)))
}
sink()

cat("\nDONE ->", out_dir, "\n")
