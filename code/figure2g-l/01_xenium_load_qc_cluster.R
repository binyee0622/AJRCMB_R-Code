#!/usr/bin/env Rscript
# =============================================================================
# Figure 2g-l | Xenium spatial transcriptomics of COPD lung tissue
#
# Dataset : GSE313006, 10x Xenium, four COPD TMA sections
#           (GSM9358871_COPD_TMA1 ... GSM9358874_COPD_TMA4)
# Input   : per-sample Cell Ranger / Xenium output
#             <sample>_cells.csv.gz
#             <sample>_matrix.mtx.gz
#             <sample>_barcodes.tsv.gz
#             <sample>_features.tsv.gz
#             <sample>_cell_boundaries.parquet
# Output  : QC plots, spatial clustering, Louvain clustering
#
# Steps
#   1  read one Xenium sample into a SpatialExperiment
#   2  per-cell QC
#   3  filtering and normalisation
#   4  variable genes and PCA
#   5  spatial k-nearest-neighbour graph and Louvain clustering
#   6  figures
#
# The object written at the end (sfe_filtered) is the input of
# 02_redbox_recluster.R.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(SpatialExperiment)
  library(scater)
  library(scuttle)
  library(scran)
  library(igraph)
  library(FNN)
  library(ggplot2)
  library(viridis)
  library(patchwork)
  library(RColorBrewer)
})

## ---- 0. paths ---------------------------------------------------------------
## Resolve paths from the script location; DATA_DIR overrides the input folder
## and OUT_DIR the output folder.
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 1L) return(dirname(normalizePath(sub("^--file=", "", hit))))
  getwd()
}

fig_dir  <- get_script_dir()
setwd(fig_dir)
data_dir <- Sys.getenv("DATA_DIR", unset = fig_dir)
out_dir  <- Sys.getenv("OUT_DIR",  unset = file.path(fig_dir, "output"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## One Xenium section. TMA1..TMA4 are available; TMA2 is the section that
## 02_redbox_recluster.R works on.
sample_id <- Sys.getenv("XENIUM_SAMPLE", unset = "GSM9358872_COPD_TMA2")

set.seed(123)

## ---- 1. read one Xenium sample ----------------------------------------------
f <- function(suffix) file.path(data_dir, paste0(sample_id, suffix))
for (p in c(f("_cells.csv.gz"), f("_matrix.mtx.gz"),
            f("_barcodes.tsv.gz"), f("_features.tsv.gz"))) {
  if (!file.exists(p)) {
    stop("Xenium input not found: ", p,
         "\nDownload GSE313006 from GEO, or set DATA_DIR to the folder holding ",
         sample_id, "_*.")
  }
}

## per-cell metadata (x_centroid, y_centroid, transcript counts, ...)
cells <- fread(file = f("_cells.csv.gz"))

## cell boundaries are only needed for polygon overlays and are not used by the
## clustering below, so they are read only when arrow is installed
cell_boundaries <- NULL
if (file.exists(f("_cell_boundaries.parquet")) &&
    requireNamespace("arrow", quietly = TRUE)) {
  cell_boundaries <- arrow::read_parquet(f("_cell_boundaries.parquet"))
}

## expression matrix (Xenium ships MTX)
exp_matrix <- readMM(f("_matrix.mtx.gz"))
barcodes <- fread(f("_barcodes.tsv.gz"), header = FALSE,
                  col.names = "cell_id")
features <- fread(f("_features.tsv.gz"), header = FALSE,
                  col.names = c("gene_id", "gene_name", "feature_type"))

rownames(exp_matrix) <- features$gene_name
colnames(exp_matrix) <- barcodes$cell_id

## coordinates, aligned to the matrix columns
spatial_coords <- as.matrix(cells[, .(x_centroid, y_centroid)])
rownames(spatial_coords) <- cells$cell_id
spatial_coords <- spatial_coords[colnames(exp_matrix), , drop = FALSE]

spe <- SpatialExperiment(
  assays         = list(counts = as(exp_matrix, "CsparseMatrix")),
  colData        = DataFrame(cells, row.names = cells$cell_id),
  spatialCoords  = spatial_coords,
  sample_id      = sample_id
)
rm(exp_matrix); invisible(gc())

message("cells: ", ncol(spe), "  genes: ", nrow(spe))

## ---- 2. per-cell QC ---------------------------------------------------------
spe <- addPerCellQC(
  spe,
  subsets = list(mito = grep("^MT-", rownames(spe), ignore.case = TRUE))
)

qc_plots <- function(spe) {
  cd <- as.data.frame(colData(spe))

  p1 <- ggplot(cd, aes(x = sum)) +
    geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
    theme_minimal() +
    labs(x = "Total UMI counts", y = "Frequency",
         title = "Total UMI Count Distribution")

  p2 <- ggplot(cd, aes(x = detected)) +
    geom_histogram(bins = 50, fill = "darkorange", alpha = 0.7) +
    theme_minimal() +
    labs(x = "Number of detected genes", y = "Frequency",
         title = "Detected Genes Distribution")

  p3 <- NULL
  if ("subsets_mito_percent" %in% colnames(cd)) {
    p3 <- ggplot(cd, aes(x = subsets_mito_percent)) +
      geom_histogram(bins = 50, fill = "darkred", alpha = 0.7) +
      theme_minimal() +
      labs(x = "Mitochondrial gene percentage", y = "Frequency",
           title = "Mitochondrial Content")
  }

  coords <- as.data.frame(spatialCoords(spe))
  cd$x_centroid <- coords$x_centroid
  cd$y_centroid <- coords$y_centroid

  p4 <- ggplot(cd, aes(x = x_centroid, y = y_centroid, color = sum)) +
    geom_point(size = 0.5, alpha = 0.7) +
    scale_color_viridis_c(option = "C", name = "Total UMI") +
    theme_classic() +
    labs(x = "X coordinate", y = "Y coordinate",
         title = "Spatial Distribution of Total UMI")

  if (!is.null(p3)) (p1 + p2) / (p3 + p4) else (p1 + p2) / p4
}

qc_plot <- qc_plots(spe)
print(qc_plot)
ggsave(file.path(out_dir, "QC_plots.png"), qc_plot,
       width = 12, height = 8, dpi = 300)

## ---- single-gene spatial map ------------------------------------------------
## One gene, capped at its 99th percentile so a few high cells do not flatten
## the colour scale.
plot_gene_spatial <- function(spe, gene, point_size = 1, alpha = 0.8) {
  if (!gene %in% rownames(spe)) stop("Gene not found in dataset: ", gene)

  gene_expr <- assay(spe, "counts")[gene, ]
  plot_data <- data.frame(x = spatialCoords(spe)[, 1],
                          y = spatialCoords(spe)[, 2],
                          expression = gene_expr)
  expr_limit <- quantile(plot_data$expression, 0.99, na.rm = TRUE)

  ggplot(plot_data, aes(x = x, y = y,
                        color = pmin(expression, expr_limit))) +
    geom_point(size = point_size, alpha = alpha) +
    scale_color_viridis_c(option = "plasma", name = "Expression",
                          limits = c(0, expr_limit), na.value = "grey90") +
    theme_classic() +
    labs(title = paste("Spatial Expression of", gene),
         subtitle = sample_id,
         x = "X Coordinate", y = "Y Coordinate") +
    coord_fixed() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          legend.position = "right",
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 12))
}

target_gene <- "TP53"
p_gene <- plot_gene_spatial(spe, target_gene, point_size = 1.2)
print(p_gene)
ggsave(file.path(out_dir, paste0(sample_id, "_", target_gene, "_spatial.png")),
       p_gene, width = 10, height = 8, dpi = 300)

## ---- multiple genes in one facetted figure ----------------------------------
plot_multiple_genes <- function(spe, genes, ncol = 3) {
  genes <- genes[genes %in% rownames(spe)]
  if (length(genes) == 0) stop("None of the specified genes found in dataset")

  plot_data_list <- lapply(genes, function(gene) {
    data.frame(x = spatialCoords(spe)[, 1],
               y = spatialCoords(spe)[, 2],
               expression = assay(spe, "counts")[gene, ],
               gene = gene)
  })
  combined_data <- do.call(rbind, plot_data_list)

  combined_data <- combined_data %>%
    group_by(gene) %>%
    mutate(expr_limit = quantile(expression, 0.99, na.rm = TRUE),
           expression_scaled = pmin(expression, expr_limit)) %>%
    ungroup()

  ggplot(combined_data, aes(x = x, y = y, color = expression_scaled)) +
    geom_point(size = 0.8, alpha = 0.7) +
    facet_wrap(~ gene, ncol = ncol) +
    scale_color_viridis_c(option = "plasma", name = "Expression",
                          na.value = "grey90") +
    theme_classic() +
    labs(title = "Spatial Expression of Multiple Genes",
         subtitle = sample_id,
         x = "X Coordinate", y = "Y Coordinate") +
    coord_fixed() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          legend.position = "right",
          strip.background = element_rect(fill = "lightgrey"),
          strip.text = element_text(face = "bold"))
}

marker_genes <- c("TP53", "EGFR", "CD8A", "CD4", "EPCAM", "PECAM1",
                  "VIM", "FOXP3")
p_multi <- plot_multiple_genes(spe, marker_genes, ncol = 4)
print(p_multi)
ggsave(file.path(out_dir, paste0(sample_id, "_multiple_genes_spatial.png")),
       p_multi, width = 14, height = 10, dpi = 300)

## ---- 3. filtering and normalisation ----------------------------------------
min_umi   <- 100   # minimum UMI per cell
min_genes <- 50    # minimum detected genes
max_mito  <- 20    # maximum mitochondrial percentage

qc_cells <- colData(spe)$sum >= min_umi & colData(spe)$detected >= min_genes
if ("subsets_mito_percent" %in% colnames(colData(spe))) {
  qc_cells <- qc_cells & colData(spe)$subsets_mito_percent <= max_mito
}
sfe_filtered <- spe[, qc_cells]
message("retained ", ncol(sfe_filtered), " / ", ncol(spe), " cells after QC")

sfe_filtered <- computeLibraryFactors(sfe_filtered)
sfe_filtered <- logNormCounts(sfe_filtered)

## ---- 4. variable genes and PCA ---------------------------------------------
decomp <- modelGeneVar(sfe_filtered)
hvgs   <- getTopHVGs(decomp, n = 2000)
sfe_filtered <- runPCA(sfe_filtered, subset_row = hvgs, ncomponents = 30)

## ---- 5. spatial graph and Louvain clustering -------------------------------
## A k-nearest-neighbour graph on the spatial coordinates, then Louvain
## community detection. Coordinates are used rather than expression, so the
## clusters are spatially contiguous tissue domains.
k <- 10
coords <- spatialCoords(sfe_filtered)
nn_index <- get.knn(coords, k = k)

## sparse adjacency: one row per cell, one column per neighbour
adj_matrix <- sparseMatrix(
  i = rep(seq_len(ncol(sfe_filtered)), each = k),
  j = as.vector(nn_index$nn.index),
  x = 1,
  dims = c(ncol(sfe_filtered), ncol(sfe_filtered))
)
## symmetrise so the graph is undirected
adj_matrix <- adj_matrix + t(adj_matrix)
adj_matrix@x[adj_matrix@x > 0] <- 1

g <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected",
                                 weighted = NULL, diag = FALSE)
message("spatial graph: ", vcount(g), " vertices, ", ecount(g), " edges")

clusters <- cluster_louvain(g)
sfe_filtered$spatial_cluster <- factor(membership(clusters))

## ---- 6. figures -------------------------------------------------------------
plot_spatial_clusters <- function(sfe_obj, cluster_col = "spatial_cluster",
                                  title = "Spatial Clustering") {
  plot_data <- data.frame(x = spatialCoords(sfe_obj)[, 1],
                          y = spatialCoords(sfe_obj)[, 2],
                          cluster = factor(sfe_obj[[cluster_col]]))

  n_clusters <- nlevels(plot_data$cluster)
  colors <- if (n_clusters <= 8) {
    brewer.pal(n = max(3, n_clusters), name = "Set2")[seq_len(n_clusters)]
  } else if (n_clusters <= 12) {
    brewer.pal(n = n_clusters, name = "Set3")
  } else {
    colorRampPalette(brewer.pal(8, "Set2"))(n_clusters)
  }

  ggplot(plot_data, aes(x = x, y = y, color = cluster)) +
    geom_point(size = 1.2, alpha = 0.8) +
    scale_color_manual(values = colors, name = "Cluster") +
    theme_classic() +
    labs(title = title,
         subtitle = paste("Number of clusters:", n_clusters),
         x = "X Coordinate", y = "Y Coordinate") +
    coord_fixed() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          legend.position = "right",
          legend.text = element_text(size = 10),
          legend.title = element_text(size = 12, face = "bold"))
}

p_clusters <- plot_spatial_clusters(sfe_filtered)
print(p_clusters)
ggsave(file.path(out_dir, "spatial_clustering.png"), p_clusters,
       width = 9, height = 8, dpi = 300)

## ---- resolution sweep -------------------------------------------------------
## Louvain resolution controls the number of communities. The sweep records how
## many clusters each value gives, and the value closest to the target is kept.
recluster_with_louvain <- function(sfe_obj, resolution = 1.0, n_neighbors = 10) {
  coords <- spatialCoords(sfe_obj)
  knn <- get.knn(coords, k = n_neighbors)
  edges <- data.frame(from = rep(seq_len(nrow(coords)), each = n_neighbors),
                      to = as.vector(knn$nn.index))
  g <- graph_from_data_frame(edges, directed = FALSE)
  cl <- cluster_louvain(g, resolution = resolution)
  sfe_obj$louvain_cluster <- factor(paste0("L", cl$membership))
  sfe_obj
}

resolutions <- c(0.5, 0.8, 1.0, 1.2, 1.5)
results <- list()
for (res in resolutions) {
  temp_sfe <- recluster_with_louvain(sfe_filtered, resolution = res)
  n_clusters <- nlevels(temp_sfe$louvain_cluster)
  message("resolution ", res, " -> ", n_clusters, " clusters")
  results[[as.character(res)]] <- list(sfe = temp_sfe, n_clusters = n_clusters)
}

target_n <- 15
target_resolution <- names(which.min(
  abs(sapply(results, function(x) x$n_clusters) - target_n)))
sfe_filtered <- results[[target_resolution]]$sfe
message("kept resolution ", target_resolution)

## cluster size distribution
cluster_counts <- table(sfe_filtered$louvain_cluster)
print(cluster_counts)
cluster_df <- as.data.frame(cluster_counts)
colnames(cluster_df) <- c("Cluster", "Count")

p_dist <- ggplot(cluster_df, aes(x = reorder(Cluster, -Count), y = Count,
                                 fill = Cluster)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = Count), vjust = -0.5) +
  scale_fill_viridis_d(option = "D") +
  labs(title = "Cluster Distribution", x = "Cluster",
       y = "Number of Spots") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        legend.position = "none")
print(p_dist)
ggsave(file.path(out_dir, "louvain_cluster_distribution.png"), p_dist,
       width = 9, height = 5, dpi = 300)

## the publication panels flip y so the tissue is not upside down
p_louvain <- plot_spatial_clusters(
  sfe_filtered, cluster_col = "louvain_cluster",
  title = paste("Louvain Clustering (Resolution =", target_resolution, ")"))
print(p_louvain)
ggsave(file.path(out_dir, "louvain_clustering.png"), p_louvain,
       width = 9, height = 8, dpi = 300)

p_louvain_flipped <- {
  plot_data <- data.frame(x = spatialCoords(sfe_filtered)[, 1],
                          y = -spatialCoords(sfe_filtered)[, 2],
                          cluster = factor(sfe_filtered$louvain_cluster))
  n_clusters <- nlevels(plot_data$cluster)
  colors <- if (n_clusters <= 12) {
    brewer.pal(n = max(3, n_clusters), name = "Set3")
  } else {
    colorRampPalette(brewer.pal(12, "Set3"))(n_clusters)
  }
  ggplot(plot_data, aes(x = x, y = y, color = cluster)) +
    geom_point(size = 1.2, alpha = 0.8) +
    scale_color_manual(values = colors, name = "Cluster") +
    theme_classic() +
    labs(title = paste("Louvain Clustering (Resolution =", target_resolution, ")"),
         subtitle = paste(n_clusters, "clusters"),
         x = "X Coordinate", y = "Y Coordinate (flipped)") +
    coord_fixed() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          legend.position = "right",
          legend.text = element_text(size = 10),
          legend.title = element_text(size = 12, face = "bold"))
}
print(p_louvain_flipped)
ggsave(file.path(out_dir, "louvain_clustering_flipped.png"), p_louvain_flipped,
       width = 9, height = 8, dpi = 300)

## ---- 7. save ----------------------------------------------------------------
saveRDS(sfe_filtered, file.path(out_dir, "sfe_filtered.rds"))
message("written: ", file.path(out_dir, "sfe_filtered.rds"))
