#!/usr/bin/env Rscript
# ============================================================================
# Figure 2b-c | GSVA of mouse KEGG pathways in Map2+ neurons
# ----------------------------------------------------------------------------
# Comparison : COPD 8-month  vs  control 8-month  (NJP single-cell RNA-seq)
# Input      : COPD-8M-NJP.rds  -- Seurat object built by copd_cs8m_njp.R
# Output     : figure2b_GSVA_heatmap.pdf / .png     -> panel b (heat map)
#              figure2c_pathway_violin.pdf / .png   -> panel c (violin plot)
#              figure2b_GSVA_limma_results.tsv      -> statistics behind panel b
#              figure2b_GSVA_zscore_matrix.tsv      -> matrix drawn in panel b
#              figure2b_GSVA_objects.rds            -> reusable intermediate data
#
# Both panels are produced by this single script so that the whole figure can
# be rebuilt with one call; no auxiliary analysis script is created.
# ============================================================================


# ---------------------------------------------------------------------------
# 0. Global setup
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)          # single-cell container and subsetting
  library(KEGGREST)        # mouse KEGG pathway definitions
  library(GSVA)            # per-cell pathway enrichment scores
  library(BiocParallel)    # forked workers that speed up the GSVA step
  library(limma)           # moderated t-test between groups
  library(ComplexHeatmap)  # panel b
  library(circlize)        # continuous colour mapping
  library(dplyr)           # data wrangling
  library(tidyr)           # reshaping for panel c
  library(ggplot2)         # panel c
  library(ggpubr)          # significance labels in panel c
})

# Working directory: the folder that holds the Seurat object and that receives
# every output file. Defaults to the directory of this script; override with
# the MAP2R_DIR environment variable when the object lives elsewhere.
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 1L) return(dirname(normalizePath(sub("^--file=", "", hit))))
  getwd()
}
PROJECT_DIR <- Sys.getenv("MAP2R_DIR", unset = "")
if (!nzchar(PROJECT_DIR)) PROJECT_DIR <- get_script_dir()
setwd(PROJECT_DIR)

# All tunable values live in one list, so the figure can be adjusted without
# editing the analysis code itself.
PARAMS <- list(
  seurat_rds    = "COPD-8M-NJP.rds",  # input Seurat object
  marker_gene   = "Map2",             # neuronal marker used for subsetting
  # Assay read for the marker gate. "default" reproduces the published panel
  # exactly (the object keeps the integrated assay as its default, so the gate
  # becomes "Map2 above the cross-cell mean"); "RNA" would instead gate on
  # log-normalised Map2 > 0 and yields a different cell set.
  map2_assay    = "default",
  n_hvg         = 3000,               # variable genes for the re-clustering
  n_pcs         = 15,                 # PCs used by the re-clustering
  cluster_res   = 0.3,                # resolution of the re-clustering
  min_cluster_n = 50,                 # discard clusters smaller than this
  kegg_pattern  = "NEURON|SYNAP|AXON|IMMUNE|CYTOKINE|INFLAM",
  kegg_cache    = "kegg_mmu_pathways.rds",
  gsva_min_size = 10,                 # smallest gene set kept by GSVA
  gsva_max_size = 500,                # largest gene set kept by GSVA
  gsva_workers  = 8,                  # forks used by GSVA (1 = serial)
  n_top         = 10,                 # top pathways taken per direction
  group_levels  = c("control-8m", "copd-8m"),
  group_cols    = c("control-8m" = "#377EB8", "copd-8m" = "#E41A1C"),
  # colourRamp2() needs one break per colour, so the three stops are explicit
  heat_cols     = c("#2166AC", "white", "#B2182B"),
  heat_breaks   = c(-2, 0, 2),
  fig_width     = 14,
  fig_height    = 7.5,
  fig_res       = 300
)

set.seed(1234)  # reproducible PCA, clustering and heat-map rasterisation


# ---------------------------------------------------------------------------
# 1. Load the Seurat object and keep Map2+ neurons only
# ---------------------------------------------------------------------------

sce <- readRDS(PARAMS$seurat_rds)
message("Loaded object: ", ncol(sce), " cells x ", nrow(sce), " features")

# The marker gate is evaluated on the assay that the object uses by default,
# which keeps the cell selection identical to the published analysis. Note that
# this assay stores scaled values, so the gate selects cells whose Map2 level is
# above the cross-cell mean rather than cells with non-zero counts.
if (identical(PARAMS$map2_assay, "default")) {
  gate_assay <- DefaultAssay(sce)
} else {
  gate_assay <- PARAMS$map2_assay
}
message("Marker gate computed on assay: ", gate_assay)

marker_df  <- FetchData(sce, vars = c(PARAMS$marker_gene, "orig.ident"), assay = gate_assay)
map2_cells <- rownames(marker_df)[marker_df[[PARAMS$marker_gene]] > 0]
message("Map2+ cells retained: ", length(map2_cells))
print(table(marker_df$orig.ident[marker_df[[PARAMS$marker_gene]] > 0]))

neurons <- subset(sce, cells = map2_cells)
rm(sce, marker_df)
invisible(gc())

# All downstream work uses log-normalised RNA expression, never the integrated
# (batch-corrected, scaled) matrix, because GSVA needs non-negative values.
DefaultAssay(neurons) <- "RNA"

# Normalise only when the subset does not already carry normalised data, so the
# script is safe to run on either a raw or a processed object.
if (!"data" %in% Layers(neurons[["RNA"]])) {
  message("Normalised data missing, running NormalizeData()")
  neurons <- NormalizeData(neurons, verbose = FALSE)
} else {
  message("Normalised data already present, NormalizeData() skipped")
}


# ---------------------------------------------------------------------------
# 2. Re-cluster the neurons and drop low-abundance clusters
# ---------------------------------------------------------------------------

neurons <- FindVariableFeatures(neurons, nfeatures = PARAMS$n_hvg, verbose = FALSE)
neurons <- ScaleData(neurons, features = VariableFeatures(neurons), verbose = FALSE)
neurons <- RunPCA(neurons, features = VariableFeatures(neurons), verbose = FALSE)
neurons <- FindNeighbors(neurons, dims = 1:PARAMS$n_pcs, verbose = FALSE)
neurons <- FindClusters(neurons, resolution = PARAMS$cluster_res, verbose = FALSE)

message("Cluster sizes before filtering:")
print(table(neurons$seurat_clusters))

# Small clusters are dominated by doublets and ambient RNA and would add noise
# to the GSVA scores, so they are discarded.
clusters_to_keep <- names(which(table(neurons$seurat_clusters) >= PARAMS$min_cluster_n))
neurons_filtered <- subset(neurons, idents = clusters_to_keep)
message("Neurons kept after cluster filtering: ", ncol(neurons_filtered))
print(table(neurons_filtered$orig.ident))

# Group label used by limma and by the heat-map annotation. The factor levels
# fix the reference group (control) and therefore the sign of every log fold
# change reported below.
meta <- data.frame(
  Group = factor(neurons_filtered$orig.ident, levels = PARAMS$group_levels),
  row.names = colnames(neurons_filtered)
)
stopifnot(!anyNA(meta$Group))


# ---------------------------------------------------------------------------
# 3. Build the mouse KEGG gene sets used by the GSVA
# ---------------------------------------------------------------------------
# KEGGREST is queried for the gene-set catalogue only; no enrichment test is
# run here. This returns exactly the KEGG mouse pathways whose titles match
# PARAMS$kegg_pattern, which is the same pathway family shown in the panel.
# The result is cached so the script can be re-run without network access.

build_kegg_sets <- function(pattern) {
  pathways  <- keggList("pathway", "mmu")                  # "path:mmu04060" -> title
  path_name <- sub("\\s*-\\s*Mus musculus.*$", "", unname(pathways))
  path_id   <- sub("^path:", "", names(pathways))

  keep <- grepl(pattern, path_name, ignore.case = TRUE)
  if (!any(keep)) stop("No KEGG pathway matched the pattern: ", pattern)

  id2name <- setNames(path_name[keep], path_id[keep])

  gene_sets <- list()
  for (pid in names(id2name)) {
    record <- tryCatch(keggGet(pid), error = function(e) NULL)
    if (is.null(record) || length(record) == 0) next

    # The GENE field alternates entrez id / "symbol; description" entries, so
    # every second element carries the gene symbol in front of the semicolon.
    gene_field <- record[[1]]$GENE
    if (is.null(gene_field)) next

    symbols <- gene_field[c(FALSE, TRUE)]
    symbols <- sub(";.*$", "", symbols)
    gene_sets[[unname(id2name[pid])]] <- unique(symbols)
  }

  if (length(gene_sets) == 0) stop("KEGG returned no usable gene sets")
  gene_sets
}

if (file.exists(PARAMS$kegg_cache)) {
  selected_gene_sets_list <- readRDS(PARAMS$kegg_cache)
  message("KEGG gene sets restored from cache: ", length(selected_gene_sets_list))
} else {
  selected_gene_sets_list <- build_kegg_sets(PARAMS$kegg_pattern)
  saveRDS(selected_gene_sets_list, PARAMS$kegg_cache)
  message("KEGG gene sets downloaded and cached: ", length(selected_gene_sets_list))
}

print(sapply(selected_gene_sets_list, length))


# ---------------------------------------------------------------------------
# 4. GSVA scores per cell
# ---------------------------------------------------------------------------

expr_matrix <- LayerData(neurons_filtered, assay = "RNA", layer = "data")

# Single-cell log-normalised data are continuous, hence the Gaussian kernel.
pp <- gsvaParam(
  exprData = expr_matrix,
  geneSets = selected_gene_sets_list,
  kcdf     = "Gaussian",
  minSize  = PARAMS$gsva_min_size,
  maxSize  = PARAMS$gsva_max_size
)

# GSVA fits one kernel density per cell and is the slowest step of the script:
# on this object it needs several minutes on a single core, so the cells are
# spread over forked workers. SerialParam is used when only one worker is asked
# for, which keeps the run reproducible on machines that forbid forking.
gsva_bpparam <- if (PARAMS$gsva_workers > 1) {
  MulticoreParam(workers = PARAMS$gsva_workers, progressbar = TRUE)
} else {
  SerialParam(progressbar = TRUE)
}

gsva_es <- gsva(pp, verbose = FALSE, BPPARAM = gsva_bpparam)
gsva_es <- as.matrix(gsva_es)
message("GSVA matrix: ", nrow(gsva_es), " pathways x ", ncol(gsva_es), " cells")

# Columns must follow the metadata order before the group comparison.
gsva_es <- gsva_es[, rownames(meta), drop = FALSE]


# ---------------------------------------------------------------------------
# 5. Differential pathway activity: COPD vs control
# ---------------------------------------------------------------------------

design <- model.matrix(~ 0 + meta$Group)
# Column names must be syntactically valid: "copd-8m" would be parsed as a
# subtraction inside makeContrasts(), so short aliases are used instead.
colnames(design) <- c("control", "copd")

fit <- lmFit(gsva_es, design)
contrast_matrix <- makeContrasts(contrasts = "copd - control", levels = design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix))
res  <- topTable(fit2, coef = 1, number = Inf, sort.by = "P")

write.table(
  data.frame(Pathway = rownames(res), res, check.names = FALSE),
  file = "figure2b_GSVA_limma_results.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

# The strongest PARAMS$n_top pathways in each direction define the heat-map
# rows: most positive first for the up block, most negative first for the down
# block.
up_pathways   <- rownames(res)[res$logFC > 0]
up_pathways   <- head(up_pathways[order(res$logFC[res$logFC > 0], decreasing = TRUE)], PARAMS$n_top)
down_pathways <- rownames(res)[res$logFC < 0]
down_pathways <- head(down_pathways[order(res$logFC[res$logFC < 0], decreasing = FALSE)], PARAMS$n_top)

message("Up-regulated in COPD   (n = ", length(up_pathways), ")")
print(up_pathways)
message("Down-regulated in COPD (n = ", length(down_pathways), ")")
print(down_pathways)


# ---------------------------------------------------------------------------
# 6. Panel b: heat map of the top pathways
# ---------------------------------------------------------------------------

target_pathways <- c(up_pathways, down_pathways)
stopifnot(all(target_pathways %in% rownames(gsva_es)))

plot_data <- gsva_es[target_pathways, , drop = FALSE]
plot_data <- t(scale(t(plot_data)))   # row-wise z-score, as in the original panel

write.table(
  data.frame(Pathway = rownames(plot_data), plot_data, check.names = FALSE),
  file = "figure2b_GSVA_zscore_matrix.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

col_fun <- colorRamp2(PARAMS$heat_breaks, PARAMS$heat_cols)

ha <- HeatmapAnnotation(
  Group = meta$Group,
  col = list(Group = PARAMS$group_cols),
  show_legend = TRUE,
  annotation_name_side = "right"
)

# The split vector follows the row order c(up, down), while its factor levels
# decide which block is drawn first: ComplexHeatmap places slices in level
# order, so the down-regulated block ends up on top exactly as published.
split_vec <- factor(
  rep(c("Up-regulated", "Down-regulated"),
      times = c(length(up_pathways), length(down_pathways))),
  levels = c("Down-regulated", "Up-regulated")
)

ht <- Heatmap(
  plot_data,
  name                 = "Z-score",
  col                  = col_fun,
  top_annotation       = ha,
  cluster_rows         = FALSE,
  cluster_columns      = TRUE,
  show_column_names    = FALSE,
  show_row_names       = TRUE,
  row_names_side       = "right",
  row_names_gp         = gpar(fontsize = 9),
  row_split            = split_vec,
  row_title_rot        = 90,
  row_gap              = unit(1.5, "mm"),
  column_title         = "Top Pathways: COPD vs Control",
  column_title_gp      = gpar(fontsize = 15),
  use_raster           = TRUE,
  raster_quality       = 5,
  heatmap_legend_param = list(
    title         = "Z-score",
    at            = c(-2, -1, 0, 1, 2),
    legend_height = unit(30, "mm")
  )
)

# A tiny wrapper keeps the PDF and PNG branches identical in content. The
# cairo-based png() device is used because ragg is unavailable on this server.
save_heatmap <- function(file) {
  if (grepl("\\.pdf$", file)) {
    cairo_pdf(file, width = PARAMS$fig_width, height = PARAMS$fig_height)
  } else {
    png(file, width = PARAMS$fig_width, height = PARAMS$fig_height,
        units = "in", res = PARAMS$fig_res, type = "cairo")
  }
  on.exit(dev.off(), add = TRUE)
  draw(ht, merge_legend = TRUE)
}

save_heatmap("figure2b_GSVA_heatmap.pdf")
save_heatmap("figure2b_GSVA_heatmap.png")
message("Panel b written: figure2b_GSVA_heatmap.pdf / .png")


# ---------------------------------------------------------------------------
# 7. Panel c: per-pathway distribution of the GSVA scores
# ---------------------------------------------------------------------------
# The key pathways are intersected with the pathways that survived the GSVA size
# filters, so a missing pathway degrades the panel instead of aborting the run.

key_pathways <- c(
  "Synaptic vesicle cycle",
  "Axon guidance",
  "Dopaminergic synapse",
  "Cholinergic synapse",
  "Glutamatergic synapse",
  "Adipocytokine signaling pathway",
  "GABAergic synapse",
  "Serotonergic synapse",
  "Viral protein interaction with cytokine and cytokine receptor",
  "Cytokine-cytokine receptor interaction",
  "Inflammatory bowel disease"
)

key_pathways <- intersect(key_pathways, rownames(gsva_es))
if (length(key_pathways) == 0) {
  warning("None of the key pathways is present; panel c skipped")
} else {
  plot_df <- as.data.frame(t(gsva_es[key_pathways, , drop = FALSE]))
  plot_df$Group <- meta$Group

  plot_df_long <- pivot_longer(
    plot_df, cols = -Group,
    names_to = "Pathway", values_to = "Score"
  )
  # Keep the original pathway order in the facets.
  plot_df_long$Pathway <- factor(plot_df_long$Pathway, levels = key_pathways)

  # The longest pathway name is wider than a third of the panel, so facet labels
  # are wrapped over two lines instead of being clipped at the panel edge.
  p_c <- ggplot(plot_df_long, aes(x = Group, y = Score, fill = Group)) +
    geom_violin(trim = FALSE, alpha = 0.7, linewidth = 0.3) +
    geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.3) +
    facet_wrap(~Pathway, scales = "free_y", ncol = 3,
               labeller = label_wrap_gen(width = 34)) +
    stat_compare_means(method = "t.test", label = "p.signif", size = 3) +
    scale_fill_manual(values = PARAMS$group_cols) +
    labs(x = NULL, y = "GSVA score") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none",
      strip.text = element_text(size = 9),
      panel.grid.minor = element_blank()
    )

  ggsave("figure2c_pathway_violin.pdf", p_c,
         width = 11, height = 7.5, device = cairo_pdf)
  ggsave("figure2c_pathway_violin.png", p_c,
         width = 11, height = 7.5, dpi = PARAMS$fig_res)
  message("Panel c written: figure2c_pathway_violin.pdf / .png")
}


# ---------------------------------------------------------------------------
# 8. Save the intermediate objects for downstream panels
# ---------------------------------------------------------------------------

saveRDS(
  list(gsva_es   = gsva_es,
       meta      = meta,
       res       = res,
       gene_sets = selected_gene_sets_list,
       neurons   = neurons_filtered),
  "figure2b_GSVA_objects.rds"
)

message("Done.")
