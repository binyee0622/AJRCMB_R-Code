# ============================================================================
# Excitatory-inhibitory neural pathways and COPD progression
# ----------------------------------------------------------------------------
# Dataset  : GSE57148 (FPKM-normalised expression matrix, 189 samples)
# Output   : Figure 1a-c
# Note     : All comments and in-code text (titles, axis labels, list names,
#            output file names) have been translated into English.
#
# Script layout
#   0. Setup, paths and helper functions
#   1. Neural gene sets from KEGG / GO / MSigDB
#   2. Expression preprocessing and PCA (Figure 1a)
#   3. Differential expression with limma (COPD vs Normal)
#   4. Overlap between neural gene sets and COPD DEGs (Figure 1b)
#   5. Functional enrichment of the overlapping genes
#   6. Protein-protein interaction network and hub genes
#   7. Pro-inflammatory vs anti-inflammatory neural balance
#   8. Excitatory-inhibitory (E/I) balance analysis (Figure 1c)
#   9. Pathway-specific activity and summary figures
# ============================================================================


# ----------------------------------------------------------------------------
# 0. Setup, paths and helper functions
# ----------------------------------------------------------------------------

# Resolve the project directory: environment variable MAP2R_DIR wins, otherwise
# fall back to the directory that contains this script.
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 1L) {
    return(dirname(normalizePath(sub("^--file=", "", hit))))
  }
  getwd()
}

PROJECT_DIR <- Sys.getenv("MAP2R_DIR", unset = "")
if (!nzchar(PROJECT_DIR)) PROJECT_DIR <- get_script_dir()
setwd(PROJECT_DIR)
rm(list = ls()[!ls() %in% c("PROJECT_DIR")])

# ---- Analysis parameters ---------------------------------------------------
PADJ_CUTOFF        <- 0.05   # adjusted p-value cutoff for differential expression
LOGFC_CUTOFF       <- 0.5    # absolute log2 fold-change cutoff
HIGHLY_VARIABLE_N  <- 2000   # number of highly variable genes kept for PCA
EXPR_FILE          <- "GSE57148_COPD_FPKM_Normalized.txt"
PDATA_FILE         <- "GSE57148_pdata.csv"

# ---- Required packages -----------------------------------------------------
# Packages that every run needs. Optional packages (FactoMineR, clusterProfiler,
# org.Hs.eg.db, KEGGREST, STRINGdb, ggvenn, sva, enrichR) are loaded on demand
# inside the sections that use them, so the core pipeline still runs without
# them.
required_pkgs <- c("limma", "ggplot2", "patchwork", "msigdbr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Required package '%s' is not installed.", pkg), call. = FALSE)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# Convenience wrapper for optional dependencies.
has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)


# ----------------------------------------------------------------------------
# 1. Neural gene sets from KEGG / GO / MSigDB
# ----------------------------------------------------------------------------

# The packages below are only needed for the gene-set retrieval step. Install
# them once with:
#   BiocManager::install(c("KEGGREST", "org.Hs.eg.db", "clusterProfiler"))
#   devtools::install_github("cran/fmsb")
# They are intentionally not installed from inside the script.

# Method 1: neuronal pathways from KEGG
kegg_neuronal <- c("hsa04724", "hsa04725", "hsa04726", "hsa04727", "hsa04728") # glutamatergic, GABAergic, cholinergic and other synapses

# Retrieve the gene list of one or more KEGG pathways.
get_kegg_genes <- function(kegg_ids) {
  all_genes <- list()
  for (id in kegg_ids) {
    tryCatch({
      pathway <- KEGGREST::keggGet(id)
      genes <- pathway[[1]]$GENE
      if (!is.null(genes)) {
        # Gene symbols are stored in every second element of the GENE vector.
        gene_symbols <- genes[seq(1, length(genes), 2)]
        # KEGG returns "SYMBOL; description" strings, so keep the symbol only.
        gene_symbols <- sub(";.*$", "", gene_symbols)
        all_genes[[id]] <- unique(gene_symbols)
      }
    }, error = function(e) {
      message(paste("Error retrieving", id, ":", e$message))
    })
  }
  return(unique(unlist(all_genes)))
}

# Retrieve the genes annotated to one or more GO terms. GO gene sets are taken
# from MSigDB (C5 / GO:BP), where each set keeps its GO identifier in the
# `gs_exact_source` column.
get_go_genes <- function(go_ids) {
  go_bp <- msigdbr::msigdbr(species = "Homo sapiens",
                            collection = "C5",
                            subcollection = "GO:BP")
  go_bp <- go_bp[go_bp$gs_exact_source %in% go_ids, ]
  return(unique(go_bp$gene_symbol))
}

if (has_pkg("KEGGREST")) {
  # Genes of the neuronal KEGG pathways (requires internet access).
  neuronal_genes <- get_kegg_genes(kegg_neuronal)
} else {
  message("KEGGREST is not installed; skipping the KEGG gene-set retrieval.")
  neuronal_genes <- character(0)
}

# Method 2: GO biological processes related to neurotransmission
go_neuronal <- c("GO:0007268", "GO:0050877", "GO:0098698") # chemical synaptic transmission, nervous system process, ...
neuronal_genes_go <- get_go_genes(go_neuronal)

# Method 3: MSigDB C5 gene sets related to neurons / synapses / transmitters
msig_neuronal <- msigdbr::msigdbr(species = "Homo sapiens",
                                  collection = "C5",
                                  subcollection = "GO:BP")
msig_neuronal <- msig_neuronal[grepl("neuron|synapse|neurotransmitter",
                                     msig_neuronal$gs_name, ignore.case = TRUE), ]

# Method 3b: dopaminergic gene sets from MSigDB
msig_dopamine <- msigdbr::msigdbr(species = "Homo sapiens",
                                  collection = "C5",
                                  subcollection = "GO:BP")
msig_dopamine <- msig_dopamine[grepl("dopamine|dopaminergic",
                                     msig_dopamine$gs_name, ignore.case = TRUE), ]


# ----------------------------------------------------------------------------
# 2. Expression preprocessing and PCA (Figure 1a)
# ----------------------------------------------------------------------------

# Load the GSE57148 expression matrix (genes in rows, samples in columns).
# The raw header is read first: read.table() makes duplicated column names
# unique ("CTRL", "CTRL.1", ...), but the plain group labels are needed later
# for the consistency check against the annotation table.
expr_header <- strsplit(readLines(EXPR_FILE, n = 1), "\t")[[1]][-1]
expr_header <- trimws(expr_header)

expr_data <- read.table(EXPR_FILE, header = TRUE, row.names = 1)
print(range(as.matrix(expr_data)))

# Log2 transformation followed by a per-gene Z-score, so that genes with very
# different expression ranges become comparable.
expr_log2 <- log2(expr_data + 1)

# Genes with zero variance would turn into NaN after scale(), so they are
# removed before the standardisation.
gene_sd <- apply(expr_log2, 1, sd, na.rm = TRUE)
expr_log2 <- expr_log2[is.finite(gene_sd) & gene_sd > 0, , drop = FALSE]
message("Genes kept after the zero-variance filter: ", nrow(expr_log2))

expr_data <- t(scale(t(expr_log2)))
write.csv(expr_data, "expr_data.csv", row.names = TRUE)

# Feature selection: keep the genes with the highest coefficient of variation.
# The CV must be computed on the log2 scale, because after the Z-score every
# gene has mean 0 and sd 1, which makes CV = sd / mean meaningless.
calculate_cv <- function(x) sd(x) / mean(x)
cv_values <- apply(expr_log2, 1, calculate_cv)
top_genes <- head(names(sort(cv_values, decreasing = TRUE)), HIGHLY_VARIABLE_N)
expr_filtered <- expr_data[top_genes, ]

# Sample annotation table. `disease_state` is the COPD / Normal label column.
# The table may be a GEO phenotype table (one row per sample, no sample-ID
# column that matches the expression header) or a custom table whose first
# column holds the sample identifiers. Both layouts are supported.
pdata <- read.csv(PDATA_FILE, header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE)

if (!"disease_state" %in% colnames(pdata)) {
  stop("The column 'disease_state' was not found in ", PDATA_FILE, ".",
       call. = FALSE)
}

# Look for a column that identifies the samples of the expression matrix.
id_col <- NA_character_
for (cn in colnames(pdata)) {
  vals <- as.character(pdata[[cn]])
  if (all(colnames(expr_data) %in% vals)) {
    id_col <- cn
    break
  }
}

# Make sure the sample annotation and the expression matrix describe the same
# samples and are in the same order.
if (!is.na(id_col)) {
  message("Samples matched on the '", id_col, "' column.")
  pdata <- pdata[match(colnames(expr_data), as.character(pdata[[id_col]])), ,
                 drop = FALSE]
} else if (nrow(pdata) == ncol(expr_data)) {
  message("No sample-ID column matches the expression header; ",
          "assuming both tables are in the same sample order.")
} else {
  stop("pdata has ", nrow(pdata), " rows but the expression matrix has ",
       ncol(expr_data), " samples.", call. = FALSE)
}

# Grouping variable for all downstream comparisons.
group <- factor(pdata$disease_state)
group <- droplevels(group)

# Consistency check: the GSE57148 FPKM header carries the group of each column,
# so it can be compared with the annotation table. Disagreements are reported
# instead of being silently averaged away; the annotation table wins.
header_labels <- expr_header
if (length(header_labels) == ncol(expr_data) &&
    length(unique(header_labels)) <= 5) {
  to_group <- function(x) ifelse(grepl("COPD|obstruct|case|disease", x,
                                       ignore.case = TRUE), "COPD", "Normal")
  mismatch <- which(to_group(header_labels) != to_group(as.character(group)))
  if (length(mismatch) > 0) {
    warning("Group labels in the expression header disagree with the ",
            "annotation table for ", length(mismatch), " sample(s): ",
            paste(mismatch, collapse = ", "),
            ". The annotation table (", PDATA_FILE, ") is used.",
            call. = FALSE)
  } else {
    message("Expression header and annotation table agree on all samples.")
  }
}

# PCA on the highly variable genes, samples as observations.
dat <- as.data.frame(t(expr_filtered))

# Optional batch correction when a batch column is available.
if ("batch" %in% colnames(pdata) && has_pkg("sva")) {
  batch <- pdata$batch
  expr_corrected <- sva::ComBat(dat = as.matrix(expr_filtered), batch = batch)
  dat <- as.data.frame(t(expr_corrected))
}

# Run the PCA without drawing the default plot. FactoMineR is only used to
# compute the principal components; the plotting is done with base ggplot2 so
# that factoextra (whose dependency sysfonts needs libpng headers) is optional.
if (has_pkg("FactoMineR")) {
  dat.pca <- FactoMineR::PCA(dat, graph = FALSE, scale.unit = TRUE, ncp = 10)
  pca_scores <- as.data.frame(dat.pca$ind$coord[, 1:2])
  colnames(pca_scores) <- c("Dim1", "Dim2")
  pca_var <- round(dat.pca$eig[1:2, 2], 1)
} else {
  # Fallback: plain prcomp() gives the same first two components.
  dat.pca <- prcomp(dat, center = TRUE, scale. = TRUE)
  pca_scores <- as.data.frame(dat.pca$x[, 1:2])
  colnames(pca_scores) <- c("Dim1", "Dim2")
  pca_var <- round(100 * dat.pca$sdev[1:2]^2 / sum(dat.pca$sdev^2), 1)
}
pca_scores$Group <- group

# PCA scatter plot of the individual samples, coloured by group.
pca_plot <- ggplot(pca_scores, aes(x = Dim1, y = Dim2, colour = Group)) +
  geom_point(size = 2.5, alpha = 0.85) +
  stat_ellipse(aes(fill = Group), geom = "polygon",
               level = 0.95, alpha = 0.12, show.legend = FALSE) +
  scale_colour_manual(values = c("#E74C3C", "#3498DB")) +  # high-contrast palette
  scale_fill_manual(values   = c("#E74C3C", "#3498DB")) +
  labs(title = "PCA - COPD vs Normal",
       x = paste0("PC1 (", pca_var[1], "%)"),
       y = paste0("PC2 (", pca_var[2], "%)"),
       colour = "Groups") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank())

print(pca_plot)


# ----------------------------------------------------------------------------
# 3. Differential expression with limma (COPD vs Normal)
# ----------------------------------------------------------------------------

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

# Rename the design columns to neutral names so that the contrast works no
# matter how the disease states are spelled in the sample annotation.
lv <- levels(group)
case_lv <- grep("COPD|obstruct|case|disease", lv, ignore.case = TRUE, value = TRUE)[1]
if (is.na(case_lv)) case_lv <- lv[2]
ctrl_lv <- setdiff(lv, case_lv)[1]
design <- design[, c(ctrl_lv, case_lv), drop = FALSE]
colnames(design) <- c("Control", "Case")

# Fit the linear model.
fit <- lmFit(expr_data, design)

# Contrast matrix: COPD versus Normal.
contrast.matrix <- makeContrasts(
  COPD_vs_Normal = Case - Control,
  levels = design
)

# Compute the contrast and the moderated t-statistics.
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Full differential expression table.
de_results <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH")
de_results <- de_results[order(de_results$P.Value), ]

# Significantly differential genes.
significant_genes <- de_results[de_results$adj.P.Val < PADJ_CUTOFF &
                                  abs(de_results$logFC) > LOGFC_CUTOFF, ]
print(paste("Significant differentially expressed genes:", nrow(significant_genes)))

# Save the full result table. It is kept in memory afterwards; the original
# script re-read the CSV, which added a spurious "X" column.
write.csv(de_results, "de_results_all.csv")

if (has_pkg("ggvenn")) {
  library(ggvenn)
}


# ----------------------------------------------------------------------------
# 4. Overlap between neural gene sets and COPD DEGs (Figure 1b)
# ----------------------------------------------------------------------------

# Step 1: neuronal gene universe from MSigDB C5.
neuronal_msig <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C5")
neuronal_msig <- neuronal_msig[grepl("neuron|synapse", neuronal_msig$gs_name,
                                     ignore.case = TRUE), ]
neuronal_list <- unique(neuronal_msig$gene_symbol)
msig_dopamine_list <- unique(msig_dopamine$gene_symbol)

# Step 2: differential expression was already computed in section 3.
# Step 3: list of COPD DEGs.
copd_deg_list <- rownames(significant_genes)

# Step 4: Venn diagram of the three gene sets.
venn_data <- list(
  "Neuronal Pathways" = neuronal_list,
  "COPD DEGs"         = copd_deg_list,
  "DOPAMINE"          = msig_dopamine_list
)

if (has_pkg("ggvenn")) {
  print(ggvenn(venn_data,
               fill_color = c("lightblue", "lightpink", "green"),
               stroke_size = 0.5))
}

# Step 5: genes shared by the neuronal set and the COPD DEGs.
intersection_genes <- intersect(neuronal_list, copd_deg_list)
print(paste("Neuronal-COPD overlapping genes:", length(intersection_genes)))

# Genes present in all three sets.
intersection_genes2 <- intersect(intersect(neuronal_list, copd_deg_list),
                                 msig_dopamine_list)

if (length(intersection_genes2) > 0) {
  print("Overlapping genes:")
  print(intersection_genes2)

  # Expression direction of the overlapping genes.
  intersection_results <- de_results[intersection_genes2, ]
  print("Differential expression of the overlapping genes:")
  print(intersection_results[, c("logFC", "P.Value", "adj.P.Val")])
} else {
  # Keep an empty table with the same columns so that the export below works.
  intersection_results <- de_results[0, c("logFC", "P.Value", "adj.P.Val"), drop = FALSE]
}

write.csv(intersection_results, "neural_COPD_intersection_genes.csv", row.names = TRUE)

# Genes shared by the neuronal set and the COPD DEGs (two-way overlap).
intersect_genes1 <- intersect(neuronal_list, copd_deg_list)
write.csv(intersect_genes1, "intersect_genes1.csv", row.names = TRUE)


# ----------------------------------------------------------------------------
# 5. Functional enrichment of the overlapping genes
# ----------------------------------------------------------------------------

if (has_pkg("clusterProfiler") && has_pkg("org.Hs.eg.db")) {
  library(clusterProfiler)
  library(org.Hs.eg.db)

  # GO biological process enrichment of the three-way overlapping genes.
  ego <- enrichGO(gene          = intersection_genes2,  # target gene set
                  OrgDb         = org.Hs.eg.db,
                  keyType       = "SYMBOL",
                  ont           = "BP",
                  pvalueCutoff  = 0.05,
                  qvalueCutoff  = 0.05)

  print(dotplot(ego, showCategory = 15))

  # Extract the genes of one enriched term by its row index.
  get_genes_by_index <- function(go_result, index) {
    all_genes <- geneInCategory(go_result)
    return(all_genes[[index]])
  }

  # Genes of the first listed term (the top row of the result table).
  first_pathway_genes <- get_genes_by_index(ego, 2)
  print(first_pathway_genes)
} else {
  message("clusterProfiler / org.Hs.eg.db not installed; skipping GO enrichment.")
}


# ----------------------------------------------------------------------------
# KEGG pathway enrichment with enrichR
# ----------------------------------------------------------------------------

if (has_pkg("enrichR")) {
  library(enrichR)

  # enrichR works directly with gene symbols.
  dbs <- c("KEGG_2021_Human")

  kegg_enriched <- tryCatch(
    enrichR::enrichr(intersect_genes1, dbs),
    error = function(e) {
      message("enrichR request failed: ", conditionMessage(e))
      NULL
    }
  )

  if (!is.null(kegg_enriched) && nrow(kegg_enriched[[1]]) > 0) {
    kegg_results <- kegg_enriched$KEGG_2021_Human
    print("KEGG pathway enrichment results:")
    print(kegg_results[1:10, c("Term", "P.value", "Adjusted.P.value", "Genes")])

    # Bar plot of the ten most significant pathways.
    print(plotEnrich(kegg_results[1:10, ],
                     title = "KEGG Pathway Enrichment",
                     showTerms = 10))

    # Save the enrichment table.
    write.csv(kegg_results, "KEGG_enrichment_results.csv")
  }
} else {
  message("enrichR not installed; skipping KEGG enrichment.")
}


# ----------------------------------------------------------------------------
# 6. Protein-protein interaction network and hub genes
# ----------------------------------------------------------------------------

if (has_pkg("STRINGdb") && has_pkg("igraph")) {
  library(igraph)

  # Create the STRINGdb object (requires an internet connection).
  string_db <- STRINGdb::STRINGdb$new(version = "11.5", species = 9606,
                                      score_threshold = 400)

  # Map the gene symbols to STRING identifiers.
  mapped_genes <- string_db$map(data.frame(gene = intersect_genes1), "gene",
                                removeUnmappedRows = TRUE)

  # Retrieve the interaction sub-network. The download can be slow, so the
  # call is wrapped in tryCatch.
  hits <- mapped_genes$STRING_id
  string_network <- tryCatch(
    string_db$get_subnetwork(hits),
    error = function(e) {
      message("Could not download the STRING sub-network: ",
              conditionMessage(e))
      NULL
    }
  )

  if (!is.null(string_network)) {
    # Compute several centrality measures of the network.
    calculate_centrality <- function(network) {
      # Degree centrality: number of direct connections.
      degree_cent <- degree(network)

      # Betweenness centrality: importance as a bridge between nodes.
      betweenness_cent <- betweenness(network)

      # Closeness centrality: mean distance to all other nodes.
      closeness_cent <- closeness(network)

      # Eigenvector centrality: connection to other important nodes.
      eigen_cent <- eigen_centrality(network)$vector

      centrality_df <- data.frame(
        STRING_id   = V(network)$name,
        Degree      = degree_cent,
        Betweenness = betweenness_cent,
        Closeness   = closeness_cent,
        Eigenvector = eigen_cent
      )

      return(centrality_df)
    }

    centrality_scores <- calculate_centrality(string_network)

    # Attach the gene symbols to the centrality table.
    centrality_scores$gene_symbol <-
      mapped_genes$gene[match(centrality_scores$STRING_id,
                              mapped_genes$STRING_id)]

    # Rank the nodes by a composite centrality score.
    filter_top_nodes <- function(centrality_df, top_n = 20) {
      # Standardise the individual centrality measures.
      centrality_df$Degree_scaled      <- scale(centrality_df$Degree)
      centrality_df$Betweenness_scaled <- scale(centrality_df$Betweenness)
      centrality_df$Eigenvector_scaled <- scale(centrality_df$Eigenvector)

      # Composite centrality score.
      centrality_df$Composite_Score <-
        centrality_df$Degree_scaled +
        centrality_df$Betweenness_scaled +
        centrality_df$Eigenvector_scaled

      # Sort by the composite score.
      top_nodes <- centrality_df[order(-centrality_df$Composite_Score), ][1:top_n, ]

      return(top_nodes)
    }

    top_nodes <- filter_top_nodes(centrality_scores, 20)
    print("Top 20 hub genes:")
    print(top_nodes[, c("gene_symbol", "Degree", "Betweenness", "Composite_Score")])
  }
} else {
  message("STRINGdb / igraph not installed; skipping the PPI network analysis.")
}


# ----------------------------------------------------------------------------
# 7. Pro-inflammatory vs anti-inflammatory neural balance
# ----------------------------------------------------------------------------

# Definition of the pro-inflammatory neural genes.
pro_neural_genes <- c(
  # Pro-inflammatory neuropeptides and receptors
  "TAC1", "TACR1", "TACR2", "CALCA", "CALCB", "NKAIN",
  # Excitatory neurotransmitter receptors
  "GRIN2A", "GRIN2B", "GRIA1", "GRIA2",
  # Neuro-modulators linked to pro-inflammatory cytokines
  "NGF", "NGFR", "NTRK1",
  # Ion channels involved in pain and inflammation
  "TRPV1", "TRPA1", "P2RX3"
)

# Definition of the anti-inflammatory neural genes.
anti_neural_genes <- c(
  # Anti-inflammatory neurotransmitter receptors
  "CHRNA7", "ADRB2", "ADRA2A",
  # Inhibitory neurotransmitter system
  "GAD1", "GAD2", "GABRA1", "GABRB1",
  # Anti-inflammatory neuropeptides
  "VIP", "VPAC1", "VPAC2",
  # Neurotrophic factors (anti-apoptotic)
  "BDNF", "NTF3", "GDNF"
)

# Compare the expression changes of the two gene sets in COPD.
check_neural_balance <- function(de_results, pro_genes, anti_genes) {
  pro_in_de  <- intersect(pro_genes,  rownames(de_results))
  anti_in_de <- intersect(anti_genes, rownames(de_results))

  pro_expr  <- de_results[pro_in_de, ]
  anti_expr <- de_results[anti_in_de, ]

  # Mean expression change of each gene set.
  pro_mean_fc  <- mean(pro_expr$logFC,  na.rm = TRUE)
  anti_mean_fc <- mean(anti_expr$logFC, na.rm = TRUE)

  # Count of significantly up- and down-regulated genes.
  pro_up    <- sum(pro_expr$logFC  > 0 & pro_expr$adj.P.Val  < 0.05, na.rm = TRUE)
  pro_down  <- sum(pro_expr$logFC  < 0 & pro_expr$adj.P.Val  < 0.05, na.rm = TRUE)
  anti_up   <- sum(anti_expr$logFC > 0 & anti_expr$adj.P.Val < 0.05, na.rm = TRUE)
  anti_down <- sum(anti_expr$logFC < 0 & anti_expr$adj.P.Val < 0.05, na.rm = TRUE)

  return(list(
    pro_mean_fc  = pro_mean_fc,
    anti_mean_fc = anti_mean_fc,
    pro_up       = pro_up,
    pro_down     = pro_down,
    anti_up      = anti_up,
    anti_down    = anti_down,
    balance_score = pro_mean_fc - anti_mean_fc
  ))
}

# Run the balance analysis.
neural_balance <- check_neural_balance(de_results, pro_neural_genes, anti_neural_genes)

# Visualisation of the pro- / anti-inflammatory balance.
create_custom_balance_viz <- function(balance_results) {
  library(patchwork)

  pro_fc  <- balance_results$pro_mean_fc
  anti_fc <- balance_results$anti_mean_fc
  balance <- balance_results$balance_score

  # Panel 1: balance indicator.
  p1 <- ggplot(data.frame(x = 0, y = 0), aes(x = x, y = y)) +
    geom_point(size = 0) +
    xlim(-1, 1) + ylim(-1, 1) +
    # Double-headed arrow showing the balance axis
    geom_segment(aes(x = -0.8, xend = 0.8, y = 0, yend = 0),
                 arrow = arrow(length = unit(0.3, "cm"), ends = "both"),
                 linewidth = 2, color = "grey") +
    # Current position on the balance axis
    geom_point(aes(x = balance * 0.8, y = 0), size = 8, color = "red", alpha = 0.7) +
    # Axis labels
    annotate("text", x = -0.9, y = 0.3, label = "Inhibits COPD", size = 5, color = "blue") +
    annotate("text", x = 0.9,  y = 0.3, label = "Promotes COPD", size = 5, color = "red") +
    annotate("text", x = balance * 0.8, y = 0,
             label = paste(round(balance, 3)), color = "white", fontface = "bold") +
    labs(title = "Overall direction of the neural effect on COPD") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  # Panel 2: detailed signal strength.
  detail_data <- data.frame(
    Type  = c("Pro-inflammatory signal", "Anti-inflammatory signal"),
    Value = c(pro_fc, anti_fc),
    Genes = c(paste0("Up ", balance_results$pro_up, " Down ", balance_results$pro_down),
              paste0("Up ", balance_results$anti_up, " Down ", balance_results$anti_down))
  )

  p2 <- ggplot(detail_data, aes(x = Type, y = Value, fill = Type)) +
    geom_col(alpha = 0.8, width = 0.5) +
    geom_text(aes(label = paste(round(Value, 3), "\n", Genes)),
              vjust = -0.3, size = 4) +
    scale_fill_manual(values = c("Pro-inflammatory signal" = "red",
                                 "Anti-inflammatory signal" = "blue")) +
    ylim(-0.1, 0.1) +
    labs(title = "Detailed signal strength", y = "Mean logFC") +
    theme_minimal() +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, face = "bold"))

  # Combine both panels.
  combined <- p1 / p2 +
    plot_annotation(
      title    = "Functional balance of the nervous system in COPD",
      subtitle = paste("Based on",
                       balance_results$pro_up + balance_results$pro_down +
                         balance_results$anti_up + balance_results$anti_down,
                       "neural differentially expressed genes"),
      theme = theme(plot.title    = element_text(hjust = 0.5, face = "bold", size = 16),
                    plot.subtitle = element_text(hjust = 0.5, size = 12))
    )

  return(combined)
}

# Draw the pro- / anti-inflammatory balance figure.
custom_viz <- create_custom_balance_viz(neural_balance)
print(custom_viz)


# ----------------------------------------------------------------------------
# 8. Excitatory-inhibitory (E/I) balance analysis (Figure 1c)
# ----------------------------------------------------------------------------

# 8.1 Excitatory neural pathway genes
excitatory_neuronal_genes <- c(
  # Glutamatergic synapse - the main excitatory neurotransmitter
  "GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIN3A", "GRIN3B",
  "GRIA1", "GRIA2", "GRIA3", "GRIA4",
  "GRIK1", "GRIK2", "GRIK3", "GRIK4", "GRIK5",
  "GRID1", "GRID2",
  "SLC17A6", "SLC17A7", "SLC17A8",          # vesicular glutamate transporters
  "SLC1A1", "SLC1A2", "SLC1A3", "SLC1A6",   # glutamate uptake
  "SLC38A1", "SLC38A2",                     # glutamine transporters

  # Cholinergic system - excitatory
  "CHRNA1", "CHRNA2", "CHRNA3", "CHRNA4", "CHRNA5", "CHRNA6", "CHRNA7", "CHRNA9", "CHRNA10",
  "CHRNB1", "CHRNB2", "CHRNB3", "CHRNB4", "CHRND", "CHRNE", "CHRNG",
  "SLC5A7",                                 # choline transporter
  "ACHE",                                   # acetylcholinesterase

  # Excitatory ion channels
  "SCN1A", "SCN2A", "SCN3A", "SCN4A", "SCN5A", "SCN8A", "SCN9A", "SCN10A", "SCN11A",
  "CACNA1A", "CACNA1B", "CACNA1C", "CACNA1D", "CACNA1E", "CACNA1F", "CACNA1G", "CACNA1H", "CACNA1I",
  "CACNA2D1", "CACNA2D2", "CACNA2D3", "CACNA2D4",
  "CACNB1", "CACNB2", "CACNB3", "CACNB4",
  "TRPV1", "TRPA1", "TRPM8"                 # nociception-related
)

# 8.2 Inhibitory neural pathway genes
inhibitory_neuronal_genes <- c(
  # GABAergic synapse - the main inhibitory neurotransmitter
  "GAD1", "GAD2",                            # glutamate decarboxylase
  "GABRA1", "GABRA2", "GABRA3", "GABRA4", "GABRA5", "GABRA6",
  "GABRB1", "GABRB2", "GABRB3",
  "GABRG1", "GABRG2", "GABRG3",
  "GABRD", "GABRE", "GABRP", "GABRQ",
  "GABRR1", "GABRR2", "GABRR3",
  "SLC6A1", "SLC6A11", "SLC6A12", "SLC6A13", # GABA transporters
  "ABAT",                                    # GABA transaminase

  # Glycinergic system
  "GLRA1", "GLRA2", "GLRA3", "GLRA4",
  "GLRB",
  "GPHN",                                    # gephyrin
  "SLC6A5", "SLC6A9",                        # glycine transporters

  # Inhibitory ion channels
  "KCNJ3", "KCNJ6", "KCNJ9", "KCNJ10", "KCNJ11", "KCNJ12", "KCNJ13", "KCNJ14", "KCNJ15", "KCNJ16",
  "KCNK1", "KCNK2", "KCNK3", "KCNK4", "KCNK5", "KCNK6", "KCNK7", "KCNK9", "KCNK10", "KCNK12", "KCNK13", "KCNK15", "KCNK16", "KCNK17", "KCNK18",
  "KCNA1", "KCNA2", "KCNA3", "KCNA4", "KCNA5", "KCNA6", "KCNA7", "KCNA10",
  "KCNB1", "KCNB2",
  "KCNC1", "KCNC2", "KCNC3", "KCNC4",
  "KCND1", "KCND2", "KCND3",
  "KCNF1", "KCNG1", "KCNG2", "KCNG3", "KCNG4",
  "KCNH1", "KCNH2", "KCNH3", "KCNH4", "KCNH5", "KCNH6", "KCNH7", "KCNH8",
  "KCNQ1", "KCNQ2", "KCNQ3", "KCNQ4", "KCNQ5",
  "KCNV1", "KCNV2",
  "HCN1", "HCN2", "HCN3", "HCN4"
  # Note: the alpha7 nicotinic receptor is inhibitory under some conditions.
)

print(paste("Number of excitatory neural genes:", length(excitatory_neuronal_genes)))
print(paste("Number of inhibitory neural genes:", length(inhibitory_neuronal_genes)))

# 8.3 Excitation-inhibition balance analysis
analyze_excitation_inhibition_balance <- function(de_results, excitatory_genes, inhibitory_genes) {
  # Keep only the genes that are present in the differential expression table.
  available_excitatory <- excitatory_genes[excitatory_genes %in% rownames(de_results)]
  available_inhibitory <- inhibitory_genes[inhibitory_genes %in% rownames(de_results)]

  message(paste("Available excitatory genes:", length(available_excitatory)))
  message(paste("Available inhibitory genes:", length(available_inhibitory)))

  if (length(available_excitatory) == 0 | length(available_inhibitory) == 0) {
    stop("Not enough genes available for the analysis.", call. = FALSE)
  }

  # Extract the expression statistics of the two gene sets.
  excitatory_expr <- de_results[available_excitatory, ]
  inhibitory_expr <- de_results[available_inhibitory, ]

  # Summary statistics.
  excitatory_mean_fc <- mean(excitatory_expr$logFC, na.rm = TRUE)
  inhibitory_mean_fc <- mean(inhibitory_expr$logFC, na.rm = TRUE)

  excitatory_up   <- sum(excitatory_expr$logFC > 0 & excitatory_expr$adj.P.Val < 0.05, na.rm = TRUE)
  excitatory_down <- sum(excitatory_expr$logFC < 0 & excitatory_expr$adj.P.Val < 0.05, na.rm = TRUE)
  inhibitory_up   <- sum(inhibitory_expr$logFC > 0 & inhibitory_expr$adj.P.Val < 0.05, na.rm = TRUE)
  inhibitory_down <- sum(inhibitory_expr$logFC < 0 & inhibitory_expr$adj.P.Val < 0.05, na.rm = TRUE)

  # E/I balance score: excitatory minus inhibitory mean log fold-change.
  ei_balance_score <- excitatory_mean_fc - inhibitory_mean_fc

  # E/I ratio: proportion of up-regulated genes in each set.
  ei_ratio <- (excitatory_up / length(available_excitatory)) /
    (inhibitory_up / length(available_inhibitory))

  return(list(
    excitatory_mean_fc  = excitatory_mean_fc,
    inhibitory_mean_fc  = inhibitory_mean_fc,
    ei_balance_score    = ei_balance_score,
    ei_ratio            = ei_ratio,
    excitatory_up       = excitatory_up,
    excitatory_down     = excitatory_down,
    inhibitory_up       = inhibitory_up,
    inhibitory_down     = inhibitory_down,
    excitatory_genes_used = length(available_excitatory),
    inhibitory_genes_used = length(available_inhibitory),
    all_excitatory_genes  = available_excitatory,
    all_inhibitory_genes  = available_inhibitory,
    interpretation = ifelse(ei_balance_score > 0,
                            "Excitatory bias (may promote COPD progression)",
                            "Inhibitory bias (may inhibit COPD progression)")
  ))
}

# Run the E/I balance analysis.
ei_balance <- analyze_excitation_inhibition_balance(de_results,
                                                    excitatory_neuronal_genes,
                                                    inhibitory_neuronal_genes)

print("Excitation-inhibition balance results:")
print(ei_balance[c("excitatory_mean_fc", "inhibitory_mean_fc",
                   "ei_balance_score", "interpretation")])


# ----------------------------------------------------------------------------
# 9. Pathway-specific activity and summary figures
# ----------------------------------------------------------------------------

# Activity of individual neural pathways in COPD.
analyze_specific_neural_pathways <- function(de_results) {
  # Definition of the neural pathways of interest.
  neural_pathways <- list(
    "Glutamatergic excitatory pathway" = c(
      "GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIN3A", "GRIN3B",
      "GRIA1", "GRIA2", "GRIA3", "GRIA4",
      "GRIK1", "GRIK2", "GRIK3", "GRIK4", "GRIK5",
      "GRID1", "GRID2",
      "SLC17A6", "SLC17A7", "SLC17A8",          # vesicular glutamate transporters
      "SLC1A1", "SLC1A2", "SLC1A3", "SLC1A6",   # glutamate uptake
      "SLC38A1", "SLC38A2"),                    # glutamine transporters

    "Cholinergic system - excitatory" = c(
      "CHRNA1", "CHRNA2", "CHRNA3", "CHRNA4", "CHRNA5", "CHRNA6", "CHRNA7", "CHRNA9", "CHRNA10",
      "CHRNB1", "CHRNB2", "CHRNB3", "CHRNB4", "CHRND", "CHRNE", "CHRNG",
      "SLC5A7",                                 # choline transporter
      "ACHE"),                                  # acetylcholinesterase

    "Serotonergic system (partly excitatory)" = c(
      "HTR1A", "HTR1B", "HTR1D", "HTR1E", "HTR1F",
      "HTR2A", "HTR2B", "HTR2C", "HTR3A", "HTR3B", "HTR3C", "HTR3D", "HTR3E",
      "HTR4", "HTR5A", "HTR6", "HTR7",
      "TPH1", "TPH2",                           # tryptophan hydroxylase
      "SLC6A4"),                                # serotonin transporter

    "Noradrenergic system" = c(
      "ADRA1A", "ADRA1B", "ADRA1D", "ADRA2A", "ADRA2B", "ADRA2C",
      "ADRB1", "ADRB2", "ADRB3",
      "TH", "DBH",                              # synthesis enzymes
      "SLC6A2"),                                # noradrenaline transporter

    "Dopaminergic system" = c(
      "DRD1", "DRD2", "DRD3", "DRD4", "DRD5",
      "SLC6A3",                                 # dopamine transporter
      "COMT"),                                  # catechol-O-methyltransferase

    "Neuropeptides (excitatory)" = c(
      "TAC1", "TAC3", "TAC4",                   # tachykinins
      "TACR1", "TACR2", "TACR3",                # tachykinin receptors
      "CALCA", "CALCB",                         # calcitonin gene-related peptide
      "NPVF", "NPY"),                           # neuropeptide Y (excitatory in some contexts)

    "Neurotrophic factors (neuronal survival and excitation)" = c(
      "NGF", "BDNF", "NTF3", "NTF4", "NTF5",
      "NGFR", "NTRK1", "NTRK2", "NTRK3"),

    "Excitatory ion channels" = c(
      "SCN1A", "SCN2A", "SCN3A", "SCN4A", "SCN5A", "SCN8A", "SCN9A", "SCN10A", "SCN11A",
      "CACNA1A", "CACNA1B", "CACNA1C", "CACNA1D", "CACNA1E", "CACNA1F", "CACNA1G", "CACNA1H", "CACNA1I",
      "CACNA2D1", "CACNA2D2", "CACNA2D3", "CACNA2D4",
      "CACNB1", "CACNB2", "CACNB3", "CACNB4",
      "TRPV1", "TRPA1", "TRPM8"),

    "GABAergic inhibitory pathway" = c(
      "GAD1", "GAD2",                           # glutamate decarboxylase
      "GABRA1", "GABRA2", "GABRA3", "GABRA4", "GABRA5", "GABRA6",
      "GABRB1", "GABRB2", "GABRB3",
      "GABRG1", "GABRG2", "GABRG3",
      "GABRD", "GABRE", "GABRP", "GABRQ",
      "GABRR1", "GABRR2", "GABRR3",
      "SLC6A1", "SLC6A11", "SLC6A12", "SLC6A13", # GABA transporters
      "ABAT"),                                  # GABA transaminase

    "Glycinergic system" = c(
      "GLRA1", "GLRA2", "GLRA3", "GLRA4",
      "GLRB",
      "GPHN",                                   # gephyrin
      "SLC6A5", "SLC6A9"),                      # glycine transporters

    "Adenosinergic system (inhibitory)" = c(
      "ADORA1", "ADORA2A", "ADORA2B", "ADORA3",
      "ENTPD1", "ENTPD2", "ENTPD3", "ENTPD4", "ENTPD5", "ENTPD6", "ENTPD7", "ENTPD8",
      "NT5E"),                                  # 5'-nucleotidase

    "Endocannabinoid system (inhibitory modulation)" = c(
      "CNR1", "CNR2",                           # cannabinoid receptors
      "DAGLA", "DAGLB",                         # DAG lipase
      "MGLL", "ABHD6", "ABHD12"),               # metabolic enzymes

    "Inhibitory neuropeptides" = c(
      "SST", "SSTR1", "SSTR2", "SSTR3", "SSTR4", "SSTR5",     # somatostatin
      "NPY", "NPY1R", "NPY2R", "NPY4R", "NPY5R", "NPY6R",     # neuropeptide Y (inhibitory in some contexts)
      "GAL", "GALR1", "GALR2", "GALR3"),                      # galanin

    "Inhibitory neurotrophic factors" = c(
      "GDNF", "GFRA1", "GFRA2", "GFRA3", "GFRA4",
      "ARTN", "PSPN", "NRTN"),

    "Inhibitory ion channels" = c(
      "KCNJ3", "KCNJ6", "KCNJ9", "KCNJ10", "KCNJ11", "KCNJ12", "KCNJ13", "KCNJ14", "KCNJ15", "KCNJ16",
      "KCNK1", "KCNK2", "KCNK3", "KCNK4", "KCNK5", "KCNK6", "KCNK7", "KCNK9", "KCNK10", "KCNK12", "KCNK13", "KCNK15", "KCNK16", "KCNK17", "KCNK18",
      "KCNA1", "KCNA2", "KCNA3", "KCNA4", "KCNA5", "KCNA6", "KCNA7", "KCNA10",
      "KCNB1", "KCNB2",
      "KCNC1", "KCNC2", "KCNC3", "KCNC4",
      "KCND1", "KCND2", "KCND3",
      "KCNF1", "KCNG1", "KCNG2", "KCNG3", "KCNG4",
      "KCNH1", "KCNH2", "KCNH3", "KCNH4", "KCNH5", "KCNH6", "KCNH7", "KCNH8",
      "KCNQ1", "KCNQ2", "KCNQ3", "KCNQ4", "KCNQ5",
      "KCNV1", "KCNV2",
      "HCN1", "HCN2", "HCN3", "HCN4")
  )

  pathway_results <- list()

  for (pathway_name in names(neural_pathways)) {
    genes <- neural_pathways[[pathway_name]]
    available_genes <- genes[genes %in% rownames(de_results)]

    if (length(available_genes) > 0) {
      pathway_expr <- de_results[available_genes, ]
      mean_fc    <- mean(pathway_expr$logFC, na.rm = TRUE)
      up_count   <- sum(pathway_expr$logFC > 0 & pathway_expr$adj.P.Val < 0.05, na.rm = TRUE)
      down_count <- sum(pathway_expr$logFC < 0 & pathway_expr$adj.P.Val < 0.05, na.rm = TRUE)

      pathway_results[[pathway_name]] <- list(
        mean_fc     = mean_fc,
        up_count    = up_count,
        down_count  = down_count,
        total_genes = length(available_genes),
        direction   = ifelse(mean_fc > 0, "Activated", "Inhibited")
      )
    }
  }

  return(pathway_results)
}

# Run the pathway-specific analysis.
pathway_analysis <- analyze_specific_neural_pathways(de_results)

# Bar chart of the mean log fold-change of each pathway.
create_pathway_heatmap <- function(pathway_results) {
  # Prepare the plotting table.
  pathway_data <- data.frame(
    Pathway    = names(pathway_results),
    Mean_FC    = sapply(pathway_results, function(x) x$mean_fc),
    Activation = sapply(pathway_results, function(x) x$direction),
    Genes_Used = sapply(pathway_results, function(x) x$total_genes)
  )

  # Horizontal bar chart, ordered by the mean log fold-change.
  p <- ggplot(pathway_data, aes(x = reorder(Pathway, Mean_FC), y = Mean_FC, fill = Activation)) +
    geom_col(alpha = 0.8) +
    geom_text(aes(label = paste0(round(Mean_FC, 3), "\n(", Genes_Used, " genes)")),
              hjust = ifelse(pathway_data$Mean_FC >= 0, -0.1, 1.1),
              size = 3, fontface = "bold") +
    scale_fill_manual(values = c("Activated" = "red", "Inhibited" = "blue")) +
    coord_flip() +
    labs(title    = "Activity change of specific neural pathways in COPD",
         x        = "Neural pathway",
         y        = "Mean logFC",
         subtitle = "Positive values indicate pathway activation, negative values indicate inhibition") +
    theme_minimal() +
    theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))

  return(p)
}

# Draw the pathway activity chart.
pathway_heatmap <- create_pathway_heatmap(pathway_analysis)
print(pathway_heatmap)


# ----------------------------------------------------------------------------
# 9.1 E/I balance visualisation - version 1 (simple layout)
# ----------------------------------------------------------------------------
# The original script defined this function twice; the second definition
# silently replaced the first one. Both versions are kept here under distinct
# names, and version 2 is the one used for the final figure.
create_ei_balance_visualization_v1 <- function(ei_balance) {
  # Panel 1: E/I balance indicator.
  p1 <- ggplot(data.frame(x = 0, y = 0), aes(x = x, y = y)) +
    geom_point(size = 0) +
    xlim(-1.5, 1.5) + ylim(-1, 1) +
    # Double-headed arrow showing the E/I axis
    geom_segment(aes(x = -1.2, xend = 1.2, y = 0, yend = 0),
                 arrow = arrow(length = unit(0.3, "cm"), ends = "both"),
                 linewidth = 3, color = "grey", alpha = 0.7) +
    # Current E/I balance position
    geom_point(aes(x = ei_balance$ei_balance_score * 1.2, y = 0),
               size = 12,
               color = ifelse(ei_balance$ei_balance_score > 0, "red", "blue"),
               alpha = 0.7) +
    # Axis labels
    annotate("text", x = -1.3, y = 0.3, label = "Inhibitory bias",
             size = 5, color = "blue", fontface = "bold") +
    annotate("text", x = 1.3, y = 0.3, label = "Excitatory bias",
             size = 5, color = "red", fontface = "bold") +
    annotate("text", x = ei_balance$ei_balance_score * 1.2, y = 0,
             label = paste("E/I balance\n", round(ei_balance$ei_balance_score, 3)),
             color = "white", fontface = "bold", size = 3) +
    labs(title = "Effect of the neural excitation-inhibition balance on COPD") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

  # Panel 2: detailed mean log fold-change.
  detail_data <- data.frame(
    Type        = c("Excitatory neurons", "Inhibitory neurons"),
    Mean_FC     = c(ei_balance$excitatory_mean_fc, ei_balance$inhibitory_mean_fc),
    Genes_Up    = c(ei_balance$excitatory_up, ei_balance$inhibitory_up),
    Genes_Down  = c(ei_balance$excitatory_down, ei_balance$inhibitory_down),
    Total_Genes = c(ei_balance$excitatory_genes_used, ei_balance$inhibitory_genes_used)
  )

  p2 <- ggplot(detail_data, aes(x = Type, y = Mean_FC, fill = Type)) +
    geom_col(alpha = 0.5, width = 0.6) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 1) +
    geom_text(aes(label = paste0(round(Mean_FC, 3),
                                 "\nUp ", Genes_Up, " Down ", Genes_Down,
                                 "\n(", Total_Genes, " genes)")),
              vjust = ifelse(detail_data$Mean_FC >= 0, -0.3, 1.3),
              size = 3, fontface = "bold") +
    scale_fill_manual(values = c("Excitatory neurons" = "red",
                                 "Inhibitory neurons" = "blue")) +
    ylim(min(detail_data$Mean_FC, 0), max(detail_data$Mean_FC, 0.3)) +
    labs(title = "Expression change of excitatory and inhibitory neural pathways",
         y = "Mean logFC", x = "") +
    theme_minimal() +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, vjust = 0.5, face = "bold"))

  # Panel 3: counts of up- and down-regulated genes.
  change_data <- data.frame(
    Direction = rep(c("Up-regulated", "Down-regulated"), 2),
    Count     = c(ei_balance$excitatory_up, ei_balance$excitatory_down,
                  ei_balance$inhibitory_up, ei_balance$inhibitory_down),
    Type      = rep(c("Excitatory", "Inhibitory"), each = 2)
  )

  p3 <- ggplot(change_data, aes(x = Type, y = Count, fill = Direction)) +
    geom_col(position = "dodge", alpha = 0.8) +
    geom_text(aes(label = Count), position = position_dodge(0.9),
              vjust = -0.5, size = 4, fontface = "bold") +
    scale_fill_manual(values = c("Up-regulated" = "darkred",
                                 "Down-regulated" = "darkblue")) +
    labs(title = "Gene expression change statistics", y = "Number of genes") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  # Combine the three panels.
  combined <- p1 / (p2 | p3) +
    plot_annotation(
      title    = "Neural excitation-inhibition balance analysis in COPD",
      subtitle = paste("E/I balance score:", round(ei_balance$ei_balance_score, 4),
                       "|", ei_balance$interpretation),
      caption  = paste("Based on",
                       ei_balance$excitatory_genes_used + ei_balance$inhibitory_genes_used,
                       "neural pathway genes"),
      theme = theme(plot.title    = element_text(hjust = 0.5, face = "bold", size = 16),
                    plot.subtitle = element_text(hjust = 0.5, size = 12, face = "bold"))
    )

  return(combined)
}

# Draw version 1 (kept for comparison, not used for the final figure).
ei_viz_v1 <- create_ei_balance_visualization_v1(ei_balance)
print(ei_viz_v1)


# ----------------------------------------------------------------------------
# 9.2 E/I balance visualisation - version 2 (polished layout, final figure)
# ----------------------------------------------------------------------------
create_ei_balance_visualization <- function(ei_balance) {
  # ggrepel is loaded when available; the panel layout below does not depend on it.
  if (has_pkg("ggrepel")) library(ggrepel)

  # Global theme and colour scheme.
  theme_set(theme_minimal(base_size = 12))

  color_excitatory <- "#E74C3C"  # soft red
  color_inhibitory <- "#3498DB"  # soft blue
  color_up         <- "#E67E22"  # orange
  color_down       <- "#2980B9"  # dark blue
  color_neutral    <- "#95A5A6"  # grey

  # The interpretation string is already in English, so it can be used as is.
  interpretation_en <- ei_balance$interpretation

  # Panel 1: modern E/I balance indicator.
  p1 <- ggplot(data.frame(x = 0, y = 0), aes(x = x, y = y)) +
    # Empty background layer that defines the coordinate system
    geom_point(size = 0) +
    # Balance axis
    geom_segment(aes(x = -1.2, xend = 1.2, y = 0, yend = 0),
                 linewidth = 2, color = color_neutral, alpha = 0.5) +
    # Tick marks
    geom_segment(aes(x = -1.2, xend = -1.2, y = -0.1,  yend = 0.1),
                 linewidth = 1, color = color_neutral) +
    geom_segment(aes(x = -0.6, xend = -0.6, y = -0.05, yend = 0.05),
                 linewidth = 0.5, color = color_neutral) +
    geom_segment(aes(x = 0,    xend = 0,    y = -0.08, yend = 0.08),
                 linewidth = 1, color = color_neutral, linetype = "dashed") +
    geom_segment(aes(x = 0.6,  xend = 0.6,  y = -0.05, yend = 0.05),
                 linewidth = 0.5, color = color_neutral) +
    geom_segment(aes(x = 1.2,  xend = 1.2,  y = -0.1,  yend = 0.1),
                 linewidth = 1, color = color_neutral) +
    # Double-headed arrow along the axis
    geom_segment(aes(x = -1.2, xend = 1.2, y = 0, yend = 0),
                 arrow = arrow(length = unit(0.3, "cm"), ends = "both"),
                 linewidth = 1.5, color = color_neutral, alpha = 0.8) +
    # Current balance position (halo plus marker)
    geom_point(aes(x = ei_balance$ei_balance_score * 1.2, y = 0),
               size = 16,
               color = ifelse(ei_balance$ei_balance_score > 0, color_excitatory, color_inhibitory),
               alpha = 0.8) +
    geom_point(aes(x = ei_balance$ei_balance_score * 1.2, y = 0),
               size = 14,
               color = "white",
               alpha = 0.9) +
    # Axis labels
    annotate("text", x = -1.35, y = 0.25, label = "Inhibitory Bias",
             size = 5, color = color_inhibitory, fontface = "bold",
             angle = 0, hjust = 0.5) +
    annotate("text", x = 1.35, y = 0.25, label = "Excitatory Bias",
             size = 5, color = color_excitatory, fontface = "bold",
             angle = 0, hjust = 0.5) +
    # The score label sits above the axis, otherwise the white marker hides it.
    annotate("text", x = ei_balance$ei_balance_score * 1.2, y = 0.14,
             label = paste("Balance Score:", round(ei_balance$ei_balance_score, 3)),
             color = ifelse(ei_balance$ei_balance_score > 0, color_excitatory, color_inhibitory),
             fontface = "bold", size = 4) +
    labs(title = "Neural Excitation-Inhibition Balance Indicator") +
    theme_void() +
    theme(
      plot.title  = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 15)),
      plot.margin = margin(20, 20, 20, 20)
    ) +
    coord_cartesian(xlim = c(-1.5, 1.5), ylim = c(-0.5, 0.5))

  # Panel 2: mean log fold-change of the two gene sets.
  detail_data <- data.frame(
    Type        = c("Excitatory Neural", "Inhibitory Neural"),
    Mean_FC     = c(ei_balance$excitatory_mean_fc, ei_balance$inhibitory_mean_fc),
    Genes_Up    = c(ei_balance$excitatory_up, ei_balance$inhibitory_up),
    Genes_Down  = c(ei_balance$excitatory_down, ei_balance$inhibitory_down),
    Total_Genes = c(ei_balance$excitatory_genes_used, ei_balance$inhibitory_genes_used)
  )

  # y position of the gene-count labels and the matching axis limits. The
  # labels are placed below the lowest bar so that they never overlap the bars,
  # and the axis limits must cover them, otherwise ggplot2 silently drops them.
  label_y  <- min(c(detail_data$Mean_FC, 0)) - 0.04
  y_limits <- c(label_y - 0.04, max(c(detail_data$Mean_FC, 0.1)) + 0.05)

  p2 <- ggplot(detail_data, aes(x = Type, y = Mean_FC, fill = Type)) +
    geom_col(width = 0.6, alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.8) +
    # Value labels
    geom_text(aes(label = sprintf("%.3f", Mean_FC)),
              vjust = ifelse(detail_data$Mean_FC >= 0, -1.2, 1.2),
              size = 4.5, fontface = "bold", color = "black") +
    # Gene count labels, placed below the bars
    geom_text(aes(y = label_y,
                  label = paste0("Up ", Genes_Up, " Down ", Genes_Down,
                                 "\n(", Total_Genes, " genes)")),
              size = 3.2, color = "gray30", lineheight = 0.9, vjust = 1) +
    scale_fill_manual(values = c("Excitatory Neural" = color_excitatory,
                                 "Inhibitory Neural" = color_inhibitory)) +
    scale_y_continuous(limits = y_limits) +
    labs(title = "Pathway Expression Changes",
         y = "Mean log2 Fold Change", x = "") +
    theme_minimal() +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x      = element_text(face = "bold", size = 11),
      axis.title.y     = element_text(face = "bold", size = 11),
      legend.position  = "none",
      panel.grid.major.x = element_blank(),
      plot.margin      = margin(10, 10, 10, 10)
    )

  # Panel 3: counts of up- and down-regulated genes.
  change_data <- data.frame(
    Direction = rep(c("Upregulated", "Downregulated"), 2),
    Count     = c(ei_balance$excitatory_up, ei_balance$excitatory_down,
                  ei_balance$inhibitory_up, ei_balance$inhibitory_down),
    Type      = rep(c("Excitatory", "Inhibitory"), each = 2)
  )

  p3 <- ggplot(change_data, aes(x = Type, y = Count, fill = Direction)) +
    geom_col(position = "dodge", width = 0.7, alpha = 0.85) +
    geom_text(aes(label = Count),
              position = position_dodge(0.7),
              vjust = -0.5, size = 4.2, fontface = "bold") +
    scale_fill_manual(values = c("Upregulated" = color_up, "Downregulated" = color_down)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(title = "Gene Expression Change Statistics",
         y = "Gene Count",
         x = "",
         fill = "Expression Direction") +
    theme_minimal() +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x      = element_text(face = "bold", size = 11),
      axis.title.y     = element_text(face = "bold", size = 11),
      legend.position  = "top",
      legend.title     = element_text(face = "bold"),
      panel.grid.major.x = element_blank(),
      plot.margin      = margin(10, 10, 10, 10)
    )

  # Combine the three panels.
  combined <- p1 / (p2 | p3) +
    plot_annotation(
      title    = "Neural Excitation-Inhibition Balance Analysis in COPD",
      subtitle = paste("E/I Balance Score:", round(ei_balance$ei_balance_score, 4),
                       " | Conclusion:", interpretation_en),
      caption  = paste("Analysis based on",
                       ei_balance$excitatory_genes_used + ei_balance$inhibitory_genes_used,
                       "neural pathway genes | ",
                       "Excitatory genes: Up", ei_balance$excitatory_up,
                       " Down", ei_balance$excitatory_down,
                       " | Inhibitory genes: Up", ei_balance$inhibitory_up,
                       " Down", ei_balance$inhibitory_down),
      theme = theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 20,
                                     margin = margin(b = 10)),
        plot.subtitle = element_text(hjust = 0.5, size = 14, face = "bold",
                                     margin = margin(b = 15)),
        plot.caption  = element_text(hjust = 0.5, size = 10, color = "gray40",
                                     margin = margin(t = 15)),
        plot.background  = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA)
      )
    ) &
    theme(plot.background = element_rect(fill = "white", color = NA))

  return(combined)
}

# Draw the final English E/I balance figure.
ei_viz <- create_ei_balance_visualization(ei_balance)
print(ei_viz)

# Save the figure as a high-resolution PNG.
ggsave("COPD_EI_Balance_Analysis_English.png", ei_viz,
       width = 14, height = 12, dpi = 300, bg = "white")
