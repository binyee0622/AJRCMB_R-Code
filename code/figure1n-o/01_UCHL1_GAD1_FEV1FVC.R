#!/usr/bin/env Rscript
# =============================================================================
# Figure 1n-o | UCHL1 and GAD1 expression versus FEV1/FVC
#
# Dataset : GSE76925, human lung tissue, Illumina HumanHT-12 V4 (GPL10558)
# Content : probe -> gene collapse, correlation of each gene with FEV1/FVC
#           (Pearson + Spearman, overall and by COPD status), covariate
#           adjusted linear models, and the two-panel publication figure.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(ggplot2)
  library(patchwork)
})

## ------------------------------------------------------------------ setup --
## Resolve the project directory from the script location so the pipeline runs
## from any checkout; MAP2R_DIR overrides it.
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 1L) return(dirname(normalizePath(sub("^--file=", "", hit))))
  getwd()
}
proj_dir <- Sys.getenv("MAP2R_DIR", unset = "")
if (!nzchar(proj_dir)) proj_dir <- get_script_dir()
setwd(proj_dir)
data_dir <- file.path(proj_dir, "data")
out_dir  <- file.path(proj_dir, "output")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

matrix_file <- file.path(data_dir, "GSE76925_series_matrix.txt.gz")
annot_file  <- file.path(data_dir, "GPL10558.annot.gz")
genes       <- c("UCHL1", "GAD1")

say <- function(...) cat(sprintf(...), "\n", sep = "")

## ------------------------------------------------------- 1. clinical data --
say("[1/6] Parsing sample annotation ...")
sm  <- readLines(gzfile(matrix_file))
tb  <- grep("^!series_matrix_table_begin", sm)
hdr <- sm[seq_len(tb - 1)]

sample_field <- function(key) {
  ln <- grep(paste0("^!Sample_", key, "\\t"), hdr, value = TRUE)
  if (!length(ln)) return(NULL)
  gsub('^"|"$', "", strsplit(ln[1], "\t")[[1]][-1])
}

ch_lines <- grep("^!Sample_characteristics_ch1\\t", hdr, value = TRUE)
ch       <- lapply(ch_lines, function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))
ch_name  <- vapply(ch, function(v) sub(":.*$", "", v[1]), character(1))
ch_value <- lapply(ch, function(v) trimws(sub("^[^:]+:", "", v)))

pdata <- as.data.frame(ch_value, stringsAsFactors = FALSE, check.names = FALSE)
names(pdata) <- ch_name
pdata$geo_accession <- sample_field("geo_accession")
pdata$title         <- sample_field("title")

num_vars <- c("age", "bmi", "packyears", "fev1.pp", "fev1fvc", "laa950", "perc15", "pi10")
for (v in intersect(num_vars, names(pdata))) {
  pdata[[v]] <- suppressWarnings(as.numeric(pdata[[v]]))
}

say("      samples = %d, FEV1/FVC available = %d", nrow(pdata), sum(!is.na(pdata$fev1fvc)))
say("      COPD status: %s", paste(names(table(pdata$copd)), table(pdata$copd), sep = "=", collapse = ", "))

## ------------------------------------------------------ 2. probe intensity --
say("[2/6] Reading probe expression matrix ...")
expr_dt <- fread(cmd = paste("zcat", shQuote(matrix_file)),
                 skip = tb, header = TRUE, sep = "\t",
                 fill = TRUE, data.table = FALSE)
expr_dt <- expr_dt[!grepl("^!", expr_dt[[1]]), , drop = FALSE]

probe_id <- expr_dt[[1]]
expr     <- as.matrix(expr_dt[, -1, drop = FALSE])
rownames(expr) <- probe_id
storage.mode(expr) <- "double"

say("      probes = %d, samples = %d, value range = %.2f to %.2f",
    nrow(expr), ncol(expr), min(expr, na.rm = TRUE), max(expr, na.rm = TRUE))

## ------------------------------------------------------ 3. probe -> gene ---
say("[3/6] Mapping probes to gene symbols (GPL10558) ...")
annot_lines <- readLines(gzfile(annot_file))
i0 <- grep("^!platform_table_begin", annot_lines)
i1 <- grep("^!platform_table_end",   annot_lines)
annot <- fread(text = annot_lines[(i0 + 1):(i1 - 1)],
               sep = "\t", header = TRUE, quote = "", data.table = FALSE)

sym <- setNames(annot[["Gene symbol"]], annot[["ID"]])
sym <- sym[!is.na(sym) & sym != ""]

keep <- rownames(expr) %in% names(sym)
expr <- expr[keep, , drop = FALSE]
say("      mapped probes = %d / %d", nrow(expr), length(probe_id))

expr_gene <- limma::avereps(expr, ID = unname(sym[rownames(expr)]))
say("      genes after collapsing duplicate probes = %d", nrow(expr_gene))

missing <- setdiff(genes, rownames(expr_gene))
if (length(missing)) stop("gene(s) not measured on this platform: ", paste(missing, collapse = ", "))
for (g in genes) {
  say("      %s: probes = %d", g, sum(sym[rownames(expr)] == g, na.rm = TRUE))
}

## ------------------------------------------------------- 4. analysis frame -
say("[4/6] Building analysis dataset ...")
dat <- data.frame(sample_id = colnames(expr_gene), stringsAsFactors = FALSE)
idx <- match(dat$sample_id, pdata$geo_accession)

dat$COPD_status <- factor(pdata$copd[idx], levels = c("cont", "case"),
                          labels = c("Control", "COPD"))
dat$FEV1_FVC    <- pdata$fev1fvc[idx]
dat$age         <- pdata$age[idx]
dat$sex         <- factor(pdata$Sex[idx])
dat$bmi         <- pdata$bmi[idx]
dat$pack_years  <- pdata$packyears[idx]
for (g in genes) dat[[g]] <- as.numeric(expr_gene[g, ])

say("      complete cases (expression + FEV1/FVC) = %d",
    sum(stats::complete.cases(dat[, c(genes, "FEV1_FVC")])))
say("      by group: %s", paste(names(table(dat$COPD_status)), table(dat$COPD_status), sep = "=", collapse = ", "))

write.csv(dat, file.path(out_dir, "Figure1n-o_analysis_dataset.csv"), row.names = FALSE)

## ---------------------------------------------------------- 5. statistics --
say("[5/6] Computing correlations ...")

fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)))
}

cor_block <- function(df, x, y, gene, group) {
  d <- df[stats::complete.cases(df[[x]], df[[y]]), ]
  n <- nrow(d)
  if (n < 3) return(NULL)
  pe <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "pearson"))
  sp <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman", exact = FALSE))
  data.frame(
    gene          = gene,
    group         = group,
    n             = n,
    pearson_r     = unname(pe$estimate),
    pearson_CI_low  = pe$conf.int[1],
    pearson_CI_high = pe$conf.int[2],
    pearson_P     = pe$p.value,
    spearman_rho  = unname(sp$estimate),
    spearman_P    = sp$p.value,
    stringsAsFactors = FALSE
  )
}

res <- do.call(rbind, lapply(genes, function(g) {
  do.call(rbind, list(
    cor_block(dat, g, "FEV1_FVC", g, "All"),
    cor_block(dat[dat$COPD_status == "Control", ], g, "FEV1_FVC", g, "Control"),
    cor_block(dat[dat$COPD_status == "COPD",    ], g, "FEV1_FVC", g, "COPD")
  ))
}))
res <- res[, c("gene", "group", "n", "pearson_r", "pearson_CI_low", "pearson_CI_high",
               "pearson_P", "spearman_rho", "spearman_P")]
rownames(res) <- NULL
write.csv(res, file.path(out_dir, "Figure1n-o_correlation_results.csv"), row.names = FALSE)

# covariate-adjusted linear models (partial correlation as a robustness check)
adj <- do.call(rbind, lapply(genes, function(g) {
  d <- dat[stats::complete.cases(dat[, c("FEV1_FVC", g, "age", "sex", "bmi", "pack_years")]), ]
  f <- stats::as.formula(sprintf("FEV1_FVC ~ `%s` + age + sex + bmi + pack_years", g))
  fit <- stats::lm(f, data = d)
  cf  <- summary(fit)$coefficients
  tval <- cf[2, "t value"]
  dfree <- fit$df.residual
  data.frame(
    gene          = g,
    n             = nrow(d),
    beta          = cf[2, "Estimate"],
    se            = cf[2, "Std. Error"],
    t_value       = tval,
    partial_r     = tval / sqrt(tval^2 + dfree),
    P             = cf[2, "Pr(>|t|)"],
    covariates    = "age + sex + bmi + pack-years",
    stringsAsFactors = FALSE
  )
}))
write.csv(adj, file.path(out_dir, "Figure1n-o_adjusted_models.csv"), row.names = FALSE)

say("")
say("  ---- Pearson / Spearman correlation with FEV1/FVC ----")
say("  %-6s %-8s %4s %8s %18s %9s %9s %9s",
    "gene", "group", "n", "r", "95% CI", "P", "rho", "P")
for (i in seq_len(nrow(res))) {
  with(res[i, ], say("  %-6s %-8s %4d %8.3f %18s %9s %9.3f %9s",
                     gene, group, n, pearson_r,
                     sprintf("(%.3f, %.3f)", pearson_CI_low, pearson_CI_high),
                     fmt_p(pearson_P), spearman_rho, fmt_p(spearman_P)))
}
say("")
say("  ---- Adjusted for age, sex, BMI and pack-years ----")
for (i in seq_len(nrow(adj))) {
  with(adj[i, ], say("  %-6s n = %3d  beta = %7.3f (SE %5.3f)  partial r = %6.3f  P = %s",
                     gene, n, beta, se, partial_r, fmt_p(P)))
}
say("")

## --------------------------------------------------------------- 6. plots --
say("[6/6] Drawing figure ...")

pal <- c(Control = "#1f77b4", COPD = "#ff7f0e")

theme_pub <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
    panel.border     = element_rect(colour = "black", linewidth = 0.6),
    axis.text        = element_text(colour = "black"),
    legend.position  = "bottom",
    legend.title     = element_blank(),
    legend.key       = element_blank(),
    plot.tag         = element_text(face = "bold", size = 16),
    plot.margin      = margin(t = 16, r = 8, b = 6, l = 8)
  )

panel_plot <- function(df, gene, tag) {
  d <- df[stats::complete.cases(df[[gene]], df$FEV1_FVC), ]
  pe <- suppressWarnings(cor.test(d[[gene]], d$FEV1_FVC, method = "pearson"))
  lab <- sprintf("italic(r) == %.2f*','~italic(P) == '%s'*','~~italic(n) == %d",
                 unname(pe$estimate), fmt_p(pe$p.value), nrow(d))

  ggplot(d, aes(x = .data[[gene]], y = FEV1_FVC)) +
    geom_point(aes(colour = COPD_status), size = 2.2, alpha = 0.85) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black",
                fill = "grey80", linewidth = 0.8) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = -0.45,
             size = 3.6, parse = TRUE, label = lab) +
    scale_colour_manual(values = pal, drop = FALSE) +
    coord_cartesian(clip = "off") +
    labs(x = sprintf("%s expression (log2)", gene),
         y = "FEV1/FVC ratio",
         tag = tag) +
    theme_pub
}

p_n <- panel_plot(dat, "UCHL1", "n")
p_o <- panel_plot(dat, "GAD1",  "o")
fig  <- p_n | p_o

panel_facet <- function(df, gene, tag) {
  d <- df[stats::complete.cases(df[[gene]], df$FEV1_FVC), ]
  lab <- do.call(rbind, lapply(levels(droplevels(d$COPD_status)), function(g) {
    s <- d[d$COPD_status == g, ]
    pe <- suppressWarnings(cor.test(s[[gene]], s$FEV1_FVC, method = "pearson"))
    data.frame(COPD_status = factor(g, levels = names(pal)),
               label = sprintf("italic(r) == %.2f*','~italic(P) == '%s'",
                               unname(pe$estimate), fmt_p(pe$p.value)))
  }))

  ggplot(d, aes(x = .data[[gene]], y = FEV1_FVC, colour = COPD_status)) +
    geom_point(size = 2.0, alpha = 0.85) +
    geom_smooth(method = "lm", formula = y ~ x, aes(fill = COPD_status),
                linewidth = 0.8, alpha = 0.25) +
    geom_text(data = lab, aes(label = label), parse = TRUE,
              x = min(d[[gene]]), y = Inf,
              hjust = -0.04, vjust = 1.6,
              size = 3.3, inherit.aes = FALSE) +
    facet_wrap(~ COPD_status, nrow = 1) +
    scale_colour_manual(values = pal, drop = FALSE) +
    scale_fill_manual(values = pal, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.26))) +
    labs(x = sprintf("%s expression (log2)", gene), y = "FEV1/FVC ratio", tag = tag) +
    theme_pub + theme(legend.position = "none",
                      strip.background = element_rect(fill = "grey95", colour = "black"),
                      strip.text = element_text(face = "bold"))
}

fig_facet <- panel_facet(dat, "UCHL1", "n") / panel_facet(dat, "GAD1", "o")

save_fig <- function(plot, stem, width, height) {
  ggsave(file.path(out_dir, paste0(stem, ".pdf")),  plot, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, ".png")),  plot, width = width, height = height, dpi = 600, bg = "white")
  ggsave(file.path(out_dir, paste0(stem, ".tiff")), plot, width = width, height = height, dpi = 600,
         device = "tiff", compression = "lzw", bg = "white")
}

save_fig(fig,       "Figure1n-o_UCHL1_GAD1_vs_FEV1FVC",           8.6, 4.6)
save_fig(fig_facet, "Figure1n-o_UCHL1_GAD1_vs_FEV1FVC_by_COPD",   9.2, 7.4)

say("      written to: %s", out_dir)
say("Done.")
