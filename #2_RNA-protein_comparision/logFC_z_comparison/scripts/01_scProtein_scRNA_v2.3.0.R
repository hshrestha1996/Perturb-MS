# =============================================================================
# 01_scProtein_scRNA_v2.3.0.R
#
# Perturb-MS (single-cell proteomics) vs Perturb-seq (scRNA-seq) concordance on
# the logFC_z scale. For every knockout (KO), each gene's log2 fold change vs
# NTC (z-scored) is compared between protein and RNA.
#
# Input (paths and all parameters are set in config.R):
#   input/shared_genes_z_delta_zwide_v1.0.1.csv
#       protein_accession, gene, RNA_z_<KO>, Protein_z_<KO>, Delta_z_<KO>, ...
#       genes already matched between modalities; Delta_z = Protein_z - RNA_z
#   input/COG_categories.csv      Gene, COG_category, Description
#   input/optional/               optional extras; sections skip when absent
#
# Parts (outputs under output/MS_vs_seq_correlation_v2.3.0/):
#   1  Input and formatting
#   2  Per-KO MS vs seq correlation          -> ./
#   3  COG-stratified correlation             -> COG_stratified/
#   4  Function-dependence summary            -> COG_stratified/function_dependence/
#   5  Extensions 00-09                       -> extensions_v2.3.0/
#
# Run (from any folder):
#   Rscript scripts/01_scProtein_scRNA_v2.3.0.R
#   Rscript scripts/01_scProtein_scRNA_v2.3.0.R --config my_config.R --outdir output/my_run
# or open this file in RStudio and click "Source".
# Then run scripts/02_lollipop_MS_vs_seq.R for the per-KO lollipop plots.
#
# History
#   v2.0.1  read two separate matrices (PerturbMS_logFC_z.csv, PerturbSeq_logFC_z.csv)
#           and intersected KOs / genes itself.
#   v2.1.0  reads the single, already-matched wide table and rebuilds prot_master /
#           rna_master in the v2.0.1 format, so all downstream analyses run unchanged.
#   v2.2.0  adds the function-dependence summary (part 4).
#   v2.3.0  adds the extensions (part 5).
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })

# ---- locate the analysis folder, read config.R --------------------------------
find_analysis_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])                       # Rscript
  if (!length(f) && !is.null(sys.frames()[[1]]$ofile)) f <- sys.frames()[[1]]$ofile  # source()
  if (length(f)) return(dirname(dirname(normalizePath(f[1]))))
  if (file.exists("config.R")) return(normalizePath("."))
  if (file.exists(file.path("..", "config.R"))) return(normalizePath(".."))
  stop("Cannot find config.R. Set the working directory to logFC_z_comparison/.")
}
cli_arg <- function(flag, default = NULL) {
  a <- commandArgs(trailingOnly = TRUE); i <- match(flag, a)
  if (is.na(i) || i == length(a)) default else a[i + 1]
}
ANALYSIS_DIR <- find_analysis_dir()
source(cli_arg("--config", file.path(ANALYSIS_DIR, "config.R")))
COR_OUTDIR <- cli_arg("--outdir", COR_OUTDIR)
cat(sprintf("Analysis folder: %s\nOutput folder:   %s\n", ANALYSIS_DIR, COR_OUTDIR))

# =============================================================================
# PART 1  Input and formatting
# =============================================================================
# ---- input ------------------------------------------------------------------

zwide <- read.csv(ZWIDE_FILE, check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("NA", ""))

if (!"gene" %in% names(zwide)) stop("Column 'gene' not found in ", ZWIDE_FILE)
zwide$gene <- trimws(zwide$gene)
zwide <- zwide[!is.na(zwide$gene) & zwide$gene != "", , drop = FALSE]

rna_cols  <- grep("^RNA_z_",     names(zwide), value = TRUE)
prot_cols <- grep("^Protein_z_", names(zwide), value = TRUE)
ko_rna    <- sub("_+$", "", sub("^RNA_z_",     "", rna_cols))
ko_prot   <- sub("_+$", "", sub("^Protein_z_", "", prot_cols))

# match common perturbations / KOs (should be all of them in the shared table)
common_KO <- intersect(ko_prot, ko_rna)
if (length(common_KO) == 0) stop("No KO has both RNA_z_ and Protein_z_ columns.")
if (length(setdiff(union(ko_rna, ko_prot), common_KO)))
  warning("KOs present in only one modality (dropped): ",
          paste(setdiff(union(ko_rna, ko_prot), common_KO), collapse = ", "))

# force numeric (guards against stray text values in any column)
to_num <- function(df) { df[] <- lapply(df, function(x) suppressWarnings(as.numeric(x))); df }

PerturbMS  <- to_num(zwide[, prot_cols[match(common_KO, ko_prot)], drop = FALSE])
PerturbSeq <- to_num(zwide[, rna_cols [match(common_KO, ko_rna)],  drop = FALSE])
colnames(PerturbMS) <- colnames(PerturbSeq) <- common_KO

# genes are already shared; collapse any duplicate symbols (e.g. two accessions)
# by keeping make.unique() suffixes -- melt_metric() below averages them back
gene_ids <- make.unique(zwide$gene)
rownames(PerturbMS) <- rownames(PerturbSeq) <- gene_ids

cat(sprintf("Input: %d genes x %d KOs (%d NA protein, %d NA RNA values).\n",
            nrow(PerturbMS), length(common_KO),
            sum(is.na(PerturbMS)), sum(is.na(PerturbSeq))))

# optional sanity check: Delta_z should equal Protein_z - RNA_z
delta_cols <- paste0("Delta_z_", common_KO)
if (all(delta_cols %in% names(zwide))) {
  d_obs <- as.matrix(to_num(zwide[, delta_cols, drop = FALSE]))
  d_exp <- as.matrix(PerturbMS) - as.matrix(PerturbSeq)
  max_dev <- max(abs(d_obs - d_exp), na.rm = TRUE)
  cat(sprintf("Delta_z check (Protein_z - RNA_z): max |deviation| = %.2g\n", max_dev))
  if (max_dev > 1e-6) warning("Delta_z columns do not equal Protein_z - RNA_z.")
}

# format the proteome data
prot_master <- PerturbMS
prot_master$Gene <- rownames(prot_master)
rownames(prot_master) <- NULL
prot_master <- prot_master[, c("Gene", setdiff(names(prot_master), "Gene"))]
names(prot_master)[-1] <- paste0(names(prot_master)[-1], "_vs_NTC_logFC_z")

# format the RNA data
rna_master <- PerturbSeq
rna_master$Gene <- rownames(rna_master)
rownames(rna_master) <- NULL
rna_master <- rna_master[, c("Gene", setdiff(names(rna_master), "Gene"))]
names(rna_master)[-1] <- paste0(names(rna_master)[-1], "_vs_NTC_logFC_z")

# =============================================================================
# PART 2  Per-KO MS vs seq correlation
# =============================================================================
# parameters (config.R): COR_METRIC, COR_NCOL, COR_MIN_N, COR_CAP, PD_ADJUST, COR_OUTDIR

dir.create(COR_OUTDIR, showWarnings = FALSE, recursive = TRUE)
cor_out <- function(stem, ext) file.path(COR_OUTDIR, sprintf("%s.%s", stem, ext))

# ---- master table -> long (symbol, KO, value) for one metric ----------------
melt_metric <- function(master, metric) {
  suffix <- paste0("_vs_NTC_", metric)
  cols   <- grep(paste0(suffix, "$"), colnames(master), value = TRUE)
  if (length(cols) == 0)
    stop(sprintf("No '*%s' columns found -- is COR_METRIC ('%s') correct for this table?",
                 suffix, metric))
  master %>%
    dplyr::select(Gene, all_of(cols)) %>%
    pivot_longer(-Gene, names_to = "KO", values_to = "value") %>%
    mutate(KO     = sub(paste0(suffix, "$"), "", KO),
           symbol = sub("\\.[0-9]+$", "", Gene)) %>%     # strip make.unique() suffix
    filter(!is.na(value)) %>%
    group_by(symbol, KO) %>%                             # collapse duplicate symbols
    summarise(value = mean(value), .groups = "drop")
}

prot_long <- melt_metric(prot_master, COR_METRIC)
rna_long  <- melt_metric(rna_master,  COR_METRIC)

# diagnostics: how much actually overlaps
ko_shared <- intersect(unique(prot_long$KO), unique(rna_long$KO))
cat(sprintf("KOs: %d proteomics, %d scRNA, %d shared.\n",
            dplyr::n_distinct(prot_long$KO), dplyr::n_distinct(rna_long$KO),
            length(ko_shared)))
if (length(ko_shared) == 0)
  stop("No KO labels shared between modalities -- check that KO naming matches (case/spelling).")

paired <- inner_join(prot_long, rna_long, by = c("symbol", "KO"),
                     suffix = c("_prot", "_rna"))
cat(sprintf("Paired genes (all shared KOs): %d rows across %d KOs.\n",
            nrow(paired), dplyr::n_distinct(paired$KO)))

# ---- per-KO correlation statistics (on UNCLAMPED values) --------------------
cor_stats <- paired %>%
  group_by(KO) %>%
  filter(dplyr::n() >= COR_MIN_N) %>%
  summarise(
    n            = dplyr::n(),
    pearson_r    = cor(value_prot, value_rna, use = "complete.obs"),
    pearson_p    = tryCatch(cor.test(value_prot, value_rna)$p.value,
                            error = function(e) NA_real_),
    spearman_rho = cor(value_prot, value_rna, method = "spearman", use = "complete.obs"),
    .groups = "drop"
  ) %>%
  arrange(desc(pearson_r))

if (nrow(cor_stats) == 0)
  stop(sprintf("No KO has >= %d paired genes -- lower COR_MIN_N or check the join.", COR_MIN_N))

write.csv(cor_stats, cor_out("Correlation_MS_vs_seq_stats", "csv"), row.names = FALSE)
cat("Per-KO correlation summary:\n"); print(as.data.frame(cor_stats))

# keep only scored KOs, in r-ranked order, and clamp to +/-COR_CAP for display
paired_plot <- paired %>%
  semi_join(cor_stats, by = "KO") %>%
  mutate(value_prot = pmax(pmin(value_prot, COR_CAP), -COR_CAP),
         value_rna  = pmax(pmin(value_rna,  COR_CAP), -COR_CAP))
paired_plot$KO <- factor(paired_plot$KO, levels = cor_stats$KO)

lab_df <- cor_stats %>%
  mutate(label = sprintf("r=%.2f  p=%.1g\nn=%d", pearson_r, pearson_p, n))
lab_df$KO <- factor(lab_df$KO, levels = cor_stats$KO)

# ---- faceted density scatter, one panel per KO  (RNA on x, protein on y) -----
have_pd <- requireNamespace("ggpointdensity", quietly = TRUE)
if (!have_pd)
  message("ggpointdensity not installed -- using plain points. ",
          "install.packages('ggpointdensity') for the density colouring.")

p <- ggplot(paired_plot, aes(value_rna, value_prot))
p <- p + if (have_pd) {
  ggpointdensity::geom_pointdensity(size = 0.5, adjust = PD_ADJUST)
} else {
  geom_point(alpha = 0.3, size = 0.5, colour = "#3366aa")
}
p <- p +
  geom_vline(xintercept = 0, linetype = "dotdash") +
  geom_hline(yintercept = 0, linetype = "dotdash") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              linewidth = 0.4, colour = "black")
if (have_pd) p <- p + scale_color_viridis_c(option = "turbo", name = "Local density")
p <- p +
  geom_text(data = lab_df, aes(x = Inf, y = Inf, label = label),
            hjust = 1.08, vjust = 1.25, size = 2.7, inherit.aes = FALSE) +
  facet_wrap(~ KO, ncol = COR_NCOL, scales = "free") +
  labs(title = sprintf("Perturb-seq vs Perturb-MS per KO  (%s)", COR_METRIC),
       x = sprintf("RNA %s  (seq)",  COR_METRIC),
       y = sprintf("Protein %s  (MS)", COR_METRIC)) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

n_ko_cor <- nrow(cor_stats)
ggsave(cor_out("Correlation_MS_vs_seq_perKO", "pdf"), plot = p,
       width  = COR_NCOL * 3.2,
       height = ceiling(n_ko_cor / COR_NCOL) * 3.0,
       limitsize = FALSE)
cat(sprintf("Saved per-KO correlation grid (%d KOs).\n", n_ko_cor))

# ---- summary bar: per-KO Pearson r ------------------------------------------
rbar <- ggplot(cor_stats, aes(reorder(KO, pearson_r), pearson_r, fill = pearson_r > 0)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#B31B21", "FALSE" = "#1465AC"), guide = "none") +
  labs(title = "Per-KO MS-seq concordance",
       x = "KO", y = sprintf("Pearson r (protein vs RNA %s)", COR_METRIC)) +
  theme_bw(base_size = 10)
ggsave(cor_out("Correlation_perKO_rbarv2", "pdf"), plot = rbar,
       width = 6, height = 10, limitsize = FALSE) #max(3, 0.3 * n_ko_cor + 1)

cat("Correlation section complete.\n")

# =============================================================================
# PART 3  COG-stratified Perturb-MS vs Perturb-seq correlation
#   requires `paired` and `cor_stats` from part 2.
#   parameters (config.R): COG_FILE, COG_MIN_N, COG_NCOL, COG_PERKO, COG_SINGLE_ONLY,
#                          COG_HEATMAP_KO, COG_GROUPED_HEATMAP_KO
# =============================================================================
COG_OUTDIR  <- file.path(COR_OUTDIR, "COG_stratified")

dir.create(COG_OUTDIR, showWarnings = FALSE, recursive = TRUE)
cog_out <- function(stem, ext) file.path(COG_OUTDIR, sprintf("%s.%s", stem, ext))

# ---- canonical COG categories (single letters only) -------------------------
COG_NAMES <- c(
  A = "RNA processing and modification",
  B = "Chromatin structure and dynamics",
  C = "Energy production and conversion",
  D = "Cell cycle control, cell division, chromosome partitioning",
  E = "Amino acid transport and metabolism",
  F = "Nucleotide transport and metabolism",
  G = "Carbohydrate transport and metabolism",
  H = "Coenzyme transport and metabolism",
  I = "Lipid transport and metabolism",
  J = "Translation, ribosomal structure and biogenesis",
  K = "Transcription",
  L = "Replication, recombination and repair",
  M = "Cell wall/membrane/envelope biogenesis",
  N = "Cell motility",
  O = "Posttranslational modification, protein turnover, chaperones",
  P = "Inorganic ion transport and metabolism",
  Q = "Secondary metabolites biosynthesis, transport and catabolism",
  R = "General function prediction only",
  S = "Function unknown",
  T = "Signal transduction mechanisms",
  U = "Intracellular trafficking, secretion, and vesicular transport",
  V = "Defense mechanisms",
  W = "Extracellular structures",
  X = "Mobilome: prophages, transposons",
  Y = "Nuclear structure",
  Z = "Cytoskeleton"
)

# ---- gene -> COG map ------------------------------------------------------
# multi-letter codes ("EPT") are split so a gene counts in each canonical class,
# unless COG_SINGLE_ONLY = TRUE
cog_raw <- read.csv(COG_FILE, stringsAsFactors = FALSE) %>%
  transmute(symbol = Gene, code = toupper(trimws(COG_category))) %>%
  filter(!is.na(code), code != "", code != "-")

cog_map <- if (COG_SINGLE_ONLY) {
  cog_raw %>% filter(nchar(code) == 1)
} else {
  cog_raw %>% mutate(code = strsplit(code, "")) %>% unnest(code)
} %>%
  filter(code %in% names(COG_NAMES)) %>%
  distinct(symbol, code)

cat(sprintf("COG map [%s]: %d gene-category pairs over %d genes (%d categories).\n",
            ifelse(COG_SINGLE_ONLY, "single-letter only", "multi-letter split"),
            nrow(cog_map), dplyr::n_distinct(cog_map$symbol),
            dplyr::n_distinct(cog_map$code)))

# ---- report what the single-letter filter discarded --------------------------
if (COG_SINGLE_ONLY) {
  dropped <- cog_raw %>% filter(nchar(code) > 1)
  lost <- setdiff(
    unique(unlist(strsplit(dropped$code, ""))),
    unique(cog_map$code))
  cat(sprintf("Dropped %d multi-letter rows (%.1f%% of annotations).\n",
              nrow(dropped), 100 * nrow(dropped) / nrow(cog_raw)))
  if (length(lost))
    cat(sprintf("Categories now present ONLY via multi-letter codes (lost): %s\n",
                paste(sprintf("%s = %s", lost, COG_NAMES[lost]), collapse = "; ")))
}


# ---- attach COG to the paired table -----------------------------------------
paired_cog <- paired %>%
  inner_join(cog_map, by = "symbol", relationship = "many-to-many") %>%  # gene x KO  <->  gene x COG letter
  mutate(category = factor(COG_NAMES[code], levels = unname(COG_NAMES)))

cat(sprintf("Annotated %d of %d paired genes (%.0f%%).\n",
            dplyr::n_distinct(paired_cog$symbol), dplyr::n_distinct(paired$symbol),
            100 * dplyr::n_distinct(paired_cog$symbol) / dplyr::n_distinct(paired$symbol)))

# ---- per KO x category correlation ------------------------------------------
cog_stats <- paired_cog %>%
  group_by(KO, code, category) %>%
  filter(dplyr::n() >= COG_MIN_N) %>%
  summarise(
    n            = dplyr::n(),
    pearson_r    = cor(value_prot, value_rna, use = "complete.obs"),
    pearson_p    = tryCatch(cor.test(value_prot, value_rna)$p.value,
                            error = function(e) NA_real_),
    spearman_rho = cor(value_prot, value_rna, method = "spearman", use = "complete.obs"),
    .groups = "drop"
  ) %>%
  mutate(padj = p.adjust(pearson_p, method = "BH")) %>%
  arrange(KO, desc(pearson_r))

if (nrow(cog_stats) == 0)
  stop(sprintf("No KO x category has >= %d genes -- lower COG_MIN_N.", COG_MIN_N))

write.csv(cog_stats, cog_out("COG_correlation_statsv2", "csv"), row.names = FALSE)
cat(sprintf("Scored %d KO x category cells (%d KOs, %d categories).\n",
            nrow(cog_stats), dplyr::n_distinct(cog_stats$KO),
            dplyr::n_distinct(cog_stats$code)))

# ---- combined grid: one bar panel per KO ------------------------------------
bar_theme <- theme_bw(base_size = 9) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_rect(fill = "grey95", colour = NA),
        strip.text         = element_text(face = "bold"))

grid_df <- cog_stats %>%
  mutate(lab = paste0(category, "  (n=", n, ")"))

g_all <- ggplot(grid_df, aes(reorder(lab, pearson_r), pearson_r)) +
  geom_col(fill = "#b6e2a1", colour = "black", width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  coord_flip() +
  facet_wrap(~ KO, ncol = COG_NCOL, scales = "free_y") +
  labs(title = "Perturb-MS vs Perturb-seq correlation, stratified by COG functional class",
       x = NULL, y = "Correlation coeff. (Pearson r)") +
  bar_theme

ggsave(cog_out("COG_correlation_allKO_gridv2", "pdf"), g_all,
       width  = COG_NCOL * 5.0,
       height = ceiling(dplyr::n_distinct(cog_stats$KO) / COG_NCOL) * 3.4,
       limitsize = FALSE)

# ---- one figure per KO (matches the manual example) -------------------------
if (COG_PERKO) {
  perko_dir <- file.path(COG_OUTDIR, "per_KO"); dir.create(perko_dir, showWarnings = FALSE)
  for (ko in unique(cog_stats$KO)) {
    d <- filter(cog_stats, KO == ko)
    g <- ggplot(d, aes(reorder(category, pearson_r), pearson_r)) +
      geom_col(fill = "#b6e2a1", colour = "black", width = 0.7) +
      geom_hline(yintercept = 0, linewidth = 0.3) +
      coord_flip() +
      labs(title = sprintf("%s: Perturb-MS vs Perturb-seq correlation by functional class", ko),
           x = NULL, y = "Correlation coeff.") +
      bar_theme + theme(plot.title = element_text(size = 10))
    ggsave(file.path(perko_dir, sprintf("COG_corr_%s.pdf", ko)), g,
           width = 8, height = max(3, 0.28 * nrow(d) + 1.2), limitsize = FALSE)
  }
  cat(sprintf("Wrote %d per-KO figures to %s.\n", dplyr::n_distinct(cog_stats$KO), perko_dir))
}

# ---- heatmap: KO x COG category ---------------------------------------------
hm_lvls <- cog_stats %>% group_by(code) %>%
  summarise(m = mean(pearson_r), .groups = "drop") %>% arrange(m) %>% pull(code)
ko_lvls <- cog_stats %>% group_by(KO) %>%
  summarise(m = mean(pearson_r), .groups = "drop") %>% arrange(m) %>% pull(KO)

hm <- cog_stats %>%
  mutate(code = factor(code, levels = hm_lvls), KO = factor(KO, levels = ko_lvls)) %>%
  ggplot(aes(code, KO, fill = pearson_r)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = "#1465AC", mid = "white", high = "#B31B21",
                       midpoint = 0, name = "Pearson r") +
  labs(title = "MS-seq concordance across KOs and COG classes",
       x = "COG category", y = "KO") +
  theme_bw(base_size = 9) + theme(panel.grid = element_blank())

ggsave(cog_out("COG_correlation_heatmapv2", "pdf"), hm,
       width = 0.32 * length(hm_lvls) + 4,
       height = 0.22 * length(ko_lvls) + 2, limitsize = FALSE)

# ---- which classes are consistently concordant across KOs? ------------------
cog_summary <- cog_stats %>%
  group_by(code, category) %>%
  summarise(n_KO = dplyr::n(), mean_r = mean(pearson_r), sd_r = sd(pearson_r),
            median_n = median(n), .groups = "drop") %>%
  arrange(desc(mean_r))
write.csv(cog_summary, cog_out("COG_correlation_summary_byCategory", "csv"), row.names = FALSE)

g_sum <- ggplot(cog_summary, aes(reorder(category, mean_r), mean_r)) +
  geom_col(fill = "#b6e2a1", colour = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean_r - sd_r, ymax = mean_r + sd_r), width = 0.25,
                linewidth = 0.3) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  coord_flip() +
  labs(title = "Mean MS-seq correlation per COG class (across all KOs)",
       x = NULL, y = "Mean Pearson r +/- SD") +
  bar_theme
ggsave(cog_out("COG_correlation_meanByCategory", "pdf"), g_sum,
       width = 8, height = 0.28 * nrow(cog_summary) + 1.5, limitsize = FALSE)

cat("COG-stratified_nomultilevel correlation section complete.\n")

# ---- KO x COG heatmap, full category names (KO subset: COG_HEATMAP_KO) ----------
HM_KO <- COG_HEATMAP_KO   # NULL or character(0) = all KOs

hm_dat <- cog_stats
if (length(HM_KO)) {
  missing_ko <- setdiff(HM_KO, unique(cog_stats$KO))
  if (length(missing_ko))
    warning("Not in cog_stats (check spelling / COG_MIN_N): ",
            paste(missing_ko, collapse = ", "))
  hm_dat <- dplyr::filter(cog_stats, KO %in% HM_KO)
  if (nrow(hm_dat) == 0) stop("No rows left after KO subsetting.")
}

# y = full category names, ordered by mean r; x = KOs in the requested order
cat_lvls <- hm_dat %>% group_by(code) %>%
  summarise(m = mean(pearson_r), .groups = "drop") %>% arrange(m) %>%
  mutate(name = COG_NAMES[code]) %>% pull(name)
ko_lvls <- if (length(HM_KO)) intersect(HM_KO, unique(hm_dat$KO)) else
  hm_dat %>% group_by(KO) %>% summarise(m = mean(pearson_r), .groups = "drop") %>%
  arrange(m) %>% pull(KO)


hm <- hm_dat %>%
  mutate(category = factor(COG_NAMES[code], levels = cat_lvls),
         KO       = factor(KO, levels = ko_lvls)) %>%
  ggplot(aes(KO, category, fill = pearson_r)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  #geom_text(aes(label = sprintf("%.2f", pearson_r)), size = 2.4) +
  scale_fill_gradient2(
    low = "#1465AC", mid = "white", high = "#B31B21",
    midpoint = 0, limits = c(-1, 1),
    name = "Pearson r"
  ) +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, 34)) +
  labs(title = "MS-seq concordance by COG class",
       subtitle = if (length(HM_KO)) paste("KOs:", paste(HM_KO, collapse = ", ")) else NULL,
       x = "KO", y = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank())


ggsave(cog_out(if (length(HM_KO)) "COG_correlation_heatmap_subset_verticlev2"
               else "COG_correlation_heatmap", "pdf"), hm,
       width  = 0.55 * length(ko_lvls) + 5.5,   # + room for long category labels
       height = 0.32 * length(cat_lvls) + 2.0, limitsize = FALSE)

# key no longer needed for the figure, but handy as a lookup
hm_dat %>% distinct(code) %>% arrange(code) %>%
  mutate(category = COG_NAMES[code]) %>%
  write.csv(cog_out("COG_heatmap_category_keyv2", "csv"), row.names = FALSE)

# ---- grouped KO x COG heatmap (KO subset: COG_GROUPED_HEATMAP_KO) ---------------
HM_KO <- COG_GROUPED_HEATMAP_KO   # NULL or character(0) = all KOs

# ---- canonical COG super-groups ---------------------------------------------
COG_GROUP <- c(
  A = "Information storage and processing", B = "Information storage and processing",
  J = "Information storage and processing", K = "Information storage and processing",
  L = "Information storage and processing",
  D = "Cellular processes and signaling",   M = "Cellular processes and signaling",
  N = "Cellular processes and signaling",   O = "Cellular processes and signaling",
  T = "Cellular processes and signaling",   U = "Cellular processes and signaling",
  V = "Cellular processes and signaling",   W = "Cellular processes and signaling",
  Y = "Cellular processes and signaling",   Z = "Cellular processes and signaling",
  C = "Metabolism", E = "Metabolism", F = "Metabolism", G = "Metabolism",
  H = "Metabolism", I = "Metabolism", P = "Metabolism", Q = "Metabolism",
  R = "Poorly characterized", S = "Poorly characterized")

GROUP_LVLS <- c("Information storage and processing",
                "Cellular processes and signaling",
                "Metabolism", "Poorly characterized")
CODE_ORDER <- c("A","B","J","K","L",                      # within-group order
                "D","M","N","O","T","U","V","W","Y","Z",
                "C","E","F","G","H","I","P","Q",
                "R","S")

hm_dat <- cog_stats
if (length(HM_KO)) {
  missing_ko <- setdiff(HM_KO, unique(cog_stats$KO))
  if (length(missing_ko))
    warning("Not in cog_stats (check spelling / COG_MIN_N): ",
            paste(missing_ko, collapse = ", "))
  hm_dat <- dplyr::filter(cog_stats, KO %in% HM_KO)
  if (nrow(hm_dat) == 0) stop("No rows left after KO subsetting.")
}

# y levels: canonical order within group; reversed so it reads top-down
cat_lvls <- rev(COG_NAMES[intersect(CODE_ORDER, unique(hm_dat$code))])
ko_lvls  <- if (length(HM_KO)) intersect(HM_KO, unique(hm_dat$KO)) else
  hm_dat %>% group_by(KO) %>% summarise(m = mean(pearson_r), .groups = "drop") %>%
  arrange(m) %>% pull(KO)

hm <- hm_dat %>%
  mutate(category = factor(COG_NAMES[code], levels = cat_lvls),
         KO       = factor(KO, levels = ko_lvls),
         group    = factor(COG_GROUP[code], levels = GROUP_LVLS)) %>%
  ggplot(aes(KO, category, fill = pearson_r)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  #geom_text(aes(label = sprintf("%.2f", pearson_r)), size = 2.4) +
  scale_fill_gradient2(low = "#1465AC", mid = "white", high = "#B31B21",
                       midpoint = 0, name = "Pearson r", limits = c(-1, 1)) +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, 34)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y",
             labeller = labeller(group = function(x) stringr::str_wrap(x, 18))) +
  labs(title = "MS-seq concordance by COG class",
       subtitle = if (length(HM_KO)) paste("KOs:", paste(HM_KO, collapse = ", ")) else NULL,
       x = "KO", y = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        panel.spacing.y = unit(2, "pt"),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text.y = element_text(angle = 0, face = "bold", size = 7.5))

if (interactive()) print(hm)
ggsave(cog_out(if (length(HM_KO)) "COG_correlation_heatmap_subset_groupedv2"
               else "COG_correlation_heatmap_grouped", "pdf"), hm,
       width  = 0.55 * length(ko_lvls) + 7.0,   # + category labels + group strips
       height = 0.32 * length(cat_lvls) + 2.6,  # + facet strip overhead
       limitsize = FALSE)

hm_dat %>% distinct(code) %>%
  mutate(category = COG_NAMES[code], group = COG_GROUP[code]) %>%
  arrange(factor(code, levels = CODE_ORDER)) %>%
  write.csv(cog_out("COG_heatmap_category_key_grouped", "csv"), row.names = FALSE)

# =============================================================================
# PART 4  FUNCTION-DEPENDENCE SUMMARY  (v2.2.0, compact main-figure alternative to the
# full KO x COG heatmap)
#
# Question: across KOs, does MS-seq concordance depend on gene function?
#
# For every KO and COG class:
#   excess_r = r(KO, class) - E[r(KO, random gene set of the same size)]
#   i.e. each KO's own concordance level (and the small-set bias of r) is removed,
#   so strong and weak KOs are comparable and only the class-specific shift remains.
# Per class we summarise excess_r across KOs (n-weighted mean) and test it against
# a GENE-LABEL PERMUTATION null: COG label sets are shuffled among annotated genes
# (same shuffle for all KOs, so gene-gene correlation across KOs is preserved).
#   - per-class p (two-sided) -> BH q
#   - global test: T = sum_c W_c * mean_c^2  ("does function matter at all?")
#   - share of variance in r explained by COG class beyond KO identity
#
# Shared-pattern test: each KO's class profile vs. the mean profile of all other
# KOs (leave-one-out r); median compared with the same permutation null.
#
# Requires from above: paired, cog_map, COG_NAMES, COG_GROUP, GROUP_LVLS,
#                      CODE_ORDER, COG_MIN_N, COG_OUTDIR, cog_out()
# =============================================================================
# parameters (config.R): FD_NPERM, FD_MIN_KO, FD_ALPHA, FD_SEED
FD_GROUP_COL <- c("Information storage and processing" = "#2a78d6",
                  "Cellular processes and signaling"   = "#eb6834",
                  "Metabolism"                         = "#1baf7a",
                  "Poorly characterized"               = "#eda100")
FD_OUTDIR   <- file.path(COG_OUTDIR, "function_dependence")
dir.create(FD_OUTDIR, showWarnings = FALSE, recursive = TRUE)
fd_out <- function(stem, ext) file.path(FD_OUTDIR, sprintf("%s.%s", stem, ext))

# ---- gene x KO matrices (annotated genes only) ------------------------------
ann_genes <- sort(intersect(unique(paired$symbol), unique(cog_map$symbol)))
kos       <- sort(unique(paired$KO))

to_mat <- function(col) {
  m <- paired %>% filter(symbol %in% ann_genes) %>%
    select(symbol, KO, v = all_of(col)) %>%
    pivot_wider(names_from = KO, values_from = v)
  out <- as.matrix(m[, kos]); rownames(out) <- m$symbol
  out[ann_genes, , drop = FALSE]
}
Xp <- to_mat("value_prot"); Xr <- to_mat("value_rna")
ok <- !is.na(Xp) & !is.na(Xr)                    # pairwise-complete mask
Xp0 <- ifelse(ok, Xp, 0); Xr0 <- ifelse(ok, Xr, 0); W <- ok * 1

# class x gene indicator (multi-letter genes count in each letter, as above)
codes <- intersect(CODE_ORDER, unique(cog_map$code))
M <- matrix(0, length(codes), length(ann_genes), dimnames = list(codes, ann_genes))
cm <- cog_map %>% filter(symbol %in% ann_genes, code %in% codes)
M[cbind(match(cm$code, codes), match(cm$symbol, ann_genes))] <- 1

# fast grouped Pearson r via sufficient statistics: rows = groups, cols = KOs
group_r <- function(G) {
  n   <- G %*% W
  sp  <- G %*% Xp0;      sr  <- G %*% Xr0
  spp <- G %*% Xp0^2;    srr <- G %*% Xr0^2;   spr <- G %*% (Xp0 * Xr0)
  r <- (n * spr - sp * sr) / sqrt((n * spp - sp^2) * (n * srr - sr^2))
  list(r = r, n = n)
}

base <- group_r(matrix(1, 1, length(ann_genes)))   # per-KO baseline, annotated genes
r_base <- base$r[1, ]

# summarise one (possibly permuted) indicator matrix -> per-class weighted mean delta_r
summarise_M <- function(G) {
  g  <- group_r(G)
  d  <- sweep(g$r, 2, r_base)                      # delta_r, classes x KOs
  w  <- g$n
  keep <- w >= COG_MIN_N & is.finite(d)
  d[!keep] <- NA; w[!keep] <- 0
  mu <- rowSums(d * w, na.rm = TRUE) / rowSums(w)
  list(mu = mu, W = rowSums(w), d = d, n = g$n, r = g$r, nKO = rowSums(keep))
}

obs <- summarise_M(M)
cls <- codes[obs$nKO >= FD_MIN_KO]
cat(sprintf("Function-dependence: %d annotated genes, %d KOs, %d classes (scored in >= %d KOs).\n",
            length(ann_genes), length(kos), length(cls), FD_MIN_KO))

# ---- permutation null --------------------------------------------------------
# Random gene sets of a class's size do NOT have r = r_base on average: KO
# signatures are heavy-tailed, so a few extreme genes carry much of the pooled r
# and most small subsets miss them. Every class is therefore compared with its
# own permutation EXPECTATION (same KO, same set size), not with zero.
set.seed(FD_SEED)
perm_mu <- matrix(NA_real_, FD_NPERM, length(cls), dimnames = list(NULL, cls))
perm_W  <- perm_mu
r_sum   <- matrix(0, length(cls), length(kos), dimnames = list(cls, kos)); r_cnt <- r_sum
perm_r  <- array(NA_real_, c(FD_NPERM, length(cls), length(kos)))
for (b in seq_len(FD_NPERM)) {
  s <- summarise_M(M[, sample.int(ncol(M)), drop = FALSE])
  perm_mu[b, ] <- s$mu[cls]; perm_W[b, ] <- s$W[cls]
  rr <- s$r[cls, , drop = FALSE]; fin <- is.finite(rr)
  r_sum[fin] <- r_sum[fin] + rr[fin]; r_cnt <- r_cnt + fin
  perm_r[b, , ] <- rr
}
r_exp  <- r_sum / r_cnt                              # expected r per class x KO under null
null_c <- colMeans(perm_mu, na.rm = TRUE)            # expected weighted-mean delta_r per class

mu_obs <- obs$mu[cls] - null_c                       # excess shift, centred on the null
mu_nul <- sweep(perm_mu, 2, null_c)
T_obs  <- sum(obs$W[cls] * mu_obs^2)                 # global heterogeneity statistic
perm_T <- rowSums(perm_W * mu_nul^2, na.rm = TRUE)
p_global <- (1 + sum(perm_T >= T_obs)) / (FD_NPERM + 1)
p_cls  <- sapply(cls, function(k)
  (1 + sum(abs(mu_nul[, k]) >= abs(mu_obs[k]), na.rm = TRUE)) / (FD_NPERM + 1))

# per KO x class excess over the null expectation (dots in panel A)
d_exc <- obs$r[cls, , drop = FALSE] - r_exp
d_exc[!(obs$n[cls, , drop = FALSE] >= COG_MIN_N)] <- NA

# ---- is the function pattern SHARED across KOs? (leave-one-KO-out) -----------
# For each KO: correlate its class profile (excess r over classes) with the mean
# profile of all OTHER KOs. Positive = this KO follows the common function pattern.
loo_cor <- function(D) {
  vapply(seq_len(ncol(D)), function(k) {
    x <- D[, k]; o <- rowMeans(D[, -k, drop = FALSE], na.rm = TRUE)
    ok <- is.finite(x) & is.finite(o)
    if (sum(ok) < 5) NA_real_ else cor(x[ok], o[ok])
  }, numeric(1))
}
mask    <- obs$n[cls, , drop = FALSE] >= COG_MIN_N
loo_obs <- setNames(loo_cor(d_exc), kos)
loo_med <- median(loo_obs, na.rm = TRUE)
loo_null <- vapply(seq_len(FD_NPERM), function(b) {
  D <- perm_r[b, , ] - r_exp; D[!mask] <- NA
  median(loo_cor(D), na.rm = TRUE)
}, numeric(1))
p_consist <- (1 + sum(loo_null >= loo_med)) / (FD_NPERM + 1)
cat(sprintf("Shared pattern: median leave-one-out r = %.2f (%d/%d KOs > 0), permutation p = %.2g.\n",
            loo_med, sum(loo_obs > 0, na.rm = TRUE), sum(is.finite(loo_obs)), p_consist))
write.csv(data.frame(KO = kos, loo_r = loo_obs) %>% arrange(desc(loo_r)),
          fd_out("FunctionDependence_perKO_sharedPattern", "csv"), row.names = FALSE)

# ---- variance in r explained by class beyond KO identity ---------------------
long_obs <- as.data.frame(as.table(obs$r)) %>%
  setNames(c("code", "KO", "r")) %>%
  mutate(n = as.vector(obs$n), d = as.vector(obs$d)) %>%
  filter(code %in% cls, n >= COG_MIN_N, is.finite(r)) %>%
  mutate(r_expected = r_exp[cbind(as.character(code), as.character(KO))],
         excess_r   = r - r_expected)
fit_full <- lm(excess_r ~ KO + code, data = long_obs, weights = n)
fit_ko   <- lm(excess_r ~ KO,        data = long_obs, weights = n)
ss <- function(f) sum(weights(f) * residuals(f)^2)
part_eta2 <- (ss(fit_ko) - ss(fit_full)) / ss(fit_ko)   # share of within-KO variance due to class
cat(sprintf("COG class explains %.0f%% of within-KO variance in r; global permutation p = %.2g.\n",
            100 * part_eta2, p_global))

# ---- per-class summary table -------------------------------------------------
fd_summary <- tibble(
  code     = cls,
  category = unname(COG_NAMES[cls]),
  group    = unname(COG_GROUP[cls]),
  n_KO     = obs$nKO[cls],
  median_genes = apply(obs$n[cls, , drop = FALSE], 1, function(x) median(x[x >= COG_MIN_N])),
  raw_delta_r  = obs$mu[cls],                  # vs KO baseline, uncorrected
  excess_r     = mu_obs,                       # vs null expectation (plotted)
  null_lo  = apply(mu_nul, 2, quantile, 0.025, na.rm = TRUE),
  null_hi  = apply(mu_nul, 2, quantile, 0.975, na.rm = TRUE),
  KO_up    = rowSums(d_exc > 0, na.rm = TRUE),
  perm_p   = p_cls
) %>%
  mutate(perm_q = p.adjust(perm_p, method = "BH"),
         frac_KO_up = KO_up / n_KO) %>%
  arrange(desc(excess_r))
write.csv(fd_summary, fd_out("FunctionDependence_byClass", "csv"), row.names = FALSE)
write.csv(long_obs %>% mutate(category = COG_NAMES[as.character(code)]) %>%
            rename(delta_r = d, n_genes = n),
          fd_out("FunctionDependence_KOxClass_excess_r", "csv"), row.names = FALSE)
writeLines(c(sprintf("global_perm_p\t%.4g", p_global),
             sprintf("partial_eta2_class\t%.4f", part_eta2),
             sprintf("shared_pattern_median_loo_r\t%.4f", loo_med),
             sprintf("shared_pattern_perm_p\t%.4g", p_consist),
             sprintf("n_perm\t%d", FD_NPERM),
             sprintf("n_genes_annotated\t%d", length(ann_genes)),
             sprintf("n_KO\t%d", length(kos))),
           fd_out("FunctionDependence_globalTest", "tsv"))

# ---- Panel A: per-class shift in concordance across KOs ----------------------
lvl <- fd_summary %>%
  mutate(group = factor(group, levels = GROUP_LVLS)) %>%
  arrange(group, excess_r) %>% pull(category)

pA_dat  <- fd_summary %>%
  mutate(category = factor(category, levels = lvl),
         group    = factor(group, levels = GROUP_LVLS),
         sig      = perm_q < FD_ALPHA,
         lab      = sprintf("%d/%d%s", KO_up, n_KO, ifelse(sig, " *", "")))
pA_dots <- long_obs %>%
  mutate(code = as.character(code)) %>%
  inner_join(select(pA_dat, code, category, group), by = "code")

x_rng <- range(c(pA_dots$excess_r, pA_dat$null_lo, pA_dat$null_hi), na.rm = TRUE)
x_lab <- x_rng[2] + 0.06 * diff(x_rng)

wrap <- function(x, w) vapply(x, function(s) paste(strwrap(s, w), collapse = "\n"), "")

pA <- ggplot(pA_dat, aes(y = category)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = null_lo, xmax = null_hi), height = 0,
                 colour = "grey80", linewidth = 2.6) +            # 95% permutation null
  geom_point(data = pA_dots, aes(x = excess_r), colour = "grey45",
             size = 0.7, alpha = 0.45,
             position = position_jitter(height = 0.18, width = 0, seed = 1)) +
  geom_point(aes(x = excess_r, fill = group), shape = 21,
             size = 2.8, stroke = 0.5, colour = "black") +
  geom_text(aes(x = x_lab, label = lab), hjust = 0, size = 2.5, colour = "grey30") +
  scale_fill_manual(values = FD_GROUP_COL, guide = "none") +
  scale_y_discrete(labels = function(x) wrap(x, 38)) +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.16))) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y",
             labeller = labeller(group = function(x) wrap(x, 16))) +
  coord_cartesian(clip = "off") +
  labs(x = expression("Excess " * italic(r) ~ "(class vs. random genes, same KO)"), y = NULL,
       title = "MS-seq concordance shifts with gene function",
       subtitle = sprintf("dots = individual KOs; circle = n-weighted mean; grey bar = 95%% gene-label null\nright: KOs in which the class beats random genes;  * BH q < %.2g", FD_ALPHA)) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        panel.spacing.y = unit(3, "pt"),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text.y = element_text(angle = 0, face = "bold", size = 7, hjust = 0),
        legend.position = "none",
        plot.subtitle = element_text(size = 7, colour = "grey30"))

# ---- Panel B: global test ----------------------------------------------------
pB <- ggplot(data.frame(T = perm_T), aes(T)) +
  geom_histogram(bins = 40, fill = "grey75", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = T_obs, colour = "#B31B21", linewidth = 0.6) +
  annotate("text", x = T_obs, y = Inf, vjust = 1.4, hjust = 1.05, size = 2.6,
           label = sprintf("observed\np %s %.1g", ifelse(sum(perm_T >= T_obs) == 0, "<", "="),
                           ifelse(sum(perm_T >= T_obs) == 0, 1 / (FD_NPERM + 1), p_global))) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = "Between-class heterogeneity (T)", y = "Permutations",
       title = "Does function matter?",
       subtitle = sprintf("observed vs. %d gene-label shuffles\nCOG class explains %.0f%% of within-KO\nvariance in concordance",
                          FD_NPERM, 100 * part_eta2)) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        plot.subtitle = element_text(size = 7, colour = "grey30"))

# ---- Panel C: shared across KOs ---------------------------------------------
null_band <- quantile(loo_null, c(0.025, 0.975))
pC <- ggplot(data.frame(r = loo_obs), aes(r)) +
  annotate("rect", xmin = null_band[1], xmax = null_band[2], ymin = -Inf, ymax = Inf,
           fill = "grey88") +
  geom_histogram(binwidth = 0.1, boundary = 0, fill = "#2a78d6",
                 colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = loo_med, colour = "#B31B21", linewidth = 0.6) +
  annotate("text", x = loo_med, y = Inf, vjust = 1.4, hjust = -0.08, size = 2.6,
           label = sprintf("median r = %.2f\np %s %.1g", loo_med,
                           ifelse(sum(loo_null >= loo_med) == 0, "<", "="),
                           ifelse(sum(loo_null >= loo_med) == 0, 1 / (FD_NPERM + 1), p_consist))) +
  scale_x_continuous(limits = c(-1, 1)) +
  scale_y_continuous(breaks = function(l) unique(floor(pretty(c(0, l[2]))))) +
  labs(x = "KO class profile vs. other KOs (r)", y = "KOs",
       title = "Is the pattern shared?",
       subtitle = sprintf("leave-one-KO-out; %d/%d KOs > 0\ngrey = 95%% null range of the median",
                          sum(loo_obs > 0, na.rm = TRUE), sum(is.finite(loo_obs)))) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        plot.subtitle = element_text(size = 7, colour = "grey30"))

h_main <- 0.24 * length(cls) + 2.2
ggsave(fd_out("FunctionDependence_panelA_classShift", "pdf"), pA,
       width = 6.2, height = h_main, limitsize = FALSE)
ggsave(fd_out("FunctionDependence_panelB_globalTest", "pdf"), pB,
       width = 3.2, height = 2.8)
ggsave(fd_out("FunctionDependence_panelC_sharedPattern", "pdf"), pC,
       width = 3.2, height = 2.8)

if (requireNamespace("patchwork", quietly = TRUE)) {
  fig <- patchwork::wrap_plots(
    pA, patchwork::wrap_plots(pB, pC, patchwork::plot_spacer(), ncol = 1,
                                heights = c(1, 1, 0.25)),
    ncol = 2, widths = c(2.1, 1)) +
    patchwork::plot_annotation(tag_levels = "A")
  ggsave(fd_out("FunctionDependence_mainFigure", "pdf"), fig,
         width = 9.2, height = h_main, limitsize = FALSE)
}
cat("Function-dependence summary complete.\n")

# =============================================================================
# PART 5  EXTENSIONS v2.3.0  -- appended; nothing above is modified.
#
#   00 Perturbed-gene (KO) functional classes + panel-C bar recoloured by class
#   01 Concordance vs perturbation strength (confounder control) + residual r
#   02 Per-KO response decomposition (concordant / opposite / protein-only / RNA-only)
#      + direction of protein-only changes (stabilised vs depleted)
#   03 On-target knockout check (target protein & mRNA z, percentile)
#   04 KO x KO similarity: mirrored protein/RNA heatmap, Mantel test,
#      functional-class recovery, dendrograms
#   05 Gene-module preservation protein <-> RNA (WGCNA-style Zsummary),
#      module overlap, module eigengenes per KO, annotation-group coherence
#   06 Gene-level RNA-protein correlation across KOs, stratified by function,
#      dynamic range, complex membership, half-life
#   07 Known-substrate / discordant-feature showcase
#   08 KO-specificity of concordance (cross-modal KO x KO) + optional noise ceiling
#   09 Per-KO summary table, dashboard, assembled candidate panels for the
#      two empty boxes
#
# Requires from above: paired, cor_stats, prot_long, rna_long, cog_map, COG_NAMES,
#   COG_GROUP, GROUP_LVLS, CODE_ORDER, COR_OUTDIR, COR_CAP (FD_GROUP_COL optional)
#
# Optional inputs in input/optional/ (sections skip gracefully if absent;
# paths in config.R, formats in input/readme.txt):
#   KO_function_classes.csv  columns: KO, class   (else KO_CLASS_LIST in config.R)
#   KO_strength.csv          columns: KO + any numeric strength measures
#                            (e.g. energy distance, nDE from DE test, KO efficiency)
#   CORUM_complexes.csv      columns: complex, gene
#   protein_half_life.csv    columns: gene, half_life
#   splithalf_z_wide.csv     columns: gene, Protein_zA_<KO>, Protein_zB_<KO>,
#                                     RNA_zA_<KO>, RNA_zB_<KO>
# Optional packages: ggrepel, patchwork, dynamicTreeCut
# =============================================================================
# parameters (config.R): EXT_Z_THR, EXT_Z_FLAT, EXT_NPERM, EXT_SEED, EXT_MIN_KO and the
# section-specific settings listed at each section

# ---- setup ------------------------------------------------------------------
EXT_OUTDIR  <- file.path(COR_OUTDIR, "extensions_v2.3.0")
EXT_SUBDIRS <- c("00_KO_classes", "01_strength", "02_decomposition", "03_on_target",
                 "04_KO_similarity", "05_module_preservation", "06_gene_level",
                 "07_substrates", "08_specificity_noise", "09_summary")
for (d in EXT_SUBDIRS) dir.create(file.path(EXT_OUTDIR, d), showWarnings = FALSE, recursive = TRUE)
ext_out  <- function(sub, stem, ext = "pdf") file.path(EXT_OUTDIR, sub, sprintf("%s.%s", stem, ext))
ext_save <- function(plot, sub, stem, w, h)
  ggsave(ext_out(sub, stem), plot, width = w, height = h, limitsize = FALSE)


have_repel <- requireNamespace("ggrepel",        quietly = TRUE)
have_patch <- requireNamespace("patchwork",      quietly = TRUE)
have_dtc   <- requireNamespace("dynamicTreeCut", quietly = TRUE)
if (!have_repel) message("ggrepel not installed -- labels use geom_text (may overlap).")
if (!have_patch) message("patchwork not installed -- class strips and assembled figures skipped.")
if (!have_dtc)   message("dynamicTreeCut not installed -- modules use cutree(k = MOD_K_FALLBACK).")

ext_theme <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"),
        plot.subtitle = element_text(size = 7, colour = "grey30"),
        legend.key.size = unit(8, "pt"), legend.text = element_text(size = 7))

ext_label <- function(data, mapping, size = 2.3, ...) {
  if (have_repel)
    ggrepel::geom_text_repel(data = data, mapping = mapping, size = size, inherit.aes = FALSE,
                             max.overlaps = Inf, segment.size = 0.2,
                             min.segment.length = 0, ...)
  else geom_text(data = data, mapping = mapping, size = size, vjust = -0.7,
                 inherit.aes = FALSE, ...)
}
fmt_p <- function(p) ifelse(is.na(p), "NA",
                            ifelse(p < 1e-3, formatC(p, format = "e", digits = 1),
                                   formatC(p, format = "f", digits = 3)))
perm_p <- function(null, obs, two_sided = FALSE) {
  null <- null[is.finite(null)]
  if (!length(null) || !is.finite(obs)) return(NA_real_)
  if (two_sided) (1 + sum(abs(null - mean(null)) >= abs(obs - mean(null)))) / (length(null) + 1)
  else           (1 + sum(null >= obs)) / (length(null) + 1)
}

# =============================================================================
# 00  Perturbed-gene (KO) functional classes
#     Classes come from KO_CLASS_FILE if present, else KO_CLASS_LIST (config.R).
# =============================================================================

if (file.exists(KO_CLASS_FILE)) {
  ko_class_raw  <- read.csv(KO_CLASS_FILE, stringsAsFactors = FALSE) %>%
    transmute(KO = trimws(KO), ko_class = trimws(class))
  KO_CLASS_LVLS <- unique(ko_class_raw$ko_class)
} else {
  ko_class_raw  <- tibble(KO = unlist(KO_CLASS_LIST, use.names = FALSE),
                          ko_class = rep(names(KO_CLASS_LIST), lengths(KO_CLASS_LIST)))
  KO_CLASS_LVLS <- names(KO_CLASS_LIST)
}
ext_KOs  <- as.character(cor_stats$KO)          # r-ranked (desc), KOs passing COR_MIN_N
ko_class <- tibble(KO = ext_KOs) %>%
  left_join(distinct(ko_class_raw, KO, .keep_all = TRUE), by = "KO") %>%
  mutate(ko_class = ifelse(is.na(ko_class), "Other / unassigned", ko_class))
unassigned <- ko_class$KO[ko_class$ko_class == "Other / unassigned"]
if (length(unassigned))
  message("KOs without a class (edit KO_CLASS_LIST): ", paste(unassigned, collapse = ", "))
KO_CLASS_LVLS <- intersect(c(KO_CLASS_LVLS, "Other / unassigned"), unique(ko_class$ko_class))
ko_class$ko_class <- factor(ko_class$ko_class, levels = KO_CLASS_LVLS)
KO_CLASS_COL <- setNames(grDevices::hcl.colors(length(KO_CLASS_LVLS), "Dark 3"), KO_CLASS_LVLS)
if ("Other / unassigned" %in% KO_CLASS_LVLS) KO_CLASS_COL["Other / unassigned"] <- "grey60"
write.csv(ko_class, ext_out("00_KO_classes", "KO_class_assignment", "csv"), row.names = FALSE)

# class strip helper (for attaching to KO-ordered plots)
ko_strip <- function(levels_y) {
  ggplot(ko_class %>% filter(KO %in% levels_y) %>% mutate(KO = factor(KO, levels = levels_y)),
         aes(x = 1, y = KO, fill = ko_class)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
    theme_void() +
    theme(legend.text = element_text(size = 7), legend.title = element_text(size = 8),
          legend.key.size = unit(8, "pt"))
}
with_strip <- function(g, levels_y, w = 0.04) {
  if (!have_patch) return(g)
  patchwork::wrap_plots(g, ko_strip(levels_y), nrow = 1, widths = c(1, w)) +
    patchwork::plot_layout(guides = "collect")
}

# ---- 00a: panel-C bar coloured by perturbed-gene class -------------------------
cs <- cor_stats %>% left_join(ko_class, by = "KO") %>%
  mutate(KO = factor(KO, levels = rev(ext_KOs)))
med_r <- median(cs$pearson_r)
g00a <- ggplot(cs, aes(pearson_r, KO, fill = ko_class)) +
  geom_col(width = 0.8) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_vline(xintercept = med_r, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = "Pearson r (Perturb-MS vs Perturb-seq log2FC-z)", y = NULL,
       title = "Perturb MS-seq concordance by perturbed-gene class",
       subtitle = sprintf("dashed = median r (%.2f)", med_r)) +
  ext_theme
ext_save(g00a, "00_KO_classes", "rbar_byKOclass", 7, 0.16 * length(ext_KOs) + 1.5)

# ---- 00b: r by class ---------------------------------------------------------
kw0 <- tryCatch(kruskal.test(pearson_r ~ ko_class, data = cs)$p.value,
                error = function(e) NA_real_)
g00b <- ggplot(cs, aes(pearson_r, ko_class)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_boxplot(aes(fill = ko_class), alpha = 0.3, outlier.shape = NA, width = 0.6) +
  geom_point(aes(fill = ko_class), shape = 21, size = 2, stroke = 0.3) +
  ext_label(cs, aes(pearson_r, ko_class, label = KO), size = 2.1) +
  scale_fill_manual(values = KO_CLASS_COL, guide = "none") +
  scale_y_discrete(limits = rev(KO_CLASS_LVLS)) +
  labs(x = "Pearson r (MS vs seq)", y = NULL,
       title = "Concordance by perturbed-gene class",
       subtitle = sprintf("Kruskal-Wallis p = %s (raw r, not strength-corrected; see 01)", fmt_p(kw0))) +
  ext_theme
ext_save(g00b, "00_KO_classes", "r_byKOclass_box", 6.5, 0.4 * length(KO_CLASS_LVLS) + 1.8)

# =============================================================================
# 01  Concordance vs perturbation strength
#     A weak KO gives r ~ 0 from noise alone. Show that function still separates
#     KOs once strength is accounted for.
# =============================================================================
# parameters (config.R): STRENGTH_FILE, EXT_STRENGTH_PRIMARY

ext_wide <- function(col) {
  m <- paired %>% filter(KO %in% ext_KOs) %>%
    select(symbol, KO, v = all_of(col)) %>%
    pivot_wider(names_from = KO, values_from = v)
  out <- as.matrix(m[, ext_KOs, drop = FALSE]); rownames(out) <- m$symbol; out
}
Zp <- ext_wide("value_prot")
Zr <- ext_wide("value_rna")[rownames(Zp), , drop = FALSE]

kurt_ex <- function(x) {
  x <- x[is.finite(x)]; m <- mean(x); v <- mean((x - m)^2)
  if (v == 0) NA_real_ else mean((x - m)^4) / v^2 - 3
}
sd_p <- apply(Zp, 2, sd, na.rm = TRUE); sd_r <- apply(Zr, 2, sd, na.rm = TRUE)
z_is_std <- all(abs(sd_p - 1) < 0.05) && all(abs(sd_r - 1) < 0.05)
if (z_is_std)
  message("log2FC-z looks standardised per KO (SD ~ 1): RMS is uninformative; ",
          "primary strength = tail fraction (better: supply KO_strength.csv).")

strength <- tibble(
  KO        = ext_KOs,
  rms_prot  = sqrt(colMeans(Zp^2, na.rm = TRUE)),
  rms_rna   = sqrt(colMeans(Zr^2, na.rm = TRUE)),
  nDE_prot  = colSums(abs(Zp) >= EXT_Z_THR, na.rm = TRUE),
  nDE_rna   = colSums(abs(Zr) >= EXT_Z_THR, na.rm = TRUE),
  tail_prot = colMeans(abs(Zp) >= 4, na.rm = TRUE),
  tail_rna  = colMeans(abs(Zr) >= 4, na.rm = TRUE),
  kurt_prot = apply(Zp, 2, kurt_ex),
  kurt_rna  = apply(Zr, 2, kurt_ex)) %>%
  mutate(S_rms  = sqrt(rms_prot * rms_rna),
         S_nDE  = sqrt((nDE_prot + 1) * (nDE_rna + 1)),
         S_tail = sqrt((tail_prot + 1e-4) * (tail_rna + 1e-4)),
         S_kurt = sqrt(pmax(kurt_prot, 0) * pmax(kurt_rna, 0)))

if (file.exists(STRENGTH_FILE)) {
  ext_s <- read.csv(STRENGTH_FILE, stringsAsFactors = FALSE, check.names = FALSE)
  num_cols <- setdiff(names(ext_s)[vapply(ext_s, is.numeric, logical(1))], "KO")
  if (length(num_cols)) {
    ext_s <- ext_s[, c("KO", num_cols)]
    names(ext_s)[-1] <- paste0("S_ext_", make.names(num_cols))
    strength <- left_join(strength, ext_s, by = "KO")
  }
}
S_COLS <- grep("^S_", names(strength), value = TRUE)
if (EXT_STRENGTH_PRIMARY == "auto")
  EXT_STRENGTH_PRIMARY <- if (any(grepl("^S_ext_", S_COLS))) grep("^S_ext_", S_COLS, value = TRUE)[1] else
    if (z_is_std) "S_tail" else "S_rms"
S_LABELS <- c(S_rms  = "RMS log2FC-z (geo. mean MS, seq)",
              S_nDE  = sprintf("# features |z| >= %g (geo. mean)", EXT_Z_THR),
              S_tail = "Fraction |z| >= 4 (geo. mean)",
              S_kurt = "Excess kurtosis (geo. mean)")
s_lab <- function(x) unname(ifelse(x %in% names(S_LABELS), S_LABELS[x], sub("^S_ext_", "external: ", x)))
lx <- function(x) {
  pos <- x[is.finite(x) & x > 0]
  if (!length(pos)) return(rep(NA_real_, length(x)))
  log10(pmax(x, min(pos)))
}

st <- cor_stats %>% select(KO, pearson_r) %>%
  inner_join(strength, by = "KO") %>% left_join(ko_class, by = "KO") %>%
  mutate(S_primary = .data[[EXT_STRENGTH_PRIMARY]], logS = lx(S_primary))
fit_s <- lm(pearson_r ~ logS, data = st, na.action = na.exclude)
st$r_fitted <- as.vector(fitted(fit_s)); st$resid_r <- as.vector(resid(fit_s))
r2_s  <- summary(fit_s)$r.squared
rho_s <- cor(st$pearson_r, st$S_primary, method = "spearman", use = "complete.obs")
write.csv(st, ext_out("01_strength", "KO_strength_and_residual_r", "csv"), row.names = FALSE)
cat(sprintf("[01] strength (%s): R2 = %.2f, Spearman rho = %.2f\n", EXT_STRENGTH_PRIMARY, r2_s, rho_s))

# ---- 01a: r vs every strength metric -----------------------------------------
st_long <- st %>% select(KO, pearson_r, ko_class, all_of(S_COLS)) %>%
  pivot_longer(all_of(S_COLS), names_to = "metric", values_to = "S") %>%
  filter(is.finite(S), S > 0) %>% mutate(metric_lab = s_lab(metric))
rho_df <- st_long %>% group_by(metric_lab) %>%
  summarise(rho = cor(pearson_r, S, method = "spearman"),
            p   = tryCatch(cor.test(pearson_r, S, method = "spearman", exact = FALSE)$p.value,
                           error = function(e) NA_real_), .groups = "drop") %>%
  mutate(lab = sprintf("rho = %.2f\np = %s", rho, fmt_p(p)))
g01a <- ggplot(st_long, aes(S, pearson_r)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey85", linewidth = 0.4) +
  geom_point(aes(fill = ko_class), shape = 21, size = 2, stroke = 0.3) +
  geom_text(data = rho_df, aes(x = -Inf, y = Inf, label = lab),
            hjust = -0.1, vjust = 1.2, size = 2.4, inherit.aes = FALSE) +
  scale_x_log10() +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  facet_wrap(~ metric_lab, scales = "free_x") +
  labs(x = "Perturbation strength (log scale)", y = "Pearson r (MS vs seq)",
       title = "Is concordance just perturbation strength?") +
  ext_theme
ext_save(g01a, "01_strength", "r_vs_strength_allMetrics", 9, 6)

# ---- 01b: main-figure version, primary metric, labelled ----------------------
g01b <- ggplot(st %>% filter(is.finite(logS)), aes(S_primary, pearson_r)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey85", linewidth = 0.4) +
  geom_point(aes(fill = ko_class), shape = 21, size = 2.3, stroke = 0.3) +
  ext_label(st %>% filter(is.finite(logS)), aes(S_primary, pearson_r, label = KO), size = 2.1) +
  scale_x_log10() +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = s_lab(EXT_STRENGTH_PRIMARY), y = "Pearson r (MS vs seq)",
       title = "Concordance vs perturbation strength",
       subtitle = sprintf("R2 = %.2f, Spearman rho = %.2f", r2_s, rho_s)) +
  ext_theme
ext_save(g01b, "01_strength", "r_vs_strength_primary", 6.5, 4.6)

# ---- 01c: residual r by class -------------------------------------------------
kw1 <- tryCatch(kruskal.test(resid_r ~ ko_class, data = st)$p.value, error = function(e) NA_real_)
g01c <- ggplot(st, aes(resid_r, ko_class)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_boxplot(aes(fill = ko_class), alpha = 0.3, outlier.shape = NA, width = 0.6) +
  geom_point(aes(fill = ko_class), shape = 21, size = 2, stroke = 0.3) +
  ext_label(st, aes(resid_r, ko_class, label = KO), size = 2.1) +
  scale_fill_manual(values = KO_CLASS_COL, guide = "none") +
  scale_y_discrete(limits = rev(KO_CLASS_LVLS)) +
  labs(x = "Residual r (after regressing out strength)", y = NULL,
       title = "Function-dependent concordance beyond strength",
       subtitle = sprintf("Kruskal-Wallis p = %s", fmt_p(kw1))) +
  ext_theme
ext_save(g01c, "01_strength", "residual_r_byKOclass", 6.5, 0.4 * length(KO_CLASS_LVLS) + 1.8)

# ---- 01d: residual r per KO --------------------------------------------------
st_ord <- st %>% arrange(resid_r) %>% pull(KO)
g01d <- ggplot(st %>% mutate(KO = factor(KO, levels = st_ord)), aes(resid_r, KO, fill = ko_class)) +
  geom_col(width = 0.8) + geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = "Residual r (strength-corrected)", y = NULL,
       title = "Concordance not explained by perturbation strength") +
  ext_theme
ext_save(g01d, "01_strength", "residual_r_perKO", 6.5, 0.16 * length(ext_KOs) + 1.5)

# ---- 01e: protein vs RNA response size ----------------------------------------
g01e <- ggplot(st, aes(nDE_rna + 1, nDE_prot + 1)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(aes(fill = ko_class, size = pearson_r), shape = 21, stroke = 0.3) +
  ext_label(st, aes(nDE_rna + 1, nDE_prot + 1, label = KO), size = 2) +
  scale_x_log10() + scale_y_log10() + scale_size(range = c(1, 4), name = "r") +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = sprintf("RNA features |z| >= %g (+1)", EXT_Z_THR),
       y = sprintf("Protein features |z| >= %g (+1)", EXT_Z_THR),
       title = "Response size per modality") +
  ext_theme
ext_save(g01e, "01_strength", "responseSize_prot_vs_rna", 6.5, 5)

# =============================================================================
# 02  Response decomposition per KO
# =============================================================================
DEC_LVLS <- c("Concordant", "Opposite", "Protein only", "RNA only")
DEC_COL  <- c("Concordant" = "#B31B21", "Opposite" = "#7b3294",
              "Protein only" = "#eb6834", "RNA only" = "#2a78d6")

dec <- paired %>% filter(KO %in% ext_KOs) %>%
  mutate(sig_p = abs(value_prot) >= EXT_Z_THR, sig_r = abs(value_rna) >= EXT_Z_THR,
         cat = case_when(sig_p & sig_r & sign(value_prot) == sign(value_rna) ~ "Concordant",
                         sig_p & sig_r ~ "Opposite",
                         sig_p ~ "Protein only",
                         sig_r ~ "RNA only")) %>%
  filter(!is.na(cat))

dec_sum <- dec %>% mutate(cat = factor(cat, levels = DEC_LVLS)) %>%
  count(KO, cat, .drop = FALSE) %>%
  tidyr::complete(KO = ext_KOs, cat = factor(DEC_LVLS, levels = DEC_LVLS), fill = list(n = 0)) %>%
  group_by(KO) %>% mutate(total = sum(n), frac = ifelse(total > 0, n / total, 0)) %>% ungroup()

dec_ko <- dec_sum %>% mutate(cat = as.character(cat)) %>% select(KO, cat, n) %>%
  pivot_wider(names_from = cat, values_from = n, values_fill = 0) %>%
  mutate(n_prot_DE = Concordant + Opposite + `Protein only`,
         n_rna_DE  = Concordant + Opposite + `RNA only`,
         frac_prot_supported = ifelse(n_prot_DE > 0, Concordant / n_prot_DE, NA_real_),
         frac_prot_only      = ifelse(n_prot_DE > 0, `Protein only` / n_prot_DE, NA_real_),
         frac_rna_supported  = ifelse(n_rna_DE > 0, Concordant / n_rna_DE, NA_real_)) %>%
  left_join(cor_stats %>% select(KO, pearson_r), by = "KO") %>%
  left_join(ko_class, by = "KO")

# direction of protein-only changes: E2/E3 loss -> substrates stabilised (up);
# DUB loss -> substrates destabilised (down)
po_dir <- dec %>% filter(cat == "Protein only") %>% group_by(KO) %>%
  summarise(n_po = n(), n_up = sum(value_prot > 0), .groups = "drop") %>%
  mutate(frac_up_prot_only = n_up / n_po,
         binom_p = mapply(function(x, n) binom.test(x, n, 0.5)$p.value, n_up, n_po)) %>%
  mutate(binom_q = p.adjust(binom_p, "BH")) %>%
  right_join(tibble(KO = ext_KOs), by = "KO") %>% left_join(ko_class, by = "KO")

write.csv(dec_ko, ext_out("02_decomposition", "decomposition_perKO", "csv"), row.names = FALSE)
write.csv(po_dir, ext_out("02_decomposition", "proteinOnly_direction_perKO", "csv"), row.names = FALSE)

# ---- 02a: stacked fraction ---------------------------------------------------
dec_tot <- dec_sum %>% distinct(KO, total) %>% mutate(KO = factor(KO, levels = rev(ext_KOs)))
g02a <- ggplot(dec_sum %>% mutate(KO = factor(KO, levels = rev(ext_KOs))),
               aes(frac, KO, fill = cat)) +
  geom_col(width = 0.8) +
  geom_text(data = dec_tot, aes(x = 1.01, y = KO, label = total),
            hjust = 0, size = 2, colour = "grey30", inherit.aes = FALSE) +
  scale_fill_manual(values = DEC_COL, name = sprintf("|z| >= %g in", EXT_Z_THR)) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(clip = "off") +
  labs(x = "Fraction of changed features", y = NULL,
       title = "How each KO acts: transcriptional vs post-transcriptional",
       subtitle = "KOs ordered by MS-seq r (top = highest); right: # changed features") +
  ext_theme
ext_save(g02a, "02_decomposition", "decomposition_stacked_fraction", 6.5, 0.16 * length(ext_KOs) + 1.6)
ext_save(with_strip(g02a, rev(ext_KOs)), "02_decomposition",
         "decomposition_stacked_fraction_withClassStrip", 8, 0.16 * length(ext_KOs) + 1.6)

# ---- 02b: absolute counts ----------------------------------------------------
g02b <- ggplot(dec_sum %>% mutate(KO = factor(KO, levels = rev(ext_KOs))),
               aes(n, KO, fill = cat)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = DEC_COL, name = sprintf("|z| >= %g in", EXT_Z_THR)) +
  labs(x = "# changed features", y = NULL, title = "Response decomposition (counts)") +
  ext_theme
ext_save(g02b, "02_decomposition", "decomposition_stacked_counts", 6.5, 0.16 * length(ext_KOs) + 1.6)

# ---- 02c: RNA support of protein changes vs r --------------------------------
rho2 <- cor(dec_ko$frac_prot_supported, dec_ko$pearson_r, method = "spearman", use = "complete.obs")
g02c <- ggplot(dec_ko, aes(frac_prot_supported, pearson_r)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey85", linewidth = 0.4) +
  geom_point(aes(fill = ko_class, size = n_prot_DE), shape = 21, stroke = 0.3) +
  ext_label(dec_ko, aes(frac_prot_supported, pearson_r, label = KO), size = 2) +
  scale_x_continuous(labels = scales::percent) +
  scale_size(range = c(1, 4), name = "# protein DE") +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = "Protein changes with concordant mRNA change", y = "Pearson r (MS vs seq)",
       title = "Concordance tracks transcriptional mode of action",
       subtitle = sprintf("Spearman rho = %.2f", rho2)) +
  ext_theme
ext_save(g02c, "02_decomposition", "proteinSupported_vs_r", 6.5, 4.8)

# ---- 02d: protein-only fraction by class -------------------------------------
g02d <- ggplot(dec_ko, aes(frac_prot_only, ko_class)) +
  geom_boxplot(aes(fill = ko_class), alpha = 0.3, outlier.shape = NA, width = 0.6) +
  geom_point(aes(fill = ko_class), shape = 21, size = 2, stroke = 0.3) +
  ext_label(dec_ko, aes(frac_prot_only, ko_class, label = KO), size = 2) +
  scale_fill_manual(values = KO_CLASS_COL, guide = "none") +
  scale_y_discrete(limits = rev(KO_CLASS_LVLS)) +
  scale_x_continuous(labels = scales::percent) +
  labs(x = "Protein changes WITHOUT mRNA change", y = NULL,
       title = "Post-transcriptional share by perturbed-gene class") +
  ext_theme
ext_save(g02d, "02_decomposition", "proteinOnly_fraction_byKOclass", 6.5, 0.4 * length(KO_CLASS_LVLS) + 1.8)

# ---- 02e: direction of protein-only changes -----------------------------------
g02e <- ggplot(po_dir %>% mutate(KO = factor(KO, levels = rev(ext_KOs))),
               aes(frac_up_prot_only - 0.5, KO, fill = ko_class)) +
  geom_col(width = 0.8) + geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_text(aes(label = ifelse(!is.na(binom_q) & binom_q < 0.05, "*", "")),
            hjust = ifelse(po_dir$frac_up_prot_only[match(rev(ext_KOs), po_dir$KO)] >= 0.5, -0.3, 1.3),
            size = 3, vjust = 0.75) +
  scale_x_continuous(labels = function(x) scales::percent(x + 0.5), limits = c(-0.55, 0.55)) +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = "Protein-only changes that go UP (stabilised)", y = NULL,
       title = "Stabilisation vs depletion among protein-only changes",
       subtitle = "centre = 50%; * binomial BH q < 0.05") +
  ext_theme
ext_save(g02e, "02_decomposition", "proteinOnly_direction", 6.5, 0.16 * length(ext_KOs) + 1.6)

# =============================================================================
# 03  On-target knockout check
# =============================================================================
pct_rank <- function(long, ko) {
  v <- long$value[long$KO == ko]; x <- long$value[long$KO == ko & long$symbol == ko]
  if (!length(x) || !length(v)) NA_real_ else mean(v <= x[1])
}
ont <- tibble(KO = ext_KOs) %>%
  left_join(prot_long %>% filter(symbol == KO) %>% select(KO, z_prot = value), by = "KO") %>%
  left_join(rna_long  %>% filter(symbol == KO) %>% select(KO, z_rna  = value), by = "KO") %>%
  mutate(pct_prot = vapply(KO, function(k) pct_rank(prot_long, k), numeric(1)),
         pct_rna  = vapply(KO, function(k) pct_rank(rna_long,  k), numeric(1))) %>%
  left_join(cor_stats %>% select(KO, pearson_r), by = "KO") %>% left_join(ko_class, by = "KO")
write.csv(ont, ext_out("03_on_target", "onTarget_perKO", "csv"), row.names = FALSE)
cat(sprintf("[03] target quantified: protein %d/%d, RNA %d/%d KOs.\n",
            sum(!is.na(ont$z_prot)), nrow(ont), sum(!is.na(ont$z_rna)), nrow(ont)))

ont_long <- ont %>% select(KO, Protein = z_prot, RNA = z_rna) %>%
  pivot_longer(-KO, names_to = "modality", values_to = "z") %>%
  mutate(KO = factor(KO, levels = rev(ext_KOs)),
         zc = pmax(pmin(z, COR_CAP), -COR_CAP))
g03a <- ggplot(ont_long, aes(zc, KO)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = -EXT_Z_THR, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_line(data = ont_long %>% filter(!is.na(z)), aes(group = KO), colour = "grey75", linewidth = 0.4) +
  geom_point(data = ont_long %>% filter(!is.na(z)), aes(colour = modality), size = 2) +
  geom_text(data = ont_long %>% filter(is.na(z)),
            aes(x = ifelse(modality == "Protein", 0.6, -0.6), label = paste(modality, "n.q.")),
            size = 1.8, colour = "grey50") +
  scale_colour_manual(values = c(Protein = "#eb6834", RNA = "#2a78d6"), name = NULL) +
  labs(x = "Target-gene log2FC-z in its own KO", y = NULL,
       title = "On-target knockout check",
       subtitle = "KOs ordered by MS-seq r; n.q. = target not quantified") +
  ext_theme
ext_save(g03a, "03_on_target", "onTarget_dumbbell", 5.8, 0.16 * length(ext_KOs) + 1.6)

g03b <- ont %>% select(KO, pearson_r, ko_class, Protein = z_prot, RNA = z_rna) %>%
  pivot_longer(c(Protein, RNA), names_to = "modality", values_to = "z") %>%
  filter(!is.na(z)) %>%
  { ggplot(., aes(z, pearson_r)) +
      geom_vline(xintercept = -EXT_Z_THR, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
      geom_point(aes(fill = ko_class), shape = 21, size = 2, stroke = 0.3) +
      ext_label(., aes(z, pearson_r, label = KO), size = 2) +
      scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
      facet_wrap(~ modality, scales = "free_x") +
      labs(x = "Target-gene z in its own KO", y = "Pearson r (MS vs seq)",
           title = "Does knockout efficiency explain concordance?") +
      ext_theme }
ext_save(g03b, "03_on_target", "onTarget_vs_r", 8.5, 4.2)

# =============================================================================
# 04  KO x KO similarity (do both modalities recover the same functional map?)
# =============================================================================
sim_p <- cor(Zp, use = "pairwise.complete.obs"); sim_r <- cor(Zr, use = "pairwise.complete.obs")
sim_p[!is.finite(sim_p)] <- 0; sim_r[!is.finite(sim_r)] <- 0
diag(sim_p) <- 1; diag(sim_r) <- 1
hc_ko  <- hclust(as.dist(1 - (sim_p + sim_r) / 2), method = "average")
ko_ord <- rownames(sim_p)[hc_ko$order]
ko_col_vec <- unname(KO_CLASS_COL[as.character(ko_class$ko_class[match(ko_ord, ko_class$KO)])])
nK <- length(ko_ord)

mir <- expand.grid(i = seq_len(nK), j = seq_len(nK)) %>%
  mutate(rowKO = ko_ord[i], colKO = ko_ord[j],
         val = case_when(j > i ~ sim_p[cbind(rowKO, colKO)],
                         j < i ~ sim_r[cbind(rowKO, colKO)],
                         TRUE  ~ NA_real_))
lim4 <- max(quantile(abs(mir$val), 0.98, na.rm = TRUE), 0.05)

ut_idx   <- which(upper.tri(sim_p), arr.ind = TRUE)
pairs_df <- tibble(KO1 = rownames(sim_p)[ut_idx[, 1]], KO2 = colnames(sim_p)[ut_idx[, 2]],
                   sim_prot = sim_p[ut_idx], sim_rna = sim_r[ut_idx])
mantel_r <- cor(pairs_df$sim_prot, pairs_df$sim_rna, method = "spearman")
set.seed(EXT_SEED)
mantel_null <- replicate(EXT_NPERM, {
  o <- sample(nK); Sr <- sim_r[o, o]; cor(sim_p[ut_idx], Sr[ut_idx], method = "spearman") })
mantel_p <- perm_p(mantel_null, mantel_r)
cat(sprintf("[04] Mantel (Spearman) protein vs RNA KO-similarity: r = %.2f, p = %s\n",
            mantel_r, fmt_p(mantel_p)))

g04a <- ggplot(mir, aes(factor(colKO, levels = ko_ord), factor(rowKO, levels = rev(ko_ord)), fill = val)) +
  geom_tile() +
  scale_fill_gradient2(low = "#1465AC", mid = "white", high = "#B31B21", midpoint = 0,
                       limits = c(-lim4, lim4), oob = scales::squish, na.value = "grey85",
                       name = "KO-KO r") +
  annotate("text", x = nK + 0.4, y = nK + 0.4, label = "Protein (MS)", hjust = 1, vjust = 1,
           fontface = "bold", size = 3) +
  annotate("text", x = 0.6, y = 0.6, label = "RNA (seq)", hjust = 0, vjust = 0,
           fontface = "bold", size = 3) +
  coord_fixed() +
  labs(x = NULL, y = NULL, title = "KO-KO response similarity",
       subtitle = sprintf("upper = protein, lower = RNA; Mantel rho = %.2f (p = %s); labels coloured by class",
                          mantel_r, fmt_p(mantel_p))) +
  ext_theme +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6, colour = ko_col_vec),
        axis.text.y = element_text(size = 6, colour = rev(ko_col_vec)))
suppressWarnings(ext_save(g04a, "04_KO_similarity", "KOsimilarity_mirrored_heatmap",
                          0.14 * nK + 2.6, 0.14 * nK + 1.6))

cl_of <- function(k) as.character(ko_class$ko_class[match(k, ko_class$KO)])
pairs_df <- pairs_df %>%
  mutate(c1 = cl_of(KO1), c2 = cl_of(KO2),
         same_class = c1 == c2 & c1 != "Other / unassigned",
         pair = paste(KO1, KO2, sep = "-"))
write.csv(pairs_df, ext_out("04_KO_similarity", "KOpair_similarity", "csv"), row.names = FALSE)

top_pairs <- bind_rows(
  pairs_df %>% slice_max(sim_prot + sim_rna, n = 6),
  pairs_df %>% slice_max(sim_prot - sim_rna, n = 4),
  pairs_df %>% slice_max(sim_rna - sim_prot, n = 4)) %>% distinct(pair, .keep_all = TRUE)
g04b <- ggplot(pairs_df, aes(sim_rna, sim_prot)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_abline(slope = 1, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(aes(colour = same_class), size = 1, alpha = 0.7) +
  ext_label(top_pairs, aes(sim_rna, sim_prot, label = pair), size = 2) +
  scale_colour_manual(values = c(`TRUE` = "#B31B21", `FALSE` = "grey60"),
                      labels = c(`TRUE` = "same class", `FALSE` = "different"), name = NULL) +
  labs(x = "KO-KO similarity, RNA (r)", y = "KO-KO similarity, protein (r)",
       title = "Pairwise KO similarity across modalities",
       subtitle = sprintf("Mantel rho = %.2f, p = %s", mantel_r, fmt_p(mantel_p))) +
  ext_theme
ext_save(g04b, "04_KO_similarity", "KOpair_similarity_scatter", 6, 5)

same_delta <- function(c1, c2, s) {
  sm <- c1 == c2 & c1 != "Other / unassigned"
  if (!any(sm) || all(sm)) NA_real_ else mean(s[sm]) - mean(s[!sm])
}
cl_vec <- cl_of(rownames(sim_p))
obs_dp <- same_delta(cl_vec[ut_idx[, 1]], cl_vec[ut_idx[, 2]], pairs_df$sim_prot)
obs_dr <- same_delta(cl_vec[ut_idx[, 1]], cl_vec[ut_idx[, 2]], pairs_df$sim_rna)
set.seed(EXT_SEED)
perm_d <- replicate(EXT_NPERM, {
  pc <- sample(cl_vec); c1 <- pc[ut_idx[, 1]]; c2 <- pc[ut_idx[, 2]]
  c(prot = same_delta(c1, c2, pairs_df$sim_prot), rna = same_delta(c1, c2, pairs_df$sim_rna)) })
p_same <- c(Protein = perm_p(perm_d["prot", ], obs_dp), RNA = perm_p(perm_d["rna", ], obs_dr))

same_long <- pairs_df %>% select(same_class, Protein = sim_prot, RNA = sim_rna) %>%
  pivot_longer(c(Protein, RNA), names_to = "modality", values_to = "sim") %>%
  mutate(grp = ifelse(same_class, "same class", "different class"))
p_lab <- tibble(modality = names(p_same),
                lab = sprintf("delta = %.3f\nperm p = %s", c(obs_dp, obs_dr), fmt_p(p_same)))
g04c <- ggplot(same_long, aes(grp, sim)) +
  geom_boxplot(aes(fill = grp), alpha = 0.35, outlier.shape = NA, width = 0.55) +
  geom_point(position = position_jitter(width = 0.15, seed = EXT_SEED), size = 0.5, alpha = 0.4) +
  geom_text(data = p_lab, aes(x = 1.5, y = Inf, label = lab), vjust = 1.2, size = 2.4, inherit.aes = FALSE) +
  scale_fill_manual(values = c("same class" = "#B31B21", "different class" = "grey60"), guide = "none") +
  facet_wrap(~ modality) +
  labs(x = NULL, y = "KO-KO similarity (r)", title = "Functional relationships recovered per modality",
       subtitle = "permutation of KO class labels") +
  ext_theme
ext_save(g04c, "04_KO_similarity", "sameClass_vs_different", 5.5, 4)

hc_p <- hclust(as.dist(1 - sim_p), "average"); hc_r <- hclust(as.dist(1 - sim_r), "average")
coph_r <- cor(cophenetic(hc_p), cophenetic(hc_r))
pdf(ext_out("04_KO_similarity", "KO_dendrograms_protein_vs_RNA"), width = 12, height = 5.5)
op <- par(mfrow = c(1, 2), mar = c(7, 4, 3, 1))
plot(hc_p, main = "Protein (Perturb-MS)", xlab = "", sub = "", cex = 0.6, ylab = "1 - r")
plot(hc_r, main = sprintf("RNA (Perturb-seq)   cophenetic r = %.2f", coph_r),
     xlab = "", sub = "", cex = 0.6, ylab = "1 - r")
par(op); dev.off()

# =============================================================================
# 05  Protein <-> RNA module preservation
#     Modules = genes co-varying across KO perturbations, defined in one modality
#     and tested in the other. Zsummary follows the WGCNA logic:
#       Zdensity  = mean(Z meanCor, Z propVarExplained)
#       Zconnect  = mean(Z cor.cor, Z cor.kME)
#       Zsummary  = (Zdensity + Zconnect) / 2
#     Z is computed against random gene sets of equal size.
# =============================================================================
# parameters (config.R): MOD_N_GENES, MOD_MIN_SIZE, MOD_DEEPSPLIT, MOD_K_FALLBACK,
#   MOD_NPERM, MOD_GROUP_MIN, MOD_CORUM_MIN, MOD_GROUP_MAXG, CORUM_FILE
MOD_GROUP_COL  <- c(if (exists("FD_GROUP_COL")) FD_GROUP_COL else
  setNames(grDevices::hcl.colors(length(GROUP_LVLS), "Dark 3"), GROUP_LVLS),
  "no enrichment" = "grey80")

corum <- if (file.exists(CORUM_FILE))
  read.csv(CORUM_FILE, stringsAsFactors = FALSE) %>%
  transmute(complex = trimws(complex), symbol = trimws(gene)) %>% distinct() else NULL

mod_pool <- rownames(Zp)[rowSums(!is.finite(Zp)) == 0 & rowSums(!is.finite(Zr)) == 0]
mod_pool <- mod_pool[apply(Zp[mod_pool, , drop = FALSE], 1, var) > 0 &
                       apply(Zr[mod_pool, , drop = FALSE], 1, var) > 0]
cat(sprintf("[05] %d genes complete in both modalities across %d KOs.\n", length(mod_pool), ncol(Zp)))

eig <- function(X) {
  Y <- t(scale(t(X))); Y[!is.finite(Y)] <- 0
  s <- svd(Y, nu = 0, nv = 1)
  me <- s$v[, 1]
  kme <- as.vector(cor(t(X), me))
  if (mean(kme, na.rm = TRUE) < 0) { me <- -me; kme <- -kme }
  list(me = me, kme = kme, pve = s$d[1]^2 / sum(s$d^2))
}
mod_stat <- function(g, Xref, Xtest, Cref, Ctest) {
  u  <- upper.tri(diag(length(g)))
  cr <- Cref[g, g][u]; ct <- Ctest[g, g][u]
  er <- eig(Xref[g, , drop = FALSE]); et <- eig(Xtest[g, , drop = FALSE])
  c(meanCor_ref  = mean(cr),
    meanCor_test = mean(sign(cr) * ct),
    pve_test     = et$pve,
    cor_cor      = suppressWarnings(cor(cr, ct)),
    cor_kME      = suppressWarnings(cor(er$kme, et$kme)))
}
detect_modules <- function(X) {
  C <- cor(t(X))
  h <- hclust(as.dist(1 - C), method = "average")
  if (have_dtc) {
    m <- dynamicTreeCut::cutreeDynamic(h, distM = 1 - C, deepSplit = MOD_DEEPSPLIT,
                                       minClusterSize = MOD_MIN_SIZE, verbose = 0)
  } else {
    m <- cutree(h, k = min(MOD_K_FALLBACK, nrow(X) - 1))
    tb <- table(m); m[m %in% as.integer(names(tb)[tb < MOD_MIN_SIZE])] <- 0
  }
  m <- as.integer(m); names(m) <- rownames(X)
  sz  <- sort(table(m[m > 0]), decreasing = TRUE)
  map <- setNames(seq_along(sz), names(sz))
  m2  <- ifelse(m > 0, map[as.character(m)], 0L); names(m2) <- names(m)
  list(modules = as.integer(m2) |> setNames(names(m)), C = C)
}
annot_module <- function(mods) {
  univ <- intersect(names(mods), cog_map$symbol)
  cm   <- cog_map %>% filter(symbol %in% univ)
  ids  <- setdiff(sort(unique(mods)), 0)
  bind_rows(lapply(ids, function(k) {
    g <- intersect(names(mods)[mods == k], univ)
    e <- cm %>% group_by(code) %>%
      summarise(K = n_distinct(symbol), x = sum(unique(symbol) %in% g), .groups = "drop") %>%
      mutate(p = phyper(x - 1, K, length(univ) - K, length(g), lower.tail = FALSE),
             fold = if (length(g)) (x / length(g)) / (K / length(univ)) else NA_real_) %>%
      arrange(p, desc(fold))
    cx <- NA_character_
    if (!is.null(corum)) {
      ov <- corum %>% filter(symbol %in% names(mods)[mods == k]) %>% count(complex, sort = TRUE)
      if (nrow(ov) && ov$n[1] >= 3) cx <- sprintf("%s (%d)", ov$complex[1], ov$n[1])
    }
    if (!nrow(e)) return(tibble(module = k, top_code = NA_character_, top_x = NA_real_,
                                top_fold = NA_real_, top_p = 1, top_complex = cx))
    tibble(module = k, top_code = e$code[1], top_x = e$x[1], top_fold = e$fold[1],
           top_p = e$p[1], top_complex = cx)
  })) %>%
    mutate(top_q = p.adjust(top_p, "BH"),
           annot = ifelse(top_q < 0.05, sprintf("M%d %s", module, top_code), sprintf("M%d", module)),
           annot_group = ifelse(top_q < 0.05, unname(COG_GROUP[top_code]), "no enrichment"),
           annot_name  = ifelse(top_q < 0.05, unname(COG_NAMES[top_code]), NA_character_))
}
module_preservation <- function(Xref_all, Xtest_all, ref_lab, test_lab) {
  vref  <- apply(Xref_all[mod_pool, , drop = FALSE], 1, var)
  genes <- names(sort(vref, decreasing = TRUE))[seq_len(min(MOD_N_GENES, length(vref)))]
  Xref  <- Xref_all[genes, , drop = FALSE]; Xtest <- Xtest_all[genes, , drop = FALSE]
  det   <- detect_modules(Xref)
  Cref  <- det$C; Ctest <- cor(t(Xtest)); mods <- det$modules
  ids   <- setdiff(sort(unique(mods)), 0)
  if (!length(ids)) { warning("No modules found for ", ref_lab); return(NULL) }
  obs   <- do.call(rbind, lapply(ids, function(k)
    mod_stat(names(mods)[mods == k], Xref, Xtest, Cref, Ctest)))
  sizes <- vapply(ids, function(k) sum(mods == k), integer(1))
  set.seed(EXT_SEED)
  null_cache <- list()
  for (s in unique(sizes))
    null_cache[[as.character(s)]] <- do.call(rbind, replicate(MOD_NPERM,
                                                              mod_stat(sample(genes, s), Xref, Xtest, Cref, Ctest), simplify = FALSE))
  zc <- c("meanCor_test", "pve_test", "cor_cor", "cor_kME")
  Z  <- do.call(rbind, lapply(seq_along(ids), function(i) {
    nl <- null_cache[[as.character(sizes[i])]]
    (obs[i, zc] - colMeans(nl[, zc], na.rm = TRUE)) / apply(nl[, zc], 2, sd, na.rm = TRUE) }))
  colnames(Z) <- paste0("Z_", zc)
  tab <- tibble(direction = sprintf("%s modules -> tested in %s", ref_lab, test_lab),
                ref = ref_lab, module = ids, size = sizes) %>%
    bind_cols(as_tibble(obs)) %>% bind_cols(as_tibble(Z)) %>%
    mutate(Zdensity = (Z_meanCor_test + Z_pve_test) / 2,
           Zconnect = (Z_cor_cor + Z_cor_kME) / 2,
           Zsummary = (Zdensity + Zconnect) / 2) %>%
    left_join(annot_module(mods), by = "module")
  list(table = tab, modules = mods, genes = genes)
}

pres_PR <- tryCatch(module_preservation(Zp, Zr, "Protein", "RNA"), error = function(e) { message("[05] P->R failed: ", conditionMessage(e)); NULL })
pres_RP <- tryCatch(module_preservation(Zr, Zp, "RNA", "Protein"), error = function(e) { message("[05] R->P failed: ", conditionMessage(e)); NULL })
pres_all <- bind_rows(pres_PR$table, pres_RP$table)

if (nrow(pres_all)) {
  write.csv(pres_all, ext_out("05_module_preservation", "module_preservation_stats", "csv"), row.names = FALSE)
  mod_membership <- bind_rows(
    if (!is.null(pres_PR)) tibble(defined_in = "Protein", symbol = names(pres_PR$modules), module = pres_PR$modules),
    if (!is.null(pres_RP)) tibble(defined_in = "RNA",     symbol = names(pres_RP$modules), module = pres_RP$modules))
  write.csv(mod_membership, ext_out("05_module_preservation", "module_membership", "csv"), row.names = FALSE)
  
  # ---- 05a: Zsummary vs size ---------------------------------------------------
  g05a <- ggplot(pres_all, aes(size, Zsummary)) +
    annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 2, fill = "grey93") +
    geom_hline(yintercept = 2,  linetype = "dashed", colour = "grey55", linewidth = 0.3) +
    geom_hline(yintercept = 10, linetype = "dashed", colour = "grey25", linewidth = 0.3) +
    geom_point(aes(fill = annot_group), shape = 21, size = 2.6, stroke = 0.3) +
    ext_label(pres_all, aes(size, Zsummary, label = annot), size = 2.1) +
    scale_x_log10() +
    scale_fill_manual(values = MOD_GROUP_COL, name = "Top COG enrichment", na.value = "grey80") +
    facet_wrap(~ direction) +
    labs(x = "Module size (genes)", y = "Preservation Zsummary",
         title = "Protein-RNA module preservation",
         subtitle = "modules = gene co-variation across KOs; Z vs random gene sets of equal size\nZ < 2 not preserved, 2-10 moderate, > 10 strong (WGCNA convention)") +
    ext_theme
  ext_save(g05a, "05_module_preservation", "Zsummary_vs_size", 9.5, 4.6)
  
  # ---- 05b: density in reference vs test ----------------------------------------
  g05b <- ggplot(pres_all, aes(meanCor_ref, meanCor_test)) +
    geom_abline(slope = 1, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_point(aes(fill = annot_group, size = size), shape = 21, stroke = 0.3) +
    ext_label(pres_all, aes(meanCor_ref, meanCor_test, label = annot), size = 2) +
    scale_size(range = c(1.5, 5), name = "genes") +
    scale_fill_manual(values = MOD_GROUP_COL, name = "Top COG enrichment", na.value = "grey80") +
    facet_wrap(~ direction) +
    labs(x = "Mean intra-module r, defining modality", y = "Mean intra-module r, other modality",
         title = "Module coherence lost / kept across modalities") +
    ext_theme
  ext_save(g05b, "05_module_preservation", "density_ref_vs_test", 9.5, 4.6)
  
  # ---- 05c: module overlap protein-defined vs RNA-defined -----------------------
  if (!is.null(pres_PR) && !is.null(pres_RP)) {
    common <- intersect(names(pres_PR$modules), names(pres_RP$modules))
    a <- pres_PR$modules[common]; b <- pres_RP$modules[common]
    keep <- a > 0 & b > 0; a <- a[keep]; b <- b[keep]
    ari <- function(x, y) {
      tb <- table(x, y); s2 <- function(v) sum(choose(v, 2))
      e <- s2(rowSums(tb)) * s2(colSums(tb)) / choose(sum(tb), 2)
      (s2(tb) - e) / ((s2(rowSums(tb)) + s2(colSums(tb))) / 2 - e)
    }
    ari_val <- if (length(a) > 2) ari(a, b) else NA_real_
    jac <- expand.grid(pm = sort(unique(a)), rm = sort(unique(b))) %>%
      rowwise() %>%
      mutate(inter = sum(a == pm & b == rm), union = sum(a == pm | b == rm),
             jaccard = ifelse(union > 0, inter / union, NA_real_)) %>% ungroup()
    lab_p <- setNames(pres_PR$table$annot, pres_PR$table$module)
    lab_r <- setNames(pres_RP$table$annot, pres_RP$table$module)
    jac <- jac %>% mutate(pm_lab = factor(lab_p[as.character(pm)], levels = rev(lab_p)),
                          rm_lab = factor(lab_r[as.character(rm)], levels = lab_r))
    write.csv(jac, ext_out("05_module_preservation", "module_overlap_jaccard", "csv"), row.names = FALSE)
    g05c <- ggplot(jac, aes(rm_lab, pm_lab, fill = jaccard)) +
      geom_tile(colour = "white", linewidth = 0.3) +
      geom_text(aes(label = ifelse(inter > 0, inter, "")), size = 2) +
      scale_fill_gradient(low = "white", high = "#B31B21", name = "Jaccard") +
      labs(x = "RNA-defined modules", y = "Protein-defined modules",
           title = "Do protein and RNA find the same modules?",
           subtitle = sprintf("genes assigned in both (n = %d); ARI = %.2f; numbers = shared genes",
                              length(a), ari_val)) +
      ext_theme + theme(axis.text.x = element_text(angle = 60, hjust = 1))
    ext_save(g05c, "05_module_preservation", "module_overlap_heatmap",
             0.35 * length(unique(b)) + 3.5, 0.3 * length(unique(a)) + 2.2)
  }
  
  # ---- 05d / 05e: module eigengenes per KO in both modalities --------------------
  module_eigengenes <- function(res) {
    if (is.null(res)) return(NULL)
    mods <- res$modules; ids <- setdiff(sort(unique(mods)), 0)
    lab  <- setNames(res$table$annot, res$table$module)
    bind_rows(lapply(ids, function(k) {
      g <- names(mods)[mods == k]
      ep <- eig(Zp[g, , drop = FALSE]); er <- eig(Zr[g, , drop = FALSE])
      tibble(defined_in = res$table$ref[1], module = k, annot = lab[[as.character(k)]],
             KO = colnames(Zp), Protein = as.vector(scale(ep$me)), RNA = as.vector(scale(er$me)),
             me_r = cor(ep$me, er$me))
    }))
  }
  eg_all <- bind_rows(module_eigengenes(pres_PR), module_eigengenes(pres_RP))
  write.csv(eg_all, ext_out("05_module_preservation", "module_eigengenes_perKO", "csv"), row.names = FALSE)
  
  for (src in unique(eg_all$defined_in)) {
    eg <- eg_all %>% filter(defined_in == src)
    mod_lvls <- eg %>% distinct(module, annot) %>% arrange(desc(module)) %>% pull(annot)
    eg_long <- eg %>% pivot_longer(c(Protein, RNA), names_to = "modality", values_to = "eigengene") %>%
      mutate(KO = factor(KO, levels = ko_ord), annot = factor(annot, levels = mod_lvls),
             modality = paste(modality, "eigengene"))
    g05d <- ggplot(eg_long, aes(KO, annot, fill = eigengene)) +
      geom_tile(colour = "white", linewidth = 0.2) +
      scale_fill_gradient2(low = "#1465AC", mid = "white", high = "#B31B21", midpoint = 0,
                           limits = c(-2.5, 2.5), oob = scales::squish, name = "eigengene (z)") +
      facet_wrap(~ modality, ncol = 1) +
      labs(x = NULL, y = sprintf("%s-defined modules", src),
           title = sprintf("Module activity per KO (%s-defined modules)", src),
           subtitle = "KOs in KO-similarity order (section 04); labels coloured by KO class") +
      ext_theme +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6, colour = ko_col_vec))
    suppressWarnings(ext_save(g05d, "05_module_preservation", sprintf("eigengene_heatmap_%sDefined", src),
                              0.14 * nK + 3.5, 2 * (0.22 * length(mod_lvls) + 0.6) + 1.6))
  }
  
  me_df <- eg_all %>% distinct(defined_in, module, annot, me_r) %>%
    left_join(pres_all %>% select(ref, module, Zsummary, annot_group), by = c("defined_in" = "ref", "module"))
  g05e <- ggplot(me_df, aes(me_r, reorder(paste(defined_in, annot, sep = ": "), me_r), fill = annot_group)) +
    geom_col(width = 0.75) + geom_vline(xintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = MOD_GROUP_COL, name = "Top COG enrichment", na.value = "grey80") +
    facet_grid(defined_in ~ ., scales = "free_y", space = "free_y") +
    labs(x = "Protein vs RNA eigengene correlation across KOs", y = NULL,
         title = "Module-level MS-seq concordance",
         subtitle = "does the module respond to the same KOs in both modalities?") +
    ext_theme
  ext_save(g05e, "05_module_preservation", "eigengene_concordance_perModule",
           6.5, 0.2 * nrow(me_df) + 1.8)
}

# ---- 05f: annotation-group coherence (COG classes, CORUM complexes) ---------
grp_list <- list(); grp_src <- character()
for (cd in intersect(CODE_ORDER, unique(cog_map$code))) {
  g <- intersect(cog_map$symbol[cog_map$code == cd], mod_pool)
  if (length(g) >= MOD_GROUP_MIN) { nm <- COG_NAMES[[cd]]; grp_list[[nm]] <- g; grp_src[nm] <- "COG class" }
}
if (!is.null(corum)) {
  cl_split <- split(corum$symbol, corum$complex)
  for (nm in names(cl_split)) {
    g <- intersect(cl_split[[nm]], mod_pool)
    if (length(g) >= MOD_CORUM_MIN) { grp_list[[nm]] <- g; grp_src[nm] <- "CORUM complex" }
  }
}
mean_pair <- function(X, g) { C <- cor(t(X[g, , drop = FALSE])); mean(C[upper.tri(C)], na.rm = TRUE) }
coh_null <- list()
set.seed(EXT_SEED)
coh <- bind_rows(lapply(names(grp_list), function(nm) {
  g <- grp_list[[nm]]; if (length(g) > MOD_GROUP_MAXG) g <- sample(g, MOD_GROUP_MAXG)
  s <- length(g)
  out <- tibble(group = nm, source = grp_src[[nm]], n_genes = length(grp_list[[nm]]), n_used = s)
  for (md in c("prot", "rna")) {
    X <- if (md == "prot") Zp else Zr
    key <- paste(md, s)
    if (is.null(coh_null[[key]]))
      coh_null[[key]] <<- replicate(MOD_NPERM, mean_pair(X, sample(mod_pool, s)))
    nl <- coh_null[[key]]; o <- mean_pair(X, g)
    out[[paste0("coh_", md)]]    <- o
    out[[paste0("excess_", md)]] <- o - mean(nl)
    out[[paste0("z_", md)]]      <- (o - mean(nl)) / sd(nl)
  }
  out
}))
if (nrow(coh)) {
  coh <- coh %>% mutate(prot_minus_rna = excess_prot - excess_rna)
  write.csv(coh, ext_out("05_module_preservation", "group_coherence_prot_vs_rna", "csv"), row.names = FALSE)
  coh_lab <- bind_rows(coh %>% slice_max(prot_minus_rna, n = 8),
                       coh %>% slice_min(prot_minus_rna, n = 5),
                       coh %>% filter(source == "COG class")) %>% distinct(group, .keep_all = TRUE)
  g05f <- ggplot(coh, aes(excess_rna, excess_prot)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_abline(slope = 1, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_point(aes(colour = source, size = n_genes), alpha = 0.7) +
    ext_label(coh_lab, aes(excess_rna, excess_prot, label = stringr::str_trunc(group, 40)), size = 2) +
    scale_colour_manual(values = c("COG class" = "#1baf7a", "CORUM complex" = "#7b3294"), name = NULL) +
    scale_size(range = c(0.8, 4), name = "genes") +
    labs(x = "Excess co-variation across KOs, RNA", y = "Excess co-variation across KOs, protein",
         title = "Which functional groups move together in each modality?",
         subtitle = "mean pairwise r within group minus random gene sets of equal size\nabove diagonal = more coherent at protein level") +
    ext_theme
  ext_save(g05f, "05_module_preservation", "group_coherence_scatter", 7, 5.5)
  
  g05g <- ggplot(coh, aes(prot_minus_rna, source, fill = source)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_boxplot(alpha = 0.35, outlier.shape = NA, width = 0.5) +
    geom_point(position = position_jitter(height = 0.12, seed = EXT_SEED), size = 0.8, alpha = 0.6) +
    scale_fill_manual(values = c("COG class" = "#1baf7a", "CORUM complex" = "#7b3294"), guide = "none") +
    labs(x = "Excess coherence, protein - RNA", y = NULL,
         title = "Protein-level coherence advantage by group type") +
    ext_theme
  ext_save(g05g, "05_module_preservation", "group_coherence_delta_box", 5.5, 2.6)
}

# =============================================================================
# 06  Gene-level RNA-protein correlation across perturbations
# =============================================================================
# parameters (config.R): HALFLIFE_FILE

gene_r <- paired %>% filter(KO %in% ext_KOs) %>% group_by(symbol) %>%
  filter(dplyr::n() >= EXT_MIN_KO) %>%
  summarise(n_KO = dplyr::n(),
            r = suppressWarnings(cor(value_prot, value_rna)),
            sd_prot = sd(value_prot), sd_rna = sd(value_rna),
            mean_abs_prot = mean(abs(value_prot)), mean_abs_rna = mean(abs(value_rna)),
            .groups = "drop") %>%
  filter(is.finite(r)) %>%
  mutate(dyn = sqrt(sd_prot * sd_rna))
write.csv(gene_r, ext_out("06_gene_level", "perGene_r_acrossKOs", "csv"), row.names = FALSE)

g06a <- ggplot(gene_r, aes(r)) +
  geom_histogram(bins = 60, fill = "grey70", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = median(gene_r$r), colour = "#B31B21", linewidth = 0.6) +
  labs(x = "Per-gene RNA-protein r across KOs", y = "Genes",
       title = "Per-gene concordance across perturbations",
       subtitle = sprintf("%d genes; median r = %.2f", nrow(gene_r), median(gene_r$r))) +
  ext_theme
ext_save(g06a, "06_gene_level", "perGene_r_histogram", 5, 3.5)

gene_r_cog <- gene_r %>%
  inner_join(cog_map, by = "symbol", relationship = "many-to-many") %>%
  mutate(category = unname(COG_NAMES[code]),
         group = factor(unname(COG_GROUP[code]), levels = GROUP_LVLS))
cat_keep <- gene_r_cog %>% count(category) %>% filter(n >= 10) %>% pull(category)
gene_r_cog <- gene_r_cog %>% filter(category %in% cat_keep)
if (nrow(gene_r_cog)) {
  kw6 <- tryCatch(kruskal.test(r ~ factor(category), data = gene_r_cog)$p.value, error = function(e) NA_real_)
  cat_lv6 <- gene_r_cog %>% group_by(category) %>% summarise(m = median(r), .groups = "drop") %>%
    arrange(m) %>% pull(category)
  g06b <- ggplot(gene_r_cog %>% mutate(category = factor(category, levels = cat_lv6)),
                 aes(r, category, fill = group)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = median(gene_r$r), colour = "#B31B21", linetype = "dashed", linewidth = 0.3) +
    geom_violin(scale = "width", alpha = 0.45, linewidth = 0.2) +
    geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", linewidth = 0.25) +
    scale_fill_manual(values = MOD_GROUP_COL, name = NULL) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, 40)) +
    labs(x = "Per-gene RNA-protein r across KOs", y = NULL,
         title = "Per-gene concordance by COG class",
         subtitle = sprintf("red dashed = overall median; Kruskal-Wallis p = %s", fmt_p(kw6))) +
    ext_theme + theme(legend.position = "bottom")
  ext_save(g06b, "06_gene_level", "perGene_r_byCOG", 7.5, 0.3 * length(cat_lv6) + 2.2)
}

gene_r <- gene_r %>% mutate(dyn_bin = factor(dplyr::ntile(dyn, 10)))
rho6 <- cor(gene_r$dyn, gene_r$r, method = "spearman")
g06c <- ggplot(gene_r, aes(dyn_bin, r)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_boxplot(fill = "#2a78d6", alpha = 0.35, outlier.size = 0.3, linewidth = 0.3) +
  labs(x = "Response dynamic range across KOs (decile of sqrt(SD_prot x SD_rna))",
       y = "Per-gene RNA-protein r",
       title = "Concordance needs a response to correlate",
       subtitle = sprintf("Spearman rho = %.2f", rho6)) +
  ext_theme
ext_save(g06c, "06_gene_level", "perGene_r_vs_dynamicRange", 5.5, 3.8)

if (!is.null(corum)) {
  gene_r <- gene_r %>% mutate(complex_member = symbol %in% corum$symbol)
  wp6 <- tryCatch(wilcox.test(r ~ complex_member, data = gene_r)$p.value, error = function(e) NA_real_)
  g06d <- ggplot(gene_r, aes(ifelse(complex_member, "CORUM complex subunit", "other"), r)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_violin(aes(fill = complex_member), alpha = 0.4, scale = "width") +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    scale_fill_manual(values = c(`TRUE` = "#7b3294", `FALSE` = "grey70"), guide = "none") +
    labs(x = NULL, y = "Per-gene RNA-protein r", title = "Complex subunits are buffered at protein level?",
         subtitle = sprintf("Wilcoxon p = %s", fmt_p(wp6))) +
    ext_theme
  ext_save(g06d, "06_gene_level", "perGene_r_complexMembership", 4, 3.8)
}

if (file.exists(HALFLIFE_FILE)) {
  hl <- read.csv(HALFLIFE_FILE, stringsAsFactors = FALSE) %>%
    transmute(symbol = trimws(gene), half_life = suppressWarnings(as.numeric(half_life))) %>%
    filter(is.finite(half_life)) %>% group_by(symbol) %>%
    summarise(half_life = median(half_life), .groups = "drop")
  gh <- gene_r %>% inner_join(hl, by = "symbol") %>% mutate(hl_bin = factor(dplyr::ntile(half_life, 5)))
  if (nrow(gh) > 20) {
    rho_hl <- cor(gh$half_life, gh$r, method = "spearman")
    g06e <- ggplot(gh, aes(hl_bin, r)) +
      geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
      geom_boxplot(fill = "#eb6834", alpha = 0.35, outlier.size = 0.3) +
      labs(x = "Protein half-life quintile (1 = shortest)", y = "Per-gene RNA-protein r",
           title = "Turnover and RNA-protein concordance",
           subtitle = sprintf("n = %d genes; Spearman rho = %.2f", nrow(gh), rho_hl)) +
      ext_theme
    ext_save(g06e, "06_gene_level", "perGene_r_byHalfLifeQuintile", 4.8, 3.8)
  }
}

# =============================================================================
# 07  Known-substrate / discordant-feature showcase
#     Expected substrates: SUBSTRATE_LIST in config.R (also SHOWCASE_KO, EXT_N_AUTO).
# =============================================================================

showcase <- if (length(SHOWCASE_KO)) intersect(SHOWCASE_KO, ext_KOs) else
  unique(c(head(ext_KOs, 3), intersect(names(SUBSTRATE_LIST), ext_KOs), tail(ext_KOs, 3)))
known_df <- bind_rows(lapply(names(SUBSTRATE_LIST), function(k)
  tibble(KO = k, symbol = SUBSTRATE_LIST[[k]])))

sc <- paired %>% filter(KO %in% showcase) %>%
  mutate(x = pmax(pmin(value_rna, COR_CAP), -COR_CAP), y = pmax(pmin(value_prot, COR_CAP), -COR_CAP))
lab_known <- sc %>% semi_join(known_df, by = c("KO", "symbol"))
lab_auto  <- sc %>% filter(abs(value_rna) < EXT_Z_FLAT) %>% group_by(KO) %>%
  slice_max(abs(value_prot), n = EXT_N_AUTO, with_ties = FALSE) %>% ungroup() %>%
  anti_join(lab_known, by = c("KO", "symbol"))
r_lab7 <- cor_stats %>% filter(KO %in% showcase) %>% mutate(lab = sprintf("r = %.2f", pearson_r))
fac7 <- function(d) d %>% mutate(KO = factor(KO, levels = showcase))

g07a <- ggplot(fac7(sc), aes(x, y)) +
  annotate("rect", xmin = -EXT_Z_FLAT, xmax = EXT_Z_FLAT, ymin = EXT_Z_THR, ymax = Inf,
           fill = "#eb6834", alpha = 0.10) +
  annotate("rect", xmin = -EXT_Z_FLAT, xmax = EXT_Z_FLAT, ymin = -Inf, ymax = -EXT_Z_THR,
           fill = "#eb6834", alpha = 0.10) +
  geom_hline(yintercept = 0, linetype = "dotdash", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype = "dotdash", linewidth = 0.25) +
  geom_point(size = 0.4, colour = "grey60", alpha = 0.5) +
  geom_point(data = fac7(lab_auto), size = 1, colour = "grey20") +
  geom_point(data = fac7(lab_known), size = 1.6, colour = "#B31B21") +
  ext_label(fac7(lab_auto),  aes(x, y, label = symbol), size = 1.9, colour = "grey25") +
  ext_label(fac7(lab_known), aes(x, y, label = symbol), size = 2.2, colour = "#B31B21", fontface = "bold") +
  geom_text(data = fac7(r_lab7), aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.3,
            size = 2.4, inherit.aes = FALSE) +
  facet_wrap(~ KO, scales = "free", ncol = 3) +
  labs(x = "RNA log2FC-z (Perturb-seq)", y = "Protein log2FC-z (Perturb-MS)",
       title = "Protein-only responses: known substrates / partners and top discordant features",
       subtitle = sprintf("orange zone = |protein z| >= %g with |RNA z| < %g; red = expected substrates (SUBSTRATE_LIST); black = top %d auto",
                          EXT_Z_THR, EXT_Z_FLAT, EXT_N_AUTO)) +
  ext_theme
ext_save(g07a, "07_substrates", "showcase_quadrants", 10, 3.2 * ceiling(length(showcase) / 3) + 1)

sub_genes <- intersect(unique(known_df$symbol), unique(paired$symbol))
if (length(sub_genes)) {
  sh7 <- paired %>% filter(symbol %in% sub_genes, KO %in% ext_KOs) %>%
    select(symbol, KO, Protein = value_prot, RNA = value_rna) %>%
    pivot_longer(c(Protein, RNA), names_to = "modality", values_to = "z") %>%
    mutate(KO = factor(KO, levels = ext_KOs), symbol = factor(symbol, levels = rev(sub_genes)))
  mark7 <- known_df %>% filter(KO %in% ext_KOs, symbol %in% sub_genes) %>%
    tidyr::crossing(modality = c("Protein", "RNA")) %>%
    mutate(KO = factor(KO, levels = ext_KOs), symbol = factor(symbol, levels = rev(sub_genes)))
  g07b <- ggplot(sh7, aes(KO, symbol, fill = z)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_point(data = mark7, aes(KO, symbol), shape = 0, size = 2.2, inherit.aes = FALSE) +
    scale_fill_gradient2(low = "#1465AC", mid = "white", high = "#B31B21", midpoint = 0,
                         limits = c(-4, 4), oob = scales::squish, name = "log2FC-z") +
    facet_wrap(~ modality, ncol = 1) +
    labs(x = "KO (ordered by MS-seq r)", y = NULL,
         title = "Expected substrates / partners across all KOs",
         subtitle = "squares = KO for which the gene is listed in SUBSTRATE_LIST") +
    ext_theme + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
  ext_save(g07b, "07_substrates", "substrate_heatmap_allKO",
           0.14 * length(ext_KOs) + 3, 2 * (0.18 * length(sub_genes) + 0.6) + 1.6)
}

prot_only_tbl <- paired %>% filter(KO %in% ext_KOs,
                                   abs(value_prot) >= EXT_Z_THR, abs(value_rna) < EXT_Z_FLAT) %>%
  arrange(KO, desc(abs(value_prot))) %>%
  left_join(known_df %>% mutate(expected = TRUE), by = c("KO", "symbol")) %>%
  mutate(expected = !is.na(expected))
write.csv(prot_only_tbl, ext_out("07_substrates", "proteinOnly_features_allKO", "csv"), row.names = FALSE)

# =============================================================================
# 08  KO-specificity of concordance + optional noise ceiling
#     r(protein KO_i, RNA KO_j): if the diagonal is not above the off-diagonal,
#     "concordance" reflects a generic shared response, not KO-specific biology.
# =============================================================================
# parameters (config.R): SPLITHALF_FILE

Xpr <- cor(Zp, Zr, use = "pairwise.complete.obs")      # rows = protein KO, cols = RNA KO
spec <- tibble(KO = ext_KOs,
               r_self = diag(Xpr),
               r_offdiag_mean = vapply(seq_along(ext_KOs), function(i) mean(Xpr[i, -i], na.rm = TRUE), numeric(1)),
               r_offdiag_sd   = vapply(seq_along(ext_KOs), function(i) sd(Xpr[i, -i], na.rm = TRUE), numeric(1)),
               r_offdiag_q95  = vapply(seq_along(ext_KOs), function(i) quantile(Xpr[i, -i], 0.95, na.rm = TRUE), numeric(1)),
               self_rank      = vapply(seq_along(ext_KOs), function(i) rank(-Xpr[i, ], ties.method = "min")[i], numeric(1))) %>%
  mutate(spec_z = (r_self - r_offdiag_mean) / r_offdiag_sd) %>%
  left_join(ko_class, by = "KO")
top1 <- mean(spec$self_rank == 1)
cat(sprintf("[08] protein profile best-matches its own RNA profile in %d/%d KOs (chance ~ %.0f%%).\n",
            sum(spec$self_rank == 1), nrow(spec), 100 / nrow(spec)))
write.csv(spec, ext_out("08_specificity_noise", "KO_specificity", "csv"), row.names = FALSE)

xpr_long <- as.data.frame(as.table(Xpr)) %>% setNames(c("prot_KO", "rna_KO", "r")) %>%
  mutate(prot_KO = factor(prot_KO, levels = rev(ko_ord)), rna_KO = factor(rna_KO, levels = ko_ord),
         self = as.character(prot_KO) == as.character(rna_KO))
lim8 <- max(quantile(abs(xpr_long$r), 0.98, na.rm = TRUE), 0.05)
g08a <- ggplot(xpr_long, aes(rna_KO, prot_KO, fill = r)) +
  geom_tile() +
  geom_tile(data = filter(xpr_long, self), fill = NA, colour = "black", linewidth = 0.4) +
  scale_fill_gradient2(low = "#1465AC", mid = "white", high = "#B31B21", midpoint = 0,
                       limits = c(-lim8, lim8), oob = scales::squish, name = "r") +
  coord_fixed() +
  labs(x = "RNA profile of KO (Perturb-seq)", y = "Protein profile of KO (Perturb-MS)",
       title = "Cross-modal KO x KO correlation",
       subtitle = sprintf("boxed diagonal = matched KO; self is best match in %d/%d KOs",
                          sum(spec$self_rank == 1), nrow(spec))) +
  ext_theme +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6, colour = ko_col_vec),
        axis.text.y = element_text(size = 6, colour = rev(ko_col_vec)))
suppressWarnings(ext_save(g08a, "08_specificity_noise", "crossModal_KOxKO_heatmap",
                          0.14 * nK + 2.6, 0.14 * nK + 1.8))

g08b <- ggplot(spec %>% mutate(KO = factor(KO, levels = rev(ext_KOs))), aes(y = KO)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_segment(aes(x = r_offdiag_mean - r_offdiag_sd, xend = r_offdiag_q95, yend = KO),
               colour = "grey75", linewidth = 1.6) +
  geom_point(aes(x = r_offdiag_mean), colour = "grey40", size = 1.4) +
  geom_point(aes(x = r_self, fill = ko_class), shape = 21, size = 2.3, stroke = 0.3) +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = "Pearson r", y = NULL,
       title = "Matched-KO concordance vs unmatched pairs",
       subtitle = "coloured = matched (protein KO vs its own RNA KO); grey dot = mean unmatched; bar = mean-SD .. 95th pct") +
  ext_theme
ext_save(g08b, "08_specificity_noise", "selfVsOffdiag_perKO", 6.8, 0.16 * length(ext_KOs) + 1.6)

g08c <- ggplot(spec, aes(spec_z, r_self)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 2, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(aes(fill = ko_class), shape = 21, size = 2.2, stroke = 0.3) +
  ext_label(spec, aes(spec_z, r_self, label = KO), size = 2) +
  scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
  labs(x = "Specificity z (matched r vs unmatched distribution)", y = "Matched r",
       title = "KO-specific vs generic concordance") +
  ext_theme
ext_save(g08c, "08_specificity_noise", "specificity_vs_r", 6.5, 4.8)

if (file.exists(SPLITHALF_FILE)) {
  shf <- read.csv(SPLITHALF_FILE, check.names = FALSE, stringsAsFactors = FALSE)
  sbr <- function(r) ifelse(is.finite(r) & r > 0, 2 * r / (1 + r), NA_real_)   # Spearman-Brown
  rel <- bind_rows(lapply(ext_KOs, function(k) {
    cols <- paste0(c("Protein_zA_", "Protein_zB_", "RNA_zA_", "RNA_zB_"), k)
    if (!all(cols %in% names(shf))) return(NULL)
    v <- lapply(shf[cols], function(x) suppressWarnings(as.numeric(x)))
    tibble(KO = k,
           rel_prot = sbr(cor(v[[1]], v[[2]], use = "complete.obs")),
           rel_rna  = sbr(cor(v[[3]], v[[4]], use = "complete.obs")))
  }))
  if (nrow(rel)) {
    rel <- rel %>% left_join(cor_stats %>% select(KO, pearson_r), by = "KO") %>%
      left_join(ko_class, by = "KO") %>%
      mutate(ceiling = sqrt(rel_prot * rel_rna), r_disattenuated = pearson_r / ceiling)
    write.csv(rel, ext_out("08_specificity_noise", "noiseCeiling_perKO", "csv"), row.names = FALSE)
    g08d <- ggplot(rel %>% mutate(KO = factor(KO, levels = rev(ext_KOs))), aes(y = KO)) +
      geom_segment(aes(x = pearson_r, xend = ceiling, yend = KO), colour = "grey75", linewidth = 1) +
      geom_point(aes(x = ceiling), shape = "|", size = 3) +
      geom_point(aes(x = pearson_r, fill = ko_class), shape = 21, size = 2.2, stroke = 0.3) +
      scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
      labs(x = "Pearson r", y = NULL, title = "Observed concordance vs noise ceiling",
           subtitle = "| = sqrt(rel_MS x rel_seq), split-half reliability (Spearman-Brown corrected)") +
      ext_theme
    ext_save(g08d, "08_specificity_noise", "noiseCeiling_dumbbell", 6.5, 0.16 * nrow(rel) + 1.6)
    g08e <- ggplot(rel, aes(ceiling, pearson_r)) +
      geom_abline(slope = 1, linetype = "dashed", colour = "grey60") +
      geom_point(aes(fill = ko_class), shape = 21, size = 2.2, stroke = 0.3) +
      ext_label(rel, aes(ceiling, pearson_r, label = KO), size = 2) +
      scale_fill_manual(values = KO_CLASS_COL, name = "Perturbed-gene class") +
      labs(x = "Noise ceiling", y = "Observed r",
           title = "How much of the gap is measurement noise?",
           subtitle = sprintf("median disattenuated r = %.2f", median(rel$r_disattenuated, na.rm = TRUE))) +
      ext_theme
    ext_save(g08e, "08_specificity_noise", "noiseCeiling_scatter", 6, 4.8)
  } else message("[08] ", SPLITHALF_FILE, " found but no KO had all four split-half columns.")
} else {
  message("[08] Noise ceiling skipped. To enable: split each KO's cells (and NTC cells) into two random ",
          "halves per modality, recompute log2FC-z per half, and save ", SPLITHALF_FILE,
          " with columns gene, Protein_zA_<KO>, Protein_zB_<KO>, RNA_zA_<KO>, RNA_zB_<KO>.")
}

# =============================================================================
# 09  Per-KO summary, dashboard, assembled candidate panels
# =============================================================================
ko_summary <- cor_stats %>% select(KO, n_genes = n, pearson_r, spearman_rho) %>%
  left_join(ko_class, by = "KO") %>%
  left_join(st %>% select(KO, S_primary, resid_r), by = "KO") %>%
  left_join(dec_ko %>% select(KO, n_prot_DE, n_rna_DE, frac_prot_supported, frac_prot_only), by = "KO") %>%
  left_join(po_dir %>% select(KO, frac_up_prot_only), by = "KO") %>%
  left_join(ont %>% select(KO, target_z_prot = z_prot, target_z_rna = z_rna), by = "KO") %>%
  left_join(spec %>% select(KO, r_offdiag_mean, spec_z, self_rank), by = "KO")
write.csv(ko_summary, ext_out("09_summary", "KO_summary_table", "csv"), row.names = FALSE)

DASH_METRICS <- c(pearson_r = "MS-seq r", resid_r = "Residual r\n(strength-corr.)",
                  S_primary = "Strength", frac_prot_supported = "Protein DE\nRNA-supported",
                  frac_prot_only = "Protein-only\nshare", frac_up_prot_only = "Protein-only\n% up",
                  target_z_prot = "Target z\nprotein", target_z_rna = "Target z\nRNA",
                  spec_z = "Specificity z")
dash <- ko_summary %>% select(KO, all_of(names(DASH_METRICS))) %>%
  pivot_longer(-KO, names_to = "metric", values_to = "value") %>%
  group_by(metric) %>%
  mutate(scaled = { s <- sd(value, na.rm = TRUE); if (is.finite(s) && s > 0) (value - mean(value, na.rm = TRUE)) / s else 0 }) %>%
  ungroup() %>%
  mutate(KO = factor(KO, levels = rev(ext_KOs)),
         metric = factor(DASH_METRICS[metric], levels = DASH_METRICS),
         txt = ifelse(is.na(value), "", ifelse(abs(value) >= 10, sprintf("%.0f", value), sprintf("%.2f", value))))
g09a <- ggplot(dash, aes(metric, KO, fill = scaled)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = txt), size = 1.8) +
  scale_fill_gradient2(low = "#1465AC", mid = "white", high = "#B31B21", midpoint = 0,
                       limits = c(-2.5, 2.5), oob = scales::squish, na.value = "grey90",
                       name = "column z") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Per-KO dashboard (rows ordered by MS-seq r)") +
  ext_theme + theme(axis.text.x = element_text(size = 6.5))
ext_save(g09a, "09_summary", "KO_dashboard", 8, 0.16 * length(ext_KOs) + 2)
ext_save(with_strip(g09a, rev(ext_KOs), w = 0.035), "09_summary", "KO_dashboard_withClassStrip",
         9.5, 0.16 * length(ext_KOs) + 2)

if (have_patch) {
  # Box 1: "Correlation is impacted by functions"
  box1_list <- list(g01b, g01c, g02c, g02d)
  if (exists("pA")) box1_list <- c(box1_list, list(pA))   # gene-function panel from v2.2.0
  box1 <- patchwork::wrap_plots(box1_list, ncol = 2) +
    patchwork::plot_annotation(tag_levels = "a",
                               title = "Correlation is impacted by function")
  ext_save(box1, "09_summary", "BOX1_correlation_by_function", 13, 4.6 * ceiling(length(box1_list) / 2))
  
  # Box 2: "Protein-RNA module preservation"
  box2_list <- list()
  if (exists("g05a")) box2_list <- c(box2_list, list(g05a))
  if (exists("g05f")) box2_list <- c(box2_list, list(g05f))
  box2_list <- c(box2_list, list(g04b, g04c))
  box2 <- patchwork::wrap_plots(box2_list, ncol = 2) +
    patchwork::plot_annotation(tag_levels = "a",
                               title = "Protein-RNA module preservation")
  ext_save(box2, "09_summary", "BOX2_module_preservation", 14, 5 * ceiling(length(box2_list) / 2))
}

writeLines(c(
  sprintf("strength_metric\t%s", EXT_STRENGTH_PRIMARY),
  sprintf("z_standardised_per_KO\t%s", z_is_std),
  sprintf("strength_R2\t%.4f", r2_s),
  sprintf("strength_spearman_rho\t%.4f", rho_s),
  sprintf("KWp_raw_r_by_KOclass\t%.4g", kw0),
  sprintf("KWp_resid_r_by_KOclass\t%.4g", kw1),
  sprintf("mantel_rho_KOsim\t%.4f", mantel_r),
  sprintf("mantel_p\t%.4g", mantel_p),
  sprintf("cophenetic_r_dendrograms\t%.4f", coph_r),
  sprintf("sameClass_delta_prot\t%.4f\tp=%.4g", obs_dp, p_same[["Protein"]]),
  sprintf("sameClass_delta_rna\t%.4f\tp=%.4g", obs_dr, p_same[["RNA"]]),
  sprintf("self_best_match_fraction\t%.4f", top1),
  sprintf("median_perGene_r\t%.4f", median(gene_r$r)),
  sprintf("n_modules_protein\t%d", if (!is.null(pres_PR)) nrow(pres_PR$table) else 0L),
  sprintf("n_modules_rna\t%d", if (!is.null(pres_RP)) nrow(pres_RP$table) else 0L)),
  ext_out("09_summary", "key_stats", "tsv"))

cat(sprintf("Extensions v2.3.0 complete. Outputs in %s\n", EXT_OUTDIR))
# =============================================================================