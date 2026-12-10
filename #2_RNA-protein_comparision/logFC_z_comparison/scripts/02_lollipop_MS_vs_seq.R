# =============================================================================
# 02_lollipop_MS_vs_seq.R
#
# Per-KO MS-seq concordance (Pearson r, protein vs RNA logFC_z) as lollipop plots.
# Run after 01_scProtein_scRNA_v2.3.0.R, which writes the input table.
#
# Input : <COR_OUTDIR>/Correlation_MS_vs_seq_stats.csv
# Output: <COR_OUTDIR>/Per_KO_MS_seq_concordance_lollipop.pdf    vertical, coloured by p
#         <COR_OUTDIR>/Per_KO_MS_seq_concordance_lollipopv2.pdf  horizontal, coloured by p
#         <COR_OUTDIR>/Per_KO_MS_seq_concordance_lollipopv3.pdf  horizontal, grey, shorter
# (COR_OUTDIR and LOLLIPOP_SIG_P are set in config.R)
#
# Run (from any folder):
#   Rscript scripts/02_lollipop_MS_vs_seq.R
#   Rscript scripts/02_lollipop_MS_vs_seq.R --config my_config.R --outdir output/my_run
# =============================================================================
suppressPackageStartupMessages(library(ggplot2))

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
lp_out <- function(name) file.path(COR_OUTDIR, name)

stats_file <- lp_out("Correlation_MS_vs_seq_stats.csv")
if (!file.exists(stats_file))
  stop(stats_file, " not found. Run scripts/01_scProtein_scRNA_v2.3.0.R first.")
df <- read.csv(stats_file)

# Order KOs by Pearson r (highest at top), flag significance
sig_lab <- sprintf("p < %g", LOLLIPOP_SIG_P)
df$KO  <- reorder(df$KO, df$pearson_r)
df$sig <- ifelse(df$pearson_p < LOLLIPOP_SIG_P, sig_lab, "n.s.")

# ---- vertical, coloured by significance ---------------------------------------
p <- ggplot(df, aes(x = pearson_r, y = KO)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = pearson_r, yend = KO),
               colour = "grey70", linewidth = 0.6) +
  geom_point(aes(colour = sig), size = 2.8) +
  scale_colour_manual(values = setNames(c("#1f77b4", "grey55"), c(sig_lab, "n.s.")),
                      name = NULL) +
  labs(x = "Pearson r (protein vs RNA logFC_z)",
       y = "KO",
       title = "Per-KO MS-seq concordance") +
  theme_classic(base_size = 11) +
  theme(axis.text.y = element_text(size = 8),
        legend.position = c(0.85, 0.1))

ggsave(lp_out("Per_KO_MS_seq_concordance_lollipop.pdf"), p, width = 5, height = 8)

# ---- horizontal, coloured by significance (v2) --------------------------------
p <- ggplot(df, aes(x = KO, y = pearson_r)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_segment(aes(xend = KO, y = 0, yend = pearson_r),
               colour = "grey70", linewidth = 0.6) +
  geom_point(aes(colour = sig), size = 2.8) +
  scale_colour_manual(values = setNames(c("#1f77b4", "grey55"), c(sig_lab, "n.s.")),
                      name = NULL) +
  labs(x = "KO",
       y = "Pearson r (protein vs RNA logFC_z)",
       title = "Per-KO MS-seq concordance") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(size = 8, angle = 90, hjust = 1, vjust = 0.5),
        legend.position = c(0.08, 0.85))

ggsave(lp_out("Per_KO_MS_seq_concordance_lollipopv2.pdf"), p, width = 10, height = 4.5)

# ---- horizontal, all grey, shorter (v3) ---------------------------------------
p <- ggplot(df, aes(x = KO, y = pearson_r)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_segment(aes(xend = KO, y = 0, yend = pearson_r),
               colour = "grey70", linewidth = 0.6) +
  geom_point(aes(colour = sig), size = 2.8) +
  scale_colour_manual(values = setNames(c("grey55", "grey55"), c(sig_lab, "n.s.")),
                      name = NULL) +
  labs(x = "KO",
       y = "Pearson r (protein vs RNA logFC_z)",
       title = "Per-KO MS-seq concordance") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(size = 8, angle = 90, hjust = 1, vjust = 0.5),
        legend.position = c(0.08, 0.85))

ggsave(lp_out("Per_KO_MS_seq_concordance_lollipopv3.pdf"), p, width = 10, height = 3.5)
cat(sprintf("Lollipop plots written to %s\n", COR_OUTDIR))
