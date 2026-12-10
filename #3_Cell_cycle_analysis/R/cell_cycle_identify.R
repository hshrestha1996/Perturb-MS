##################################################################################
## Cell-cycle phase assignment: Perturb-MS (protein) and Perturb-seq (RNA)   v5.0
##
## Shared analysis code. Do not run this file directly: run one of the entry scripts,
## which set ROOT (the repository folder), read the matching settings file and then
## source this file.
##   scripts/01_cell_cycle_phase_SCP.R  settings config/identify_SCP.R  -> output/cell_cycle_SCP_v5.0.0/
##   scripts/02_cell_cycle_phase_RNA.R  settings config/identify_RNA.R  -> output/cell_cycle_RNA_v5.0.2/
## The code below the settings is identical for both modalities (it was
## cell_cycle_identify_v5.0.0.R and cell_cycle_identify_RNA_v5.0.0.R before).
##
## WORKFLOW
##  1. Load data      protein: UniProt -> gene, keep proteins quantified in >= 75% of
##                    cells, min-impute | RNA: log-normalize
##  2. Markers        Seurat cc.genes.updated.2019 (2 alias errors fixed) + additions
##                    -> marker coherence QC on non-imputed data -> final marker list
##  3. Module scores  AddModuleScore, computed once; both rules below use the same scores
##  4. Phase calls    a. Seurat rule (reference): G1 if both scores < 0, else the larger
##                    b. Approach 4: scores as z relative to NTC; two cut-offs calibrated
##                       on NTC cells only, to FACS fractions; same rule for every cell
##                         t : cycling if max(zS, zG2M) > t   (NTC G1 fraction  = FACS G1)
##                         b : G2M if zG2M - zS > b           (NTC S:G2M split  = FACS)
##  5. Test           primary   : Wilcoxon on S and G2M scores, UBE2L3 vs NTC (no cut-offs)
##                    secondary : phase fractions, Fisher's exact, bootstrap 95% CI with
##                                cut-offs re-calibrated in every resample
##  6. Robustness     FACS gating +/- 5 and 10 points, control-feature seeds, detection
##                    depth, Seurat rule
##  7. Validation     held-out proteins vs abundance-matched random sets (protein only)
##  8. KO screen      every KO vs NTC (Fig 3, Fig S4)
##  +  Figure 1 v2    alternative layout of Figure 1
##
## OUTPUTS (folder output/cell_cycle_<data_tag>_<version_tag>/)
##  Fig1_phase_assignment       main figure: score plane, phase fractions, score test
##  Figv2_phase_assignment      Figure 1, alternative layout
##  Fig2_heldout_validation     held-out protein validation (protein only)
##  Fig3_KO_screen              KO screen vs NTC
##  FigS1_marker_QC             marker coherence QC
##  FigS2_robustness            FACS gating, seeds, depth, Seurat rule
##  FigS3_progression           histones / APC/C substrates across S -> G2M (protein only)
##  FigS4_KO_screen_QC          KO screen calibration
##  cell_phase_*.csv            per-cell calls and scores (Phase, s.score, g2m.score, ...)
##  Table*.csv, *_stats.csv, *_sourcedata_*.csv, *_caption.txt, methods_draft_*.txt,
##  sessionInfo_*.txt
##
## Uses R/marker_coherence_qc.R.
##################################################################################
############# load the packages  ########
library(Seurat)
library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)

##################################################################################
## DERIVED SETTINGS
## The settings you may edit are in config/identify_<data_tag>.R, which the entry
## script reads before this file.
##################################################################################
if (!exists("ROOT") || !exists("data_type"))
  stop("Run scripts/01_cell_cycle_phase_SCP.R or scripts/02_cell_cycle_phase_RNA.R, not this file.")
qc_file    <- file.path(ROOT, "R", "marker_coherence_qc.R")

tag        <- paste0(data_tag, "_", version_tag)
out_dir    <- file.path(ROOT, "output", paste0("cell_cycle_", tag)); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out        <- function(f) file.path(out_dir, f)
lv         <- c("G1", "S", "G2M")
phase_cols <- c(G1 = "#4C72B0", S = "#DD8452", G2M = "#55A868")
grp_cols   <- setNames(c("#8C8C8C", "#C44E52"), c(ref_group, test_group))
base       <- 7                    # figure base font size (pt)
use_cairo  <- capabilities("cairo")
pdf_dev    <- if (use_cairo) cairo_pdf else "pdf"
stopifnot(data_type %in% c("protein", "RNA"), abs(sum(facs_ntc) - 1) < 1e-6)

## ---- input files must be present (see input/readme.txt) ----
in_files <- c(expr_file, meta_file, if (data_type == "protein") uniprot_file)
if (any(!file.exists(in_files)))
  stop("Input file(s) not found:\n  ", paste(in_files[!file.exists(in_files)], collapse = "\n  "),
       "\nSee input/readme.txt for where to obtain them.")
cat(sprintf("Data: %s | output folder: %s\n", data_type, out_dir))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 1. Load data
##################################################################################
exp.mat <- read.table(file = expr_file, header = TRUE, sep = ",", row.names = 1,
                      check.names = FALSE, stringsAsFactors = FALSE)

if (data_type == "protein") {
  ## ---- UniProt accession -> gene symbol ----
  uniprot <- read.csv(uniprot_file, check.names = FALSE, stringsAsFactors = FALSE)
  gene_of <- setNames(trimws(sub(";.*", "", uniprot[["Gene Names (primary)"]])), uniprot[["Entry"]])
  acc <- sub("^(sp|tr)\\|([^|]+)\\|.*", "\\2", rownames(exp.mat))  # sp|P12345|NAME -> P12345
  acc <- sub(";.*", "", acc)                                        # protein group -> first accession
  acc <- sub("-\\d+$", "", acc)                                     # isoform P12345-2 -> P12345
  gene <- gene_of[acc]
  cat(sprintf("Mapped %d of %d proteins to genes\n", sum(!is.na(gene) & gene != ""), length(gene)))
  gene[is.na(gene) | gene == ""] <- rownames(exp.mat)[is.na(gene) | gene == ""]   # unmapped: keep accession

  ## several accessions -> same gene: keep the row with the most quantified values
  ord <- order(rowSums(!is.na(exp.mat)), decreasing = TRUE)
  exp.mat <- exp.mat[ord, ]; gene <- gene[ord]
  keep <- !duplicated(gene)
  exp.mat <- exp.mat[keep, ]; rownames(exp.mat) <- gene[keep]
  exp.mat_all <- exp.mat                                            # unfiltered, for held-out validation

  ## ---- missingness filter and imputation ----
  exp.mat <- exp.mat[rowMeans(is.na(exp.mat)) <= max_missing, ]
  exp.mat_imputed <- if (impute == "cell_min") {
    apply(exp.mat, 2, function(x) { x[is.na(x)] <- min(x, na.rm = TRUE); x })      # lowest protein in that cell
  } else {
    t(apply(exp.mat, 1, function(x) { x[is.na(x)] <- min(x, na.rm = TRUE); x }))   # lowest value of that protein
  }
  obj <- CreateSeuratObject(counts = as.matrix(exp.mat_imputed))
  LayerData(obj, assay = "RNA", layer = "data") <- LayerData(obj, assay = "RNA", layer = "counts")
  detected <- !is.na(exp.mat)
} else {
  obj <- CreateSeuratObject(counts = as.matrix(exp.mat))
  if (rna_input == "counts") {
    obj <- NormalizeData(obj, verbose = FALSE)
  } else {
    LayerData(obj, assay = "RNA", layer = "data") <- LayerData(obj, assay = "RNA", layer = "counts")
  }
  exp.mat     <- as.matrix(LayerData(obj, layer = "data"))
  exp.mat_all <- exp.mat
  detected    <- exp.mat > 0
}
cells <- colnames(obj)
n_det <- colSums(detected)[cells]                                   # features detected per cell
cat(sprintf("%s: %d features x %d cells | impute = %s\n", data_type, nrow(obj), length(cells),
            if (data_type == "protein") impute else "none"))

## ---- cell annotation ----
meta <- read.csv(meta_file, row.names = 1, check.names = FALSE)
tg   <- setNames(as.character(meta[cells, group_col]), cells)
ref_cells  <- cells[which(tg == ref_group)]
test_cells <- cells[which(tg == test_group)]
cat(sprintf("Annotated cells: %d of %d | %s: %d | %s: %d\n", sum(!is.na(tg)), length(cells),
            ref_group, length(ref_cells), test_group, length(test_cells)))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 2. Markers: reference lists -> coherence QC -> final list
##################################################################################
s.genes <- cc.genes.updated.2019$s.gene
s.genes[s.genes == "POLR1B"] <- "RPA2"      # alias error in cc.genes.updated.2019
s.genes[s.genes == "MRPL36"] <- "BRIP1"     # alias error in cc.genes.updated.2019
g2m.genes <- cc.genes.updated.2019$g2m.gene

# Additional S-phase and G2/M-phase markers
s.genes   <- unique(c(s.genes,   "MCM2", "MCM3", "DNMT1", "LIG1", "RPA1", "RPA2", "DHFR"))
g2m.genes <- unique(c(g2m.genes, "BUB1B", "KIF4A", "SMC2", "NCAPG", "NCAPH", "KPNA2"))
stopifnot(length(intersect(s.genes, g2m.genes)) == 0)

s.use   <- intersect(s.genes,   rownames(obj))
g2m.use <- intersect(g2m.genes, rownames(obj))
cat(sprintf("Markers quantified: S %d/%d | G2M %d/%d\n",
            length(s.use), length(s.genes), length(g2m.use), length(g2m.genes)))

## ---- coherence QC on non-imputed data ----
source(qc_file)
qc <- marker_coherence_qc(exp.mat, s.use, g2m.use, seed = seed_score)
print(qc$summary)
plot_marker_qc(qc, out(sprintf("FigS1_marker_QC_%s.pdf", tag)))

m <- as.matrix(exp.mat[c(s.use, g2m.use), ])
marker.stats <- data.frame(protein = c(s.use, g2m.use),
                           phase = rep(c("S", "G2M"), c(length(s.use), length(g2m.use))),
                           mean = rowMeans(m, na.rm = TRUE), sd = apply(m, 1, sd, na.rm = TRUE),
                           detection = rowMeans(detected[c(s.use, g2m.use), , drop = FALSE]))
marker.stats <- merge(marker.stats, qc$markers, by = c("protein", "phase"))
marker.stats <- marker.stats[order(match(marker.stats$phase, c("S", "G2M")), -marker.stats$r_own), ]
write.csv(marker.stats, out(sprintf("TableS1_marker_QC_%s.csv", tag)), row.names = FALSE)

s.use   <- qc$keep$S
g2m.use <- qc$keep$G2M
write.csv(data.frame(protein = c(s.use, g2m.use), phase = rep(c("S", "G2M"), c(length(s.use), length(g2m.use)))),
          out("cc_markers_used.csv"), row.names = FALSE)
cat(sprintf("Markers kept after QC: S %d | G2M %d\n", length(s.use), length(g2m.use)))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 3-4a. Module scores + original Seurat rule
## Seurat::CellCycleScoring runs AddModuleScore; approach 4 reuses these exact scores,
## so the two methods differ only in the decision rule.
##################################################################################
obj <- Seurat::CellCycleScoring(obj, s.features = s.use, g2m.features = g2m.use,
                                ctrl = ctrl_n, nbin = nbin_n, seed = seed_score, set.ident = FALSE)
raw4 <- cbind(S = obj$S.Score, G2M = obj$G2M.Score); rownames(raw4) <- cells
phase_seurat <- setNames(as.character(obj$Phase), cells)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 4b. Approach 4: NTC-referenced scores, cut-offs calibrated to FACS on NTC only
##################################################################################
## ---- helpers ----
fr  <- function(x) prop.table(table(factor(x, levels = lv)))
std <- function(M, ref) sweep(sweep(M, 2, colMeans(ref), "-"), 2, apply(ref, 2, sd), "/")
calibrate_to_facs <- function(s, g, facs) {
  m <- pmax(s, g)
  t <- unname(quantile(m, facs[["G1"]]))
  d <- (g - s)[m > t]
  b <- unname(quantile(d, 1 - facs[["G2M"]] / (facs[["S"]] + facs[["G2M"]])))
  list(t = t, b = b)
}
assign_phase  <- function(s, g, p) ifelse(pmax(s, g) <= p$t, "G1", ifelse(g - s > p$b, "G2M", "S"))
module_scores <- function(seed) {
  o <- AddModuleScore(obj, features = list(s.use, g2m.use), name = "CCseed_",
                      ctrl = ctrl_n, nbin = nbin_n, seed = seed)
  cbind(S = o$CCseed_1, G2M = o$CCseed_2)
}

## ---- standardize to NTC, calibrate on NTC, assign every cell ----
z         <- std(raw4, raw4[ref_cells, ])
cc_params <- calibrate_to_facs(z[ref_cells, "S"], z[ref_cells, "G2M"], facs_ntc)
phase4    <- setNames(assign_phase(z[, "S"], z[, "G2M"], cc_params), cells)
cat(sprintf("Calibrated cut-offs: t = %.3f (cycling), b = %.3f (G2M vs S)\n", cc_params$t, cc_params$b))

frac_tab <- rbind(facs_ntc[lv], fr(phase4[ref_cells]), fr(phase4[test_cells]))
rownames(frac_tab) <- c("FACS", ref_group, test_group)
print(round(frac_tab, 3))

## ---- per-cell table (column names as before, so the notebook still reads it) ----
merged_meta <- data.frame(cell = cells, meta[cells, , drop = FALSE],
                          Phase = phase4, s.score = z[, "S"], g2m.score = z[, "G2M"],
                          Phase_seurat = phase_seurat, s.module = raw4[, "S"], g2m.module = raw4[, "G2M"],
                          n_detected = n_det, check.names = FALSE)
write.csv(merged_meta, out(sprintf("cell_phase_%s.csv", tag)), row.names = FALSE)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 5. UBE2L3 vs NTC
##################################################################################
sc2 <- data.frame(group = factor(tg[c(ref_cells, test_cells)], c(ref_group, test_group)),
                  S = z[c(ref_cells, test_cells), "S"], G2M = z[c(ref_cells, test_cells), "G2M"],
                  Phase = factor(phase4[c(ref_cells, test_cells)], lv))
w_s   <- wilcox.test(S   ~ group, data = sc2, exact = FALSE)$p.value     # primary, threshold-free
w_g2m <- wilcox.test(G2M ~ group, data = sc2, exact = FALSE)$p.value     # primary, threshold-free
cnt   <- table(sc2$group, sc2$Phase)
f_p   <- fisher.test(cnt[, colSums(cnt) > 0, drop = FALSE])$p.value     # secondary
cat(sprintf("Wilcoxon S p = %.3g | Wilcoxon G2M p = %.3g | Fisher (phase) p = %.3g\n", w_s, w_g2m, f_p))

## bootstrap: resample NTC and UBE2L3, re-standardize and re-calibrate on the
## resampled NTC each time -> CIs include the uncertainty of the cut-offs
set.seed(seed_score)
boot <- t(replicate(n_boot, {
  r  <- raw4[sample(ref_cells,  replace = TRUE), , drop = FALSE]
  u  <- raw4[sample(test_cells, replace = TRUE), , drop = FALSE]
  zr <- std(r, r); zu <- std(u, r)
  p  <- calibrate_to_facs(zr[, "S"], zr[, "G2M"], facs_ntc)
  fu <- as.numeric(fr(assign_phase(zu[, "S"], zu[, "G2M"], p)))
  c(fu, fu - as.numeric(fr(assign_phase(zr[, "S"], zr[, "G2M"], p))))
}))
colnames(boot) <- c(paste0("test_", lv), paste0("delta_", lv))

## ---- phase-fraction table (both rules) ----
binom_row <- function(ph, cc, method, levs = lv) {
  k <- as.vector(table(factor(ph[cc], levs))); n <- length(cc)
  ci <- t(sapply(k, function(x) binom.test(x, n)$conf.int))
  data.frame(method = method, group = unname(tg[cc[1]]), Phase = levs, n_group = n, n_phase = k,
             prop = k / n, binom_lo = ci[, 1], binom_hi = ci[, 2])
}
lv_s <- c(lv, setdiff(unique(phase_seurat), lv))                     # Seurat can also return "Undecided"
cnt_s <- table(factor(tg[c(ref_cells, test_cells)], c(ref_group, test_group)), factor(phase_seurat[c(ref_cells, test_cells)], lv_s))
f_p_seurat <- fisher.test(cnt_s[, colSums(cnt_s) > 0, drop = FALSE])$p.value
phase_frac <- rbind(binom_row(phase4, ref_cells, "Approach 4"), binom_row(phase4, test_cells, "Approach 4"),
                    binom_row(phase_seurat, ref_cells, "Seurat rule", lv_s), binom_row(phase_seurat, test_cells, "Seurat rule", lv_s))
phase_frac$fisher_p <- ifelse(phase_frac$method == "Approach 4", f_p, f_p_seurat)
a4_test <- phase_frac$method == "Approach 4" & phase_frac$group == test_group
phase_frac$boot_lo <- phase_frac$boot_hi <- phase_frac$delta <- phase_frac$delta_lo <- phase_frac$delta_hi <- NA
phase_frac$boot_lo[a4_test]  <- apply(boot[, paste0("test_", lv)], 2, quantile, 0.025)
phase_frac$boot_hi[a4_test]  <- apply(boot[, paste0("test_", lv)], 2, quantile, 0.975)
phase_frac$delta[a4_test]    <- as.numeric(fr(phase4[test_cells]) - fr(phase4[ref_cells]))
phase_frac$delta_lo[a4_test] <- apply(boot[, paste0("delta_", lv)], 2, quantile, 0.025)
phase_frac$delta_hi[a4_test] <- apply(boot[, paste0("delta_", lv)], 2, quantile, 0.975)
write.csv(phase_frac, out(sprintf("Table_phase_fractions_%s.csv", tag)), row.names = FALSE)
print(phase_frac[a4_test, c("Phase", "prop", "boot_lo", "boot_hi", "delta", "delta_lo", "delta_hi")], digits = 3)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE 1: phase assignment and UBE2L3 effect
##################################################################################
fmt_p   <- function(p) ifelse(p < 1e-4, sprintf("%.1e", p), sprintf("%.2g", p))
pct_str <- function(x) paste(sprintf("%s %.0f%%", lv, 100 * as.numeric(fr(x))), collapse = "   ")
t_cut   <- cc_params$t; b_cut <- cc_params$b
highlight_groups <- c(ref_group, test_group)

d <- data.frame(cell = cells, S = z[, "S"], G2M = z[, "G2M"], Phase = factor(phase4, lv),
                group = tg, stringsAsFactors = FALSE)

## ---- decision regions and boundaries ----
xr <- range(d$S) + c(-0.3, 0.3); yr <- range(d$G2M) + c(-0.3, 0.3)
gr <- expand.grid(S = seq(xr[1], xr[2], length.out = 300), G2M = seq(yr[1], yr[2], length.out = 300))
gr$Phase <- factor(assign_phase(gr$S, gr$G2M, cc_params), lv)
bl <- data.frame(x = c(xr[1], t_cut), xend = c(t_cut, t_cut), y = c(t_cut, yr[1]), yend = c(t_cut, t_cut))
st <- if (b_cut >= 0) c(t_cut - b_cut, t_cut) else c(t_cut, t_cut + b_cut)
xe <- min(xr[2], yr[2] - b_cut)
dl <- data.frame(x = st[1], y = st[2], xend = xe, yend = xe + b_cut)

sc_theme <- theme_bw(base_size = base) +
  theme(panel.grid = element_blank(), aspect.ratio = 0.85,
        plot.title = element_text(size = base, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = base - 1, hjust = 0.5),
        plot.tag = element_text(face = "bold", size = base + 2))
base_layers <- list(
  geom_raster(data = gr, aes(S, G2M, fill = Phase), alpha = 0.10, inherit.aes = FALSE, show.legend = FALSE),
  geom_segment(data = bl, aes(x = x, xend = xend, y = y, yend = yend), linetype = "dashed",
               linewidth = 0.3, colour = "grey30", inherit.aes = FALSE),
  geom_segment(data = dl, aes(x = x, xend = xend, y = y, yend = yend), linetype = "dashed",
               linewidth = 0.3, colour = "grey30", inherit.aes = FALSE),
  scale_fill_manual(values = phase_cols),
  coord_cartesian(xlim = xr, ylim = yr, expand = FALSE),
  labs(x = sprintf("S score (z, relative to %s)", ref_group), y = sprintf("G2/M score (z, relative to %s)", ref_group)))

## ---- (a) all cells ----
pa <- ggplot() + base_layers +
  geom_point(data = d, aes(S, G2M, colour = Phase), size = 0.5, alpha = 0.75) +
  scale_colour_manual(values = phase_cols, name = "Assigned phase", drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  labs(title = sprintf("All cells (n = %d)", nrow(d)), subtitle = pct_str(d$Phase), tag = "a") +
  sc_theme

## ---- (b, c) highlighted groups ----
hl_panel <- function(g, tag) {
  h <- d[d$group %in% g, ]
  ggplot() + base_layers +
    geom_point(data = d, aes(S, G2M), colour = "grey82", size = 0.4) +
    geom_point(data = h, aes(S, G2M, fill = Phase), shape = 21, colour = "black", stroke = 0.25, size = 1.3) +
    guides(fill = "none") +
    labs(title = sprintf("%s cells (n = %d)", g, nrow(h)), subtitle = pct_str(h$Phase), tag = tag) +
    sc_theme
}
hl_plots <- lapply(seq_along(highlight_groups), function(i) hl_panel(highlight_groups[i], letters[i + 1]))
n_top    <- 1 + length(hl_plots)

## ---- (d) proportions with exact binomial CIs and bootstrap CI of the change ----
bar <- phase_frac[phase_frac$method == "Approach 4", ]
bar$group <- factor(bar$group, c(ref_group, test_group)); bar$Phase <- factor(bar$Phase, lv)
delta <- bar[bar$group == test_group, c("Phase", "delta", "delta_lo", "delta_hi")]
delta$y   <- tapply(bar$binom_hi, bar$Phase, max)[as.character(delta$Phase)] + 0.04
delta$lab <- sprintf("%+.0f pts\n(%+.0f to %+.0f)", 100 * delta$delta, 100 * delta$delta_lo, 100 * delta$delta_hi)
grp_lab <- sprintf("%s (n = %d)", c(ref_group, test_group), c(length(ref_cells), length(test_cells)))

pc <- ggplot(bar, aes(Phase, prop, fill = group)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_errorbar(aes(ymin = binom_lo, ymax = binom_hi), position = position_dodge(0.75), width = 0.18, linewidth = 0.3) +
  geom_text(data = delta, aes(Phase, y, label = lab), inherit.aes = FALSE, vjust = 0,
            size = (base - 1) / ggplot2::.pt, lineheight = 0.9) +
  scale_fill_manual(values = grp_cols, labels = grp_lab, name = NULL) +
  scale_y_continuous(labels = percent, breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(ylim = c(0, max(delta$y) + 0.15)) +
  labs(x = "Assigned phase", y = "Cells", tag = letters[n_top + 1],
       subtitle = sprintf("Fisher's exact test, %s vs %s: p = %s", test_group, ref_group, fmt_p(f_p))) +
  theme_classic(base_size = base) +
  theme(legend.position = "top", plot.subtitle = element_text(size = base - 1, hjust = 0.5),
        plot.tag = element_text(face = "bold", size = base + 2))

## ---- (e) threshold-free score comparison ----
sl <- rbind(data.frame(score = "S score",    group = sc2$group, value = sc2$S),
            data.frame(score = "G2/M score", group = sc2$group, value = sc2$G2M))
sl$score <- factor(sl$score, c("S score", "G2/M score"))
wl <- data.frame(score = factor(c("S score", "G2/M score"), levels(sl$score)),
                 lab = sprintf("Wilcoxon p = %s", fmt_p(c(w_s, w_g2m))))
pe <- ggplot(sl, aes(group, value)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.2) +
  geom_violin(aes(fill = group), colour = NA, alpha = 0.35, scale = "width", width = 0.8) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  geom_point(aes(colour = group), position = position_jitter(width = 0.08, height = 0, seed = 1),
             size = 0.6, alpha = 0.75) +
  geom_text(data = wl, aes(x = 1.5, y = Inf, label = lab), vjust = 1.4,
            size = (base - 1) / ggplot2::.pt, inherit.aes = FALSE) +
  facet_wrap(~ score) +
  scale_fill_manual(values = grp_cols, guide = "none") +
  scale_colour_manual(values = grp_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = NULL, y = sprintf("Module score (z, relative to %s)", ref_group), tag = letters[n_top + 2]) +
  theme_classic(base_size = base) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        plot.tag = element_text(face = "bold", size = base + 2))

## ---- assemble and save ----
fig1_prefix <- out(sprintf("Fig1_phase_assignment_%s", tag))
top    <- wrap_plots(c(list(pa), hl_plots), nrow = 1, guides = "collect") & theme(legend.position = "bottom")
bottom <- wrap_plots(pc, pe, nrow = 1, widths = c(1, 1.15))
fig1   <- wrap_plots(top, bottom, ncol = 1, heights = c(1.1, 1))
ggsave(paste0(fig1_prefix, ".pdf"), fig1, width = 180, height = 160, units = "mm", device = pdf_dev)
ggsave(paste0(fig1_prefix, ".png"), fig1, width = 180, height = 160, units = "mm", dpi = 600, bg = "white")
print(fig1)

write.csv(d, paste0(fig1_prefix, "_sourcedata_cells.csv"), row.names = FALSE)
write.csv(as.data.frame(boot), paste0(fig1_prefix, "_sourcedata_bootstrap.csv"), row.names = FALSE)
write.csv(data.frame(cut_t = t_cut, cut_b = b_cut, t(facs_ntc[lv]), wilcoxon_S_p = w_s, wilcoxon_G2M_p = w_g2m,
                     fisher_p = f_p, n_ref = length(ref_cells), n_test = length(test_cells), n_boot = n_boot),
          paste0(fig1_prefix, "_stats.csv"), row.names = FALSE)

cap1 <- paste0(
  "Cell-cycle phase assignment and the effect of ", test_group, " perturbation. ",
  "(a) S and G2/M module scores of all cells (n = ", nrow(d), "), standardized to ", ref_group,
  " cells (z-scores). Dashed lines and shading show the assignment rule: cells with max(zS, zG2M) <= t are G1; ",
  "remaining cells are G2M if zG2M - zS > b and S otherwise. The cut-offs t = ", sprintf("%.2f", t_cut),
  " and b = ", sprintf("%.2f", b_cut), " were calibrated on ", ref_group, " cells only, to match FACS-measured phase fractions (G1 ",
  sprintf("%.0f%%, S %.0f%%, G2M %.0f%%", 100 * facs_ntc["G1"], 100 * facs_ntc["S"], 100 * facs_ntc["G2M"]),
  "), and applied unchanged to all cells. (b, c) ", ref_group, " and ", test_group, " cells highlighted. ",
  "(d) Phase proportions in ", ref_group, " (n = ", length(ref_cells), ") and ", test_group,
  " (n = ", length(test_cells), ") cells; error bars are exact binomial 95% CIs. Labels give the change in percentage points (",
  test_group, " minus ", ref_group, ") with bootstrap 95% CIs (", n_boot,
  " resamples; cut-offs re-calibrated in each resample). Fisher's exact test p = ", fmt_p(f_p), ". ",
  "(e) Threshold-free comparison of module scores; two-sided Wilcoxon rank-sum test ",
  "(S p = ", fmt_p(w_s), "; G2/M p = ", fmt_p(w_g2m), ").")
writeLines(cap1, paste0(fig1_prefix, "_caption.txt"))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 6. Robustness (FIGURE S2)
##################################################################################
## ---- (a) FACS gating: shift G1 by +/- 5 and 10 points, keep the S:G2M ratio ----
facs_sens <- do.call(rbind, lapply(c(-0.10, -0.05, 0, 0.05, 0.10), function(dg) {
  g1 <- facs_ntc[["G1"]] + dg
  f  <- c(G1 = g1, facs_ntc[c("S", "G2M")] / sum(facs_ntc[c("S", "G2M")]) * (1 - g1))
  p  <- calibrate_to_facs(z[ref_cells, "S"], z[ref_cells, "G2M"], f)
  ph <- assign_phase(z[, "S"], z[, "G2M"], p); names(ph) <- cells
  ct <- rbind(table(factor(ph[ref_cells], lv)), table(factor(ph[test_cells], lv)))
  data.frame(FACS_G1 = g1, Phase = lv, ref = as.numeric(fr(ph[ref_cells])), test = as.numeric(fr(ph[test_cells])),
             delta = as.numeric(fr(ph[test_cells]) - fr(ph[ref_cells])),
             fisher_p = fisher.test(ct[, colSums(ct) > 0, drop = FALSE])$p.value)
}))

## ---- (b) control-feature seeds (re-calibrated per seed) ----
stopifnot(isTRUE(all.equal(unname(module_scores(seed_score)), unname(raw4))))   # same scores as CellCycleScoring
seed_res <- lapply(seq_len(n_seeds), function(s0) {
  rr <- module_scores(s0); zz <- std(rr, rr[ref_cells, ])
  p  <- calibrate_to_facs(zz[ref_cells, "S"], zz[ref_cells, "G2M"], facs_ntc)
  ph <- setNames(assign_phase(zz[, "S"], zz[, "G2M"], p), cells)
  list(ph = ph, d = data.frame(seed = s0, Phase = lv, delta = as.numeric(fr(ph[test_cells]) - fr(ph[ref_cells]))))
})
seed_calls <- sapply(seed_res, `[[`, "ph")
seed_df    <- do.call(rbind, lapply(seed_res, `[[`, "d"))
seed_agree <- colMeans(seed_calls == phase4)                       # per seed: share of cells with the same call
cell_stable <- mean(rowMeans(seed_calls == phase4) >= 0.9)         # cells with the same call in >= 90% of seeds
cat(sprintf("Seeds: per-seed agreement median %.3f (min %.3f); cells stable in >= 90%% of seeds: %.1f%%\n",
            median(seed_agree), min(seed_agree), 100 * cell_stable))

## ---- (c) detection depth ----
depth_q <- factor(paste0("Q", dplyr::ntile(n_det, 4)), paste0("Q", 1:4))
dep_tab <- table(depth = depth_q, Phase = factor(phase4, lv))
dep_p   <- chisq.test(dep_tab)$p.value
rho_s   <- cor(z[, "S"],   n_det, method = "spearman")
rho_g   <- cor(z[, "G2M"], n_det, method = "spearman")
cat(sprintf("Depth: Spearman zS = %.2f, zG2M = %.2f | phase vs depth quartile chi-square p = %.3g\n", rho_s, rho_g, dep_p))

## ---- (d) Seurat rule vs approach 4 ----
conf <- table(Seurat_rule = factor(phase_seurat, lv_s), Approach4 = factor(phase4, lv))
print(conf)

## ---- tables ----
write.csv(facs_sens, out(sprintf("TableS2_robustness_FACS_gating_%s.csv", tag)), row.names = FALSE)
write.csv(data.frame(seed_df, agreement_with_main = rep(seed_agree, each = length(lv))),
          out(sprintf("TableS3_robustness_seeds_%s.csv", tag)), row.names = FALSE)
write.csv(data.frame(as.data.frame.matrix(dep_tab), depth_range = tapply(n_det, depth_q, function(x) paste(range(x), collapse = "-")),
                     chisq_p = dep_p, spearman_zS = rho_s, spearman_zG2M = rho_g),
          out(sprintf("TableS4_robustness_depth_%s.csv", tag)))
write.csv(as.data.frame.matrix(conf), out(sprintf("TableS5_Seurat_vs_approach4_%s.csv", tag)))

## ---- figure ----
rob_theme <- theme_classic(base_size = base) +
  theme(plot.title = element_text(size = base, face = "bold"), plot.subtitle = element_text(size = base - 1),
        plot.tag = element_text(face = "bold", size = base + 2), strip.background = element_blank())
facs_sens$Phase <- factor(facs_sens$Phase, lv); seed_df$Phase <- factor(seed_df$Phase, lv)
main_delta <- data.frame(Phase = factor(lv, lv), delta = as.numeric(fr(phase4[test_cells]) - fr(phase4[ref_cells])))

r_a <- ggplot(facs_sens, aes(FACS_G1, 100 * delta, colour = Phase)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = facs_ntc[["G1"]], linetype = "dashed", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.2) +
  scale_colour_manual(values = phase_cols) + scale_x_continuous(labels = percent) +
  labs(x = "FACS G1 fraction used for calibration", y = sprintf("%s - %s (percentage points)", test_group, ref_group),
       title = "FACS gating", subtitle = "dashed: measured FACS G1", tag = "a", colour = NULL) + rob_theme

r_b <- ggplot(seed_df, aes(Phase, 100 * delta, colour = Phase)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.9, alpha = 0.7) +
  geom_point(data = main_delta, shape = 23, size = 2.4, fill = "white", colour = "black", stroke = 0.4) +
  scale_colour_manual(values = phase_cols, guide = "none") +
  labs(x = NULL, y = sprintf("%s - %s (percentage points)", test_group, ref_group), title = sprintf("%d control-feature seeds", n_seeds),
       subtitle = sprintf("diamond: main seed | per-seed agreement median %.0f%%", 100 * median(seed_agree)), tag = "b") + rob_theme

dep_df <- as.data.frame(prop.table(dep_tab, 1)); dep_df$Phase <- factor(dep_df$Phase, rev(lv))
r_c <- ggplot(dep_df, aes(depth, Freq, fill = Phase)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = phase_cols, breaks = lv) + scale_y_continuous(labels = percent, expand = c(0, 0)) +
  labs(x = "Detection-depth quartile (Q1 = fewest features detected)", y = "Cells", fill = NULL,
       title = "Detection depth", subtitle = sprintf("chi-square p = %s | Spearman with depth: zS %.2f, zG2M %.2f",
                                                    fmt_p(dep_p), rho_s, rho_g), tag = "c") + rob_theme

cmp <- phase_frac; cmp$Phase <- factor(cmp$Phase, lv_s)
cmp$method <- factor(cmp$method, c("Seurat rule", "Approach 4")); cmp$group <- factor(cmp$group, c(ref_group, test_group))
cmp_p <- data.frame(method = factor(c("Seurat rule", "Approach 4"), levels(cmp$method)),
                    lab = sprintf("Fisher p = %s", fmt_p(c(f_p_seurat, f_p))))
r_d <- ggplot(cmp, aes(Phase, prop, fill = group)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_errorbar(aes(ymin = binom_lo, ymax = binom_hi), position = position_dodge(0.75), width = 0.18, linewidth = 0.3) +
  geom_text(data = cmp_p, aes(x = Inf, y = Inf, label = lab), hjust = 1.05, vjust = 1.3,
            size = (base - 1) / ggplot2::.pt, inherit.aes = FALSE) +
  facet_wrap(~ method) +
  scale_fill_manual(values = grp_cols, name = NULL) +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Cells", title = "Seurat rule vs approach 4 (same module scores)", tag = "d") +
  rob_theme + theme(legend.position = "top")

figS2 <- (r_a | r_b) / (r_c | r_d)
ggsave(out(sprintf("FigS2_robustness_%s.pdf", tag)), figS2, width = 180, height = 150, units = "mm", device = pdf_dev)
ggsave(out(sprintf("FigS2_robustness_%s.png", tag)), figS2, width = 180, height = 150, units = "mm", dpi = 600, bg = "white")
print(figS2)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 7. FIGURE 2: held-out protein validation (protein data only)
## Proteins NOT used for scoring should follow known protein-level behaviour:
##   APC/C substrates               : highest in G2M (degraded at mitotic exit)
##   Replication-dependent histones : S + G2M > G1
##   Degraded at S-phase entry      : highest in G1 (CDT1, p21, p27)
## Non-imputed data, median-centred per cell; compared with abundance-matched random sets.
##################################################################################
if (data_type == "protein") {

  ## ---- settings ----
  fig2_prefix <- out(sprintf("Fig2_heldout_validation_%s", tag))
  min_det   <- 0.30                 # protein quantified in >= 30% of cells
  n_null    <- 1000                 # random abundance-matched sets
  nbin_null <- 15
  set.seed(2026)
  dlt <- "delta"

  fig_panels <- list(
    "APC/C substrates" = list(
      prot = c("CCNB1", "CCNA2", "PLK1", "PTTG1", "KIF20A", "TK1", "SKP2", "CDCA5", "SGO1",
               "UBE2S", "KIF22", "PRC1", "AURKA", "AURKB", "CDC20", "TPX2"),
      high = "G2M", low = c("G1", "S"), contrast = "G2M vs G1+S", short = "APC/C\nsubstrates"),
    "Replication-dependent histones" = list(
      prot = "^(H2AC|H2BC|H3C|H4C)[0-9]+$|^H1-[1-5]$|^HIST[1-4]H",      # regex
      high = c("S", "G2M"), low = "G1", contrast = "S+G2M vs G1", short = "Histones"),
    "Degraded at S-phase entry" = list(
      prot = c("CDT1", "CDKN1A", "CDKN1B"),
      high = "G1", low = c("S", "G2M"), contrast = "G1 vs S+G2M", short = "S-entry\ndegraded"))

  ph <- factor(phase4[cells], levels = lv)

  ## ---- data: non-imputed, median-centred per cell, z-scored per protein ----
  X0 <- as.matrix(exp.mat_all[, cells]); storage.mode(X0) <- "double"
  X0 <- X0[rowMeans(!is.na(X0)) >= min_det, ]
  abund <- rowMeans(X0, na.rm = TRUE)
  Xc <- sweep(X0, 2, apply(X0, 2, median, na.rm = TRUE), "-")
  Z  <- t(scale(t(Xc)))

  ## ---- resolve panels (exclude every candidate marker, used or QC-dropped) ----
  candidates <- unique(c(s.genes, g2m.genes))
  for (nm in names(fig_panels)) {
    p <- fig_panels[[nm]]$prot
    p <- if (length(p) == 1 && grepl("[\\^$|]", p)) grep(p, rownames(Z), value = TRUE) else intersect(p, rownames(Z))
    fig_panels[[nm]]$prot <- setdiff(p, candidates)
  }
  fig_panels <- fig_panels[sapply(fig_panels, function(p) length(p$prot)) >= 2]
  pnames <- names(fig_panels)
  cat("Held-out panels:\n")
  for (nm in pnames) cat(sprintf("  %s (%d): %s\n", nm, length(fig_panels[[nm]]$prot),
                                 paste(fig_panels[[nm]]$prot, collapse = ", ")))
  plab_nl <- setNames(sprintf("%s\n(%d proteins)", sapply(pnames, function(x) paste(strwrap(x, 22), collapse = "\n")),
                              sapply(fig_panels, function(p) length(p$prot))), pnames)

  ## ---- per-cell panel scores ----
  score <- sapply(fig_panels, function(p) {
    s <- colMeans(Z[p$prot, , drop = FALSE], na.rm = TRUE); s[is.nan(s)] <- NA; s })

  ## ---- effect size and abundance-matched null ----
  cliff <- function(x, y) { x <- x[!is.na(x)]; y <- y[!is.na(y)]
    unname(2 * wilcox.test(x, y, exact = FALSE)$statistic / (length(x) * length(y)) - 1) }
  contrast_d <- function(s, p) cliff(s[ph %in% p$high], s[ph %in% p$low])

  bins <- setNames(cut(rank(abund, ties.method = "random"), nbin_null, labels = FALSE), names(abund))
  pool <- setdiff(rownames(Z), c(candidates, unlist(lapply(fig_panels, `[[`, "prot"))))
  draw_matched <- function(prots) unlist(lapply(split(prots, bins[prots]), function(q) {
    cand <- pool[bins[pool] == bins[q[1]]]
    if (length(cand) < length(q)) cand <- pool
    sample(cand, length(q)) }), use.names = FALSE)
  null <- setNames(lapply(pnames, function(nm) vapply(seq_len(n_null), function(i) {
    s <- colMeans(Z[draw_matched(fig_panels[[nm]]$prot), , drop = FALSE], na.rm = TRUE); s[is.nan(s)] <- NA
    contrast_d(s, fig_panels[[nm]]) }, numeric(1))), pnames)

  ## ---- statistics table ----
  pairs <- list(c("G1", "S"), c("S", "G2M"), c("G1", "G2M"))
  val_stats <- do.call(rbind, lapply(pnames, function(nm) {
    s <- score[, nm]; p <- fig_panels[[nm]]; obs <- contrast_d(s, p)
    pw <- sapply(pairs, function(pr) wilcox.test(s[ph == pr[1]], s[ph == pr[2]], exact = FALSE)$p.value)
    data.frame(panel = nm, n_proteins = length(p$prot), proteins = paste(p$prot, collapse = ";"),
               n_G1 = sum(!is.na(s[ph == "G1"])), n_S = sum(!is.na(s[ph == "S"])), n_G2M = sum(!is.na(s[ph == "G2M"])),
               median_G1 = median(s[ph == "G1"], na.rm = TRUE), median_S = median(s[ph == "S"], na.rm = TRUE),
               median_G2M = median(s[ph == "G2M"], na.rm = TRUE),
               contrast = p$contrast, cliffs_delta = obs,
               p_null = (1 + sum(null[[nm]] >= obs, na.rm = TRUE)) / (1 + sum(!is.na(null[[nm]]))),
               p_G1_vs_S = pw[1], p_S_vs_G2M = pw[2], p_G1_vs_G2M = pw[3])
  }))
  pcol <- c("p_G1_vs_S", "p_S_vs_G2M", "p_G1_vs_G2M")
  val_stats[, sub("^p_", "padj_", pcol)] <- matrix(p.adjust(unlist(val_stats[, pcol]), "BH"), nrow = nrow(val_stats))
  pnull_str <- ifelse(val_stats$p_null <= 1 / (1 + n_null), sprintf("< %g", 1 / n_null),
                      sprintf("= %.2g", val_stats$p_null))
  fmt_pp <- function(p) ifelse(p < 1e-4, sprintf("p = %.1e", p), sprintf("p = %.2g", p))

  ## ---- (a) per-protein heatmap, rows ordered by peak phase ----
  hm <- do.call(rbind, lapply(pnames, function(nm) do.call(rbind, lapply(fig_panels[[nm]]$prot, function(q)
    data.frame(panel = fig_panels[[nm]]$short, protein = q, phase = lv,
               mean_z = vapply(lv, function(l) mean(Z[q, ph == l], na.rm = TRUE), numeric(1)),
               detected = mean(!is.na(Z[q, ])))))))
  pk <- do.call(rbind, lapply(split(hm, hm$protein), function(dd)
    data.frame(protein = dd$protein[1], panel = dd$panel[1], peak = which.max(dd$mean_z), val = max(dd$mean_z))))
  short_lv <- sapply(fig_panels, `[[`, "short")
  pk <- pk[order(match(pk$panel, short_lv), pk$peak, -pk$val), ]
  hm$protein <- factor(hm$protein, levels = rev(pk$protein))
  hm$panel   <- factor(hm$panel, levels = short_lv)
  hm$phase   <- factor(hm$phase, levels = lv)
  lim <- max(abs(hm$mean_z), na.rm = TRUE)

  pA <- ggplot(hm, aes(phase, protein, fill = mean_z)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                         limits = c(-lim, lim), name = "Mean z") +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = "Assigned phase", y = NULL, tag = "a") +
    theme_minimal(base_size = base) +
    theme(panel.grid = element_blank(), panel.spacing = unit(1.5, "mm"),
          strip.text.y = element_text(angle = -90, face = "bold"),
          legend.position = "bottom", legend.title = element_text(vjust = 0.8),
          legend.key.height = unit(2, "mm"), legend.key.width = unit(6, "mm"),
          plot.tag = element_text(face = "bold", size = base + 2))

  ## ---- (b) panel scores by phase ----
  violin_panel <- function(nm, first) {
    dd <- data.frame(phase = ph, score = score[, nm]); dd <- dd[!is.na(dd$score), ]
    stt <- val_stats[val_stats$panel == nm, ]
    rng <- range(dd$score); step <- 0.09 * diff(rng)
    br <- data.frame(x = c(1, 2, 1), xend = c(2, 3, 3), y = rng[2] + step * c(1, 2, 3.1),
                     lab = fmt_pp(unlist(stt[, c("padj_G1_vs_S", "padj_S_vs_G2M", "padj_G1_vs_G2M")])))
    n_ph <- table(dd$phase)
    g <- ggplot(dd, aes(phase, score)) +
      geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey85") +
      geom_violin(aes(fill = phase), colour = NA, alpha = 0.35, scale = "width", width = 0.85) +
      geom_boxplot(aes(colour = phase), width = 0.2, outlier.shape = NA, fill = "white", linewidth = 0.35) +
      geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.25, inherit.aes = FALSE) +
      geom_text(data = br, aes(x = (x + xend) / 2, y = y, label = lab), vjust = -0.4,
                size = (base - 1) / ggplot2::.pt, inherit.aes = FALSE) +
      scale_fill_manual(values = phase_cols, guide = "none") +
      scale_colour_manual(values = phase_cols, guide = "none") +
      scale_x_discrete(labels = function(x) sprintf("%s\n(n=%d)", x, as.vector(n_ph[x]))) +
      scale_y_continuous(expand = expansion(mult = c(0.03, 0.08))) +
      labs(title = plab_nl[[nm]], x = NULL, y = "Panel score (mean z)",
           subtitle = sprintf("Cliff's %s (%s) = %.2f", dlt, stt$contrast, stt$cliffs_delta)) +
      theme_classic(base_size = base) +
      theme(plot.title = element_text(face = "bold", size = base, hjust = 0.5),
            plot.subtitle = element_text(size = base - 1, hjust = 0.5),
            plot.tag = element_text(face = "bold", size = base + 2))
    if (first) g + labs(tag = "b") else g + theme(axis.title.y = element_blank())
  }
  pB <- wrap_plots(lapply(seq_along(pnames), function(i) violin_panel(pnames[i], first = i == 1)), nrow = 1)

  ## ---- (c) observed effect vs abundance-matched null ----
  nd <- do.call(rbind, lapply(pnames, function(nm) data.frame(panel = plab_nl[[nm]], delta = null[[nm]])))
  od <- data.frame(panel = plab_nl[val_stats$panel], delta = val_stats$cliffs_delta,
                   lab = sprintf("observed %s = %.2f\nempirical p %s", dlt, val_stats$cliffs_delta, pnull_str))
  nd$panel <- factor(nd$panel, levels = plab_nl); od$panel <- factor(od$panel, levels = plab_nl)

  pC <- ggplot(nd, aes(delta)) +
    geom_histogram(bins = 40, fill = "grey75", colour = NA) +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey60") +
    geom_vline(data = od, aes(xintercept = delta), colour = "#b2182b", linewidth = 0.5) +
    geom_text(data = od, aes(x = delta, y = Inf, label = lab), hjust = 1.05, vjust = 1.3,
              size = (base - 1) / ggplot2::.pt, lineheight = 0.9) +
    facet_wrap(~ panel, scales = "free", nrow = 1) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.45))) +
    labs(x = sprintf("Cliff's %s for the expected contrast (grey: %d random abundance-matched protein sets)",
                     dlt, n_null), y = "Random sets", tag = "c") +
    theme_classic(base_size = base) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.tag = element_text(face = "bold", size = base + 2))

  ## ---- assemble and save ----
  fig2 <- wrap_plots(wrap_plots(pA, pB, nrow = 1, widths = c(1, 2.6)), pC, ncol = 1, heights = c(2.3, 1))
  ggsave(paste0(fig2_prefix, ".pdf"), fig2, width = 180, height = 135, units = "mm", device = pdf_dev)
  ggsave(paste0(fig2_prefix, ".png"), fig2, width = 180, height = 135, units = "mm", dpi = 600, bg = "white")
  print(fig2)

  write.csv(val_stats, paste0(fig2_prefix, "_stats.csv"), row.names = FALSE)
  write.csv(data.frame(cell = cells, phase = ph, score, check.names = FALSE),
            paste0(fig2_prefix, "_sourcedata_b_cells.csv"), row.names = FALSE)
  write.csv(hm, paste0(fig2_prefix, "_sourcedata_a_proteins.csv"), row.names = FALSE)
  write.csv(nd, paste0(fig2_prefix, "_sourcedata_c_null.csv"), row.names = FALSE)

  cap2 <- paste0(
    "Validation of cell-cycle phase assignment using held-out proteins. ",
    "Proteins used for phase scoring or listed as candidate markers were excluded. Panel scores are the ",
    "per-cell mean z-score of detected panel proteins, computed from non-imputed, per-cell median-centred ",
    "intensities (proteins quantified in at least ", 100 * min_det, "% of cells). ",
    "(a) Mean z-score of each held-out protein in cells assigned to each phase; rows are ordered by peak phase. ",
    "(b) Panel scores by assigned phase. Boxes show median and interquartile range, whiskers 1.5x IQR; ",
    "brackets show two-sided Wilcoxon rank-sum tests, Benjamini-Hochberg adjusted. ",
    paste(sprintf("%s: Cliff's delta (%s) = %.2f", val_stats$panel, val_stats$contrast, val_stats$cliffs_delta),
          collapse = "; "), ". ",
    "(c) Cliff's delta for the same contrast from ", n_null, " random sets of non-marker proteins matched in ",
    "number and abundance (grey) compared with the observed value (red); empirical p ",
    paste(sprintf("%s for %s", pnull_str, val_stats$panel), collapse = " and "), ".")
  writeLines(cap2, paste0(fig2_prefix, "_caption.txt"))

  ## ---- FIGURE S3: histones and APC/C substrates across S -> G2M (supports cut-off b) ----
  if (all(c("Replication-dependent histones", "APC/C substrates") %in% pnames)) {
    cyc  <- cells[phase4 != "G1"]
    prog <- z[cyc, "G2M"] - z[cyc, "S"]                    # low = S-dominated, high = G2M-dominated
    rho_h <- cor(prog, score[cyc, "Replication-dependent histones"], method = "spearman", use = "complete.obs")
    rho_a <- cor(prog, score[cyc, "APC/C substrates"],               method = "spearman", use = "complete.obs")
    pg <- rbind(data.frame(panel = sprintf("Histones (Spearman %.2f)", rho_h), prog = prog,
                           score = score[cyc, "Replication-dependent histones"], Phase = phase4[cyc]),
                data.frame(panel = sprintf("APC/C substrates (Spearman %.2f)", rho_a), prog = prog,
                           score = score[cyc, "APC/C substrates"], Phase = phase4[cyc]))
    pg <- pg[!is.na(pg$score), ]
    figS3 <- ggplot(pg, aes(prog, score)) +
      geom_point(aes(colour = Phase), size = 0.6, alpha = 0.6) +
      geom_smooth(method = "loess", formula = y ~ x, se = TRUE, colour = "black", linewidth = 0.5) +
      geom_vline(xintercept = b_cut, linetype = "dashed", linewidth = 0.3) +
      facet_wrap(~ panel, scales = "free_y") +
      scale_colour_manual(values = phase_cols[c("S", "G2M")]) +
      labs(x = "zG2M - zS (cycling cells; dashed line = S/G2M cut-off b)",
           y = "Panel score (mean z, held-out proteins)", colour = NULL) +
      theme_classic(base_size = base) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
    ggsave(out(sprintf("FigS3_progression_%s.pdf", tag)), figS3, width = 180, height = 70, units = "mm", device = pdf_dev)
    ggsave(out(sprintf("FigS3_progression_%s.png", tag)), figS3, width = 180, height = 70, units = "mm", dpi = 600, bg = "white")
    print(figS3)
  }
} else {
  message("Held-out validation skipped: panel expectations are protein-level (e.g. APC/C degradation, ",
          "histone protein), not valid for RNA.")
}

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## Methods draft (numbers filled in) and session info
##################################################################################
methods_txt <- paste0(
  "Cell-cycle phase assignment. ",
  if (data_type == "protein") paste0("Proteins quantified in at least ", 100 * (1 - max_missing),
    "% of cells were retained and missing values were imputed with the ",
    if (impute == "cell_min") "minimum intensity of each cell. " else "minimum intensity of each protein. ")
  else "Counts were log-normalized (Seurat NormalizeData). ",
  "S and G2/M marker lists were taken from Seurat cc.genes.updated.2019 (alias errors POLR1B and MRPL36 ",
  "corrected to RPA2 and BRIP1) with ", 7, " additional S and ", 6, " additional G2/M markers. Markers were retained if their ",
  "leave-one-out correlation with the remaining markers of the same phase exceeded 0.10, exceeded that of ",
  "abundance-matched random sets (BH FDR < 0.05) and exceeded their correlation with the other phase ",
  "(", length(s.use), " S and ", length(g2m.use), " G2/M markers retained). Module scores were computed with ",
  "Seurat AddModuleScore (", ctrl_n, " control features per marker, ", nbin_n, " expression bins). ",
  "Scores were standardized to ", ref_group, " cells (n = ", length(ref_cells), "). Cells with max(zS, zG2M) <= t were ",
  "assigned G1; remaining cells were assigned G2M if zG2M - zS > b and S otherwise. The cut-offs t (", sprintf("%.2f", t_cut),
  ") and b (", sprintf("%.2f", b_cut), ") were set on ", ref_group, " cells only so that their phase fractions equal ",
  "FACS-measured fractions (G1 ", 100 * facs_ntc[["G1"]], "%, S ", 100 * facs_ntc[["S"]], "%, G2M ", 100 * facs_ntc[["G2M"]],
  "%); ", test_group, " cells were not used to set any parameter. ", test_group, " and ", ref_group,
  " were compared with two-sided Wilcoxon rank-sum tests on the scores and with Fisher's exact test on phase counts; ",
  "95% CIs for phase fractions and their differences were obtained from ", n_boot, " bootstrap resamples in which ",
  "the cut-offs were re-calibrated on each resampled ", ref_group, " set. Robustness was assessed by shifting the FACS ",
  "G1 fraction by +/- 5 and 10 percentage points, repeating scoring with ", n_seeds, " control-feature seeds, ",
  "testing association with detection depth, and comparing with the default Seurat CellCycleScoring rule.")
writeLines(methods_txt, out(sprintf("methods_draft_%s.txt", tag)))
writeLines(capture.output(sessionInfo()), out(sprintf("sessionInfo_%s.txt", tag)))
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
##################################################################################
## 8. KO screen: which perturbations change the cell-cycle phase distribution most?
##    (v4.0.0 add-on)
##
## Every KO is compared with NTC using the approach-4 phase calls and scores
## (cut-offs calibrated once on all NTC cells, then fixed).
##  Impact     total variation distance (TVD) between the KO and NTC phase fractions
##             = 0.5 x (|dG1| + |dS| + |dG2M|) = share of cells that would have to change
##             phase to turn the NTC distribution into the KO distribution (0-100%).
##  Test       permutation test: shuffle KO / NTC labels 10,000 times, only within plate,
##             so plate effects cannot create a difference; BH FDR across KOs.
##  Check      same permutation test on the shift of mean (zS, zG2M) scores, which uses
##             no cut-offs; Fisher's exact test and Wilcoxon tests are also reported.
##  Control    pseudo-KOs = random NTC subsets of KO-like size, tested against the
##             remaining NTC cells -> their p values should be uniform.
##
## Runs as section 8 of the main script. The "standalone mode" block below is kept
## from v4.0.0 (when this section could be run on its own) and is skipped here.
## Outputs: Fig3_KO_screen (a composition-shift map, b impact ranking, c composition),
##          FigS4_KO_screen_QC, TableS6_KO_screen, source data, caption, methods text.
##################################################################################
library(ggplot2)
library(patchwork)
library(scales)

## ---- standalone mode: load the v4.0.0 per-cell output ----
if (!all(vapply(c("z", "phase4", "tg", "cells"), exists, logical(1)))) {
  data_tag <- "SCP"; version_tag <- "v4.0.0"; ref_group <- "NTC"; test_group <- "UBE2L3"
  tag <- paste0(data_tag, "_", version_tag); out_dir <- paste0("cell_cycle_", tag)
  out <- function(f) file.path(out_dir, f)
  cp  <- read.csv(out(sprintf("cell_phase_%s.csv", tag)), check.names = FALSE, stringsAsFactors = FALSE)
  cells  <- cp$cell
  tg     <- setNames(as.character(cp$target_gene), cells)
  z      <- cbind(S = cp$s.score, G2M = cp$g2m.score); rownames(z) <- cells
  phase4 <- setNames(cp$Phase, cells)
  lv <- c("G1", "S", "G2M"); phase_cols <- c(G1 = "#4C72B0", S = "#DD8452", G2M = "#55A868")
  base <- 7; pdf_dev <- if (capabilities("cairo")) cairo_pdf else "pdf"
}

## ---- settings ----
min_ko_cells      <- 5             # KOs with fewer cells are listed but not tested
n_perm            <- 10000         # permutations per KO
n_pseudo          <- 200           # pseudo-KOs (negative control)
n_perm_pseudo     <- 2000
fdr_cut           <- 0.10
top_n             <- 20            # KOs shown in panels b and c
n_label           <- 12            # max KOs labelled in panel a (plus test_group)
stratify_by_plate <- TRUE
plate_from_cell   <- function(x) sub("_.*", "", x)    # "p1_protein.csv_..." -> "p1"
exclude_groups    <- c(ref_group)                     # add other control labels here if any
set.seed(2027)

fr    <- function(x) prop.table(table(factor(x, levels = lv)))
fmt_p <- function(p) ifelse(p < 1e-4, sprintf("%.1e", p), sprintf("%.2g", p))
plate  <- setNames(if (stratify_by_plate) plate_from_cell(cells) else rep("all", length(cells)), cells)
onehot <- sapply(lv, function(l) as.numeric(phase4[cells] == l)); rownames(onehot) <- cells

ref_cells <- cells[which(tg == ref_group)]
ko_n <- table(tg[!is.na(tg) & !(tg %in% exclude_groups)])
kos  <- names(ko_n)[ko_n >= min_ko_cells]
cat(sprintf("KOs: %d tested (>= %d cells), %d with fewer cells | %s cells: %d | plates: %d\n",
            length(kos), min_ko_cells, sum(ko_n < min_ko_cells), ref_group, length(ref_cells),
            length(unique(plate))))

## ---- one permutation pass, two statistics: TVD of phase fractions, shift of mean scores ----
perm_test <- function(ko, ref, n_perm) {
  pool <- c(ko, ref); y <- rep(c(TRUE, FALSE), c(length(ko), length(ref)))
  Zp <- z[pool, , drop = FALSE]; Pp <- onehot[pool, , drop = FALSE]; st <- plate[pool]
  nk <- sum(y); nr <- sum(!y)
  stats <- function(Y) {                                   # Y: cells x k logical (TRUE = KO label)
    tvd <- 0.5 * rowSums(abs(crossprod(Y, Pp) / nk - crossprod(!Y, Pp) / nr))
    sh  <- crossprod(Y, Zp) / nk - crossprod(!Y, Zp) / nr
    cbind(tvd = tvd, dist = sqrt(rowSums(sh^2)))
  }
  obs <- stats(matrix(y))
  idx <- matrix(seq_along(pool), length(pool), n_perm)
  for (s in unique(st)) {                                  # shuffle labels within each plate
    w <- which(st == s)
    if (length(w) > 1) idx[w, ] <- w[apply(matrix(runif(length(w) * n_perm), length(w)), 2, order)]
  }
  nul <- stats(matrix(y[idx], length(pool)))
  sh  <- colMeans(Zp[y, , drop = FALSE]) - colMeans(Zp[!y, , drop = FALSE])
  list(tvd = obs[1, "tvd"], dist = obs[1, "dist"], dS = unname(sh["S"]), dG2M = unname(sh["G2M"]),
       p_tvd   = (1 + sum(nul[, "tvd"]  >= obs[1, "tvd"]  - 1e-12)) / (1 + n_perm),
       p_shift = (1 + sum(nul[, "dist"] >= obs[1, "dist"] - 1e-12)) / (1 + n_perm),
       tvd_null95 = unname(quantile(nul[, "tvd"], 0.95)))
}

## ---- test every KO ----
f_ref <- fr(phase4[ref_cells])
ko_res <- do.call(rbind, lapply(kos, function(k) {
  kc <- cells[which(tg == k)]
  pt <- perm_test(kc, ref_cells, n_perm)
  f_ko <- fr(phase4[kc])
  ct <- rbind(table(factor(phase4[kc], lv)), table(factor(phase4[ref_cells], lv)))
  data.frame(KO = k, n_cells = length(kc), n_plates = length(unique(plate[kc])),
             n_cells_plate_without_NTC = sum(!plate[kc] %in% plate[ref_cells]),
             frac_G1 = f_ko[["G1"]], frac_S = f_ko[["S"]], frac_G2M = f_ko[["G2M"]],
             delta_G1 = f_ko[["G1"]] - f_ref[["G1"]], delta_S = f_ko[["S"]] - f_ref[["S"]],
             delta_G2M = f_ko[["G2M"]] - f_ref[["G2M"]],
             impact_TVD = pt$tvd, TVD_null95 = pt$tvd_null95, p_perm = pt$p_tvd,
             shift_zS = pt$dS, shift_zG2M = pt$dG2M, shift_dist = pt$dist, p_perm_score = pt$p_shift,
             p_fisher = fisher.test(ct[, colSums(ct) > 0, drop = FALSE])$p.value,
             p_wilcox_zS   = wilcox.test(z[kc, "S"],   z[ref_cells, "S"],   exact = FALSE)$p.value,
             p_wilcox_zG2M = wilcox.test(z[kc, "G2M"], z[ref_cells, "G2M"], exact = FALSE)$p.value)
}))
for (pcol in c("p_perm", "p_perm_score", "p_fisher", "p_wilcox_zS", "p_wilcox_zG2M"))
  ko_res[[sub("^p_", "fdr_", pcol)]] <- p.adjust(ko_res[[pcol]], "BH")
ko_res$direction   <- paste(lv[apply(ko_res[, paste0("delta_", lv)], 1, which.max)], "up")
ko_res$significant <- ko_res$fdr_perm < fdr_cut
ko_res <- ko_res[order(ko_res$p_perm, -ko_res$impact_TVD), ]
ko_res$rank <- seq_len(nrow(ko_res))
cat(sprintf("KOs with FDR < %.2f (phase composition): %d | (score shift): %d\n",
            fdr_cut, sum(ko_res$significant), sum(ko_res$fdr_perm_score < fdr_cut)))
print(head(ko_res[, c("rank", "KO", "n_cells", "impact_TVD", "delta_G1", "delta_S", "delta_G2M",
                      "p_perm", "fdr_perm", "p_perm_score", "direction")], 15), digits = 2, row.names = FALSE)

untested <- names(ko_n)[ko_n < min_ko_cells]
tab_out  <- ko_res
if (length(untested)) {
  extra <- ko_res[rep(1, length(untested)), ]; extra[] <- NA
  extra$KO <- untested; extra$n_cells <- as.vector(ko_n[untested])
  tab_out <- rbind(ko_res, extra)
}
write.csv(tab_out, out(sprintf("TableS6_KO_screen_%s.csv", tag)), row.names = FALSE)

## ---- negative control: pseudo-KOs drawn from NTC ----
size_pool <- as.vector(ko_n[kos])
pseudo <- do.call(rbind, lapply(seq_len(n_pseudo), function(i) {
  m  <- min(sample(size_pool, 1), floor(length(ref_cells) / 2))
  pk <- sample(ref_cells, m); rr <- setdiff(ref_cells, pk)
  pt <- perm_test(pk, rr, n_perm_pseudo)
  d  <- fr(phase4[pk]) - fr(phase4[rr])
  data.frame(pseudo_KO = i, n_cells = m, delta_G1 = d[["G1"]], delta_S = d[["S"]], delta_G2M = d[["G2M"]],
             impact_TVD = pt$tvd, p_perm = pt$p_tvd, shift_dist = pt$dist, p_perm_score = pt$p_shift)
}))
cat(sprintf("Negative control (%d pseudo-KOs), p < 0.05: phase composition %.1f%%, score shift %.1f%% (expected ~5%%)\n",
            n_pseudo, 100 * mean(pseudo$p_perm < 0.05), 100 * mean(pseudo$p_perm_score < 0.05)))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE 3: KO screen
##################################################################################
dir_cols <- setNames(phase_cols[lv], paste(lv, "up"))
col_map  <- c(dir_cols, "n.s." = "grey80")
ko_res$colour_group <- factor(ifelse(ko_res$significant, ko_res$direction, "n.s."), names(col_map))
fig_theme <- theme_classic(base_size = base) +
  theme(plot.tag = element_text(face = "bold", size = base + 2),
        plot.title = element_text(size = base, face = "bold"), plot.subtitle = element_text(size = base - 1))

## ---- (a) composition-shift map: dS vs dG2M (dG1 = -(dS + dG2M)) ----
lab_kos <- intersect(unique(c(head(ko_res$KO[ko_res$significant], n_label), test_group)), ko_res$KO)
lab_df  <- ko_res[ko_res$KO %in% lab_kos, ]
rng <- 100 * max(abs(c(ko_res$delta_S, ko_res$delta_G2M, pseudo$delta_S, pseudo$delta_G2M))) * 1.1
corner <- data.frame(x = c(rng, 0, -rng), y = c(0, rng, -rng), hj = c(1, 0.5, 0), vj = c(-0.6, 1.2, -0.4),
                     lab = c("S up", "G2/M up", "G1 up"))

pa <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_abline(slope = -1, intercept = 0, colour = "grey70", linewidth = 0.3, linetype = "dotted") +
  geom_point(data = pseudo, aes(100 * delta_S, 100 * delta_G2M), colour = "grey85", size = 0.6,
             position = position_jitter(width = 0.4, height = 0.4, seed = 1)) +
  stat_ellipse(data = pseudo, aes(100 * delta_S, 100 * delta_G2M), level = 0.95, type = "norm",
               linetype = "dashed", linewidth = 0.3, colour = "grey45") +
  geom_point(data = ko_res[order(ko_res$significant), ], aes(100 * delta_S, 100 * delta_G2M, size = n_cells, fill = colour_group),
             shape = 21, colour = "black", stroke = 0.3) +
  geom_text(data = corner, aes(x, y, label = lab, hjust = hj, vjust = vj), size = (base - 1) / .pt,
            colour = "grey35", fontface = "bold") +
  scale_fill_manual(values = col_map, name = NULL, drop = FALSE,
                    labels = c(paste(names(dir_cols), sprintf("(FDR < %.2f)", fdr_cut)), "n.s.")) +
  scale_size_continuous(range = c(1, 3.5), name = "Cells") +
  coord_equal(xlim = c(-rng, rng), ylim = c(-rng, rng)) +
  labs(x = sprintf("Change in S fraction vs %s (%% points)", ref_group),
       y = sprintf("Change in G2/M fraction vs %s (%% points)", ref_group), tag = "a",
       title = "Phase-composition change per KO",
       subtitle = sprintf("grey: random %s subsets (dashed: 95%%); dotted: G1 unchanged", ref_group)) +
  guides(fill = guide_legend(override.aes = list(size = 2.5), ncol = 2, order = 1), size = guide_legend(order = 2)) +
  fig_theme + theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
                    legend.key.size = unit(3, "mm"), legend.text = element_text(size = base - 1))
if (requireNamespace("ggrepel", quietly = TRUE)) {
  pa <- pa + ggrepel::geom_text_repel(data = lab_df, aes(100 * delta_S, 100 * delta_G2M, label = KO),
                                      size = (base - 1) / .pt, segment.size = 0.2, min.segment.length = 0,
                                      box.padding = 0.3, max.overlaps = Inf, seed = 1)
} else {
  pa <- pa + geom_text(data = lab_df, aes(100 * delta_S, 100 * delta_G2M, label = KO), size = (base - 1) / .pt,
                       vjust = -0.9, check_overlap = TRUE)
}

## ---- (b) impact ranking: TVD vs what chance gives at the same cell number ----
top   <- head(ko_res, top_n)
y_lev <- c(rev(top$KO), ref_group)                                 # NTC on top in panel c
top$KO_f <- factor(top$KO, y_lev)
pb <- ggplot(top, aes(y = KO_f)) +
  geom_segment(aes(x = 0, xend = 100 * TVD_null95, yend = KO_f), colour = "grey80", linewidth = 2.8) +
  geom_segment(aes(x = 0, xend = 100 * impact_TVD, yend = KO_f), colour = "grey40", linewidth = 0.4) +
  geom_point(aes(x = 100 * impact_TVD, fill = colour_group, size = n_cells), shape = 21, colour = "black", stroke = 0.3) +
  geom_text(aes(x = 100 * impact_TVD, label = ifelse(fdr_perm < 0.01, "**", ifelse(fdr_perm < fdr_cut, "*", ""))),
            hjust = -0.6, vjust = 0.75, size = base / .pt) +
  scale_fill_manual(values = col_map, guide = "none", drop = FALSE) +
  scale_size_continuous(range = c(1, 3.5), guide = "none") +
  scale_y_discrete(drop = FALSE, limits = y_lev) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Cells changing phase (%)", y = NULL, tag = "b",
       title = sprintf("Top %d KOs", nrow(top)),
       subtitle = sprintf("band: 95%% chance range\n* FDR < %.2f   ** FDR < 0.01", fdr_cut)) +
  fig_theme

## ---- (c) phase composition, same order; NTC boundaries as dashed lines ----
comp <- do.call(rbind, lapply(c(ref_group, top$KO), function(k) {
  kc <- if (k == ref_group) ref_cells else cells[which(tg == k)]
  data.frame(KO = k, Phase = lv, prop = as.numeric(fr(phase4[kc])), n = length(kc))
}))
comp$KO <- factor(comp$KO, y_lev); comp$Phase <- factor(comp$Phase, lv)
n_lab <- unique(comp[, c("KO", "n")])
pc <- ggplot(comp, aes(prop, KO, fill = Phase)) +
  geom_col(width = 0.75, position = position_stack(reverse = TRUE)) +
  geom_vline(xintercept = cumsum(as.numeric(f_ref))[1:2], linetype = "dashed", linewidth = 0.3, colour = "black") +
  geom_text(data = n_lab, aes(x = 1.02, y = KO, label = n), inherit.aes = FALSE, hjust = 0,
            size = (base - 1.5) / .pt) +
  scale_fill_manual(values = phase_cols, name = NULL) +
  scale_x_continuous(labels = percent, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  scale_y_discrete(drop = FALSE, limits = y_lev) +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  labs(x = "Cells", y = NULL, tag = "c", title = "Phase composition",
       subtitle = sprintf("dashed: %s boundaries\nright: cells per KO", ref_group)) +
  fig_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                    legend.position = "bottom", legend.key.size = unit(3, "mm"),
                    plot.margin = margin(5.5, 14, 5.5, 5.5))

## ---- assemble and save ----
fig3_prefix <- out(sprintf("Fig3_KO_screen_%s", tag))
fig3_h <- max(115, 45 + 3.6 * (nrow(top) + 1))
fig3 <- pa + pb + pc + plot_layout(widths = c(1.35, 0.8, 0.8))
ggsave(paste0(fig3_prefix, ".pdf"), fig3, width = 180, height = fig3_h, units = "mm", device = pdf_dev)
ggsave(paste0(fig3_prefix, ".png"), fig3, width = 180, height = fig3_h, units = "mm", dpi = 600, bg = "white")
print(fig3)
write.csv(rbind(data.frame(set = "KO", ko_res[, c("KO", "n_cells", "delta_G1", "delta_S", "delta_G2M", "impact_TVD")]),
                data.frame(set = "pseudo-KO (NTC subset)", KO = paste0("pseudo_", pseudo$pseudo_KO),
                           pseudo[, c("n_cells", "delta_G1", "delta_S", "delta_G2M", "impact_TVD")])),
          paste0(fig3_prefix, "_sourcedata_a.csv"), row.names = FALSE)
write.csv(top[, c("rank", "KO", "n_cells", "impact_TVD", "TVD_null95", "p_perm", "fdr_perm", "direction")],
          paste0(fig3_prefix, "_sourcedata_b.csv"), row.names = FALSE)
write.csv(comp, paste0(fig3_prefix, "_sourcedata_c.csv"), row.names = FALSE)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE S4: test calibration, impact vs cell number, agreement with the score test
##################################################################################
qq <- function(p, set) { p <- sort(p); data.frame(set = set, expected = -log10(ppoints(length(p))), observed = -log10(p)) }
ps_lab <- sprintf("pseudo-KOs (random %s subsets)", ref_group)
qq_df  <- rbind(qq(pseudo$p_perm, ps_lab), qq(ko_res$p_perm, "KOs"))
s_a <- ggplot(qq_df, aes(expected, observed, colour = set)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_point(size = 0.9, alpha = 0.8) +
  scale_colour_manual(values = c("grey60", "#C44E52"), breaks = c(ps_lab, "KOs"), name = NULL) +
  labs(x = expression(Expected~-log[10]~italic(P)), y = expression(Observed~-log[10]~italic(P)), tag = "a",
       title = "Test calibration",
       subtitle = sprintf("pseudo-KOs with p < 0.05: %.1f%% (expected 5%%)", 100 * mean(pseudo$p_perm < 0.05))) +
  fig_theme + theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0), legend.key.size = unit(3, "mm"))

s_b <- ggplot() +
  geom_point(data = pseudo, aes(n_cells, 100 * impact_TVD), colour = "grey75", size = 0.8,
             position = position_jitter(width = 0.25, height = 0, seed = 1)) +
  geom_point(data = ko_res, aes(n_cells, 100 * impact_TVD, fill = colour_group), shape = 21, colour = "black",
             stroke = 0.25, size = 1.6) +
  scale_fill_manual(values = col_map, guide = "none", drop = FALSE) +
  labs(x = "Cells per KO", y = "Cells changing phase (%)", tag = "b",
       title = "Impact vs number of cells", subtitle = sprintf("grey: random %s subsets of the same sizes", ref_group)) +
  fig_theme

rho_ps <- cor(-log10(ko_res$p_perm), -log10(ko_res$p_perm_score), method = "spearman")
s_c <- ggplot(ko_res, aes(-log10(p_perm_score), -log10(p_perm))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey60") +
  geom_point(aes(fill = colour_group), shape = 21, colour = "black", stroke = 0.25, size = 1.6) +
  scale_fill_manual(values = col_map, guide = "none", drop = FALSE) +
  labs(x = expression(-log[10]~italic(P)~"score shift (no cut-offs)"), y = expression(-log[10]~italic(P)~"phase composition"),
       tag = "c", title = "Phase calls vs scores", subtitle = sprintf("Spearman %.2f", rho_ps)) +
  fig_theme

figS4 <- s_a | s_b | s_c
ggsave(out(sprintf("FigS4_KO_screen_QC_%s.pdf", tag)), figS4, width = 180, height = 70, units = "mm", device = pdf_dev)
ggsave(out(sprintf("FigS4_KO_screen_QC_%s.png", tag)), figS4, width = 180, height = 70, units = "mm", dpi = 600, bg = "white")
print(figS4)
write.csv(pseudo, out(sprintf("FigS4_KO_screen_QC_%s_sourcedata_pseudoKO.csv", tag)), row.names = FALSE)

## ---- caption and methods text ----
cap3 <- paste0(
  "Effect of each knockout on the cell-cycle phase distribution. (a) Change in the fraction of S and G2/M cells ",
  "relative to ", ref_group, " for each KO (the change in G1 is minus their sum; dotted line: G1 unchanged). ",
  "Point size is the number of cells; coloured points have FDR < ", fdr_cut, " and are coloured by the phase that ",
  "increases most. Grey points and dashed ellipse (95%): ", n_pseudo, " random subsets of ", ref_group,
  " cells with the KO size distribution, compared with the remaining ", ref_group, " cells. ",
  "(b) The ", nrow(top), " KOs with the smallest p-values. Impact is the total variation distance between KO and ",
  ref_group, " phase fractions (share of cells that would have to change phase); grey bands show the 95th percentile ",
  "of impact under ", n_perm, " permutations of KO and ", ref_group, " labels within plate; asterisks give ",
  "Benjamini-Hochberg FDR. (c) Phase composition of the same KOs and of ", ref_group, " (top); dashed lines mark the ",
  ref_group, " G1/S and S/G2M boundaries; numbers give cells per KO. ", sum(ko_res$significant), " of ", nrow(ko_res),
  " KOs with at least ", min_ko_cells, " cells reached FDR < ", fdr_cut, ".")
writeLines(cap3, paste0(fig3_prefix, "_caption.txt"))

methods_ko <- paste0(
  "Knockout screen. For each KO with at least ", min_ko_cells, " cells, the impact on the cell cycle was the total ",
  "variation distance between its G1/S/G2M fractions and those of ", ref_group, " cells (half the sum of absolute ",
  "differences). Significance was assessed by permuting KO and ", ref_group, " labels ", n_perm, " times",
  if (stratify_by_plate) " within plate" else "", " (p = (1 + number of permuted values >= observed) / (1 + ",
  n_perm, ")) and adjusted across KOs with the Benjamini-Hochberg method. The same permutations were used to test the ",
  "shift of mean S and G2/M z-scores, which does not depend on phase cut-offs (Spearman correlation of -log10 p ",
  "between the two tests: ", sprintf("%.2f", rho_ps), "). As a negative control, ", n_pseudo, " pseudo-KOs were formed ",
  "from random ", ref_group, " subsets matching the KO size distribution and tested against the remaining ", ref_group,
  " cells; ", sprintf("%.1f%%", 100 * mean(pseudo$p_perm < 0.05)), " had p < 0.05.")
writeLines(methods_ko, out(sprintf("methods_draft_KO_screen_%s.txt", tag)))
##################################################################################
## FIGURE 1 v2 (add-on): same data and calls as Figure 1, two layout changes
##   (a-c) G2/M score on the x-axis, S score on the y-axis
##   (d)   stacked bars of G1 / S / G2M, one bar for NTC and one for UBE2L3 (no error bars)
##   (e)   unchanged (threshold-free Wilcoxon score comparison, reused from Figure 1)
##
## Runs at the end of the main script (after the KO screen).
## All objects here carry a _v2 suffix, so nothing from Fig 1 or Fig 3 is overwritten.
## Needs the full script run (not the KO-screen standalone mode).
##################################################################################
stopifnot(all(vapply(c("z", "phase4", "tg", "cells", "cc_params", "assign_phase",
                       "ref_cells", "test_cells", "f_p", "pe", "sc_theme"), exists, logical(1))))

fr_v2  <- function(x) prop.table(table(factor(x, levels = lv)))
pct_v2 <- function(x) paste(sprintf("%s %.0f%%", lv, 100 * as.numeric(fr_v2(x))), collapse = "   ")
fmtp_v2 <- function(p) ifelse(p < 1e-4, sprintf("%.1e", p), sprintf("%.2g", p))
t_v2 <- cc_params$t; b_v2 <- cc_params$b

d_v2 <- data.frame(cell = cells, S = z[cells, "S"], G2M = z[cells, "G2M"],
                   Phase = factor(phase4[cells], lv), group = tg[cells], stringsAsFactors = FALSE)

## ---- decision regions and boundaries in the swapped plane (x = G2/M, y = S) ----
xr_v2 <- range(d_v2$G2M) + c(-0.3, 0.3)
yr_v2 <- range(d_v2$S)   + c(-0.3, 0.3)
gr_v2 <- expand.grid(G2M = seq(xr_v2[1], xr_v2[2], length.out = 300),
                     S   = seq(yr_v2[1], yr_v2[2], length.out = 300))
gr_v2$Phase <- factor(assign_phase(gr_v2$S, gr_v2$G2M, cc_params), lv)

## G1 box: max(zS, zG2M) <= t
bl_v2 <- data.frame(x = c(xr_v2[1], t_v2), xend = c(t_v2, t_v2),
                    y = c(t_v2, yr_v2[1]), yend = c(t_v2, t_v2))
## S / G2M boundary: zG2M - zS = b  ->  S = G2M - b, starting at the edge of the G1 box
st_v2 <- if (b_v2 >= 0) c(x = t_v2, y = t_v2 - b_v2) else c(x = t_v2 + b_v2, y = t_v2)
ye_v2 <- min(yr_v2[2], xr_v2[2] - b_v2)
dl_v2 <- data.frame(x = st_v2[["x"]], y = st_v2[["y"]], xend = ye_v2 + b_v2, yend = ye_v2)

base_layers_v2 <- list(
  geom_raster(data = gr_v2, aes(G2M, S, fill = Phase), alpha = 0.10, inherit.aes = FALSE, show.legend = FALSE),
  geom_segment(data = bl_v2, aes(x = x, xend = xend, y = y, yend = yend), linetype = "dashed",
               linewidth = 0.3, colour = "grey30", inherit.aes = FALSE),
  geom_segment(data = dl_v2, aes(x = x, xend = xend, y = y, yend = yend), linetype = "dashed",
               linewidth = 0.3, colour = "grey30", inherit.aes = FALSE),
  scale_fill_manual(values = phase_cols),
  coord_cartesian(xlim = xr_v2, ylim = yr_v2, expand = FALSE),
  labs(x = sprintf("G2/M score (z, relative to %s)", ref_group),
       y = sprintf("S score (z, relative to %s)", ref_group)))

## ---- (a) all cells ----
pa_v2 <- ggplot() + base_layers_v2 +
  geom_point(data = d_v2, aes(G2M, S, colour = Phase), size = 0.5, alpha = 0.75) +
  scale_colour_manual(values = phase_cols, name = "Assigned phase", drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  labs(title = sprintf("All cells (n = %d)", nrow(d_v2)), subtitle = pct_v2(d_v2$Phase), tag = "a") +
  sc_theme

## ---- (b, c) highlighted groups ----
hl_panel_v2 <- function(g, tg_lab) {
  h <- d_v2[d_v2$group %in% g, ]
  ggplot() + base_layers_v2 +
    geom_point(data = d_v2, aes(G2M, S), colour = "grey82", size = 0.4) +
    geom_point(data = h, aes(G2M, S, fill = Phase), shape = 21, colour = "black", stroke = 0.25, size = 1.3) +
    guides(fill = "none") +
    labs(title = sprintf("%s cells (n = %d)", g, nrow(h)), subtitle = pct_v2(h$Phase), tag = tg_lab) +
    sc_theme
}
hl_groups_v2 <- c(ref_group, test_group)
hl_plots_v2  <- lapply(seq_along(hl_groups_v2), function(i) hl_panel_v2(hl_groups_v2[i], letters[i + 1]))
n_top_v2     <- 1 + length(hl_plots_v2)

## ---- (d) stacked phase composition: one bar per group ----
comp_v2 <- do.call(rbind, lapply(c(ref_group, test_group), function(g) {
  cc <- if (g == ref_group) ref_cells else test_cells
  k  <- as.vector(table(factor(phase4[cc], lv)))
  data.frame(group = g, Phase = lv, n_group = length(cc), n_phase = k, prop = k / length(cc))
}))
comp_v2$group <- factor(comp_v2$group, c(ref_group, test_group))
comp_v2$Phase <- factor(comp_v2$Phase, lv)
grp_lab_v2 <- setNames(sprintf("%s\n(n = %d)", c(ref_group, test_group), c(length(ref_cells), length(test_cells))),
                       c(ref_group, test_group))

pd_v2 <- ggplot(comp_v2, aes(group, prop, fill = Phase)) +
  geom_col(width = 0.6, position = position_stack(reverse = TRUE), colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(prop >= 0.04, sprintf("%.0f%%", 100 * prop), "")),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            size = (base - 1) / ggplot2::.pt, colour = "white", fontface = "bold") +
  scale_fill_manual(values = phase_cols, name = NULL, drop = FALSE) +
  scale_x_discrete(labels = grp_lab_v2) +
  scale_y_continuous(labels = percent, breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(x = NULL, y = "Cells", tag = letters[n_top_v2 + 1],
       subtitle = sprintf("Fisher's exact test, %s vs %s: p = %s", test_group, ref_group, fmtp_v2(f_p))) +
  theme_classic(base_size = base) +
  theme(legend.position = "right", legend.key.size = unit(3, "mm"),
        plot.subtitle = element_text(size = base - 1, hjust = 0.5),
        plot.tag = element_text(face = "bold", size = base + 2))

## ---- (e) reused from Figure 1, re-tagged ----
pe_v2 <- pe + labs(tag = letters[n_top_v2 + 2])

## ---- assemble and save ----
figv2_prefix <- out(sprintf("Figv2_phase_assignment_%s", tag))
top_v2    <- wrap_plots(c(list(pa_v2), hl_plots_v2), nrow = 1, guides = "collect") & theme(legend.position = "bottom")
bottom_v2 <- wrap_plots(pd_v2, pe_v2, nrow = 1, widths = c(0.75, 1.15))
figv2     <- wrap_plots(top_v2, bottom_v2, ncol = 1, heights = c(1.1, 1))
ggsave(paste0(figv2_prefix, ".pdf"), figv2, width = 180, height = 160, units = "mm", device = pdf_dev)
ggsave(paste0(figv2_prefix, ".png"), figv2, width = 180, height = 160, units = "mm", dpi = 600, bg = "white")
print(figv2)

write.csv(d_v2, paste0(figv2_prefix, "_sourcedata_cells.csv"), row.names = FALSE)
write.csv(comp_v2, paste0(figv2_prefix, "_sourcedata_d.csv"), row.names = FALSE)

capv2 <- paste0(
  "Cell-cycle phase assignment and the effect of ", test_group, " perturbation. ",
  "(a) G2/M (x-axis) and S (y-axis) module scores of all cells (n = ", nrow(d_v2), "), standardized to ", ref_group,
  " cells (z-scores). Dashed lines and shading show the assignment rule: cells with max(zS, zG2M) <= t are G1; ",
  "remaining cells are G2M if zG2M - zS > b and S otherwise. The cut-offs t = ", sprintf("%.2f", t_v2),
  " and b = ", sprintf("%.2f", b_v2), " were calibrated on ", ref_group, " cells only, to match FACS-measured phase fractions (G1 ",
  sprintf("%.0f%%, S %.0f%%, G2M %.0f%%", 100 * facs_ntc["G1"], 100 * facs_ntc["S"], 100 * facs_ntc["G2M"]),
  "), and applied unchanged to all cells. (b, c) ", ref_group, " and ", test_group, " cells highlighted. ",
  "(d) Phase composition of ", ref_group, " (n = ", length(ref_cells), ") and ", test_group,
  " (n = ", length(test_cells), ") cells; Fisher's exact test p = ", fmtp_v2(f_p), ". ",
  "(e) Threshold-free comparison of module scores; two-sided Wilcoxon rank-sum test ",
  "(S p = ", fmtp_v2(w_s), "; G2/M p = ", fmtp_v2(w_g2m), ").")
writeLines(capv2, paste0(figv2_prefix, "_caption.txt"))
