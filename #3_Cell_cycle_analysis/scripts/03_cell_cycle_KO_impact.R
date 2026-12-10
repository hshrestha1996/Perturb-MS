##################################################################################
## Step 3. Cell-cycle impact of KOs: RNA (Perturb-seq) and protein (Perturb-MS)
##         v5.0.0_PanelD_mod (was cell_cycle_KO_impact_v5.0.0_panelD_mod.R)
##
##   settings : config/KO_impact.R
##   input    : per-cell phase calls from steps 1 and 2
##                output/cell_cycle_SCP_v5.0.0/cell_phase_SCP_v5.0.0.csv
##                output/cell_cycle_RNA_v5.0.2/cell_phase_RNA_v5.0.2.csv
##              (run steps 1 and 2 first; see input/readme.txt)
##   output   : output/cell_cycle_KO_impact_v5.0.0_PanelD_mod/
##
## Run from any folder:   Rscript scripts/03_cell_cycle_KO_impact.R
## or open this file in RStudio and click "Source". Runtime about 2 min.
##
## QUESTIONS -> FIGURE 4
##  a  Which KOs change the cell cycle most?   impact = share of cells in a different phase
##                                              (total variation distance, TVD) vs reference
##  b  How do they change it?                   G1 / S / G2M composition (stacked bars)
##  c  Do they act at the G1/S transition?      G1/S index = log2 odds ratio of G1 vs S cells,
##                                              KO vs reference (G2M cells left out)
##                                                > 0  cells held in G1 (G1/S delay)
##                                                < 0  cells pass into S more readily
##  d  Do RNA and protein agree?                change in G1 fraction, RNA vs protein
##  e  Do RNA hits replicate?                   same KO in two independent sgRNA sub-libraries
##
## STATISTICS
##  Reference   each KO vs all OTHER KO cells (default). In the protein data NTC cells hold
##              more S cells than the KO population as a whole (checked within plate),
##              so NTC would make nearly every KO look 'G1 up'. The NTC comparison is kept
##              as a sensitivity analysis (Fig S5, Table S7).
##  Test        exact-conditional Monte Carlo: KO cells are re-drawn from the KO + reference
##              cells of the SAME plate (protein) / sample (RNA), 20,000 times, so plate and
##              batch effects cannot create a difference. Two statistics from the same draws:
##              TVD (impact, one-sided) and G1/S index (two-sided). BH FDR per modality.
##  Ranking     combined impact z (Stouffer) = sum of per-modality z / sqrt(n modalities),
##              z = (observed TVD - mean of chance TVD) / SD of chance TVD.
##
## OUTPUTS
##  Fig4_KO_cell_cycle_impact      main figure (a-e); _dRefMinusKO: panel d redrawn as Ref - KO
##  Fig4a_global_changev2_*        add-on: weighted (Cohen's w) and any phase change
##  Fig4a_cell_cycle_alteration_*  add-on: simple lollipop version of Fig 4a
##  Fig4d_RNA_vs_protein_G1_*      add-on: panel d on its own, Ref - KO
##  FigS5_KO_impact_QC             reference check, NTC sensitivity, test calibration
##  FigS6_KO_composition_all       composition of every KO, both modalities
##  TableS7_*.csv                  all statistics, both modalities, both references
##  *_sourcedata_*.csv, *_caption.txt, methods_draft_KO_impact.txt, sessionInfo_KO_impact.txt
##################################################################################

## ---- locate the repository folder ----
find_root <- function() {
  is_root <- function(d) file.exists(file.path(d, "config", "KO_impact.R")) && dir.exists(file.path(d, "R"))
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))   # Rscript
  if (!length(f)) for (i in rev(seq_len(sys.nframe()))) {                                       # source()
    o <- sys.frame(i)$ofile; if (!is.null(o)) { f <- o; break }
  }
  if (length(f)) { d <- dirname(dirname(normalizePath(f[1], winslash = "/"))); if (is_root(d)) return(d) }
  for (d in c(".", "..")) if (is_root(d)) return(normalizePath(d, winslash = "/"))
  stop("Cannot find the repository folder. Run this script from the Cell_cycle_analysis folder.")
}
ROOT <- find_root()
if (!interactive()) pdf(NULL)      # on-screen previews go nowhere instead of ./Rplots.pdf

############# load the packages  ########
library(ggplot2)
library(patchwork)
library(scales)

##################################################################################
## SETTINGS: config/KO_impact.R
##################################################################################
source(file.path(ROOT, "config", "KO_impact.R"))
if (any(!file.exists(inputs)))
  stop("Per-cell phase file(s) not found:\n  ", paste(inputs[!file.exists(inputs)], collapse = "\n  "),
       "\nRun steps 1 and 2 first.")

out_dir <- file.path(ROOT, "output", paste0("cell_cycle_KO_impact_", version_tag)); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out     <- function(f) file.path(out_dir, f)
lv         <- c("G1", "S", "G2M")
phase_cols <- c(G1 = "#4C72B0", S = "#DD8452", G2M = "#55A868")
mod_cols   <- c(RNA = "#6A3D9A", Protein = "#B15928")
mod_shapes <- c(RNA = 21, Protein = 24)
base       <- 7
pdf_dev    <- if (capabilities("cairo")) cairo_pdf else "pdf"
set.seed(seed)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 1. Load
##################################################################################
dat <- lapply(names(inputs), function(m) {
  d <- read.csv(inputs[[m]], check.names = FALSE, stringsAsFactors = FALSE)
  d <- d[!is.na(d$target_gene) & d$Phase %in% lv, ]
  d$ph_i    <- match(d$Phase, lv)
  d$stratum <- stratum_of[[m]](d)
  d$replicate <- if (!is.null(replicate_of[[m]])) replicate_of[[m]](d) else NA
  d
})
names(dat) <- names(inputs)
for (m in names(dat)) {
  d <- dat[[m]]; ko_n <- table(d$target_gene[d$target_gene != ctrl_group])
  cat(sprintf("%-7s %5d cells | %s %d | KOs %d (median %d cells; %d below %d) | strata %d\n", m, nrow(d), ctrl_group,
              sum(d$target_gene == ctrl_group), length(ko_n), as.integer(median(ko_n)), sum(ko_n < min_cells), min_cells,
              length(unique(d$stratum))))
}

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## 2. Statistics
##################################################################################
fr     <- function(ph_i) tabulate(ph_i, 3) / length(ph_i)
g1s    <- function(K, R) log2((K[, 1] + 0.5) / (K[, 2] + 0.5)) - log2((R[, 1] + 0.5) / (R[, 2] + 0.5))
tvd    <- function(K, R) 0.5 * rowSums(abs(K / rowSums(K) - R / rowSums(R)))
fmt_p  <- function(p) ifelse(p < 1e-4, sprintf("%.1e", p), sprintf("%.2g", p))
stars  <- function(q) ifelse(is.na(q), "", ifelse(q < 0.01, "**", ifelse(q < fdr_cut, "*", "")))

## ---- KO cells re-drawn within stratum (multivariate hypergeometric) ----
sim_ko_counts <- function(d, kc, rc, n) {
  st <- factor(d$stratum[c(kc, rc)]); ph <- d$ph_i[c(kc, rc)]
  pool <- table(st, factor(ph, 1:3)); nk <- table(st[seq_along(kc)])
  X <- matrix(0, n, 3)
  for (s in names(nk)[nk > 0]) {
    a <- pool[s, 1]; b <- pool[s, 2]; c <- pool[s, 3]; k <- nk[[s]]
    x1 <- rhyper(n, a, b + c, k); x2 <- rhyper(n, b, c, k - x1)
    X <- X + cbind(x1, x2, k - x1 - x2)
  }
  X
}

test_ko <- function(d, kc, rc, n = n_sim) {
  K <- matrix(tabulate(d$ph_i[kc], 3), 1); R <- matrix(tabulate(d$ph_i[rc], 3), 1)
  X <- sim_ko_counts(d, kc, rc, n); Rn <- matrix(K + R, n, 3, byrow = TRUE) - X
  t_obs <- tvd(K, R); t_nul <- tvd(X, Rn)
  l_obs <- g1s(K, R); l_nul <- g1s(X, Rn)
  se  <- sqrt(sum(1 / (c(K[1:2], R[1:2]) + 0.5))) / log(2)                     # Woolf SE, log2 scale
  fK  <- K / sum(K); fR <- R / sum(R)
  list(n_cells = length(kc), n_ref = length(rc),
       frac_G1 = fK[1], frac_S = fK[2], frac_G2M = fK[3],
       delta_G1 = fK[1] - fR[1], delta_S = fK[2] - fR[2], delta_G2M = fK[3] - fR[3],
       impact_TVD = t_obs, TVD_chance95 = unname(quantile(t_nul, 0.95)),
       impact_z = (t_obs - mean(t_nul)) / sd(t_nul),
       p_impact = (1 + sum(t_nul >= t_obs - 1e-12)) / (1 + n),
       G1S_log2OR = l_obs, G1S_lo = l_obs - 1.96 * se, G1S_hi = l_obs + 1.96 * se,
       p_G1S = min(1, 2 * min((1 + sum(l_nul >= l_obs - 1e-12)) / (1 + n), (1 + sum(l_nul <= l_obs + 1e-12)) / (1 + n))),
       shift_zS   = median(d$s.score[kc])   - median(d$s.score[rc]),
       shift_zG2M = median(d$g2m.score[kc]) - median(d$g2m.score[rc]),
       p_wilcox_zS   = wilcox.test(d$s.score[kc],   d$s.score[rc],   exact = FALSE)$p.value,
       p_wilcox_zG2M = wilcox.test(d$g2m.score[kc], d$g2m.score[rc], exact = FALSE)$p.value)
}

ref_index <- function(d, k, ref) {
  if (ref == "NTC") which(d$target_gene == ctrl_group) else which(d$target_gene != ctrl_group & d$target_gene != k)
}

analyse <- function(m, ref) {
  d <- dat[[m]]; ko_n <- table(d$target_gene[d$target_gene != ctrl_group])
  kos <- names(ko_n)[ko_n >= min_cells]
  r <- do.call(rbind, lapply(kos, function(k)
    data.frame(modality = m, reference = ref, KO = k, test_ko(d, which(d$target_gene == k), ref_index(d, k, ref)))))
  r$fdr_impact <- p.adjust(r$p_impact, "BH"); r$fdr_G1S <- p.adjust(r$p_G1S, "BH")
  r$fdr_wilcox_zS <- p.adjust(r$p_wilcox_zS, "BH"); r$fdr_wilcox_zG2M <- p.adjust(r$p_wilcox_zG2M, "BH")
  r$direction <- paste(lv[apply(r[, paste0("delta_", lv)], 1, which.max)], "up")
  r
}

res_all <- do.call(rbind, lapply(c(reference, setdiff(c("other_KOs", "NTC"), reference)), function(ref)
  do.call(rbind, lapply(names(dat), analyse, ref = ref))))
res <- res_all[res_all$reference == reference, ]
for (m in names(dat)) cat(sprintf("%-7s (vs %s): impact FDR < %.2f: %d | G1/S FDR < %.2f: %d\n", m, reference, fdr_cut,
                                  sum(res$fdr_impact[res$modality == m] < fdr_cut), fdr_cut,
                                  sum(res$fdr_G1S[res$modality == m] < fdr_cut)))

## ---- replication across sgRNA sub-libraries (RNA) ----
rep_res <- do.call(rbind, lapply(names(dat), function(m) {
  d <- dat[[m]]; if (all(is.na(d$replicate))) return(NULL)
  libs <- sort(unique(d$replicate[d$target_gene != ctrl_group]))
  do.call(rbind, lapply(unique(res$KO[res$modality == m]), function(k) do.call(rbind, lapply(libs, function(L) {
    kc <- which(d$target_gene == k & d$replicate == L)
    rc <- if (reference == "NTC") which(d$target_gene == ctrl_group & d$replicate == L)
          else which(d$target_gene != ctrl_group & d$target_gene != k & d$replicate == L)
    if (length(kc) < min_rep_cells || length(rc) < min_rep_cells) return(NULL)
    dl <- fr(d$ph_i[kc]) - fr(d$ph_i[rc])
    data.frame(modality = m, KO = k, library = L, n_cells = length(kc),
               delta_G1 = dl[1], delta_S = dl[2], delta_G2M = dl[3])
  }))))
}))

## ---- combined table (one row per KO) ----
wide <- Reduce(function(a, b) merge(a, b, by = "KO", all = TRUE), lapply(names(dat), function(m) {
  x <- res[res$modality == m, setdiff(names(res), c("modality", "reference"))]
  names(x)[-1] <- paste0(names(x)[-1], ".", m); x }))
zc <- as.matrix(wide[, paste0("impact_z.", names(dat))])
wide$impact_z_combined <- rowSums(zc, na.rm = TRUE) / sqrt(rowSums(!is.na(zc)))
sig <- sapply(names(dat), function(m) !is.na(wide[[paste0("fdr_impact.", m)]]) & wide[[paste0("fdr_impact.", m)]] < fdr_cut)
wide$hit <- ifelse(rowSums(sig) == length(dat), "Both", ifelse(rowSums(sig) == 0, "n.s.",
                   paste(names(dat)[apply(sig, 1, which.max)], "only")))
if (!is.null(rep_res) && nrow(rep_res)) {
  rl <- split(rep_res, rep_res$KO)
  wide$replicate_cosine <- sapply(wide$KO, function(k) {
    x <- rl[[k]]; if (is.null(x) || nrow(x) < 2) return(NA)
    v <- as.matrix(x[, paste0("delta_", lv)]); sum(v[1, ] * v[2, ]) / sqrt(sum(v[1, ]^2) * sum(v[2, ]^2)) })
}
wide <- wide[order(-wide$impact_z_combined), ]
wide$rank <- seq_len(nrow(wide))
write.csv(wide, out("TableS7_KO_impact_combined.csv"), row.names = FALSE)
write.csv(res_all, out("TableS7_KO_impact_by_modality_and_reference.csv"), row.names = FALSE)
if (!is.null(rep_res)) write.csv(rep_res, out("TableS7_KO_impact_RNA_sublibraries.csv"), row.names = FALSE)
print(head(wide[, c("rank", "KO", "impact_z_combined", "hit", paste0("delta_G1.", names(dat)), paste0("fdr_impact.", names(dat)),
                    paste0("G1S_log2OR.", names(dat)), paste0("fdr_G1S.", names(dat)))], 15), digits = 2, row.names = FALSE)

## ---- cross-modality concordance (change in G1 fraction), KO-label permutation ----
shared <- wide[!is.na(wide$delta_G1.RNA) & !is.na(wide$delta_G1.Protein), ]
rho_obs <- cor(shared$delta_G1.RNA, shared$delta_G1.Protein, method = "spearman")
rho_nul <- replicate(10000, cor(shared$delta_G1.RNA, sample(shared$delta_G1.Protein), method = "spearman"))
p_rho   <- (1 + sum(abs(rho_nul) >= abs(rho_obs))) / (1 + length(rho_nul))
rho_g1s <- cor(shared$G1S_log2OR.RNA, shared$G1S_log2OR.Protein, method = "spearman")
cat(sprintf("RNA vs protein, change in G1 fraction: Spearman %.2f (permutation p = %s, %d KOs) | G1/S index: %.2f\n",
            rho_obs, fmt_p(p_rho), nrow(shared), rho_g1s))

## ---- test calibration: pseudo-KOs drawn from the reference pool ----
pseudo <- do.call(rbind, lapply(names(dat), function(m) {
  d <- dat[[m]]; sizes <- res$n_cells[res$modality == m]
  pool <- if (reference == "NTC") which(d$target_gene == ctrl_group) else which(d$target_gene != ctrl_group)
  do.call(rbind, lapply(seq_len(n_pseudo), function(i) {
    k  <- min(sample(sizes, 1), floor(length(pool) / 2)); kc <- sample(pool, k)
    t  <- test_ko(d, kc, setdiff(pool, kc), n = 2000)
    data.frame(modality = m, n_cells = k, p_impact = t$p_impact, p_G1S = t$p_G1S)
  }))
}))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE 4
##################################################################################
fig_theme <- theme_classic(base_size = base) +
  theme(plot.tag = element_text(face = "bold", size = base + 2), plot.title = element_text(size = base, face = "bold"),
        plot.subtitle = element_text(size = base - 1), strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = base), legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = base - 1))
ref_lab <- if (reference == "NTC") ctrl_group else "Other KOs"
ref_txt <- if (reference == "NTC") ctrl_group else "other-KO"
top   <- head(wide, top_n)
y_lev <- c(rev(top$KO), ref_lab)                        # reference row on top
long  <- res[res$KO %in% top$KO, ]
long$KO_f  <- factor(long$KO, y_lev)
long$modality <- factor(long$modality, names(dat))
long$sig   <- long$fdr_impact < fdr_cut
long$fillc <- factor(ifelse(long$sig, long$direction, "n.s."), c(paste(lv, "up"), "n.s."))
dir_cols   <- c(setNames(phase_cols[lv], paste(lv, "up")), "n.s." = "white")
ydisc <- scale_y_discrete(limits = y_lev, drop = FALSE)

## ---- (a) impact: share of cells in a different phase, vs chance ----
pa <- ggplot(long, aes(y = KO_f)) +
  geom_segment(aes(x = 0, xend = 100 * TVD_chance95, yend = KO_f), colour = "grey85", linewidth = 2.2) +
  geom_segment(aes(x = 0, xend = 100 * impact_TVD, yend = KO_f), colour = "grey35", linewidth = 0.35) +
  geom_point(aes(x = 100 * impact_TVD, fill = fillc), shape = 21, size = 1.8, stroke = 0.3) +
  geom_text(aes(x = 100 * impact_TVD, label = stars(fdr_impact)), hjust = -0.5, vjust = 0.75, size = base / .pt) +
  facet_wrap(~ modality, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = dir_cols, name = sprintf("Phase increased\n(FDR < %.2f)", fdr_cut), drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25)), breaks = breaks_pretty(3)) + ydisc +
  labs(x = "Cells in a different phase (%)", y = NULL, tag = "a", title = "Which KOs change the cell cycle",
       subtitle = sprintf("grey band: 95%% chance range; * FDR < %.2f, ** < 0.01", fdr_cut)) +
  guides(fill = guide_legend(nrow = 2)) +
  fig_theme + theme(legend.position = "bottom", legend.title = element_text(size = base - 1))

## ---- (b) composition, reference on top, reference boundaries dashed ----
ref_comp <- do.call(rbind, lapply(names(dat), function(m) {
  d <- dat[[m]]; rc <- if (reference == "NTC") d$target_gene == ctrl_group else d$target_gene != ctrl_group
  data.frame(modality = m, KO = ref_lab, Phase = lv, prop = fr(d$ph_i[rc]))
}))
comp <- rbind(ref_comp, do.call(rbind, lapply(seq_len(nrow(long)), function(i)
  data.frame(modality = long$modality[i], KO = long$KO[i], Phase = lv,
             prop = unlist(long[i, paste0("frac_", lv)])))))
comp$KO <- factor(comp$KO, y_lev); comp$Phase <- factor(comp$Phase, lv); comp$modality <- factor(comp$modality, names(dat))
bnd <- do.call(rbind, lapply(split(ref_comp, ref_comp$modality), function(x)
  data.frame(modality = x$modality[1], x = cumsum(x$prop)[1:2])))
bnd$modality <- factor(bnd$modality, names(dat))
pb <- ggplot(comp, aes(prop, KO, fill = Phase)) +
  geom_col(width = 0.75, position = position_stack(reverse = TRUE)) +
  geom_vline(data = bnd, aes(xintercept = x), linetype = "dashed", linewidth = 0.3) +
  facet_wrap(~ modality, nrow = 1) +
  scale_fill_manual(values = phase_cols, name = NULL) +
  scale_x_continuous(labels = c("0", "50", "100"), breaks = c(0, 0.5, 1), expand = c(0, 0)) + ydisc +
  labs(x = "Cells (%)", y = NULL, tag = "b", title = "How the phase distribution changes",
       subtitle = sprintf("dashed: %s boundaries", ref_txt)) +
  fig_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom",
                    panel.spacing = unit(4, "mm"))

## ---- (c) G1/S index with 95% CI ----
lim_c <- min(4, max(1.5, ceiling(max(abs(c(long$G1S_lo[long$modality == "RNA"], long$G1S_hi[long$modality == "RNA"])), na.rm = TRUE))))
long$G1S_lo_c <- pmax(long$G1S_lo, -lim_c); long$G1S_hi_c <- pmin(long$G1S_hi, lim_c)
long$G1S_c <- pmin(pmax(long$G1S_log2OR, -lim_c), lim_c)
long$g1s_star <- stars(long$fdr_G1S)
pdg <- position_dodge(width = 0.6)
pc <- ggplot(long, aes(x = G1S_c, y = KO_f, colour = modality, fill = modality, shape = modality)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf, fill = phase_cols[["G1"]], alpha = 0.06) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = phase_cols[["S"]], alpha = 0.06) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_linerange(aes(xmin = G1S_lo_c, xmax = G1S_hi_c), position = pdg, linewidth = 0.4) +
  geom_point(position = pdg, size = 1.5, stroke = 0.3, colour = "black") +
  geom_text(aes(x = G1S_hi_c, label = g1s_star), position = pdg, hjust = -0.3, vjust = 0.75,
            size = base / .pt, colour = "black", show.legend = FALSE) +
  annotate("text", x = c(-lim_c, lim_c), y = length(y_lev) + 0.1, label = c("S entry favoured", "held in G1"),
           hjust = c(0, 1), vjust = 0, size = (base - 1) / .pt, colour = "grey30") +
  scale_colour_manual(values = mod_cols, name = NULL) + scale_fill_manual(values = mod_cols, name = NULL) +
  scale_shape_manual(values = mod_shapes, name = NULL) +
  scale_x_continuous(limits = c(-lim_c, lim_c), oob = squish) + ydisc +
  coord_cartesian(clip = "off") +
  labs(x = "G1/S index: log2 odds ratio (G1 vs S)", y = NULL, tag = "c", title = "Effect at the G1/S transition",
       subtitle = sprintf("95%% CI; * FDR < %.2f; CIs cut at +/-%g", fdr_cut, lim_c)) +
  fig_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom")

## ---- (d) RNA vs protein: change in G1 fraction ----
hit_cols <- c("Both" = "black", "RNA only" = mod_cols[["RNA"]], "Protein only" = mod_cols[["Protein"]], "n.s." = "grey80")
shared$hit <- factor(shared$hit, names(hit_cols))
lab_d <- shared[shared$hit != "n.s." | shared$KO %in% head(top$KO, 5), ]
pd <- ggplot(shared, aes(100 * delta_G1.RNA, 100 * delta_G1.Protein)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "grey40", fill = "grey88", linewidth = 0.4) +
  geom_point(aes(fill = hit), shape = 21, size = 1.8, stroke = 0.3) +
  scale_fill_manual(values = hit_cols, name = sprintf("Impact FDR < %.2f", fdr_cut), drop = FALSE) +
  labs(x = "RNA: change in G1 cells (% points)", y = "Protein: change in G1 cells (% points)", tag = "d",
       title = "RNA vs protein: change in G1",
       subtitle = sprintf("Spearman %.2f, permutation p = %s (%d KOs)", rho_obs, fmt_p(p_rho), nrow(shared))) +
  fig_theme + theme(legend.position = "right")
if (requireNamespace("ggrepel", quietly = TRUE)) {
  pd <- pd + ggrepel::geom_text_repel(data = lab_d, aes(label = KO), size = (base - 1) / .pt, segment.size = 0.2,
                                      min.segment.length = 0, max.overlaps = Inf, seed = 1)
} else pd <- pd + geom_text(data = lab_d, aes(label = KO), size = (base - 1) / .pt, vjust = -0.8, check_overlap = TRUE)

## ---- (e) RNA hits in each sgRNA sub-library ----
if (!is.null(rep_res) && nrow(rep_res)) {
  rna_hits <- wide$KO[!is.na(wide$fdr_impact.RNA) & wide$fdr_impact.RNA < fdr_cut]
  if (!length(rna_hits)) rna_hits <- head(wide$KO[order(wide$p_impact.RNA)], 6)
  rh <- rep_res[rep_res$KO %in% rna_hits, ]
  rh <- do.call(rbind, lapply(lv, function(p) data.frame(KO = rh$KO, library = rh$library, Phase = p, delta = rh[[paste0("delta_", p)]])))
  rh$Phase <- factor(rh$Phase, lv); rh$KO <- factor(rh$KO, rev(intersect(wide$KO, rna_hits)))
  agree <- mean(wide$replicate_cosine[wide$KO %in% rna_hits] > 0, na.rm = TRUE)
  cos_all <- median(wide$replicate_cosine, na.rm = TRUE); cos_hit <- median(wide$replicate_cosine[wide$KO %in% rna_hits], na.rm = TRUE)
  libs <- sort(unique(rh$library))
  pe <- ggplot(rh, aes(100 * delta, KO, fill = Phase, alpha = library)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = NA) +
    facet_wrap(~ Phase, nrow = 1) +
    scale_fill_manual(values = phase_cols, guide = "none") +
    scale_alpha_manual(values = setNames(c(1, 0.45)[seq_along(libs)], libs), name = "sgRNA\nsub-library") +
    labs(x = sprintf("Change vs %s cells (%% points)", ref_txt), y = NULL, tag = "e", title = "RNA hits in each sgRNA sub-library",
         subtitle = sprintf("same phenotype in both: %.0f%% of hits | median cosine: hits %.2f, all KOs %.2f",
                            100 * agree, cos_hit, cos_all)) +
    fig_theme + theme(legend.position = "right")
} else pe <- plot_spacer()

## ---- assemble and save ----
fig4_prefix <- out(sprintf("Fig4_KO_cell_cycle_impact_%s", version_tag))
top_row <- pa + pb + pc + plot_layout(widths = c(1.05, 1, 0.75))
bot_row <- pd + pe + plot_layout(widths = c(1, 1.15))
fig4 <- wrap_plots(top_row, bot_row, ncol = 1, heights = c(1.55, 1))
fig4_h <- 95 + 3.4 * (length(y_lev))
ggsave(paste0(fig4_prefix, ".pdf"), fig4, width = 180, height = fig4_h, units = "mm", device = pdf_dev)
ggsave(paste0(fig4_prefix, ".png"), fig4, width = 180, height = fig4_h, units = "mm", dpi = 600, bg = "white")
print(fig4)
write.csv(long[, c("modality", "KO", "n_cells", "impact_TVD", "TVD_chance95", "fdr_impact", "direction")],
          paste0(fig4_prefix, "_sourcedata_a.csv"), row.names = FALSE)
write.csv(comp, paste0(fig4_prefix, "_sourcedata_b.csv"), row.names = FALSE)
write.csv(long[, c("modality", "KO", "G1S_log2OR", "G1S_lo", "G1S_hi", "p_G1S", "fdr_G1S")],
          paste0(fig4_prefix, "_sourcedata_c.csv"), row.names = FALSE)
write.csv(shared[, c("KO", "delta_G1.RNA", "delta_G1.Protein", "hit")], paste0(fig4_prefix, "_sourcedata_d.csv"), row.names = FALSE)
if (!is.null(rep_res)) write.csv(rh, paste0(fig4_prefix, "_sourcedata_e.csv"), row.names = FALSE)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE S5: reference check, NTC sensitivity, test calibration
##################################################################################
## ---- (a) NTC vs all KO cells, per modality, within-stratum odds ratio for S ----
ref_chk <- do.call(rbind, lapply(names(dat), function(m) {
  d <- dat[[m]]; isN <- d$target_gene == ctrl_group
  st <- d$stratum %in% unique(d$stratum[isN])
  mh <- mantelhaen.test(table(factor(!isN[st], c(FALSE, TRUE)), factor(d$Phase[st] == "S", c(TRUE, FALSE)), d$stratum[st]))
  rbind(data.frame(modality = m, group = ctrl_group, Phase = lv, prop = fr(d$ph_i[isN]), n = sum(isN), mh_or = unname(mh$estimate), mh_p = mh$p.value),
        data.frame(modality = m, group = "All KO cells", Phase = lv, prop = fr(d$ph_i[!isN]), n = sum(!isN), mh_or = unname(mh$estimate), mh_p = mh$p.value))
}))
ref_chk$Phase <- factor(ref_chk$Phase, lv); ref_chk$group <- factor(ref_chk$group, c(ctrl_group, "All KO cells"))
ref_chk$modality <- factor(ref_chk$modality, names(dat))
ref_lbl <- unique(ref_chk[, c("modality", "mh_or", "mh_p")])
ref_lbl$lab <- sprintf("S-phase OR = %.2f\np = %s", ref_lbl$mh_or, fmt_p(ref_lbl$mh_p))
s_a <- ggplot(ref_chk, aes(group, prop, fill = Phase)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  geom_text(data = ref_lbl, aes(x = 1.5, y = 1.02, label = lab), inherit.aes = FALSE, vjust = 0, size = (base - 1.5) / .pt, lineheight = 0.9) +
  facet_wrap(~ modality) +
  scale_fill_manual(values = phase_cols, name = NULL) +
  scale_y_continuous(labels = percent, breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0.2))) +
  labs(x = NULL, y = "Cells", tag = "a", title = sprintf("%s vs all KO cells", ctrl_group),
       subtitle = sprintf("OR: odds of S, %s vs KO cells, within strata", ctrl_group)) +
  fig_theme + theme(legend.position = "bottom")

## ---- (b) KO ranking: other-KO reference vs NTC reference ----
sens <- merge(res_all[res_all$reference == "other_KOs", c("modality", "KO", "p_impact", "fdr_impact")],
              res_all[res_all$reference == "NTC", c("modality", "KO", "p_impact", "fdr_impact")],
              by = c("modality", "KO"), suffixes = c(".other", ".NTC"))
sens_n <- sapply(split(sens, sens$modality), function(x) sprintf("%d vs %d", sum(x$fdr_impact.other < fdr_cut), sum(x$fdr_impact.NTC < fdr_cut)))
sens$modality <- factor(sens$modality, names(dat))
s_b <- ggplot(sens, aes(-log10(p_impact.other), -log10(p_impact.NTC), colour = modality, shape = modality, fill = modality)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_point(size = 1.4, stroke = 0.3, colour = "black") +
  scale_fill_manual(values = mod_cols, name = NULL) + scale_shape_manual(values = mod_shapes, name = NULL) +
  scale_colour_manual(values = mod_cols, name = NULL) +
  labs(x = expression(-log[10]~italic(P)~"vs other KOs"), y = bquote(-log[10]~italic(P)~"vs"~.(ctrl_group)), tag = "b",
       title = "Reference choice", subtitle = paste0("KOs at FDR < ", fdr_cut, ", other KOs vs ", ctrl_group, ":\n",
                                                     paste(sprintf("%s %s", names(sens_n), sens_n), collapse = "; "))) +
  fig_theme + theme(legend.position = "bottom")

## ---- (c) test calibration (QQ), pseudo-KOs vs real KOs ----
qq <- function(p, set, m) { p <- sort(p); data.frame(modality = m, set = set, expected = -log10(ppoints(length(p))), observed = -log10(p)) }
qq_df <- do.call(rbind, lapply(names(dat), function(m) rbind(
  qq(pseudo$p_impact[pseudo$modality == m], "pseudo-KOs", m), qq(res$p_impact[res$modality == m], "KOs", m))))
qq_df$modality <- factor(qq_df$modality, names(dat))
cal <- sapply(names(dat), function(m) 100 * mean(pseudo$p_impact[pseudo$modality == m] < 0.05))
s_c <- ggplot(qq_df, aes(expected, observed, colour = set)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_point(size = 0.8, alpha = 0.8) +
  facet_wrap(~ modality, scales = "free_y") +
  scale_colour_manual(values = c("pseudo-KOs" = "grey60", "KOs" = "#C44E52"), name = NULL) +
  labs(x = expression(Expected~-log[10]~italic(P)), y = expression(Observed~-log[10]~italic(P)), tag = "c",
       title = "Test calibration", subtitle = paste0("pseudo-KOs with p < 0.05: ", paste(sprintf("%s %.1f%%", names(cal), cal), collapse = ", "))) +
  fig_theme + theme(legend.position = "bottom")

figS5 <- s_a | s_b | s_c
ggsave(out(sprintf("FigS5_KO_impact_QC_%s.pdf", version_tag)), figS5, width = 180, height = 75, units = "mm", device = pdf_dev)
ggsave(out(sprintf("FigS5_KO_impact_QC_%s.png", version_tag)), figS5, width = 180, height = 75, units = "mm", dpi = 600, bg = "white")
print(figS5)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE S6: composition of every tested KO (ordered by combined impact)
##################################################################################
all_lev <- c(rev(wide$KO), ref_lab)
comp_all <- rbind(ref_comp, do.call(rbind, lapply(seq_len(nrow(res)), function(i)
  data.frame(modality = res$modality[i], KO = res$KO[i], Phase = lv, prop = unlist(res[i, paste0("frac_", lv)])))))
comp_all$KO <- factor(comp_all$KO, all_lev); comp_all$Phase <- factor(comp_all$Phase, lv)
comp_all$modality <- factor(comp_all$modality, names(dat))
n_all <- rbind(data.frame(modality = res$modality, KO = res$KO, n = res$n_cells, star = stars(res$fdr_impact)))
n_all$KO <- factor(n_all$KO, all_lev); n_all$modality <- factor(n_all$modality, names(dat))
figS6 <- ggplot(comp_all, aes(prop, KO, fill = Phase)) +
  geom_col(width = 0.75, position = position_stack(reverse = TRUE)) +
  geom_vline(data = bnd, aes(xintercept = x), linetype = "dashed", linewidth = 0.3) +
  geom_text(data = n_all, aes(x = 1.02, y = KO, label = paste0(n, star)), inherit.aes = FALSE, hjust = 0, size = (base - 1.5) / .pt) +
  facet_wrap(~ modality, nrow = 1) +
  scale_fill_manual(values = phase_cols, name = NULL) +
  scale_x_continuous(labels = percent, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  scale_y_discrete(limits = all_lev, drop = FALSE) + coord_cartesian(clip = "off") +
  labs(x = "Cells", y = NULL, title = "Phase composition of every KO",
       subtitle = sprintf("ordered by combined impact; right: cells per KO, * FDR < %.2f; dashed: %s boundaries", fdr_cut, ref_txt)) +
  fig_theme + theme(legend.position = "bottom", panel.spacing = unit(8, "mm"), plot.margin = margin(5.5, 14, 5.5, 5.5))
ggsave(out(sprintf("FigS6_KO_composition_all_%s.pdf", version_tag)), figS6, width = 120, height = 30 + 3 * length(all_lev), units = "mm", device = pdf_dev)
ggsave(out(sprintf("FigS6_KO_composition_all_%s.png", version_tag)), figS6, width = 120, height = 30 + 3 * length(all_lev), units = "mm", dpi = 600, bg = "white")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## Caption and methods (numbers filled in)
##################################################################################
n_hits <- sapply(names(dat), function(m) sum(res$fdr_impact[res$modality == m] < fdr_cut))
cap4 <- paste0(
  "Cell-cycle impact of each knockout in RNA (Perturb-seq) and protein (Perturb-MS) data. Each KO is compared with ",
  if (reference == "NTC") paste0(ctrl_group, " cells") else "all other KO cells", "; p-values come from ", n_sim,
  " re-draws of KO cells within plate (protein) or sample (RNA), and FDR is Benjamini-Hochberg within each modality. ",
  "(a) Share of cells whose phase would have to change to turn the reference distribution into the KO distribution ",
  "(total variation distance); grey bands show the 95th percentile expected by chance for that KO's cell number; ",
  "filled points have FDR < ", fdr_cut, " and are coloured by the phase that increases most. The ", nrow(top),
  " KOs with the highest combined impact (Stouffer z across modalities) are shown. (b) G1/S/G2M composition of the same KOs; ",
  "the top row and dashed lines show the reference. (c) G1/S index: log2 odds ratio of G1 to S cells in the KO versus the ",
  "reference, with 95% Woolf CIs; positive values mean cells are held in G1, negative values mean cells pass into S more readily. ",
  "(d) Change in the G1 fraction, RNA versus protein, for ", nrow(shared), " KOs measured in both; line: linear fit with 95% band; ",
  sprintf("Spearman %.2f, p = %s from 10,000 permutations of KO labels. ", rho_obs, fmt_p(p_rho)),
  if (!is.null(rep_res)) paste0("(e) Change in each phase for KOs with RNA FDR < ", fdr_cut,
    ", computed separately in the two sgRNA sub-libraries (solid and light bars). ") else "",
  "KOs reaching FDR < ", fdr_cut, ": ", paste(sprintf("%s %d of %d", names(n_hits), n_hits, table(res$modality)[names(n_hits)]), collapse = ", "), ".")
writeLines(cap4, paste0(fig4_prefix, "_caption.txt"))

methods_txt <- paste0(
  "KO impact on the cell cycle. Phase calls (G1, S, G2M) from the NTC-calibrated assignment were compared between the cells of ",
  "each KO (at least ", min_cells, " cells) and ", if (reference == "NTC") paste0(ctrl_group, " cells") else
  paste0("all other KO cells (", ctrl_group, " cells differed from the KO population in the protein data; Fig. S5a)"), ". ",
  "Impact was the total variation distance between the two phase distributions. The G1/S index was the log2 odds ratio of G1 ",
  "to S cells (0.5 added to each count), with Woolf 95% CIs. Significance was obtained by re-drawing the KO cells ", n_sim,
  " times from the KO and reference cells of the same plate (protein) or sample (RNA) without replacement, which keeps ",
  "the number of KO cells per plate fixed and removes plate and batch effects; p = (1 + draws at least as extreme) / (1 + ", n_sim,
  "), one-sided for impact and two-sided for the G1/S index, Benjamini-Hochberg adjusted within each modality. ",
  "KOs were ranked by a combined impact z-score (Stouffer), in which each modality's z is the observed impact minus the ",
  "mean impact under re-drawing, divided by its standard deviation. RNA-protein concordance was the Spearman correlation of the ",
  "change in G1 fraction across ", nrow(shared), " shared KOs, tested with 10,000 permutations of KO labels. ",
  "Test calibration was checked with ", n_pseudo, " pseudo-KOs per modality drawn at random from the reference cells ",
  sprintf("(%s with p < 0.05). ", paste(sprintf("%s %.1f%%", names(cal), cal), collapse = ", ")),
  "Results with ", ctrl_group, " as reference are reported in Table S7.")
writeLines(methods_txt, out("methods_draft_KO_impact.txt"))
writeLines(capture.output(sessionInfo()), out("sessionInfo_KO_impact.txt"))
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE 4a (add-on): global cell-cycle change, KOs sorted by the proteome
##   a1  Weighted change   Cohen's w = sqrt( sum over phases (pKO - pRef)^2 / pRef )
##                         every phase counts, each change scaled by how common that
##                         phase is in the reference: 5 points more S (rare) counts more
##                         than 5 points more G1 (common). Rough guide: 0.1 small,
##                         0.3 medium, 0.5 large.
##   a2  Any phase change  total variation distance (same as panel a): share of cells
##                         that would have to change phase, all phases counted equally.
##   Rows: largest -> smallest protein value of THAT metric; KOs with no protein data
##   follow, sorted by RNA. Points are not coloured by phase (global change only):
##   filled = FDR < fdr_cut in that modality, white = n.s.
##   Significance for w uses the same within-plate / within-sample re-draws as above.
##   Needs objects from the main script: dat, res, reference, ref_index, sim_ko_counts,
##   stars, fig_theme, mod_cols, n_sim, fdr_cut, top_n, seed, out, version_tag, pdf_dev
##################################################################################
sort_modality <- "Protein"         # modality that sets the row order
top_n_a       <- top_n             # rows shown (all tested KOs if fewer)

## ---- weighted change (Cohen's w), same re-draw test as TVD ----
cohen_w <- function(K, R) {
  pK <- K / rowSums(K); pR <- R / rowSums(R)
  sqrt(rowSums((pK - pR)^2 / pmax(pR, 1e-9)))
}
set.seed(seed + 1)
gw <- do.call(rbind, lapply(names(dat), function(m) {
  d <- dat[[m]]
  do.call(rbind, lapply(res$KO[res$modality == m], function(k) {
    kc <- which(d$target_gene == k); rc <- ref_index(d, k, reference)
    K  <- matrix(tabulate(d$ph_i[kc], 3), 1); R <- matrix(tabulate(d$ph_i[rc], 3), 1)
    X  <- sim_ko_counts(d, kc, rc, n_sim); Rn <- matrix(K + R, n_sim, 3, byrow = TRUE) - X
    w_obs <- cohen_w(K, R); w_nul <- cohen_w(X, Rn)
    data.frame(modality = m, KO = k, weighted_w = w_obs, w_chance95 = unname(quantile(w_nul, 0.95)),
               w_z = (w_obs - mean(w_nul)) / sd(w_nul),
               p_weighted = (1 + sum(w_nul >= w_obs - 1e-12)) / (1 + n_sim))
  }))
}))
gw$fdr_weighted <- ave(gw$p_weighted, gw$modality, FUN = function(p) p.adjust(p, "BH"))
glob <- merge(res[, c("modality", "KO", "n_cells", "impact_TVD", "TVD_chance95", "impact_z", "p_impact", "fdr_impact")],
              gw, by = c("modality", "KO"))
for (m in names(dat)) cat(sprintf("%-7s (vs %s): weighted change FDR < %.2f: %d | any phase change FDR < %.2f: %d\n",
                                  m, reference, fdr_cut, sum(glob$fdr_weighted[glob$modality == m] < fdr_cut),
                                  fdr_cut, sum(glob$fdr_impact[glob$modality == m] < fdr_cut)))

## ---- row order: sort modality first (desc), then KOs measured only elsewhere ----
order_by_sort_modality <- function(col) {
  p  <- glob[glob$modality == sort_modality, ]; p <- p$KO[order(-p[[col]])]
  o  <- glob[glob$modality != sort_modality & !glob$KO %in% p, ]
  o  <- o[order(-o[[col]]), ]; o <- o$KO[!duplicated(o$KO)]
  head(c(p, o), top_n_a)
}

metrics_a <- list(
  weighted = list(val = "weighted_w", chance = "w_chance95", fdr = "fdr_weighted", scale = 1, tag = "a",
                  title = "Weighted cell-cycle change", xlab = "Cohen's w (phase changes weighted by 1 / reference share)"),
  any      = list(val = "impact_TVD", chance = "TVD_chance95", fdr = "fdr_impact", scale = 100, tag = "b",
                  title = "Any phase change", xlab = "Cells in a different phase (%)"))
mod_order <- c(sort_modality, setdiff(names(dat), sort_modality))
fill_a    <- c(mod_cols[mod_order], "n.s." = "white")

plot_global <- function(mt) {
  ko_ord <- order_by_sort_modality(mt$val)
  g <- glob[glob$KO %in% ko_ord, ]
  g$KO_f     <- factor(g$KO, rev(ko_ord))
  g$modality <- factor(g$modality, mod_order)
  g$x  <- mt$scale * g[[mt$val]]; g$xc <- mt$scale * g[[mt$chance]]; g$q <- g[[mt$fdr]]
  g$fillc <- factor(ifelse(g$q < fdr_cut, as.character(g$modality), "n.s."), names(fill_a))
  p <- ggplot(g, aes(y = KO_f)) +
    geom_segment(aes(x = 0, xend = xc, yend = KO_f), colour = "grey85", linewidth = 2.2) +
    geom_segment(aes(x = 0, xend = x, yend = KO_f), colour = "grey35", linewidth = 0.35) +
    geom_point(aes(x = x, fill = fillc), shape = 21, size = 1.8, stroke = 0.3) +
    geom_text(aes(x = x, label = stars(q)), hjust = -0.5, vjust = 0.75, size = base / .pt) +
    facet_wrap(~ modality, nrow = 1, scales = "free_x") +
    scale_fill_manual(values = fill_a, name = sprintf("FDR < %.2f", fdr_cut), drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.25)), breaks = breaks_pretty(3)) +
    scale_y_discrete(limits = rev(ko_ord), drop = FALSE) +
    labs(x = mt$xlab, y = NULL, tag = mt$tag, title = mt$title,
         subtitle = sprintf("sorted by %s, largest on top; grey band: 95%% chance; * FDR < %.2f, ** < 0.01",
                            tolower(sort_modality), fdr_cut)) +
    fig_theme + theme(legend.position = "bottom", legend.title = element_text(size = base - 1))
  list(plot = p, data = transform(g[, c("modality", "KO", "n_cells")], metric = mt$title,
                                  rank_in_panel = match(g$KO, ko_ord), value = g[[mt$val]],
                                  chance95 = g[[mt$chance]], fdr = g$q))
}

pa_glob <- lapply(metrics_a, plot_global)
fig4a <- (pa_glob$weighted$plot | pa_glob$any$plot) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
n_rows_a <- length(order_by_sort_modality("impact_TVD"))
fig4a_h  <- 30 + 3.2 * n_rows_a
fig4a_prefix <- out(sprintf("Fig4a_global_changev2_%s_sorted_%s", tolower(sort_modality), version_tag))
ggsave(paste0(fig4a_prefix, ".pdf"), fig4a, width = 240, height = fig4a_h, units = "mm", device = pdf_dev)
ggsave(paste0(fig4a_prefix, ".png"), fig4a, width = 180, height = fig4a_h, units = "mm", dpi = 600, bg = "white")
print(fig4a)

src_a <- do.call(rbind, lapply(pa_glob, `[[`, "data"))
src_a <- src_a[order(src_a$metric, src_a$rank_in_panel, src_a$modality), ]
write.csv(src_a, paste0(fig4a_prefix, "_sourcedata.csv"), row.names = FALSE)
write.csv(glob, out("TableS7_KO_global_change_weighted_and_any.csv"), row.names = FALSE)

cap4a <- paste0(
  "Global cell-cycle change of each knockout, compared with ",
  if (reference == "NTC") paste0(ctrl_group, " cells") else "all other KO cells",
  ". KOs are sorted from largest to smallest change in the ", tolower(sort_modality), " data",
  if (length(mod_order) > 1) paste0("; KOs not measured in ", tolower(sort_modality), " follow, sorted by ",
                                    paste(tolower(mod_order[-1]), collapse = "/")) else "", ". ",
  "(a) Weighted change: Cohen's w, the square root of the sum over G1, S and G2M of the squared change in the fraction ",
  "of cells divided by the reference fraction, so that a change in a less common phase counts more. ",
  "(b) Any phase change: share of cells whose phase would have to change to turn the reference distribution into the ",
  "KO distribution (total variation distance), with every phase counted equally. ",
  "Grey bands: 95th percentile expected by chance for that KO's cell number, from ", n_sim,
  " re-draws of KO cells within plate (protein) or sample (RNA); filled points: Benjamini-Hochberg FDR < ", fdr_cut,
  " within each modality. KOs reaching FDR < ", fdr_cut, ", weighted / any: ",
  paste(sapply(names(dat), function(m) sprintf("%s %d / %d of %d", m,
                                               sum(glob$fdr_weighted[glob$modality == m] < fdr_cut), sum(glob$fdr_impact[glob$modality == m] < fdr_cut),
                                               sum(glob$modality == m))), collapse = ", "), ".")
writeLines(cap4a, paste0(fig4a_prefix, "_caption.txt"))
cat("Fig 4a (global change) saved:", normalizePath(paste0(fig4a_prefix, ".pdf")), "\n")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE 4a, simple lollipop style: top KOs in the proteome, two global metrics
##   Append AFTER the Fig 4a add-on (needs its `glob` table and `sort_modality`).
##   Left:  weighted phase change (Cohen's w)
##   Right: any phase change (% of cells in a different phase, TVD)
##   Each panel shows its own top KOs, sorted largest -> smallest; * FDR < fdr_cut
##################################################################################
if (!exists("glob")) stop("Run the Fig 4a global-change add-on first (it creates `glob`).")
top_n_simple <- 20

simple_theme <- theme_classic(base_size = 8) +
  theme(plot.title = element_text(size = 8, hjust = 0.5, margin = margin(b = 6)),
        axis.text = element_text(colour = "black", size = 7), axis.title = element_text(size = 8),
        axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4),
        plot.tag = element_text(face = "bold", size = 10))

plot_simple <- function(val, fdr, scale, xlab, tag) {
  g <- glob[glob$modality == sort_modality, ]
  g <- head(g[order(-g[[val]]), ], top_n_simple)
  g$x <- scale * g[[val]]
  g$KO_f <- factor(g$KO, rev(g$KO))
  g$star <- ifelse(g[[fdr]] < fdr_cut, "*", "")
  x_max <- max(g$x) * 1.2
  ggplot(g, aes(x, KO_f)) +
    geom_segment(aes(x = 0, xend = x, yend = KO_f), colour = "grey55", linewidth = 0.35) +
    geom_point(shape = 21, size = 2, fill = "grey85", colour = "black", stroke = 0.4) +
    geom_text(aes(label = star), hjust = -0.6, vjust = 0.75, size = 9 / .pt) +
    scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0, 0.02)), breaks = breaks_pretty(3)) +
    labs(x = xlab, y = "Perturbed gene", tag = tag,
         title = sprintf("Cell-cycle alteration (top %d KO)", nrow(g))) +
    simple_theme
}

ps_weighted <- plot_simple("weighted_w", "fdr_weighted", 1,   "Weighted phase change (w)", "a")
ps_any      <- plot_simple("impact_TVD", "fdr_impact",   100, "Cell phase change (%)",             "b")
fig4a_simple <- ps_weighted | ps_any

fig4a_simple_prefix <- out(sprintf("Fig4a_cell_cycle_alteration_top%d_%s_%s", top_n_simple, tolower(sort_modality), version_tag))
ggsave(paste0(fig4a_simple_prefix, ".pdf"), fig4a_simple, width = 160, height = 80, units = "mm", device = pdf_dev)
ggsave(paste0(fig4a_simple_prefix, ".png"), fig4a_simple, width = 160, height = 80, units = "mm", dpi = 600, bg = "white")
## single panels, for placing separately
ggsave(paste0(fig4a_simple_prefix, "_weighted.pdf"), ps_weighted + labs(tag = NULL), width = 62, height = 80, units = "mm", device = pdf_dev)
ggsave(paste0(fig4a_simple_prefix, "_any.pdf"),      ps_any      + labs(tag = NULL), width = 62, height = 80, units = "mm", device = pdf_dev)
print(fig4a_simple)


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
##################################################################################
## FIGURE 4d (redo): RNA vs protein, change in G1 shown as Ref - KO
##   Append at the END of the script (needs: shared, top, fig_theme, hit_cols, base, ref_txt,
##   fdr_cut, seed, out, version_tag, pdf_dev, fig4_prefix, top_row, pe, fig4_h).
##   - axes are % G1 in reference minus % G1 in KO (= -delta_G1), so signs flip
##   - no solid fit line or 95% band; dashed least-squares line instead
##   - r (and permutation p over KO labels) printed in the panel
##   Pipeline objects are not changed; new objects end in _d2.
##################################################################################
cor_method_d2 <- "pearson"    # "pearson" (r, matches the straight line) or "spearman" (rho)
r_corner_d2   <- "topleft"    # where the r label sits: topleft, topright, bottomleft, bottomright

sh_d2 <- shared
sh_d2$G1_RefMinusKO.RNA     <- -100 * sh_d2$delta_G1.RNA      # % points, Ref - KO
sh_d2$G1_RefMinusKO.Protein <- -100 * sh_d2$delta_G1.Protein

## correlation + permutation p (KO labels shuffled, as in the main script)
set.seed(seed + 2)
r_d2     <- cor(sh_d2$G1_RefMinusKO.RNA, sh_d2$G1_RefMinusKO.Protein, method = cor_method_d2)
r_nul_d2 <- replicate(10000, cor(sh_d2$G1_RefMinusKO.RNA, sample(sh_d2$G1_RefMinusKO.Protein), method = cor_method_d2))
n_ext_d2 <- sum(abs(r_nul_d2) >= abs(r_d2))
p_r_d2   <- (1 + n_ext_d2) / (1 + length(r_nul_d2))
p_txt_d2 <- if (n_ext_d2 == 0) "italic(p) < '1E-4'" else
  sprintf("italic(p) == '%s'", if (p_r_d2 < 1e-3) sub("E-0", "E-", sprintf("%.1E", p_r_d2)) else sprintf("%.2g", p_r_d2))
r_lab_d2 <- sprintf("italic(%s) == '%.2f'*','~%s", if (cor_method_d2 == "pearson") "r" else "rho", r_d2, p_txt_d2)
cat(sprintf("Fig 4d (Ref - KO): %s = %.2f, permutation p = %.2g, %d KOs\n", cor_method_d2, r_d2, p_r_d2, nrow(sh_d2)))

## label position
pos_d2 <- list(topleft = c(-Inf, Inf, -0.08, 1.4), topright = c(Inf, Inf, 1.08, 1.4),
               bottomleft = c(-Inf, -Inf, -0.08, -0.6), bottomright = c(Inf, -Inf, 1.08, -0.6))[[r_corner_d2]]
## keep a free strip on the r-label side so gene labels cannot sit under it
top_d2  <- grepl("^top", r_corner_d2)
yr_d2   <- range(sh_d2$G1_RefMinusKO.Protein); ysp_d2 <- diff(yr_d2)
yexp_d2 <- if (top_d2) c(0.05, 0.2) else c(0.2, 0.05)
ylab_lim_d2 <- if (top_d2) c(NA, yr_d2[2] + 0.05 * ysp_d2) else c(yr_d2[1] - 0.05 * ysp_d2, NA)

lab_d2 <- sh_d2[sh_d2$hit != "n.s." | sh_d2$KO %in% head(top$KO, 5), ]
pd2 <- ggplot(sh_d2, aes(G1_RefMinusKO.RNA, G1_RefMinusKO.Protein)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey30", linewidth = 0.4, linetype = "dashed") +
  geom_point(aes(fill = hit), shape = 21, size = 1.8, stroke = 0.3) +
  annotate("text", x = pos_d2[1], y = pos_d2[2], hjust = pos_d2[3], vjust = pos_d2[4],
           label = r_lab_d2, parse = TRUE, size = (base - 1) / .pt) +
  scale_fill_manual(values = hit_cols, name = sprintf("Impact FDR < %.2f", fdr_cut), drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = yexp_d2)) +
  labs(x = "RNA: G1 cells, Ref - KO (% points)", y = "Protein: G1 cells, Ref - KO (% points)", tag = "d",
       title = "RNA vs protein: change in G1",
       subtitle = sprintf("Ref = %s cells; %d KOs measured in both", ref_txt, nrow(sh_d2))) +
  fig_theme + theme(legend.position = "right",
                    axis.line = element_blank(),                                       # full box frame for scatter
                    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5))
if (requireNamespace("ggrepel", quietly = TRUE)) {
  pd2 <- pd2 + ggrepel::geom_text_repel(data = lab_d2, aes(label = KO), size = (base - 1) / .pt, segment.size = 0.2,
                                        min.segment.length = 0, max.overlaps = Inf, seed = 1, ylim = ylab_lim_d2)
} else pd2 <- pd2 + geom_text(data = lab_d2, aes(label = KO), size = (base - 1) / .pt, vjust = -0.8, check_overlap = TRUE)

## ---- save the panel on its own ----
fig4d2_prefix <- out(sprintf("Fig4d_RNA_vs_protein_G1_RefMinusKO_%s", version_tag))
ggsave(paste0(fig4d2_prefix, ".pdf"), pd2, width = 89, height = 70, units = "mm", device = pdf_dev)
ggsave(paste0(fig4d2_prefix, ".png"), pd2, width = 89, height = 70, units = "mm", dpi = 600, bg = "white")
write.csv(sh_d2[, c("KO", "G1_RefMinusKO.RNA", "G1_RefMinusKO.Protein", "hit")],
          paste0(fig4d2_prefix, "_sourcedata.csv"), row.names = FALSE)
print(pd2)

## ---- full Fig 4 with the new panel d (new file name; original is kept) ----
fig4_d2 <- wrap_plots(top_row, pd2 + pe + plot_layout(widths = c(1, 1.15)), ncol = 1, heights = c(1.55, 1))
ggsave(paste0(fig4_prefix, "_dRefMinusKO.pdf"), fig4_d2, width = 180, height = fig4_h, units = "mm", device = pdf_dev)
ggsave(paste0(fig4_prefix, "_dRefMinusKO.png"), fig4_d2, width = 180, height = fig4_h, units = "mm", dpi = 600, bg = "white")