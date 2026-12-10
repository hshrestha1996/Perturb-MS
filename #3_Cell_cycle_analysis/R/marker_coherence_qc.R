##################################################################################
# Cell-cycle marker coherence QC
#
# For each marker, asks three questions:
#   1. Does it track the other markers of its own phase?   (item-rest correlation)
#   2. Is that better than random, abundance-matched proteins?   (permutation null)
#   3. Does it track its own phase better than the other phase?
#
# Uses the NON-imputed matrix by default: min-imputation makes proteins that go
# missing in the same low-coverage cells look correlated, which inflates
# everything. Cells are median-centered first to remove cell size / loading
# effects that make all proteins correlate positively.
#
# Nothing here uses perturbation labels, so marker selection stays independent
# of the UBE2L3-vs-NTC comparison.
##################################################################################

marker_coherence_qc <- function(
    expr,                     # proteins x cells, log scale, NAs allowed (use exp.mat)
    s.markers, g2m.markers,
    center.cells = TRUE,      # subtract each cell's median across all proteins
    method = "pearson",       # or "spearman"
    min.pairs = 50,           # min cells quantified in both proteins for a pairwise r
    nbin = 15,                # abundance bins for the matched null (as in AddModuleScore)
    n.perm = 1000,
    min.rest.cor = 0.10,      # minimum item-rest correlation to keep a marker
    fdr = 0.05,
    seed = 123
) {
  set.seed(seed)
  X <- as.matrix(expr)
  storage.mode(X) <- "double"

  shared <- intersect(s.markers, g2m.markers)
  if (length(shared)) {
    warning("Dropping markers listed in both phases: ", paste(shared, collapse = ", "))
    s.markers <- setdiff(s.markers, shared); g2m.markers <- setdiff(g2m.markers, shared)
  }
  s.markers <- intersect(s.markers, rownames(X))
  g2m.markers <- intersect(g2m.markers, rownames(X))
  markers <- c(s.markers, g2m.markers)
  phase <- setNames(c(rep("S", length(s.markers)), rep("G2M", length(g2m.markers))), markers)
  sets <- list(S = s.markers, G2M = g2m.markers)

  # Abundance bins from the raw means (before centering), for the matched null
  prot.mean <- rowMeans(X, na.rm = TRUE)
  bins <- setNames(cut(rank(prot.mean, ties.method = "random"), nbin, labels = FALSE), rownames(X))

  if (center.cells) X <- sweep(X, 2, apply(X, 2, median, na.rm = TRUE), "-")

  # Row z-scores so each protein contributes equally to a set score
  Z <- t(scale(t(X)))
  set_score <- function(prots) colMeans(Z[prots, , drop = FALSE], na.rm = TRUE)

  # ---- Pairwise marker-marker correlations --------------------------------
  M <- t(X[markers, , drop = FALSE])
  C <- suppressWarnings(cor(M, use = "pairwise.complete.obs", method = method))
  n.ov <- crossprod(!is.na(M))
  C[n.ov < min.pairs] <- NA
  diag(C) <- NA

  # ---- Item-rest correlations ---------------------------------------------
  other.of <- c(S = "G2M", G2M = "S")
  rest.cor <- t(vapply(markers, function(m) {
    own <- setdiff(sets[[phase[m]]], m)
    oth <- sets[[other.of[phase[m]]]]
    c(r_own   = suppressWarnings(cor(X[m, ], set_score(own), use = "pairwise.complete.obs", method = method)),
      r_other = suppressWarnings(cor(X[m, ], set_score(oth), use = "pairwise.complete.obs", method = method)))
  }, numeric(2)))

  # ---- Abundance-matched null ---------------------------------------------
  # Random non-marker sets with the same bin composition as each phase's set.
  pool <- setdiff(rownames(X), markers)
  pool.by.bin <- split(pool, bins[pool])
  draw_matched <- function(prots) {
    unlist(lapply(split(prots, bins[prots]), function(p) {
      cand <- pool.by.bin[[as.character(bins[p[1]])]]
      if (length(cand) < length(p)) cand <- pool          # sparse bin: fall back to all
      sample(cand, length(p))
    }), use.names = FALSE)
  }
  null.scores <- lapply(sets, function(prots) {
    vapply(seq_len(n.perm), function(i) set_score(draw_matched(prots)), numeric(ncol(X)))
  })

  p.emp <- vapply(markers, function(m) {
    nul <- suppressWarnings(cor(X[m, ], null.scores[[phase[m]]], use = "pairwise.complete.obs", method = method))
    (1 + sum(nul >= rest.cor[m, "r_own"], na.rm = TRUE)) / (1 + sum(!is.na(nul)))
  }, numeric(1))

  # ---- Assemble per-marker table ------------------------------------------
  mean_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  res <- data.frame(
    protein   = markers,
    phase     = unname(phase),
    within    = vapply(markers, function(m) mean_na(C[m, sets[[phase[m]]]]), numeric(1)),
    between   = vapply(markers, function(m) mean_na(C[m, sets[[other.of[phase[m]]]]]), numeric(1)),
    r_own     = rest.cor[, "r_own"],
    r_other   = rest.cor[, "r_other"],
    p_null    = p.emp,
    stringsAsFactors = FALSE, row.names = NULL
  )
  res$specificity <- res$r_own - res$r_other
  res$p_null_adj  <- p.adjust(res$p_null, method = "BH")

  # fits_other_phase is checked first: a marker that tracks the other phase
  # well is a reassignment candidate, which is more informative than "noise".
  res$flag <- ifelse(is.na(res$r_own), "not_enough_data",
              ifelse(res$r_other > res$r_own & res$r_other >= min.rest.cor, "fits_other_phase",
              ifelse(res$r_own < min.rest.cor | res$p_null_adj >= fdr, "low_coherence",
              ifelse(res$r_other > res$r_own, "fits_other_phase", "ok"))))
  res$keep <- res$flag == "ok"
  res <- res[order(factor(res$phase, c("S", "G2M")), -res$r_own), ]
  rownames(res) <- NULL

  # ---- Phase-level summary -------------------------------------------------
  summ <- do.call(rbind, lapply(names(sets), function(ph) {
    own <- sets[[ph]]; oth <- sets[[other.of[ph]]]
    w <- C[own, own][upper.tri(C[own, own])]
    b <- C[own, oth]
    data.frame(phase = ph, n_markers = length(own), n_keep = sum(res$keep[res$phase == ph]),
               mean_within = mean(w, na.rm = TRUE), mean_between = mean(b, na.rm = TRUE),
               median_r_own = median(res$r_own[res$phase == ph], na.rm = TRUE),
               null_mean_r = mean(unlist(lapply(own, function(m)
                 mean(suppressWarnings(cor(X[m, ], null.scores[[ph]][, 1:min(100, n.perm)],
                                           use = "pairwise.complete.obs", method = method)), na.rm = TRUE)))))
  }))

  list(markers = res, summary = summ, cor = C, phase = phase,
       keep = list(S = res$protein[res$keep & res$phase == "S"],
                   G2M = res$protein[res$keep & res$phase == "G2M"]))
}

# ---- Plots -----------------------------------------------------------------
plot_marker_qc <- function(qc, file = "marker_coherence_qc.pdf") {
  pdf(file, width = 11, height = 10)
  on.exit(dev.off())
  res <- qc$markers
  cols <- c(ok = "grey30", low_coherence = "#d7301f", fits_other_phase = "#fd8d3c",
            not_enough_data = "grey70")

  # 1. Own-phase vs other-phase item-rest correlation
  lim <- range(c(res$r_own, res$r_other), na.rm = TRUE)
  #par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
  par(mfrow = c(1, 1), mar = c(6, 6, 3, 6))
  for (ph in c("S", "G2M")) {
    d <- res[res$phase == ph, ]
    plot(d$r_other, d$r_own, pch = 19, col = cols[d$flag], xlim = lim, ylim = lim,
         xlab = "r with other-phase score", ylab = "r with own-phase score (leave-one-out)",
         main = paste(ph, "markers"))
    abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey85")
    text(d$r_other, d$r_own, d$protein, pos = 3, cex = 0.55, col = cols[d$flag])
  }
  legend("bottomright", legend = names(cols), col = cols, pch = 19, cex = 0.7, bty = "n")

  # 2. Marker-marker correlation heatmap, ordered by phase then r_own
  ord <- res$protein
  C <- qc$cor[ord, ord]; diag(C) <- 1
  pal <- colorRampPalette(c("#2166ac", "white", "#b2182b"))(101)
  zl <- max(abs(C[row(C) != col(C)]), na.rm = TRUE)
  diag(C) <- zl                     # diagonal = vmax colour
  par(mfrow = c(1, 1), mar = c(6, 6, 3, 2))
  image(seq_along(ord), seq_along(ord), C[, rev(seq_along(ord))], col = pal,
        zlim = c(-zl, zl), axes = FALSE, xlab = "", ylab = "",
        main = "Marker-marker correlation (S block then G2M block)")
  lab.col <- ifelse(res$keep, "black", "#d7301f")          # dropped markers in red
  mtext(ord, side = 1, at = seq_along(ord), las = 2, cex = 0.45, line = 0.5, col = lab.col)
  mtext(rev(ord), side = 2, at = seq_along(ord), las = 2, cex = 0.45, line = 0.5, col = rev(lab.col))
  nS <- sum(res$phase == "S")
  abline(v = nS + 0.5, h = length(ord) - nS + 0.5, lwd = 2)
  # colour bar in the right margin
  u  <- par("usr"); w <- diff(u[1:2])
  x0 <- u[2] + 0.02 * w; x1 <- x0 + 0.03 * w
  yb <- seq(u[3], u[4], length.out = length(pal) + 1)
  rect(x0, head(yb, -1), x1, yb[-1], col = pal, border = NA, xpd = NA)
  rect(x0, u[3], x1, u[4], xpd = NA)
  tk <- pretty(c(-zl, zl)); tk <- tk[abs(tk) <= zl]
  axis(4, at = u[3] + (tk + zl) / (2 * zl) * diff(u[3:4]), labels = tk,
       pos = x1, las = 1, cex.axis = 0.7, xpd = NA)
  mtext("r", side = 4, line = 3.5, at = mean(u[3:4]), cex = 0.8)
}
