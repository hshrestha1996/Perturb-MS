# Install the R packages used by scripts/01_scProtein_scRNA_v2.3.0.R and
# scripts/02_lollipop_MS_vs_seq.R.  Run once:  Rscript install_packages.R
#
# Versions used for the manuscript analysis (R 4.4.0):
#   ggplot2 4.0.3, dplyr 1.2.1, tidyr 1.3.2, stringr 1.6.0, scales 1.4.0,
#   ggpointdensity 0.2.1, ggrepel 0.9.8, patchwork 1.3.2, dynamicTreeCut 1.63.1
required <- c("ggplot2", "dplyr", "tidyr", "stringr", "scales")
# optional: without them the scripts still run, with simpler plots
#   ggpointdensity -> density colouring of the per-KO scatter (else plain points)
#   ggrepel        -> non-overlapping labels (else geom_text)
#   patchwork      -> class strips and assembled multi-panel figures (else skipped)
#   dynamicTreeCut -> module detection (else cutree with MOD_K_FALLBACK clusters)
optional <- c("ggpointdensity", "ggrepel", "patchwork", "dynamicTreeCut")

missing <- setdiff(c(required, optional), rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
cat("All packages installed.\n")
