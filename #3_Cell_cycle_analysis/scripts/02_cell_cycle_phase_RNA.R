##################################################################################
## Step 2. Cell-cycle phase assignment, Perturb-seq (scRNA-seq)
##
##   settings : config/identify_RNA.R
##   code     : R/cell_cycle_identify.R (shared with step 1), R/marker_coherence_qc.R
##   input    : input/rna/  (expr_logscaled_rna_13kcell.csv is not in the GitHub
##              repository; see input/readme.txt)
##   output   : output/cell_cycle_RNA_v5.0.2/
##
## Run from any folder:   Rscript scripts/02_cell_cycle_phase_RNA.R
## or open this file in RStudio and click "Source".
## Needs about 16 GB RAM (peak 14.3 GB); runtime about 16 min.
##################################################################################

## ---- locate the repository folder ----
find_root <- function() {
  is_root <- function(d) file.exists(file.path(d, "config", "identify_RNA.R")) && dir.exists(file.path(d, "R"))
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

source(file.path(ROOT, "config", "identify_RNA.R"))
source(file.path(ROOT, "R", "cell_cycle_identify.R"))
