##################################################################################
## Step 1. Cell-cycle phase assignment, Perturb-MS (single-cell proteomics)
##
##   settings : config/identify_SCP.R
##   code     : R/cell_cycle_identify.R (shared with step 2), R/marker_coherence_qc.R
##   input    : input/protein/, input/reference/uniprotkb_*.csv
##   output   : output/cell_cycle_SCP_v5.0.0/
##
## Run from any folder:   Rscript scripts/01_cell_cycle_phase_SCP.R
## or open this file in RStudio and click "Source". Runtime about 10 min.
##################################################################################

## ---- locate the repository folder ----
find_root <- function() {
  is_root <- function(d) file.exists(file.path(d, "config", "identify_SCP.R")) && dir.exists(file.path(d, "R"))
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

source(file.path(ROOT, "config", "identify_SCP.R"))
source(file.path(ROOT, "R", "cell_cycle_identify.R"))
