##################################################################################
## Run the whole cell-cycle pipeline, each step in a fresh R session.
##
##   Rscript run_all.R          check input checksums, then steps 1, 2, 3
##   Rscript run_all.R 1 3      only the listed steps
##
## Step 2 is skipped (with a message) when the RNA expression matrix is absent; step 3
## then uses output/cell_cycle_RNA_v5.0.2/cell_phase_RNA_v5.0.2.csv from an earlier step-2 run.
##################################################################################
find_root <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (!length(f)) for (i in rev(seq_len(sys.nframe()))) {
    o <- sys.frame(i)$ofile; if (!is.null(o)) { f <- o; break }
  }
  d <- if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else normalizePath(".", winslash = "/")
  if (!file.exists(file.path(d, "config", "KO_impact.R"))) stop("Run this file from the Cell_cycle_analysis folder.")
  d
}
ROOT <- find_root()
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

steps <- c("1" = "scripts/01_cell_cycle_phase_SCP.R",
           "2" = "scripts/02_cell_cycle_phase_RNA.R",
           "3" = "scripts/03_cell_cycle_KO_impact.R")
sel <- commandArgs(trailingOnly = TRUE)
if (!length(sel)) sel <- names(steps)
stopifnot(all(sel %in% names(steps)))

## ---- input checksums (input/checksums.md5) ----
md5 <- read.table(file.path(ROOT, "input", "checksums.md5"), col.names = c("md5", "file"),
                  colClasses = "character")
md5$path    <- file.path(ROOT, md5$file)
md5$present <- file.exists(md5$path)
hash        <- unname(tools::md5sum(md5$path))            # NA for missing files
md5$ok      <- !is.na(hash) & hash == md5$md5
cat("Input files (checksums from input/checksums.md5):\n")
for (i in seq_len(nrow(md5)))
  cat(sprintf("  %-8s %s\n", if (!md5$present[i]) "MISSING" else if (md5$ok[i]) "OK" else "CHANGED", md5$file[i]))
if (any(md5$present & !md5$ok))
  warning("Some input files differ from the versions used for the manuscript analysis (see above).")

rna_matrix <- file.path(ROOT, "input", "rna", "expr_logscaled_rna_13kcell.csv")
for (s in sel) {
  if (s == "2" && !file.exists(rna_matrix)) {
    message("\nStep 2 skipped: ", rna_matrix, " not found (see input/readme.txt).",
            "\nStep 3 will use output/cell_cycle_RNA_v5.0.2/cell_phase_RNA_v5.0.2.csv from an earlier step-2 run.")
    next
  }
  cat(sprintf("\n==== Step %s: %s ====\n", s, steps[[s]]))
  t0 <- Sys.time()
  status <- system2(rscript, shQuote(file.path(ROOT, steps[[s]])))
  if (status != 0) stop(sprintf("Step %s failed (exit status %d).", s, status))
  cat(sprintf("==== Step %s finished in %.1f min ====\n", s, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
