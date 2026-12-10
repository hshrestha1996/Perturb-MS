##################################################################################
## Install the R packages used by the pipeline. Run once:   Rscript install_packages.R
##
## Versions used for the manuscript analysis (R 4.4.0, Windows 11):
##   Seurat 5.5.1, SeuratObject 5.4.0, dplyr 1.2.1, ggplot2 4.0.3, scales 1.4.0,
##   patchwork 1.3.2, ggrepel 0.9.8
## The full package list of each run is in output/*/sessionInfo_*.txt.
## For the exact versions of every dependency, use renv instead:
##   install.packages("renv"); renv::restore()      (reads renv.lock)
##################################################################################
required <- c("Seurat", "dplyr", "ggplot2", "scales", "patchwork")
# optional: non-overlapping KO labels in Fig 3a and Fig 4 (otherwise plain geom_text)
optional <- c("ggrepel")

missing <- setdiff(c(required, optional), rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
for (p in c(required, optional)) cat(sprintf("%-12s %s\n", p, as.character(packageVersion(p))))
