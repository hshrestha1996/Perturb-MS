##################################################################################
## Settings: cell-cycle impact of KOs across RNA (Perturb-seq) and protein (Perturb-MS)
##
## Read by scripts/03_cell_cycle_KO_impact.R. ROOT (the repository folder) is set by
## the entry script. These values reproduce output/cell_cycle_KO_impact_v5.0.0_PanelD_mod/.
## Settings that belong to one add-on figure (Fig 4a, Fig 4d redo) are at the top of
## that section in the script.
##################################################################################
version_tag <- "v5.0.0_PanelD_mod"
inputs      <- c(RNA     = file.path(ROOT, "output", "cell_cycle_RNA_v5.0.2", "cell_phase_RNA_v5.0.2.csv"),   # per-cell output of step 2
                 Protein = file.path(ROOT, "output", "cell_cycle_SCP_v5.0.0", "cell_phase_SCP_v5.0.0.csv"))   # per-cell output of step 1
stratum_of  <- list(RNA     = function(d) sub("_.*", "", d$cell),   # s1-s4 (sample)
                    Protein = function(d) sub("_.*", "", d$cell))   # p1-p27 (plate)
replicate_of <- list(RNA = function(d) sub("_.*", "", d$group))     # b1 / b2 sgRNA sub-library; NULL = none
ctrl_group  <- "NTC"
reference   <- "other_KOs"     # main analysis: "other_KOs" or "NTC"
min_cells   <- 5               # KOs with fewer cells in a modality are listed, not tested
min_rep_cells <- 15            # per sub-library, for panel e
n_sim       <- 20000           # Monte Carlo draws per KO
n_pseudo    <- 200             # pseudo-KOs for test calibration
fdr_cut     <- 0.10
top_n       <- 20              # KOs shown in panels a-c
seed        <- 2026
