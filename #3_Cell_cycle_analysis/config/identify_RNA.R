##################################################################################
## Settings: cell-cycle phase assignment in the Perturb-seq (scRNA-seq) data
##
## Read by scripts/02_cell_cycle_phase_RNA.R before R/cell_cycle_identify.R.
## ROOT (the repository folder) is set by the entry script, so all paths work from
## any working directory. These values reproduce output/cell_cycle_RNA_v5.0.2/.
## Change version_tag when you change a setting, so earlier results are not overwritten.
##
## expr_file (1.6 GB) is not stored in the GitHub repository: see input/readme.txt.
##################################################################################
data_type    <- "RNA"              # "protein" (SCP) or "RNA"
data_tag     <- "RNA"              # used in file names, e.g. "SCP" or "RNA"
version_tag  <- "v5.0.2"
expr_file    <- file.path(ROOT, "input", "rna", "expr_logscaled_rna_13kcell.csv")      # features x cells
meta_file    <- file.path(ROOT, "input", "rna", "meta_scRNAseq_13863_v1.0.csv")        # row names = cells
uniprot_file <- file.path(ROOT, "input", "reference", "uniprotkb_Human_AND_model_organism_9606_2026_10_01.csv")  # protein only (not used here)

max_missing  <- 0.25               # protein only: keep proteins quantified in >= 75% of cells
impute       <- "cell_min"         # protein only: "cell_min" (as v3.1.0) or "protein_min"
rna_input    <- "lognorm"          # RNA only: "counts" (log-normalized here) or "lognorm" (already normalized)

group_col    <- "target_gene"
ref_group    <- "NTC"
test_group   <- "UBE2L3"
facs_ntc     <- c(G1 = 0.57, S = 0.198, G2M = 0.232) # FACS phase fractions of control cells; published values for
                                                     # asynchronous HeLa: input/reference/HeLa_cell_cycle_controls.xlsx

ctrl_n       <- if (data_type == "protein") 18 else 100   # control features per marker (Seurat default for RNA: 100)
nbin_n       <- if (data_type == "protein") 15 else 24    # expression bins             (Seurat default for RNA: 24)
seed_score   <- 123
n_boot       <- 2000
n_seeds      <- 20
