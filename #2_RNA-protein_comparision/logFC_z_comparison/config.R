# =============================================================================
# config.R -- parameters for the logFC_z Perturb-MS vs Perturb-seq comparison
#
# Sourced by scripts/01_scProtein_scRNA_v2.3.0.R and scripts/02_lollipop_MS_vs_seq.R.
# ANALYSIS_DIR (the logFC_z_comparison/ folder) is set by those scripts before
# this file is read, so every path below works from any working directory.
#
# The values below reproduce the manuscript analysis, written to
# output/MS_vs_seq_correlation_v2.3.0/. To try other settings without
# overwriting them, copy this file, edit the copy, and run
#   Rscript scripts/01_scProtein_scRNA_v2.3.0.R --config my_config.R --outdir output/my_run
# =============================================================================

# ---- input files ------------------------------------------------------------
# Matched wide table: protein_accession, gene, RNA_z_<KO>, Protein_z_<KO>, Delta_z_<KO>, ...
ZWIDE_FILE <- file.path(ANALYSIS_DIR, "input", "shared_genes_z_delta_zwide_v1.0.1.csv")
# eggNOG-style COG annotation: Gene, COG_category, Description
COG_FILE   <- file.path(ANALYSIS_DIR, "input", "COG_categories.csv")

# Optional inputs. Sections that use them are skipped when the file is absent
# (none were used for the manuscript analysis). Formats: input/readme.txt
OPTIONAL_DIR   <- file.path(ANALYSIS_DIR, "input", "optional")
KO_CLASS_FILE  <- file.path(OPTIONAL_DIR, "KO_function_classes.csv")  # KO, class   (else KO_CLASS_LIST below)
STRENGTH_FILE  <- file.path(OPTIONAL_DIR, "KO_strength.csv")          # KO + numeric strength measures
CORUM_FILE     <- file.path(OPTIONAL_DIR, "CORUM_complexes.csv")      # complex, gene
HALFLIFE_FILE  <- file.path(OPTIONAL_DIR, "protein_half_life.csv")    # gene, half_life
SPLITHALF_FILE <- file.path(OPTIONAL_DIR, "splithalf_z_wide.csv")     # gene, Protein_zA_<KO>, Protein_zB_<KO>, RNA_zA_<KO>, RNA_zB_<KO>

# ---- output -----------------------------------------------------------------
COR_OUTDIR <- file.path(ANALYSIS_DIR, "output", "MS_vs_seq_correlation_v2.3.0")

# ---- part 2: per-KO MS vs seq correlation -----------------------------------
COR_METRIC <- "logFC_z"   # per-KO column to correlate (the input provides z-scores only)
COR_NCOL   <- 4           # facet columns
COR_MIN_N  <- 10          # minimum paired genes to plot/score a KO
COR_CAP    <- 12          # clamp axes to +/- this for DISPLAY (stats use unclamped values)
PD_ADJUST  <- 0.5         # geom_pointdensity smoothing

# ---- part 3: COG-stratified correlation -------------------------------------
COG_MIN_N       <- 10     # min paired genes per KO x category to score
COG_NCOL        <- 4      # facet columns for the combined grid
COG_PERKO       <- TRUE   # also write one bar chart per KO
COG_SINGLE_ONLY <- FALSE  # TRUE = drop multi-letter rows (EPT, TZ, ...) entirely
                          # FALSE = split them, gene counts in each letter
COG_HEATMAP_KO         <- NULL                          # KO x COG heatmap: NULL = all KOs
COG_GROUPED_HEATMAP_KO <- c("CCAR1", "ATXN3", "UBE2L3") # grouped heatmap: KO subset (NULL = all KOs)

# ---- part 4: function-dependence summary ------------------------------------
FD_NPERM  <- 2000         # gene-label permutations
FD_MIN_KO <- 10           # a class must be scored (n >= COG_MIN_N) in >= this many KOs
FD_ALPHA  <- 0.05         # BH q threshold for a "significant" class
FD_SEED   <- 1

# ---- part 5: extensions -----------------------------------------------------
EXT_Z_THR  <- 2           # |z| to call a feature changed
EXT_Z_FLAT <- 1           # |z| below which the other modality counts as "flat"
EXT_NPERM  <- 1000        # permutations for KO-level tests
EXT_SEED   <- 1
EXT_MIN_KO <- 10          # min KOs with paired values for a per-gene r

# 00: perturbed-gene (KO) functional classes. Edit to match your biology, or
#     supply KO_CLASS_FILE above (KO_function_classes.csv), which takes precedence.
KO_CLASS_LIST <- list(
  "UBL conjugation (NEDD8/UFM1/ATG8)" = c("UBE2M", "UFC1", "ATG3"),
  "E2: priming / broad"               = c("UBE2D1", "UBE2D2", "UBE2D3", "UBE2D4", "UBE2E1",
                                          "UBE2E2", "UBE2E3", "UBE2L3", "UBE2H", "UBE2W"),
  "E2: chain elongation (K48/K11)"    = c("UBE2R2", "UBE2G1", "UBE2K", "UBE2S", "UBE2C"),
  "E2: K63 / DNA damage / mono-Ub"    = c("UBE2N", "UBE2V1", "UBE2V2", "UBE2A", "UBE2B", "UBE2T"),
  "E2: ERAD"                          = c("UBE2J1", "UBE2J2", "UBE2G2"),
  "E2: atypical"                      = c("UBE2O", "UBE2Q2", "UBE2Z"),
  "E3 ligase / CRL core"              = c("UBE3A", "STUB1", "BIRC6", "RING1", "DDB2", "RBX1"),
  "DUB"                               = c("USP14", "UCHL5", "UCHL3", "OTUB1", "ATXN3"),
  "Proteasome regulator"              = c("PSME1", "PSME3"),
  "Transcriptional co-regulator"      = c("CCAR1")
)

# 01: perturbation-strength metric used for the residual r
EXT_STRENGTH_PRIMARY <- "auto"   # or one of S_rms, S_nDE, S_tail, S_kurt, S_ext_<col>

# 05: gene-module preservation protein <-> RNA
MOD_N_GENES    <- 2000    # top-variance genes in the reference modality
MOD_MIN_SIZE   <- 20
MOD_DEEPSPLIT  <- 2
MOD_K_FALLBACK <- 30      # used only if dynamicTreeCut is not installed
MOD_NPERM      <- 200
MOD_GROUP_MIN  <- 10      # min genes for a COG class in the coherence analysis
MOD_CORUM_MIN  <- 5       # min genes for a CORUM complex
MOD_GROUP_MAXG <- 200     # subsample larger groups for speed

# 07: expected protein-level substrates / complex partners per KO (showcase)
CRL_SUBSTRATES <- c("CDT1", "CDKN1A", "CDKN1B", "NFE2L2", "WEE1", "HIF1A", "NFKBIA",
                    "RHOB", "DEPTOR", "CCNE1")
SUBSTRATE_LIST <- list(
  UBE2M  = CRL_SUBSTRATES,
  RBX1   = CRL_SUBSTRATES,
  UFC1   = c("UFL1", "DDRGK1", "CDK5RAP3", "UFM1", "UBA5", "UFSP2"),
  PSME1  = c("PSME2", "PSMB8", "PSMB9", "PSMB10"),
  UBE2N  = c("UBE2V1", "UBE2V2"),
  UBE2V1 = c("UBE2N"),
  UBE2V2 = c("UBE2N")
)
SHOWCASE_KO <- NULL      # NULL = top 3 by r + KOs in SUBSTRATE_LIST + bottom 3
EXT_N_AUTO  <- 5         # auto-label top protein-only features per KO

# ---- lollipop plots (02_lollipop_MS_vs_seq.R) --------------------------------
LOLLIPOP_SIG_P <- 0.05   # Pearson p below this is coloured as significant
