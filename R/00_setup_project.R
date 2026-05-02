# =========================================================
# 00_setup_project.R
# Anticancer Drug Toxicity Prediction
# Project root: D:/Research/My Articles/Anticancer Drug Toxicity Prediction
# =========================================================

root_dir <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

dir_list <- c(
  "code/R",
  "code/python",
  "data/raw/faers",
  "data/raw/drug_info",
  "data/raw/targets",
  "data/raw/ppi",
  "data/raw/rcd_gene_sets",
  "data/raw/gtex",
  "data/raw/tcga",
  "data/raw/perturbation",
  "data/processed/faers_clean",
  "data/processed/drug_level",
  "data/processed/network_ready",
  "data/processed/features",
  "data/processed/model_input",
  "results/qc",
  "results/exploratory",
  "results/models",
  "results/explainability",
  "results/case_studies",
  "results/sensitivity",
  "figures/main",
  "figures/supplement",
  "figures/schematics",
  "docs",
  "manuscript/drafts",
  "manuscript/tables",
  "manuscript/journal_submission"
)

for (d in dir_list) {
  dir.create(file.path(root_dir, d), recursive = TRUE, showWarnings = FALSE)
}

# -----------------------------
# Create core documentation files
# -----------------------------
readme_path   <- file.path(root_dir, "docs", "README_project.md")
protocol_path <- file.path(root_dir, "docs", "study_protocol.md")
story_path    <- file.path(root_dir, "docs", "storyboard_figures.md")
config_path   <- file.path(root_dir, "code", "R", "_config_project.R")
runall_path   <- file.path(root_dir, "code", "R", "run_all.R")

if (!file.exists(readme_path)) {
  writeLines(c(
    "# Anticancer Drug Toxicity Prediction",
    "",
    "Project theme: Explainable multi-task ML integrating pharmacovigilance, network medicine, and multi-omics.",
    "",
    "Root directory:",
    root_dir
  ), readme_path)
}

if (!file.exists(protocol_path)) {
  writeLines(c(
    "# Study Protocol / Decision Log",
    "",
    "Use this file to log:",
    "- major design decisions",
    "- data scope changes",
    "- go / no-go gate decisions",
    "- feature/model revisions",
    "- manuscript-level strategic notes"
  ), protocol_path)
}

if (!file.exists(story_path)) {
  writeLines(c(
    "# Figure Storyboard",
    "",
    "Planned main figures:",
    "1. Framework overview",
    "2. Data landscape and toxicity atlas",
    "3. Biological feature landscape",
    "4. Model benchmarking",
    "5. Explainability atlas",
    "6. Mechanistic case studies",
    "7. Clinical anchoring / external validation"
  ), story_path)
}

# -----------------------------
# Create central config file
# -----------------------------
if (!file.exists(config_path)) {
  cfg <- c(
    "PROJECT_ROOT <- 'D:/Research/My Articles/Anticancer Drug Toxicity Prediction'",
    "",
    "DIR_RAW_FAERS        <- file.path(PROJECT_ROOT, 'data/raw/faers')",
    "DIR_RAW_DRUGINFO     <- file.path(PROJECT_ROOT, 'data/raw/drug_info')",
    "DIR_RAW_TARGETS      <- file.path(PROJECT_ROOT, 'data/raw/targets')",
    "DIR_RAW_PPI          <- file.path(PROJECT_ROOT, 'data/raw/ppi')",
    "DIR_RAW_RCD          <- file.path(PROJECT_ROOT, 'data/raw/rcd_gene_sets')",
    "DIR_RAW_GTEX         <- file.path(PROJECT_ROOT, 'data/raw/gtex')",
    "DIR_RAW_TCGA         <- file.path(PROJECT_ROOT, 'data/raw/tcga')",
    "DIR_RAW_PERTURB      <- file.path(PROJECT_ROOT, 'data/raw/perturbation')",
    "",
    "DIR_PROC_FAERS       <- file.path(PROJECT_ROOT, 'data/processed/faers_clean')",
    "DIR_PROC_DRUG        <- file.path(PROJECT_ROOT, 'data/processed/drug_level')",
    "DIR_PROC_NET         <- file.path(PROJECT_ROOT, 'data/processed/network_ready')",
    "DIR_PROC_FEAT        <- file.path(PROJECT_ROOT, 'data/processed/features')",
    "DIR_PROC_MODEL       <- file.path(PROJECT_ROOT, 'data/processed/model_input')",
    "",
    "DIR_RES_QC           <- file.path(PROJECT_ROOT, 'results/qc')",
    "DIR_RES_EXPL         <- file.path(PROJECT_ROOT, 'results/exploratory')",
    "DIR_RES_MODELS       <- file.path(PROJECT_ROOT, 'results/models')",
    "DIR_RES_XAI          <- file.path(PROJECT_ROOT, 'results/explainability')",
    "DIR_RES_CASE         <- file.path(PROJECT_ROOT, 'results/case_studies')",
    "DIR_RES_SENS         <- file.path(PROJECT_ROOT, 'results/sensitivity')",
    "",
    "DIR_FIG_MAIN         <- file.path(PROJECT_ROOT, 'figures/main')",
    "DIR_FIG_SUPP         <- file.path(PROJECT_ROOT, 'figures/supplement')",
    "DIR_FIG_SCHEM        <- file.path(PROJECT_ROOT, 'figures/schematics')",
    "",
    "SEED_MAIN <- 20260415",
    "",
    "# Planned organ systems",
    "ORGANS_MAIN <- c('cardiac','hepatic','pulmonary','renal','cns','gi','cutaneous','hematologic')",
    "",
    "# Planned RCD modules",
    "RCD_MODULES <- c('apoptosis','intrinsic_apoptosis','extrinsic_apoptosis',",
    "                 'ferroptosis','necroptosis','pyroptosis','cuproptosis',",
    "                 'autophagy_dependent_death','panoptosis','immunogenic_cell_death')"
  )
  writeLines(cfg, config_path)
}

# -----------------------------
# Create run_all skeleton
# -----------------------------
if (!file.exists(runall_path)) {
  writeLines(c(
    "source('code/R/_config_project.R')",
    "",
    "# Run step-by-step; do not blindly execute all until scripts are validated.",
    "# source('code/R/01_faers_download_preprocess.R')",
    "# source('code/R/02_faers_oncology_cohort.R')",
    "# source('code/R/03_drug_master_and_targets.R')",
    "# source('code/R/04_rcd_modules_and_ppi.R')",
    "# source('code/R/05_tissue_and_tumor_context.R')",
    "# source('code/R/06_feature_engineering_phv.R')",
    "# source('code/R/07_feature_engineering_network_rcd.R')",
    "# source('code/R/08_build_model_matrix.R')",
    "# source('code/R/09_ml_modeling_multitask.R')",
    "# source('code/R/10_ml_explainability_and_importance.R')",
    "# source('code/R/11_case_studies_network_plots.R')",
    "# source('code/R/12_sensitivity_analyses.R')",
    "# source('code/R/13_figures_and_tables.R')"
  ), runall_path)
}

# -----------------------------
# Initialize renv if needed
# -----------------------------
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv")
}
if (!file.exists(file.path(root_dir, "renv.lock"))) {
  oldwd <- getwd()
  setwd(root_dir)
  renv::init(bare = TRUE)
  setwd(oldwd)
}

# -----------------------------
# Session summary
# -----------------------------
cat('Project root:', root_dir, '\n')
cat('Directories created/checked:', length(dir_list), '\n')
cat('Core files prepared:\n')
cat(' -', readme_path, '\n')
cat(' -', protocol_path, '\n')
cat(' -', story_path, '\n')
cat(' -', config_path, '\n')
cat(' -', runall_path, '\n')
cat('renv lock exists:', file.exists(file.path(root_dir, 'renv.lock')), '\n')