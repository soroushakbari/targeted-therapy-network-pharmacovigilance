# ============================================================
# 07a_network_medicine_seed_mapping_v1.R
# Project: Anticancer Drug Toxicity Prediction
# Version: 07a-v1.2
#
# Purpose:
#   Build an auditable network-medicine seed layer linking
#   06g publication-facing pharmacovigilance signatures to:
#     - target-class canonical pathway genes
#     - toxicity-axis candidate genes
#     - mechanism modules
#     - target-class x toxicity-axis gene overlaps / bridges
#
# v1.2 repairs:
#   - Fixes toxicity-axis assignment bug caused by broad regex
#     patterns such as "gi" matching inside words like dermatologic.
#   - Uses first-match priority rules with explicit word boundaries.
#   - Adds mapping audit and fatal guardrails for obvious mis-maps.
#   - Removes literal "NA" from overlap-gene summaries.
#   - Adds mechanistic caution flags for expected on-target overlaps
#     versus cross-axis hypotheses.
#
# Guardrail:
#   This step generates candidate mechanistic bridges for
#   network-medicine interpretation. It does NOT prove causality.
# ============================================================

options(stringsAsFactors = FALSE)
options(scipen = 999)

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required before running 07a.", call. = FALSE)
  }
  library(data.table)
})

SCRIPT_ID <- "07a-v1.2"
PROJECT_ROOT <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

path <- function(...) file.path(PROJECT_ROOT, ...)

DIR_QC     <- path("results", "qc")
DIR_TABLES <- path("results", "tables")
DIR_NET    <- path("results", "network_medicine")
DIR_DOCS   <- path("docs", "draft_text")

dir.create(DIR_NET, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_QC, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_DOCS, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1. Utility functions
# -----------------------------

msg <- function(...) {
  cat(sprintf("[%s] %s\n", SCRIPT_ID, sprintf(...)))
}

fatal <- function(...) {
  stop(sprintf("[%s][FATAL] %s", SCRIPT_ID, sprintf(...)), call. = FALSE)
}

safe_read <- function(fp, required = TRUE) {
  if (!file.exists(fp)) {
    if (required) fatal("Missing required file: %s", fp)
    return(NULL)
  }
  fread(fp, showProgress = FALSE)
}

clean_chr <- function(x) {
  y <- trimws(as.character(x))
  y[y == ""] <- NA_character_
  y
}

as_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

safe_median <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(stats::median(x, na.rm = TRUE))
}

safe_max <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(max(x, na.rm = TRUE))
}

fmt_num <- function(x, digits = 2) {
  x <- as_num(x)
  ifelse(is.na(x), "NA", format(round(x, digits), nsmall = digits, trim = TRUE))
}

collapse_unique <- function(x, sep = "; ") {
  x <- clean_chr(x)
  x <- x[!is.na(x) & nzchar(x) & toupper(x) != "NA"]
  x <- unique(x)
  if (length(x) == 0L) return(NA_character_)
  paste(sort(x), collapse = sep)
}

collapse_genes <- function(x, sep = "; ") {
  x <- clean_chr(x)
  x <- x[!is.na(x) & nzchar(x) & toupper(x) != "NA"]
  x <- unique(x)
  if (length(x) == 0L) return(NA_character_)
  paste(sort(x), collapse = sep)
}

extract_gene_summary <- function(x) {
  parts <- unlist(strsplit(paste(x, collapse = "; "), ";\\s*"))
  collapse_genes(parts)
}

write_diag <- function(dt, file_name) {
  out <- file.path(DIR_QC, file_name)
  fwrite(dt, out, na = "")
  out
}

qc_log <- data.table(
  check_id = character(),
  status = character(),
  observed = character(),
  expected = character(),
  severity = character(),
  note = character()
)

add_qc <- function(check_id, status, observed = NA, expected = NA,
                   severity = "INFO", note = "") {
  qc_log <<- rbind(
    qc_log,
    data.table(
      check_id = as.character(check_id),
      status = as.character(status),
      observed = as.character(observed),
      expected = as.character(expected),
      severity = as.character(severity),
      note = as.character(note)
    ),
    fill = TRUE
  )
}

# -----------------------------
# 2. Input manifest
# -----------------------------

files <- data.table(
  file_role = c(
    "table1_target_class_density",
    "table2_family_polished",
    "table3_organ_polished",
    "06g_qc"
  ),
  file_path = c(
    file.path(DIR_TABLES, "table1_target_class_signature_density_v1.csv"),
    file.path(DIR_TABLES, "table2_representative_family_signatures_polished_labels_v1.csv"),
    file.path(DIR_TABLES, "table3_organ_system_burden_axes_polished_labels_v1.csv"),
    file.path(DIR_QC, "06g_manuscript_ready_text_qc_v1.csv")
  )
)

files[, exists := file.exists(file_path)]
fwrite(files, file.path(DIR_QC, "07a_input_file_manifest_v1.csv"), na = "")

missing_files <- files[exists == FALSE]
if (nrow(missing_files) > 0L) {
  add_qc(
    "required_06g_outputs_exist",
    "FAIL",
    paste(missing_files$file_role, collapse = "; "),
    "all required 06g outputs present",
    "FATAL",
    "07a requires finalized 06g tables."
  )
  fwrite(qc_log, file.path(DIR_QC, "07a_network_seed_mapping_qc_v1.csv"), na = "")
  fatal("Missing required 06g outputs. See results/qc/07a_input_file_manifest_v1.csv")
}

add_qc(
  "required_06g_outputs_exist",
  "PASS",
  nrow(files),
  nrow(files),
  "FATAL",
  "All required 06g outputs found."
)

# -----------------------------
# 3. Load inputs
# -----------------------------

msg("Loading 06g publication-facing tables...")

table1 <- safe_read(file.path(DIR_TABLES, "table1_target_class_signature_density_v1.csv"))
family <- safe_read(file.path(DIR_TABLES, "table2_representative_family_signatures_polished_labels_v1.csv"))
organ  <- safe_read(file.path(DIR_TABLES, "table3_organ_system_burden_axes_polished_labels_v1.csv"))
qc_06g <- safe_read(file.path(DIR_QC, "06g_manuscript_ready_text_qc_v1.csv"))

msg("Loaded target-class density rows: %s", format(nrow(table1), big.mark = ","))
msg("Loaded family signature rows: %s", format(nrow(family), big.mark = ","))
msg("Loaded organ burden rows: %s", format(nrow(organ), big.mark = ","))

# -----------------------------
# 4. Validate upstream QC
# -----------------------------

if (!all(c("status", "severity") %in% names(qc_06g))) {
  fatal("06g QC lacks expected columns: status, severity")
}

fatal_06g <- qc_06g[toupper(status) == "FAIL" & toupper(severity) == "FATAL"]

add_qc(
  "06g_fatal_failures",
  ifelse(nrow(fatal_06g) == 0L, "PASS", "FAIL"),
  nrow(fatal_06g),
  0,
  "FATAL",
  "06g must have no fatal QC failures before 07a."
)

# -----------------------------
# 5. Standardize inputs
# -----------------------------

required_family <- c(
  "target_class",
  "target_class_label",
  "within_class_rank",
  "signature_label",
  "event_key",
  "event_label",
  "report_drug_event_count_A",
  "class_ROR025",
  "n_high_confidence_drugs",
  "top_drug_event_share",
  "dominance_penalized_signature_score"
)

required_organ <- c(
  "target_class",
  "target_class_label",
  "within_class_rank",
  "organ_burden_axis",
  "event_key",
  "report_drug_event_count_A",
  "class_ROR025",
  "n_high_confidence_drugs",
  "top_drug_event_share",
  "dominance_penalized_signature_score"
)

required_table1 <- c(
  "target_class",
  "target_class_label",
  "rank_priority",
  "manuscript_priority_score",
  "n_family_signatures",
  "n_organ_systems_represented",
  "median_conservative_effect_ROR025",
  "priority_tier"
)

missing_family <- setdiff(required_family, names(family))
missing_organ <- setdiff(required_organ, names(organ))
missing_table1 <- setdiff(required_table1, names(table1))

if (length(missing_family) > 0L) {
  diag_file <- write_diag(data.table(missing_col = missing_family), "07a_family_missing_required_columns_v1.csv")
  fatal("Family table missing required columns. Diagnostic: %s", diag_file)
}

if (length(missing_organ) > 0L) {
  diag_file <- write_diag(data.table(missing_col = missing_organ), "07a_organ_missing_required_columns_v1.csv")
  fatal("Organ table missing required columns. Diagnostic: %s", diag_file)
}

if (length(missing_table1) > 0L) {
  diag_file <- write_diag(data.table(missing_col = missing_table1), "07a_table1_missing_required_columns_v1.csv")
  fatal("Table1 missing required columns. Diagnostic: %s", diag_file)
}

for (cc in c("target_class", "target_class_label", "signature_label", "event_key", "event_label")) {
  family[, (cc) := clean_chr(get(cc))]
}
for (cc in c("within_class_rank", "report_drug_event_count_A", "class_ROR025",
             "n_high_confidence_drugs", "top_drug_event_share",
             "dominance_penalized_signature_score")) {
  family[, (cc) := as_num(get(cc))]
}

for (cc in c("target_class", "target_class_label", "organ_burden_axis", "event_key")) {
  organ[, (cc) := clean_chr(get(cc))]
}
for (cc in c("within_class_rank", "report_drug_event_count_A", "class_ROR025",
             "n_high_confidence_drugs", "top_drug_event_share",
             "dominance_penalized_signature_score")) {
  organ[, (cc) := as_num(get(cc))]
}

for (cc in c("target_class", "target_class_label", "priority_tier")) {
  table1[, (cc) := clean_chr(get(cc))]
}
for (cc in c("rank_priority", "manuscript_priority_score", "n_family_signatures",
             "n_organ_systems_represented", "median_conservative_effect_ROR025")) {
  table1[, (cc) := as_num(get(cc))]
}

# -----------------------------
# 6. Target-class canonical seed dictionary
# -----------------------------

msg("Building target-class canonical gene seed dictionary...")

target_seed <- data.table(
  target_class = c(
    rep("VEGFR_MULTIKINASE", 13),
    rep("MAPK_KRAS", 10),
    rep("ENDOCRINE_TARGETED_SM", 11),
    rep("ABL_TKI", 12),
    rep("ALK_ROS1_MET_RET_NTRK", 10),
    rep("BTK_JAK_BCL2", 12),
    rep("EGFR_HER_TKI", 10),
    rep("FLT3_IDH_HEDGEHOG_EZH2_XPO1", 13),
    rep("CDK4_6", 8),
    rep("FGFR_PI3K_AKT_MTOR", 17),
    rep("PARP", 11)
  ),
  gene_symbol = c(
    "VEGFA", "KDR", "FLT1", "FLT4", "PDGFRA", "PDGFRB", "KIT", "RET", "RAF1", "BRAF", "FGFR1", "FGFR2", "SRC",
    "KRAS", "NRAS", "HRAS", "BRAF", "RAF1", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3", "DUSP6",
    "ESR1", "ESR2", "PGR", "AR", "CYP17A1", "CYP19A1", "HSD17B1", "HSD17B2", "HSD3B1", "STAR", "SHBG",
    "ABL1", "ABL2", "BCR", "KIT", "PDGFRA", "PDGFRB", "SRC", "LYN", "YES1", "FYN", "CSF1R", "DDR1",
    "ALK", "ROS1", "MET", "RET", "NTRK1", "NTRK2", "NTRK3", "KDR", "FGFR1", "MAPK1",
    "BTK", "JAK1", "JAK2", "JAK3", "TYK2", "BCL2", "BCL2L1", "MCL1", "STAT1", "STAT3", "STAT5A", "STAT5B",
    "EGFR", "ERBB2", "ERBB3", "ERBB4", "AREG", "EREG", "TGFA", "MAPK1", "MAPK3", "PIK3CA",
    "FLT3", "IDH1", "IDH2", "SMO", "PTCH1", "GLI1", "GLI2", "EZH2", "EED", "SUZ12", "XPO1", "BCL2", "JAK2",
    "CDK4", "CDK6", "CCND1", "CCND2", "CCND3", "RB1", "E2F1", "CDKN2A",
    "FGFR1", "FGFR2", "FGFR3", "FGFR4", "PIK3CA", "PIK3CB", "PIK3CD", "PIK3R1", "AKT1", "AKT2", "AKT3", "MTOR", "TSC1", "TSC2", "RPTOR", "RICTOR", "PTEN",
    "PARP1", "PARP2", "BRCA1", "BRCA2", "ATM", "ATR", "CHEK1", "CHEK2", "XRCC1", "RAD51", "TP53"
  )
)

target_module_map <- data.table(
  target_class = c(
    "VEGFR_MULTIKINASE",
    "MAPK_KRAS",
    "ENDOCRINE_TARGETED_SM",
    "ABL_TKI",
    "ALK_ROS1_MET_RET_NTRK",
    "BTK_JAK_BCL2",
    "EGFR_HER_TKI",
    "FLT3_IDH_HEDGEHOG_EZH2_XPO1",
    "CDK4_6",
    "FGFR_PI3K_AKT_MTOR",
    "PARP"
  ),
  target_mechanism_module = c(
    "angiogenesis_multikinase_endothelial_RTK",
    "RAS_MAPK_ERK_signaling",
    "steroid_hormone_endocrine_axis",
    "BCR_ABL_SRC_KIT_PDGFR_signaling",
    "fusion_RTK_MET_RET_NTRK_signaling",
    "immune_hematologic_survival_signaling",
    "EGFR_HER_epithelial_RTK_signaling",
    "hematologic_epigenetic_export_differentiation",
    "cell_cycle_RB_E2F_axis",
    "FGFR_PI3K_AKT_mTOR_signaling",
    "DNA_damage_response_PARylation_repair"
  )
)

target_seed <- merge(target_seed, target_module_map, by = "target_class", all.x = TRUE, sort = FALSE)
target_seed <- unique(target_seed)
target_seed[, seed_source := "curated_canonical_target_class_seed_v1"]
target_seed[, seed_role := "target_class_seed"]

target_seed <- merge(
  target_seed,
  unique(table1[, .(target_class, target_class_label, rank_priority, priority_tier)]),
  by = "target_class",
  all.x = TRUE,
  sort = FALSE
)

# -----------------------------
# 7. Toxicity-axis seed dictionary
# -----------------------------

msg("Building toxicity-axis seed dictionary...")

tox_seed <- rbindlist(
  list(
    data.table(toxicity_axis = "dermatologic_epithelial_skin", gene_symbol = c("EGFR", "ERBB2", "KRT5", "KRT14", "KRT10", "FLG", "IL1B", "TNF", "CXCL8", "PTGS2", "VEGFA", "KDR")),
    data.table(toxicity_axis = "hand_foot_skin_endothelial", gene_symbol = c("VEGFA", "KDR", "FLT1", "PDGFRB", "NOS3", "EDN1", "CXCL8", "IL1B", "TNF", "PTGS2")),
    data.table(toxicity_axis = "endocrine_steroid_gonadal", gene_symbol = c("ESR1", "ESR2", "AR", "PGR", "CYP17A1", "CYP19A1", "HSD17B1", "HSD17B2", "STAR", "SHBG", "INS", "AKT2")),
    data.table(toxicity_axis = "vascular_hypertension_endothelial", gene_symbol = c("VEGFA", "KDR", "FLT1", "NOS3", "EDN1", "ACE", "AGT", "AGTR1", "REN", "NOX4", "PDGFRB")),
    data.table(toxicity_axis = "hepatic_metabolism_injury", gene_symbol = c("CYP3A4", "CYP2C8", "CYP2D6", "ABCB1", "ABCG2", "SLC22A1", "ALB", "NFE2L2", "HMOX1", "GCLC", "BAX", "CASP3")),
    data.table(toxicity_axis = "cardiac_ion_channel_contractility", gene_symbol = c("KCNH2", "KCNQ1", "SCN5A", "CACNA1C", "RYR2", "TNNT2", "MYH7", "NPPB", "NOS3", "EDN1")),
    data.table(toxicity_axis = "hematologic_myelosuppression_cell_count", gene_symbol = c("KIT", "FLT3", "JAK2", "BCL2", "MCL1", "BAX", "CASP3", "TP53", "RB1", "E2F1", "CDK6")),
    data.table(toxicity_axis = "immune_suppression_infection", gene_symbol = c("JAK1", "JAK2", "JAK3", "TYK2", "STAT1", "STAT3", "NFKB1", "IL6", "TNF", "CXCL8", "BTK", "BCL2")),
    data.table(toxicity_axis = "pulmonary_inflammation_fibrosis", gene_symbol = c("TGFB1", "IL6", "TNF", "CXCL8", "MMP9", "COL1A1", "EGFR", "MAPK1", "STAT3", "VEGFA")),
    data.table(toxicity_axis = "gastrointestinal_epithelial_mucosal", gene_symbol = c("EGFR", "ERBB2", "AREG", "EREG", "IL1B", "TNF", "CXCL8", "CLDN1", "MUC2", "ABCB1")),
    data.table(toxicity_axis = "ocular_retinal_epithelial", gene_symbol = c("VEGFA", "KDR", "FLT1", "FGFR1", "FGFR2", "MAPK1", "MAPK3", "EGFR", "RPE65", "CRB1")),
    data.table(toxicity_axis = "fluid_balance_edema_effusion", gene_symbol = c("VEGFA", "KDR", "FLT1", "ANGPT2", "TEK", "ALB", "AQP1", "NOS3", "EDN1", "PDGFRB")),
    data.table(toxicity_axis = "metabolic_glucose_electrolyte", gene_symbol = c("INS", "INSR", "IRS1", "AKT2", "MTOR", "SLC2A4", "FOXO1", "PPARG", "PIK3CA", "PTEN")),
    data.table(toxicity_axis = "musculoskeletal_myopathy_bone", gene_symbol = c("RYR1", "CACNA1S", "DMD", "CKM", "MYH7", "TNF", "IL6", "MAPK1", "TNFSF11", "TNFRSF11B", "SPP1", "COL1A1", "VEGFA", "KDR")),
    data.table(toxicity_axis = "neurologic_sensory_neuropathy", gene_symbol = c("SCN9A", "TRPV1", "ASIC1", "BDNF", "NGF", "MAPK1", "MAPK3", "EGFR", "TNF", "IL6")),
    data.table(toxicity_axis = "pancreatic_injury_inflammation", gene_symbol = c("PRSS1", "SPINK1", "CFTR", "CASR", "TGFB1", "IL6", "TNF", "CXCL8", "MAPK1", "EGFR")),
    data.table(toxicity_axis = "renal_transport_endothelial", gene_symbol = c("HAVCR1", "SLC22A2", "SLC22A6", "ABCB1", "ABCG2", "VEGFA", "KDR", "NOS3", "EDN1", "NFE2L2")),
    data.table(toxicity_axis = "multisystem_inflammatory_stress", gene_symbol = c("IL6", "TNF", "IL1B", "CXCL8", "NFKB1", "STAT3", "MAPK1", "MAPK3", "TP53", "CASP3"))
  ),
  use.names = TRUE,
  fill = TRUE
)

tox_module_map <- data.table(
  toxicity_axis = c(
    "dermatologic_epithelial_skin",
    "hand_foot_skin_endothelial",
    "endocrine_steroid_gonadal",
    "vascular_hypertension_endothelial",
    "hepatic_metabolism_injury",
    "cardiac_ion_channel_contractility",
    "hematologic_myelosuppression_cell_count",
    "immune_suppression_infection",
    "pulmonary_inflammation_fibrosis",
    "gastrointestinal_epithelial_mucosal",
    "ocular_retinal_epithelial",
    "fluid_balance_edema_effusion",
    "metabolic_glucose_electrolyte",
    "musculoskeletal_myopathy_bone",
    "neurologic_sensory_neuropathy",
    "pancreatic_injury_inflammation",
    "renal_transport_endothelial",
    "multisystem_inflammatory_stress"
  ),
  toxicity_mechanism_module = c(
    "epithelial_barrier_inflammation",
    "skin_microvascular_endothelial_stress",
    "steroid_hormone_metabolic_axis",
    "endothelial_tone_angiogenesis_NO_axis",
    "xenobiotic_transport_oxidative_cell_death",
    "ion_channel_contractility_vascular_tone",
    "hematopoietic_survival_apoptosis_cell_cycle",
    "immune_cytokine_JAK_STAT_survival",
    "inflammation_fibrosis_epithelial_stress",
    "epithelial_mucosal_inflammation_transport",
    "retinal_epithelial_RTK_MAPK_angiogenic_axis",
    "vascular_permeability_albumin_fluid_axis",
    "insulin_PI3K_AKT_mTOR_metabolic_axis",
    "muscle_calcium_inflammation_bone_remodeling",
    "sensory_neuroinflammation_MAPK_axis",
    "pancreatic_inflammation_epithelial_injury",
    "renal_transport_endothelial_stress",
    "systemic_cytokine_stress_response"
  )
)

tox_seed <- merge(tox_seed, tox_module_map, by = "toxicity_axis", all.x = TRUE, sort = FALSE)
tox_seed <- unique(tox_seed)
tox_seed[, seed_source := "curated_toxicity_axis_seed_v1"]
tox_seed[, seed_role := "toxicity_axis_seed"]

# -----------------------------
# 8. Robust toxicity-axis assignment
# -----------------------------

msg("Mapping family and organ signatures to toxicity axes with priority rules...")

assign_toxicity_axis <- function(label, event_key = NA_character_) {
  x <- paste(clean_chr(label), clean_chr(event_key), sep = " | ")
  x <- tolower(x)
  
  out <- rep("multisystem_inflammatory_stress", length(x))
  assigned <- rep(FALSE, length(x))
  
  set_axis <- function(pattern, axis) {
    hit <- !assigned & grepl(pattern, x, perl = TRUE)
    out[hit] <<- axis
    assigned[hit] <<- TRUE
  }
  
  # Specific-to-broad priority. First match wins.
  set_axis("hand[- ]?foot|palmar|plantar", "hand_foot_skin_endothelial")
  set_axis("pancreatic|pancreatitis", "pancreatic_injury_inflammation")
  set_axis("ocular|visual|lacrimation|\\beye\\b|retinal|retina", "ocular_retinal_epithelial")
  set_axis("gonadal|hormonal|sexual|endocrine|thyroid|adrenal", "endocrine_steroid_gonadal")
  set_axis("hypertension|ischemia|ischaemia|claudication|\\bvascular\\b|thrombo|embol", "vascular_hypertension_endothelial")
  set_axis("pulm|pulmonary|pneumonitis|\\bild\\b|respiratory|dyspnea|dyspnoea", "pulmonary_inflammation_fibrosis")
  set_axis("cardiac|arrhythm|brady|tachy|\\bqt\\b|heart|cardio", "cardiac_ion_channel_contractility")
  set_axis("hepatic|hepatobiliary|\\bliver\\b", "hepatic_metabolism_injury")
  set_axis("heme|hematologic|haematologic|leukocytosis|anemia|anaemia|pancytopenia|platelet|bleeding|bone marrow|\\bbm\\b", "hematologic_myelosuppression_cell_count")
  set_axis("immune|infection|infectious|sepsis|fungal|immunosuppression|immunodeficiency|inflammat", "immune_suppression_infection")
  set_axis("\\bgi\\b|gastrointestinal|diarrhea|diarrhoea|colitis|mucositis|stomatitis|perforation|obstruction|appetite|dry\\s*mouth|oral|mucosal", "gastrointestinal_epithelial_mucosal")
  set_axis("edema|oedema|effusion|\\bfluid\\b|dehydration|ascites", "fluid_balance_edema_effusion")
  set_axis("metabolic|hyperglyc|glucose|electrolyte|diabetes", "metabolic_glucose_electrolyte")
  set_axis("rhabdomyolysis|myopathy|musculoskeletal|osteonecrosis|osteopenia|\\bbone\\b|\\bjaw\\b|myalgia|arthralgia", "musculoskeletal_myopathy_bone")
  set_axis("neuro|dysgeusia|taste|neuropathy|radiculopathy|seizure|cognitive", "neurologic_sensory_neuropathy")
  set_axis("renal|kidney|neph|creatinine", "renal_transport_endothelial")
  set_axis("dermatologic|dermatological|rash|\\bskin\\b|cutaneous|\\bnail\\b|acneiform|photosensitivity|alopecia|\\bhair\\b|pruritus", "dermatologic_epithelial_skin")
  
  out
}

family[, toxicity_axis := assign_toxicity_axis(signature_label, event_key)]
organ[, toxicity_axis := assign_toxicity_axis(organ_burden_axis, event_key)]

mapping_audit <- rbindlist(
  list(
    family[, .(
      layer = "family_signature",
      target_class,
      target_class_label,
      feature_label = signature_label,
      event_key,
      assigned_toxicity_axis = toxicity_axis
    )],
    organ[, .(
      layer = "organ_burden_axis",
      target_class,
      target_class_label,
      feature_label = organ_burden_axis,
      event_key,
      assigned_toxicity_axis = toxicity_axis
    )]
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(mapping_audit, file.path(DIR_NET, "07a_signature_to_toxicity_axis_mapping_audit_v1.csv"), na = "")

# -----------------------------
# 9. Gene overlap and bridge scoring
# -----------------------------

msg("Computing target-class x toxicity-axis gene bridge scores...")

target_gene_by_class <- target_seed[
  ,
  .(
    target_genes = list(unique(gene_symbol)),
    target_seed_genes = collapse_genes(gene_symbol),
    target_gene_count = uniqueN(gene_symbol),
    target_mechanism_module = collapse_unique(target_mechanism_module)
  ),
  by = target_class
]

tox_gene_by_axis <- tox_seed[
  ,
  .(
    toxicity_genes = list(unique(gene_symbol)),
    toxicity_seed_genes = collapse_genes(gene_symbol),
    toxicity_gene_count = uniqueN(gene_symbol),
    toxicity_mechanism_module = collapse_unique(toxicity_mechanism_module)
  ),
  by = toxicity_axis
]

compute_bridge <- function(dt, layer_name) {
  x <- copy(dt)
  
  drop_cols <- intersect(
    names(x),
    c(
      "target_genes", "toxicity_genes",
      "target_seed_genes", "toxicity_seed_genes",
      "target_gene_count", "toxicity_gene_count",
      "target_mechanism_module", "toxicity_mechanism_module",
      "target_mechanism_module.x", "target_mechanism_module.y",
      "toxicity_mechanism_module.x", "toxicity_mechanism_module.y"
    )
  )
  
  if (length(drop_cols) > 0L) {
    x[, (drop_cols) := NULL]
  }
  
  x <- merge(x, target_gene_by_class, by = "target_class", all.x = TRUE, sort = FALSE)
  x <- merge(x, tox_gene_by_axis, by = "toxicity_axis", all.x = TRUE, sort = FALSE)
  
  x[, direct_overlap_genes := mapply(function(a, b) {
    genes <- intersect(unlist(a), unlist(b))
    collapse_genes(genes)
  }, target_genes, toxicity_genes)]
  
  x[, direct_overlap_n := mapply(function(a, b) {
    length(intersect(unlist(a), unlist(b)))
  }, target_genes, toxicity_genes)]
  
  x[, bridge_evidence_tier := fcase(
    direct_overlap_n >= 3 & class_ROR025 >= 3 & n_high_confidence_drugs >= 5, "Tier1_direct_overlap_strong_signature",
    direct_overlap_n >= 2 & class_ROR025 >= 2 & n_high_confidence_drugs >= 4, "Tier2_direct_overlap_supported_signature",
    direct_overlap_n >= 1 & class_ROR025 >= 1.5, "Tier3_direct_overlap_hypothesis",
    direct_overlap_n == 0 & class_ROR025 >= 3 & n_high_confidence_drugs >= 5, "Tier4_no_overlap_high_signal_needs_external_network",
    default = "Exploratory_low_overlap"
  )]
  
  x[, mechanistic_caution_flag := fcase(
    target_class == "ENDOCRINE_TARGETED_SM" & toxicity_axis == "endocrine_steroid_gonadal", "expected_on_target_axis_overlap",
    target_class == "VEGFR_MULTIKINASE" & toxicity_axis %in% c("vascular_hypertension_endothelial", "hand_foot_skin_endothelial", "fluid_balance_edema_effusion"), "expected_on_target_axis_overlap",
    target_class == "EGFR_HER_TKI" & toxicity_axis %in% c("dermatologic_epithelial_skin", "gastrointestinal_epithelial_mucosal"), "expected_on_target_axis_overlap",
    target_class == "BTK_JAK_BCL2" & toxicity_axis %in% c("immune_suppression_infection", "hematologic_myelosuppression_cell_count"), "expected_on_target_axis_overlap",
    direct_overlap_n == 0, "no_direct_seed_overlap_requires_external_network",
    default = "candidate_cross_axis_bridge"
  )]
  
  x[, network_bridge_score := (
    log2(class_ROR025 + 1) *
      log2(n_high_confidence_drugs + 1) *
      log10(report_drug_event_count_A + 1) *
      log2(direct_overlap_n + 1) *
      pmax(0.05, 1 - top_drug_event_share)
  )]
  
  x[, network_bridge_score := round(network_bridge_score, 4)]
  x[, layer := layer_name]
  
  list_cols <- intersect(names(x), c("target_genes", "toxicity_genes"))
  if (length(list_cols) > 0L) {
    x[, (list_cols) := NULL]
  }
  
  x[]
}

family_bridge <- compute_bridge(family, "family_signature")
organ_bridge  <- compute_bridge(organ, "organ_burden_axis")

# -----------------------------
# 10. Build edge list and nodes
# -----------------------------

msg("Building network nodes and edges...")

signature_bridge <- rbindlist(
  list(
    family_bridge[
      ,
      .(
        layer,
        target_class,
        target_class_label,
        feature_label = signature_label,
        event_key,
        toxicity_axis,
        target_mechanism_module,
        toxicity_mechanism_module,
        target_seed_genes,
        toxicity_seed_genes,
        target_gene_count,
        toxicity_gene_count,
        report_drug_event_count_A,
        class_ROR025,
        n_high_confidence_drugs,
        top_drug_event_share,
        direct_overlap_n,
        direct_overlap_genes,
        bridge_evidence_tier,
        mechanistic_caution_flag,
        network_bridge_score
      )
    ],
    organ_bridge[
      ,
      .(
        layer,
        target_class,
        target_class_label,
        feature_label = organ_burden_axis,
        event_key,
        toxicity_axis,
        target_mechanism_module,
        toxicity_mechanism_module,
        target_seed_genes,
        toxicity_seed_genes,
        target_gene_count,
        toxicity_gene_count,
        report_drug_event_count_A,
        class_ROR025,
        n_high_confidence_drugs,
        top_drug_event_share,
        direct_overlap_n,
        direct_overlap_genes,
        bridge_evidence_tier,
        mechanistic_caution_flag,
        network_bridge_score
      )
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

signature_bridge <- signature_bridge[order(
  layer,
  target_class,
  -network_bridge_score,
  -class_ROR025
)]

overlap_edges <- signature_bridge[
  !is.na(direct_overlap_genes) & direct_overlap_genes != ""
][
  ,
  {
    genes <- unlist(strsplit(direct_overlap_genes, ";\\s*"))
    genes <- genes[genes != "" & toupper(genes) != "NA"]
    data.table(gene_symbol = genes)
  },
  by = .(
    layer,
    target_class,
    target_class_label,
    feature_label,
    event_key,
    toxicity_axis,
    bridge_evidence_tier,
    mechanistic_caution_flag,
    network_bridge_score
  )
]

if (nrow(overlap_edges) > 0L) {
  overlap_edges[, edge_type := "direct_target_toxicity_seed_overlap"]
  overlap_edges[, from_node := paste0("CLASS::", target_class)]
  overlap_edges[, to_node := paste0("GENE::", gene_symbol)]
  overlap_edges[, context_node := paste0("TOXAXIS::", toxicity_axis)]
} else {
  overlap_edges <- data.table(
    layer = character(),
    target_class = character(),
    target_class_label = character(),
    feature_label = character(),
    event_key = character(),
    toxicity_axis = character(),
    bridge_evidence_tier = character(),
    mechanistic_caution_flag = character(),
    network_bridge_score = numeric(),
    gene_symbol = character(),
    edge_type = character(),
    from_node = character(),
    to_node = character(),
    context_node = character()
  )
}

class_nodes <- unique(table1[, .(
  node_id = paste0("CLASS::", target_class),
  node_type = "target_class",
  node_label = target_class_label
)])

tox_nodes <- unique(signature_bridge[, .(
  node_id = paste0("TOXAXIS::", toxicity_axis),
  node_type = "toxicity_axis",
  node_label = toxicity_axis
)])

target_gene_nodes <- unique(target_seed[, .(
  node_id = paste0("GENE::", gene_symbol),
  node_type = "gene",
  node_label = gene_symbol
)])

tox_gene_nodes <- unique(tox_seed[, .(
  node_id = paste0("GENE::", gene_symbol),
  node_type = "gene",
  node_label = gene_symbol
)])

feature_nodes <- unique(signature_bridge[, .(
  node_id = paste0("FEATURE::", layer, "::", target_class, "::", event_key),
  node_type = layer,
  node_label = feature_label
)])

network_nodes <- unique(rbindlist(
  list(class_nodes, tox_nodes, target_gene_nodes, tox_gene_nodes, feature_nodes),
  use.names = TRUE,
  fill = TRUE
))

class_feature_edges <- signature_bridge[
  ,
  .(
    from_node = paste0("CLASS::", target_class),
    to_node = paste0("FEATURE::", layer, "::", target_class, "::", event_key),
    context_node = paste0("TOXAXIS::", toxicity_axis),
    edge_type = paste0("class_to_", layer),
    weight = network_bridge_score,
    target_class,
    feature_label,
    toxicity_axis,
    bridge_evidence_tier,
    mechanistic_caution_flag,
    direct_overlap_n,
    direct_overlap_genes
  )
]

feature_tox_edges <- signature_bridge[
  ,
  .(
    from_node = paste0("FEATURE::", layer, "::", target_class, "::", event_key),
    to_node = paste0("TOXAXIS::", toxicity_axis),
    context_node = paste0("CLASS::", target_class),
    edge_type = paste0(layer, "_to_toxicity_axis"),
    weight = network_bridge_score,
    target_class,
    feature_label,
    toxicity_axis,
    bridge_evidence_tier,
    mechanistic_caution_flag,
    direct_overlap_n,
    direct_overlap_genes
  )
]

gene_edges_for_export <- overlap_edges[
  ,
  .(
    from_node,
    to_node,
    context_node,
    edge_type,
    weight = network_bridge_score,
    target_class,
    feature_label,
    toxicity_axis,
    bridge_evidence_tier,
    mechanistic_caution_flag,
    direct_overlap_n = 1L,
    direct_overlap_genes = gene_symbol
  )
]

network_edges <- rbindlist(
  list(class_feature_edges, feature_tox_edges, gene_edges_for_export),
  use.names = TRUE,
  fill = TRUE
)

# -----------------------------
# 11. Summaries
# -----------------------------

msg("Building summaries...")

class_mechanism_summary <- signature_bridge[
  ,
  .(
    n_features = .N,
    n_family_features = sum(layer == "family_signature"),
    n_organ_axes = sum(layer == "organ_burden_axis"),
    n_toxicity_axes = uniqueN(toxicity_axis),
    n_features_with_direct_overlap = sum(direct_overlap_n > 0, na.rm = TRUE),
    n_expected_axis_overlaps = sum(mechanistic_caution_flag == "expected_on_target_axis_overlap", na.rm = TRUE),
    n_cross_axis_bridges = sum(mechanistic_caution_flag == "candidate_cross_axis_bridge", na.rm = TRUE),
    n_external_network_needed = sum(mechanistic_caution_flag == "no_direct_seed_overlap_requires_external_network", na.rm = TRUE),
    median_direct_overlap_n = safe_median(direct_overlap_n),
    median_bridge_score = safe_median(network_bridge_score),
    max_bridge_score = safe_max(network_bridge_score),
    top_toxicity_axes = collapse_unique(head(toxicity_axis[order(-network_bridge_score)], 5)),
    top_overlap_genes = extract_gene_summary(direct_overlap_genes)
  ),
  by = .(target_class, target_class_label)
][order(-max_bridge_score, -n_features_with_direct_overlap)]

toxicity_axis_summary <- signature_bridge[
  ,
  .(
    n_features = .N,
    n_target_classes = uniqueN(target_class),
    n_features_with_direct_overlap = sum(direct_overlap_n > 0, na.rm = TRUE),
    median_ROR025 = safe_median(class_ROR025),
    median_bridge_score = safe_median(network_bridge_score),
    top_target_classes = collapse_unique(head(target_class_label[order(-network_bridge_score)], 5)),
    overlap_genes = extract_gene_summary(direct_overlap_genes)
  ),
  by = .(toxicity_axis, toxicity_mechanism_module)
][order(-n_target_classes, -median_bridge_score)]

top_bridge_summary <- signature_bridge[
  order(-network_bridge_score, -class_ROR025)
][
  1:min(.N, 30)
]

# -----------------------------
# 12. Optional SYMBOL-to-ENTREZ mapping
# -----------------------------

msg("Attempting optional SYMBOL-to-ENTREZ mapping if org.Hs.eg.db is available...")

all_seed_genes <- unique(c(target_seed$gene_symbol, tox_seed$gene_symbol))

gene_mapping <- data.table(
  gene_symbol = all_seed_genes,
  entrez_id = NA_character_,
  mapping_status = "not_attempted_org.Hs.eg.db_unavailable"
)

if (requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
    requireNamespace("AnnotationDbi", quietly = TRUE)) {
  suppressPackageStartupMessages({
    library(org.Hs.eg.db)
    library(AnnotationDbi)
  })
  
  mapped <- AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = all_seed_genes,
    columns = c("SYMBOL", "ENTREZID"),
    keytype = "SYMBOL"
  )
  
  mapped_dt <- as.data.table(mapped)
  setnames(mapped_dt, c("SYMBOL", "ENTREZID"), c("gene_symbol", "entrez_id"))
  mapped_dt <- unique(mapped_dt[!is.na(gene_symbol)])
  
  gene_mapping <- merge(
    data.table(gene_symbol = all_seed_genes),
    mapped_dt,
    by = "gene_symbol",
    all.x = TRUE,
    sort = FALSE
  )
  
  gene_mapping[, mapping_status := ifelse(is.na(entrez_id), "unmapped", "mapped")]
}

# -----------------------------
# 13. Write outputs
# -----------------------------

msg("Writing 07a outputs...")

fwrite(target_seed, file.path(DIR_NET, "07a_target_class_gene_seed_dictionary_v1.csv"), na = "")
fwrite(tox_seed, file.path(DIR_NET, "07a_toxicity_axis_gene_seed_dictionary_v1.csv"), na = "")
fwrite(gene_mapping, file.path(DIR_NET, "07a_seed_gene_symbol_to_entrez_mapping_v1.csv"), na = "")

fwrite(family_bridge, file.path(DIR_NET, "07a_family_signature_mechanism_bridge_v1.csv"), na = "")
fwrite(organ_bridge, file.path(DIR_NET, "07a_organ_axis_mechanism_bridge_v1.csv"), na = "")
fwrite(signature_bridge, file.path(DIR_NET, "07a_combined_signature_mechanism_bridge_v1.csv"), na = "")

fwrite(overlap_edges, file.path(DIR_NET, "07a_direct_overlap_gene_edges_v1.csv"), na = "")
fwrite(network_nodes, file.path(DIR_NET, "07a_network_nodes_v1.csv"), na = "")
fwrite(network_edges, file.path(DIR_NET, "07a_network_edges_v1.csv"), na = "")

fwrite(class_mechanism_summary, file.path(DIR_NET, "07a_class_mechanism_summary_v1.csv"), na = "")
fwrite(toxicity_axis_summary, file.path(DIR_NET, "07a_toxicity_axis_summary_v1.csv"), na = "")
fwrite(top_bridge_summary, file.path(DIR_NET, "07a_top_mechanistic_bridges_v1.csv"), na = "")

fwrite(target_seed, file.path(DIR_TABLES, "tableS13_target_class_gene_seed_dictionary_v1.csv"), na = "")
fwrite(tox_seed, file.path(DIR_TABLES, "tableS14_toxicity_axis_gene_seed_dictionary_v1.csv"), na = "")
fwrite(signature_bridge, file.path(DIR_TABLES, "tableS15_signature_to_mechanism_bridge_v1.csv"), na = "")
fwrite(class_mechanism_summary, file.path(DIR_TABLES, "tableS16_class_mechanism_summary_v1.csv"), na = "")

# -----------------------------
# 14. Draft methods/results notes
# -----------------------------

methods_note <- c(
  "# 07a Network-medicine seed mapping methods note",
  "",
  "Publication-facing target-class reporting signatures from 06g were mapped onto a curated candidate network-medicine seed layer.",
  "",
  "Two seed dictionaries were generated:",
  "",
  "1. A target-class seed dictionary containing canonical pathway genes for each classified targeted-therapy class.",
  "2. A toxicity-axis seed dictionary containing candidate genes for broad organ-system or phenotype-family toxicity axes.",
  "",
  "For each family-level signature and organ-system burden axis, the script assigned a toxicity axis using deterministic phenotype-label rules. In v1.2, assignment used first-match priority rules and explicit word boundaries to prevent broad substring artifacts.",
  "",
  "Target-class seed genes and toxicity-axis seed genes were compared to identify direct seed-gene overlap. A bridge score was calculated from conservative reporting enrichment strength, within-class high-confidence drug support, report-drug-event count, direct seed-gene overlap, and reduced single-drug dominance.",
  "",
  "Expected on-target-axis overlaps were flagged separately from cross-axis candidate bridges. This step is hypothesis-generating. It creates auditable mechanistic bridges for downstream network analysis and literature triage. It does not prove causality or molecular mechanism."
)

writeLines(methods_note, file.path(DIR_DOCS, "methods_network_seed_mapping_07a_v1.md"))

top_bridge_n <- min(nrow(top_bridge_summary), 5)

results_note <- c(
  "# Draft Results text for 07a network-medicine seed mapping",
  "",
  paste0(
    "The 06g publication-facing signatures were mapped to curated target-class and toxicity-axis gene seed dictionaries. The target-class dictionary contained ",
    uniqueN(target_seed$gene_symbol),
    " unique gene symbols across ",
    uniqueN(target_seed$target_class),
    " target classes, while the toxicity-axis dictionary contained ",
    uniqueN(tox_seed$gene_symbol),
    " unique gene symbols across ",
    uniqueN(tox_seed$toxicity_axis),
    " toxicity axes."
  ),
  "",
  paste0(
    "Across the combined family-signature and organ-burden layers, ",
    nrow(signature_bridge),
    " class-feature bridges were evaluated. ",
    signature_bridge[direct_overlap_n > 0, .N],
    " bridges showed at least one direct overlap between target-class seed genes and toxicity-axis seed genes."
  ),
  "",
  paste0(
    "The highest-scoring candidate mechanistic bridges included ",
    paste0(
      top_bridge_summary$target_class_label[1:top_bridge_n],
      "–",
      top_bridge_summary$feature_label[1:top_bridge_n],
      " via ",
      top_bridge_summary$toxicity_axis[1:top_bridge_n],
      " (overlap genes: ",
      ifelse(
        is.na(top_bridge_summary$direct_overlap_genes[1:top_bridge_n]),
        "none",
        top_bridge_summary$direct_overlap_genes[1:top_bridge_n]
      ),
      ")",
      collapse = "; "
    ),
    "."
  ),
  "",
  "These bridges should be interpreted as candidate network-medicine hypotheses linking reporting-enrichment signatures to plausible pathway-level biology. They require downstream validation through network proximity, external databases, and literature-supported mechanism review."
)

writeLines(results_note, file.path(DIR_DOCS, "results_text_network_seed_mapping_07a_v1.md"))

guardrail_note <- c(
  "# 07a Mechanistic Interpretation Guardrail",
  "",
  "Allowed wording:",
  "",
  "- candidate mechanistic bridge",
  "- network-medicine seed",
  "- pathway-level hypothesis",
  "- toxicity-axis seed mapping",
  "- direct seed-gene overlap",
  "- expected on-target-axis overlap",
  "",
  "Avoid wording:",
  "",
  "- proven mechanism",
  "- causal toxicity mechanism",
  "- validated molecular driver",
  "- confirmed pathway of toxicity",
  "",
  "Reason:",
  "",
  "07a links pharmacovigilance-derived reporting signatures to curated seed genes. This is a hypothesis-generation layer, not causal molecular validation."
)

writeLines(guardrail_note, file.path(DIR_DOCS, "claim_guardrail_network_seed_mapping_07a_v1.md"))

# -----------------------------
# 15. QC checks
# -----------------------------

add_qc(
  "target_seed_nonempty",
  ifelse(nrow(target_seed) > 0L, "PASS", "FAIL"),
  nrow(target_seed),
  ">0",
  "FATAL",
  "Target-class seed dictionary must not be empty."
)

add_qc(
  "toxicity_seed_nonempty",
  ifelse(nrow(tox_seed) > 0L, "PASS", "FAIL"),
  nrow(tox_seed),
  ">0",
  "FATAL",
  "Toxicity-axis seed dictionary must not be empty."
)

add_qc(
  "all_main_target_classes_have_target_seeds",
  ifelse(
    all(unique(table1$target_class) %in% unique(target_seed$target_class)),
    "PASS",
    "FAIL"
  ),
  paste(setdiff(unique(table1$target_class), unique(target_seed$target_class)), collapse = "; "),
  "no missing target classes",
  "FATAL",
  "Every main target class must have canonical target-class seeds."
)

add_qc(
  "family_signatures_mapped_to_toxicity_axis",
  ifelse(family[is.na(toxicity_axis), .N] == 0L, "PASS", "FAIL"),
  family[is.na(toxicity_axis), .N],
  0,
  "FATAL",
  "Every family signature must be assigned to a toxicity axis."
)

add_qc(
  "organ_axes_mapped_to_toxicity_axis",
  ifelse(organ[is.na(toxicity_axis), .N] == 0L, "PASS", "FAIL"),
  organ[is.na(toxicity_axis), .N],
  0,
  "FATAL",
  "Every organ burden axis must be assigned to a toxicity axis."
)

bad_derm_to_gi <- mapping_audit[
  grepl("dermatologic|\\[Dermatologic\\]|nail|acneiform|cutaneous", feature_label, ignore.case = TRUE) &
    assigned_toxicity_axis == "gastrointestinal_epithelial_mucosal",
  .N
]

add_qc(
  "no_dermatologic_features_mapped_to_gi",
  ifelse(bad_derm_to_gi == 0L, "PASS", "FAIL"),
  bad_derm_to_gi,
  0,
  "FATAL",
  "Dermatologic features must not be mapped to GI because of substring artifacts."
)

summary_has_literal_NA <- class_mechanism_summary[
  !is.na(top_overlap_genes) & grepl("(^|; )NA($|; )", top_overlap_genes),
  .N
]

add_qc(
  "class_summary_overlap_genes_no_literal_NA",
  ifelse(summary_has_literal_NA == 0L, "PASS", "FAIL"),
  summary_has_literal_NA,
  0,
  "FATAL",
  "top_overlap_genes should not contain literal NA."
)

add_qc(
  "direct_overlap_edges_present",
  ifelse(nrow(overlap_edges) > 0L, "PASS", "WARN"),
  nrow(overlap_edges),
  ">0 preferred",
  "WARNING",
  "If no overlap edges exist, downstream network proximity must rely entirely on external networks."
)

add_qc(
  "network_nodes_nonempty",
  ifelse(nrow(network_nodes) > 0L, "PASS", "FAIL"),
  nrow(network_nodes),
  ">0",
  "FATAL",
  "Network nodes must not be empty."
)

add_qc(
  "network_edges_nonempty",
  ifelse(nrow(network_edges) > 0L, "PASS", "FAIL"),
  nrow(network_edges),
  ">0",
  "FATAL",
  "Network edges must not be empty."
)

add_qc(
  "seed_gene_mapping_attempt",
  "PASS",
  paste(unique(gene_mapping$mapping_status), collapse = "; "),
  "documented",
  "INFO",
  "SYMBOL-to-ENTREZ mapping is optional and depends on local org.Hs.eg.db availability."
)

# -----------------------------
# 16. Final QC gate
# -----------------------------

fatal_qc <- qc_log[status == "FAIL" & severity == "FATAL"]

if (nrow(fatal_qc) > 0L) {
  fwrite(qc_log, file.path(DIR_QC, "07a_network_seed_mapping_qc_v1.csv"), na = "")
  msg("07a fatal QC failures:")
  print(fatal_qc)
  fatal("07a failed fatal QC. See results/qc/07a_network_seed_mapping_qc_v1.csv")
}

add_qc(
  "07a_gate",
  "PASS",
  "fatal failures: 0",
  "fatal failures: 0",
  "FATAL",
  "07a network-medicine seed mapping completed and passed fatal QC."
)

fwrite(qc_log, file.path(DIR_QC, "07a_network_seed_mapping_qc_v1.csv"), na = "")

# -----------------------------
# 17. Console summary
# -----------------------------

msg("07a gate passed.")

summary_console <- data.table(
  metric = c(
    "n_target_classes_with_seeds",
    "n_unique_target_seed_genes",
    "n_toxicity_axes",
    "n_unique_toxicity_seed_genes",
    "n_signature_bridges",
    "n_family_bridges",
    "n_organ_bridges",
    "n_bridges_with_direct_overlap",
    "n_direct_overlap_gene_edges",
    "n_expected_axis_overlaps",
    "n_cross_axis_bridges",
    "n_external_network_needed",
    "n_network_nodes",
    "n_network_edges"
  ),
  value = c(
    uniqueN(target_seed$target_class),
    uniqueN(target_seed$gene_symbol),
    uniqueN(tox_seed$toxicity_axis),
    uniqueN(tox_seed$gene_symbol),
    nrow(signature_bridge),
    family_bridge[, .N],
    organ_bridge[, .N],
    signature_bridge[direct_overlap_n > 0, .N],
    nrow(overlap_edges),
    signature_bridge[mechanistic_caution_flag == "expected_on_target_axis_overlap", .N],
    signature_bridge[mechanistic_caution_flag == "candidate_cross_axis_bridge", .N],
    signature_bridge[mechanistic_caution_flag == "no_direct_seed_overlap_requires_external_network", .N],
    nrow(network_nodes),
    nrow(network_edges)
  )
)

msg("Summary:")
print(summary_console)

msg("Toxicity-axis mapping audit preview:")
print(mapping_audit[1:min(.N, 25)])

msg("Top mechanistic bridges:")
print(
  top_bridge_summary[
    ,
    .(
      layer,
      target_class,
      target_class_label,
      feature_label,
      toxicity_axis,
      class_ROR025,
      n_high_confidence_drugs,
      direct_overlap_n,
      direct_overlap_genes,
      bridge_evidence_tier,
      mechanistic_caution_flag,
      network_bridge_score
    )
  ][1:min(.N, 20)]
)

msg("Class mechanism summary:")
print(
  class_mechanism_summary[
    ,
    .(
      target_class,
      target_class_label,
      n_features,
      n_toxicity_axes,
      n_features_with_direct_overlap,
      n_expected_axis_overlaps,
      n_cross_axis_bridges,
      n_external_network_needed,
      median_direct_overlap_n,
      max_bridge_score,
      top_toxicity_axes,
      top_overlap_genes
    )
  ][1:min(.N, 20)]
)

msg("Outputs:")
msg("  %s", file.path(DIR_NET, "07a_signature_to_toxicity_axis_mapping_audit_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_target_class_gene_seed_dictionary_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_toxicity_axis_gene_seed_dictionary_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_combined_signature_mechanism_bridge_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_network_nodes_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_network_edges_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_class_mechanism_summary_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_toxicity_axis_summary_v1.csv"))
msg("  %s", file.path(DIR_NET, "07a_top_mechanistic_bridges_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS15_signature_to_mechanism_bridge_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS16_class_mechanism_summary_v1.csv"))
msg("  %s", file.path(DIR_DOCS, "methods_network_seed_mapping_07a_v1.md"))
msg("  %s", file.path(DIR_DOCS, "results_text_network_seed_mapping_07a_v1.md"))
msg("  %s", file.path(DIR_DOCS, "claim_guardrail_network_seed_mapping_07a_v1.md"))
msg("  %s", file.path(DIR_QC, "07a_network_seed_mapping_qc_v1.csv"))

msg("Interpretation guardrail: 07a produces candidate mechanistic bridges, not validated causal mechanisms.")