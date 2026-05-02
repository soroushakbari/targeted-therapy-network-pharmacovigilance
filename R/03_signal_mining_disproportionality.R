# ============================================================
# 06a_signal_mining_disproportionality_by_PT_family_organ.R
# Project: Anticancer Drug Toxicity Prediction
# Version: 06a-v1.3
#
# Purpose:
#   Drug-level disproportionality signal mining at:
#     1) PT level
#     2) phenotype-family signal-key level
#     3) organ-system level
#
# Key repairs:
#   v1.1:
#     - Event-count columns selected by locked expected sums.
#     - Matrix denominator accepted only if exact/valid.
#     - Fallback denominator rebuilt from 04o_raw_core_checkpoint_v1.rds.
#   v1.2:
#     - Raw checkpoint schema support added for report_uid_04o.
#     - Denominator attachment merges by drug_key only.
#   v1.3:
#     - Type-stable denominator summary to avoid integer/double group-return errors.
#
# Guardrail:
#   These are FAERS report-drug-event reporting enrichment signals.
#   They are NOT incidence, prevalence, clinical risk, causality, or comparative safety.
# ============================================================

options(stringsAsFactors = FALSE)
options(scipen = 999)

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Please install it before running 06a.", call. = FALSE)
  }
  library(data.table)
})

SCRIPT_ID <- "06a-v1.3"
PROJECT_ROOT <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

path <- function(...) file.path(PROJECT_ROOT, ...)

DIR_SIGNAL <- path("results", "signal_mining")
DIR_QC     <- path("results", "qc")
DIR_TABLES <- path("results", "tables")
DIR_DOCS   <- path("docs", "draft_text")

dir.create(DIR_SIGNAL, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_QC, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_DOCS, recursive = TRUE, showWarnings = FALSE)

EXPECTED_PT_ROWS     <- 157948L
EXPECTED_FAMILY_ROWS <- 31578L
EXPECTED_ORGAN_ROWS  <- 2085L

EXPECTED_PT_REPORT_SUM     <- 6893567
EXPECTED_FAMILY_REPORT_SUM <- 6286492
EXPECTED_ORGAN_REPORT_SUM  <- 4625235

EXPECTED_N_DRUGS  <- 110L
EXPECTED_N_ORGANS <- 19L

FDR_ALPHA <- 0.05
ROR_LCL_THRESHOLD <- 1

MIN_A_EXPLORATORY_PT <- 3L
MIN_A_HIGHCONF_PT    <- 5L

MIN_A_EXPLORATORY_FAMILY <- 5L
MIN_A_HIGHCONF_FAMILY    <- 10L

MIN_A_EXPLORATORY_ORGAN <- 5L
MIN_A_HIGHCONF_ORGAN    <- 10L

INCLUDE_FULL_DRUG_EVENT_GRID <- TRUE

msg <- function(...) {
  cat(sprintf("[%s] %s\n", SCRIPT_ID, sprintf(...)))
}

fatal <- function(...) {
  stop(sprintf("[%s][FATAL] %s", SCRIPT_ID, sprintf(...)), call. = FALSE)
}

clean_chr <- function(x) {
  y <- trimws(as.character(x))
  y[y == ""] <- NA_character_
  y
}

as_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

first_nonempty <- function(x) {
  y <- clean_chr(x)
  y <- y[!is.na(y) & nzchar(y)]
  if (length(y) == 0L) return(NA_character_)
  y[1L]
}

find_col <- function(dt, candidates, required = TRUE, label = "column") {
  nms <- names(dt)
  nms_lower <- tolower(nms)
  
  for (cand in candidates) {
    hit <- which(nms_lower == tolower(cand))
    if (length(hit) > 0L) return(nms[hit[1L]])
  }
  
  if (required) {
    fatal(
      "Could not find required %s. Candidates tried: %s. Available columns: %s",
      label,
      paste(candidates, collapse = ", "),
      paste(nms, collapse = ", ")
    )
  }
  
  NA_character_
}

is_numericish <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  non_na_original <- sum(!is.na(x))
  if (non_na_original == 0L) return(FALSE)
  mean(!is.na(y[!is.na(x)])) >= 0.99
}

write_diag <- function(dt, file_name) {
  out <- file.path(DIR_QC, file_name)
  data.table::fwrite(dt, out, na = "")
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

column_map <- data.table(
  matrix_level = character(),
  role = character(),
  column_name = character(),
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

add_colmap <- function(matrix_level, role, column_name, note = "") {
  column_map <<- rbind(
    column_map,
    data.table(
      matrix_level = matrix_level,
      role = role,
      column_name = column_name,
      note = note
    ),
    fill = TRUE
  )
}

# -----------------------------
# 1. Input files
# -----------------------------

files <- data.table(
  file_role = c(
    "05e_readiness_checks",
    "family_signal_key_map_v1_1",
    "locked_dictionary_v1_4",
    "locked_pt_matrix_v1_4",
    "locked_family_matrix_v1_4",
    "locked_organ_matrix_v1_4",
    "raw_core_checkpoint_for_denominators"
  ),
  file_path = c(
    path("results", "qc", "05e_pre_06a_readiness_checks_v1_1.csv"),
    path("results", "tables", "tableS0_family_signal_key_map_v1_1.csv"),
    path("data", "processed", "phenotype_architecture", "frozen_toxicity_dictionary_final_ptkey_v1_4.csv"),
    path("data", "processed", "phenotype_architecture", "frozen_toxicity_pt_long_exact_ptkey_v1_4.csv"),
    path("data", "processed", "phenotype_architecture", "frozen_toxicity_family_long_exact_ptkey_v1_4.csv"),
    path("data", "processed", "phenotype_architecture", "frozen_toxicity_organ_long_exact_ptkey_v1_4.csv"),
    path("data", "processed", "phenotype_architecture", "04o_raw_core_checkpoint_v1.rds")
  )
)

files[, exists := file.exists(file_path)]
fwrite(files, file.path(DIR_QC, "06a_input_file_manifest_v1.csv"), na = "")

missing_required <- files[file_role != "raw_core_checkpoint_for_denominators" & exists == FALSE]
if (nrow(missing_required) > 0L) {
  add_qc(
    "required_input_files_exist",
    "FAIL",
    paste(missing_required$file_role, collapse = "; "),
    "all required locked files present",
    "FATAL",
    "One or more locked pre-06a input files are missing."
  )
  fwrite(qc_log, file.path(DIR_QC, "06a_signal_mining_qc_v1.csv"), na = "")
  fatal("Required input file(s) missing: %s", paste(missing_required$file_path, collapse = " | "))
}

add_qc(
  "required_input_files_exist",
  "PASS",
  nrow(files[file_role != "raw_core_checkpoint_for_denominators"]),
  "required files",
  "FATAL",
  "Locked pre-06a files found."
)

# -----------------------------
# 2. Load inputs
# -----------------------------

msg("Loading locked pre-06a inputs...")

readiness <- fread(files[file_role == "05e_readiness_checks", file_path], showProgress = FALSE)
family_key_map <- fread(files[file_role == "family_signal_key_map_v1_1", file_path], showProgress = FALSE)
dict <- fread(files[file_role == "locked_dictionary_v1_4", file_path], showProgress = FALSE)

pt_raw <- fread(files[file_role == "locked_pt_matrix_v1_4", file_path], showProgress = TRUE)
family_raw <- fread(files[file_role == "locked_family_matrix_v1_4", file_path], showProgress = TRUE)
organ_raw <- fread(files[file_role == "locked_organ_matrix_v1_4", file_path], showProgress = TRUE)

msg("Loaded PT rows: %s", format(nrow(pt_raw), big.mark = ","))
msg("Loaded family rows: %s", format(nrow(family_raw), big.mark = ","))
msg("Loaded organ rows: %s", format(nrow(organ_raw), big.mark = ","))

# -----------------------------
# 3. Gate checks
# -----------------------------

status_cols <- names(readiness)[tolower(names(readiness)) %in% c("status", "check_status", "gate_status", "result")]

if (length(status_cols) > 0L) {
  status_values <- toupper(trimws(as.character(unlist(readiness[, ..status_cols], use.names = FALSE))))
  status_values <- status_values[!is.na(status_values)]
  
  if (any(status_values %in% c("FAIL", "FAILED", "FATAL"))) {
    add_qc("05e_readiness_status", "FAIL", paste(unique(status_values), collapse = "; "), "no FAIL/FATAL", "FATAL", "05e readiness file contains failure.")
  } else {
    add_qc("05e_readiness_status", "PASS", paste(unique(status_values), collapse = "; "), "no FAIL/FATAL", "FATAL", "05e readiness file does not contain explicit failure.")
  }
} else {
  add_qc("05e_readiness_status", "PASS", "status column not detected", "downstream validation active", "WARNING", "Readiness file loaded; no standard status column detected.")
}

add_qc("pt_matrix_row_count", ifelse(nrow(pt_raw) == EXPECTED_PT_ROWS, "PASS", "FAIL"), nrow(pt_raw), EXPECTED_PT_ROWS, "FATAL", "Locked PT matrix row count.")
add_qc("family_matrix_row_count", ifelse(nrow(family_raw) == EXPECTED_FAMILY_ROWS, "PASS", "FAIL"), nrow(family_raw), EXPECTED_FAMILY_ROWS, "FATAL", "Locked family matrix row count.")
add_qc("organ_matrix_row_count", ifelse(nrow(organ_raw) == EXPECTED_ORGAN_ROWS, "PASS", "FAIL"), nrow(organ_raw), EXPECTED_ORGAN_ROWS, "FATAL", "Locked organ matrix row count.")
add_qc("dictionary_loaded", "PASS", nrow(dict), ">0", "INFO", "Locked v1.4 dictionary loaded for traceability.")

# -----------------------------
# 4. Ensure family signal key
# -----------------------------

ensure_family_signal_key <- function(family_dt, key_map_dt) {
  fam <- copy(family_dt)
  fmap <- copy(key_map_dt)
  
  sig_col <- find_col(
    fam,
    "phenotype_family_signal_key",
    required = FALSE,
    label = "phenotype_family_signal_key in family matrix"
  )
  
  if (!is.na(sig_col)) {
    if (sig_col != "phenotype_family_signal_key") {
      setnames(fam, sig_col, "phenotype_family_signal_key")
    }
    
    if (fam[is.na(phenotype_family_signal_key) | phenotype_family_signal_key == "", .N] == 0L) {
      add_qc("family_signal_key_available", "PASS", "present in matrix", "phenotype_family_signal_key", "FATAL", "Family matrix already contains complete signal key.")
      add_colmap("family", "event_key", "phenotype_family_signal_key", "Used directly from locked family matrix.")
      return(fam)
    }
  }
  
  map_sig_col <- find_col(
    fmap,
    "phenotype_family_signal_key",
    required = TRUE,
    label = "phenotype_family_signal_key in map"
  )
  
  if (map_sig_col != "phenotype_family_signal_key") {
    setnames(fmap, map_sig_col, "phenotype_family_signal_key")
  }
  
  if ("phenotype_family_signal_key" %in% names(fam)) {
    setnames(fam, "phenotype_family_signal_key", "phenotype_family_signal_key_from_matrix")
  }
  
  common_cols <- intersect(names(fam), names(fmap))
  
  excluded <- c(
    "drug_key", "study_drug", "drug", "drug_label",
    "target_class", "target_class_display",
    "n_reports", "n", "report_count",
    "n_reports_drug_any", "drug_report_denominator",
    "phenotype_family_signal_key", "phenotype_family_signal_key_from_matrix"
  )
  
  join_cols <- common_cols[!tolower(common_cols) %in% excluded]
  
  if (!("phenotype_family" %in% join_cols)) {
    fatal(
      "Cannot join family signal-key map. phenotype_family is not a common join column. Common columns: %s",
      paste(common_cols, collapse = ", ")
    )
  }
  
  map_join <- unique(fmap[, c(join_cols, "phenotype_family_signal_key"), with = FALSE])
  
  dup_map <- map_join[, .(n_signal_keys = uniqueN(phenotype_family_signal_key)), by = join_cols][n_signal_keys > 1L]
  
  if (nrow(dup_map) > 0L) {
    diag_file <- write_diag(dup_map, "06a_family_signal_key_map_nonunique_join_keys_v1.csv")
    fatal("Family signal-key map join is non-unique. Diagnostic: %s", diag_file)
  }
  
  fam[, row_id_06a := .I]
  fam2 <- merge(fam, map_join, by = join_cols, all.x = TRUE, sort = FALSE)
  setorder(fam2, row_id_06a)
  
  if ("phenotype_family_signal_key_from_matrix" %in% names(fam2)) {
    fam2[
      is.na(phenotype_family_signal_key) & !is.na(phenotype_family_signal_key_from_matrix),
      phenotype_family_signal_key := phenotype_family_signal_key_from_matrix
    ]
  }
  
  missing_key_n <- fam2[is.na(phenotype_family_signal_key) | phenotype_family_signal_key == "", .N]
  
  if (missing_key_n > 0L) {
    diag_file <- write_diag(
      fam2[is.na(phenotype_family_signal_key) | phenotype_family_signal_key == ""],
      "06a_family_rows_missing_signal_key_after_join_v1.csv"
    )
    fatal("Family signal-key join failed for %s rows. Diagnostic: %s", missing_key_n, diag_file)
  }
  
  fam2[, row_id_06a := NULL]
  
  if ("phenotype_family_signal_key_from_matrix" %in% names(fam2)) {
    fam2[, phenotype_family_signal_key_from_matrix := NULL]
  }
  
  add_qc("family_signal_key_available", "PASS", "joined from tableS0", "phenotype_family_signal_key", "FATAL", paste("Joined using:", paste(join_cols, collapse = ", ")))
  add_colmap("family", "event_key", "phenotype_family_signal_key", "Joined from tableS0_family_signal_key_map_v1_1.csv.")
  
  fam2
}

family_raw <- ensure_family_signal_key(family_raw, family_key_map)

# -----------------------------
# 5. Event-count column selection
# -----------------------------

choose_event_count_col <- function(dt, level_name, expected_sum) {
  nms <- names(dt)
  low <- tolower(nms)
  
  exclude_pattern <- paste(
    c(
      "drug_any", "denom", "denominator", "total", "all_drug", "all_report",
      "death", "fatal", "hosp", "hospital", "psss", "serious", "outcome",
      "year", "quarter", "row", "id$", "_id", "key$", "class", "rate",
      "percent", "prop", "ratio", "score", "rank", "unique_drug", "unique_report"
    ),
    collapse = "|"
  )
  
  include_pattern <- "report|count|^n$|^n_"
  
  candidate_cols <- nms[
    grepl(include_pattern, low, perl = TRUE) &
      !grepl(exclude_pattern, low, perl = TRUE)
  ]
  
  candidate_cols <- candidate_cols[vapply(candidate_cols, function(z) is_numericish(dt[[z]]), logical(1))]
  
  if (length(candidate_cols) == 0L) {
    fatal(
      "No numeric event-count candidate columns found for %s matrix. Available columns: %s",
      level_name,
      paste(nms, collapse = ", ")
    )
  }
  
  audit <- rbindlist(lapply(candidate_cols, function(z) {
    vals <- as_num(dt[[z]])
    
    data.table(
      matrix_level = level_name,
      candidate_column = z,
      n_missing = sum(is.na(vals)),
      min_value = suppressWarnings(min(vals, na.rm = TRUE)),
      max_value = suppressWarnings(max(vals, na.rm = TRUE)),
      sum_value = sum(vals, na.rm = TRUE),
      rounded_sum = round(sum(vals, na.rm = TRUE)),
      expected_sum = expected_sum,
      abs_diff_from_expected = abs(round(sum(vals, na.rm = TRUE)) - expected_sum)
    )
  }), fill = TRUE)
  
  audit_file <- file.path(DIR_QC, paste0("06a_", level_name, "_event_count_column_audit_v1.csv"))
  fwrite(audit[order(abs_diff_from_expected, candidate_column)], audit_file, na = "")
  
  exact_hits <- audit[abs_diff_from_expected == 0]
  
  if (nrow(exact_hits) == 0L) {
    fatal(
      "%s event-count column could not be identified by expected locked sum %s. Audit: %s",
      level_name,
      format(expected_sum, big.mark = ","),
      audit_file
    )
  }
  
  preferred_order <- c(
    paste0("n_reports_with_", level_name),
    "n_reports_with_pt",
    "n_reports_with_family",
    "n_reports_with_organ",
    "n_reports",
    paste0("n_reports_", level_name),
    paste0("n_report_", level_name),
    "n_reports_with_event",
    "n_event_reports",
    "report_count",
    "count",
    "n"
  )
  
  exact_hits[, priority := fifelse(tolower(candidate_column) %in% preferred_order, match(tolower(candidate_column), preferred_order), 999L)]
  exact_hits <- exact_hits[order(priority, nchar(candidate_column), candidate_column)]
  
  chosen <- exact_hits$candidate_column[1L]
  
  add_qc(
    paste0(level_name, "_event_count_column_selected"),
    "PASS",
    chosen,
    paste0("sum = ", expected_sum),
    "FATAL",
    paste0("Selected by exact match to locked expected sum. Audit: ", audit_file)
  )
  
  add_colmap(level_name, "event_count", chosen, paste0("Selected because column sum equals locked expected sum: ", expected_sum))
  
  msg("%s event-count column selected: %s | sum = %s", level_name, chosen, format(expected_sum, big.mark = ","))
  
  chosen
}

# -----------------------------
# 6. Standardize matrices
# -----------------------------

prepare_level_counts <- function(dt, level_name, expected_sum) {
  drug_col <- find_col(
    dt,
    c("drug_key", "study_drug_key", "drug_name_clean", "study_drug", "drug"),
    required = TRUE,
    label = paste0(level_name, " drug key")
  )
  
  count_col <- choose_event_count_col(dt, level_name, expected_sum)
  
  if (level_name == "pt") {
    event_key_col <- find_col(dt, c("pt_key", "event_key", "meddra_pt_key", "preferred_term_key", "pt_norm_key", "pt"), TRUE, "PT event key")
    event_label_col <- find_col(dt, c("preferred_term", "pt", "pt_name", "meddra_pt", "pt_label", "event_label", "pt_key"), FALSE, "PT event label")
  } else if (level_name == "family") {
    event_key_col <- find_col(dt, c("phenotype_family_signal_key"), TRUE, "family signal event key")
    event_label_col <- find_col(dt, c("phenotype_family", "phenotype_family_label", "family_label", "event_label", "phenotype_family_signal_key"), FALSE, "family event label")
  } else if (level_name == "organ") {
    event_key_col <- find_col(dt, c("organ_system", "organ_system_key", "toxicity_organ_system", "organ", "soc", "event_key"), TRUE, "organ event key")
    event_label_col <- find_col(dt, c("organ_system", "organ_system_label", "toxicity_organ_system", "organ", "soc", "event_label"), FALSE, "organ event label")
  } else {
    fatal("Unknown level_name: %s", level_name)
  }
  
  organ_col <- find_col(dt, c("organ_system", "organ_system_label", "toxicity_organ_system", "organ", "soc"), FALSE, paste0(level_name, " organ metadata"))
  family_col <- find_col(dt, c("phenotype_family", "phenotype_family_label", "family_label"), FALSE, paste0(level_name, " family metadata"))
  
  drug_label_col <- find_col(dt, c("drug_label", "drug_name", "study_drug", "drug", "drug_key"), FALSE, paste0(level_name, " drug label"))
  target_class_col <- find_col(dt, c("target_class", "target_class_final", "drug_target_class", "class", "target_class_key"), FALSE, paste0(level_name, " target class"))
  target_class_display_col <- find_col(dt, c("target_class_display", "target_class_label", "target_class_name", "target_class_pretty"), FALSE, paste0(level_name, " target class display"))
  
  add_colmap(level_name, "drug_key", drug_col)
  add_colmap(level_name, "event_key", event_key_col)
  add_colmap(level_name, "event_label", event_label_col)
  add_colmap(level_name, "event_organ_system", organ_col)
  add_colmap(level_name, "event_phenotype_family", family_col)
  add_colmap(level_name, "drug_label", drug_label_col)
  add_colmap(level_name, "target_class", target_class_col)
  add_colmap(level_name, "target_class_display", target_class_display_col)
  
  out <- data.table(
    analysis_level = level_name,
    drug_key = clean_chr(dt[[drug_col]]),
    event_key = clean_chr(dt[[event_key_col]]),
    event_label = if (!is.na(event_label_col)) clean_chr(dt[[event_label_col]]) else clean_chr(dt[[event_key_col]]),
    event_organ_system = if (!is.na(organ_col)) clean_chr(dt[[organ_col]]) else NA_character_,
    event_phenotype_family = if (!is.na(family_col)) clean_chr(dt[[family_col]]) else NA_character_,
    drug_label = if (!is.na(drug_label_col)) clean_chr(dt[[drug_label_col]]) else clean_chr(dt[[drug_col]]),
    target_class = if (!is.na(target_class_col)) clean_chr(dt[[target_class_col]]) else NA_character_,
    target_class_display = if (!is.na(target_class_display_col)) clean_chr(dt[[target_class_display_col]]) else NA_character_,
    a_input = as_num(dt[[count_col]])
  )
  
  out[is.na(event_label) | event_label == "", event_label := event_key]
  out[is.na(drug_label) | drug_label == "", drug_label := drug_key]
  out[is.na(target_class) | target_class == "", target_class := "UNCLASSIFIED_OR_MISSING"]
  out[is.na(target_class_display) | target_class_display == "", target_class_display := target_class]
  
  if (out[is.na(drug_key) | is.na(event_key), .N] > 0L) {
    diag_file <- write_diag(out[is.na(drug_key) | is.na(event_key)], paste0("06a_", level_name, "_missing_drug_or_event_key_v1.csv"))
    fatal("%s matrix has missing drug/event keys. Diagnostic: %s", level_name, diag_file)
  }
  
  if (out[is.na(a_input) | a_input < 0, .N] > 0L) {
    diag_file <- write_diag(out[is.na(a_input) | a_input < 0], paste0("06a_", level_name, "_missing_or_negative_event_counts_v1.csv"))
    fatal("%s matrix has missing/negative event counts. Diagnostic: %s", level_name, diag_file)
  }
  
  dup <- out[, .N, by = .(drug_key, event_key)][N > 1L]
  
  if (nrow(dup) > 0L) {
    diag_file <- write_diag(
      merge(dup, out, by = c("drug_key", "event_key"), all.x = TRUE),
      paste0("06a_", level_name, "_duplicate_drug_event_keys_v1.csv")
    )
    fatal("%s matrix has duplicate drug x event_key rows. Diagnostic: %s", level_name, diag_file)
  }
  
  observed_sum <- round(sum(out$a_input, na.rm = TRUE))
  
  if (observed_sum != expected_sum) {
    fatal(
      "%s standardized count sum mismatch. Observed %s; expected %s.",
      level_name,
      format(observed_sum, big.mark = ","),
      format(expected_sum, big.mark = ",")
    )
  }
  
  out[]
}

pt_std <- prepare_level_counts(pt_raw, "pt", EXPECTED_PT_REPORT_SUM)
family_std <- prepare_level_counts(family_raw, "family", EXPECTED_FAMILY_REPORT_SUM)
organ_std <- prepare_level_counts(organ_raw, "organ", EXPECTED_ORGAN_REPORT_SUM)

all_std_positive <- rbindlist(list(pt_std, family_std, organ_std), use.names = TRUE, fill = TRUE)

# -----------------------------
# 7. Drug metadata
# -----------------------------

drug_master_meta <- all_std_positive[
  ,
  .(
    drug_label = first_nonempty(drug_label),
    target_class = first_nonempty(target_class),
    target_class_display = first_nonempty(target_class_display)
  ),
  by = drug_key
]

drug_master_meta[is.na(drug_label), drug_label := drug_key]
drug_master_meta[is.na(target_class), target_class := "UNCLASSIFIED_OR_MISSING"]
drug_master_meta[is.na(target_class_display), target_class_display := target_class]

if (nrow(drug_master_meta) != EXPECTED_N_DRUGS) {
  diag_file <- write_diag(drug_master_meta, "06a_drug_master_meta_unexpected_drug_count_v1.csv")
  fatal("Expected %s drugs but found %s in locked matrices. Diagnostic: %s", EXPECTED_N_DRUGS, nrow(drug_master_meta), diag_file)
}

add_qc("study_drug_count", "PASS", nrow(drug_master_meta), EXPECTED_N_DRUGS, "FATAL", "All expected study drugs represented.")

# -----------------------------
# 8. Denominator construction
# -----------------------------

extract_matrix_denominator_candidates <- function(raw_list) {
  out_list <- list()
  
  for (nm in names(raw_list)) {
    dt <- raw_list[[nm]]
    
    drug_col <- find_col(
      dt,
      c("drug_key", "study_drug_key", "drug_name_clean", "study_drug", "drug"),
      required = TRUE,
      label = paste0(nm, " drug key")
    )
    
    denom_cols <- names(dt)[tolower(names(dt)) == "n_reports_drug_any"]
    
    if (length(denom_cols) == 0L) next
    
    for (dc in denom_cols) {
      tmp <- unique(data.table(
        denominator_source_level = nm,
        denominator_column = dc,
        drug_key = clean_chr(dt[[drug_col]]),
        n_reports_drug_any = as_num(dt[[dc]])
      ))
      
      out_list[[paste(nm, dc, sep = "__")]] <- tmp
    }
  }
  
  if (length(out_list) == 0L) {
    return(data.table())
  }
  
  rbindlist(out_list, use.names = TRUE, fill = TRUE)
}

build_denominator_from_raw_core <- function(valid_drugs) {
  raw_path <- files[file_role == "raw_core_checkpoint_for_denominators", file_path]
  
  if (!file.exists(raw_path)) {
    fatal(
      "Matrix n_reports_drug_any was absent/invalid and raw checkpoint is missing: %s",
      raw_path
    )
  }
  
  msg("Rebuilding drug denominators from raw checkpoint: %s", raw_path)
  
  raw_core <- readRDS(raw_path)
  raw_core <- as.data.table(raw_core)
  
  drug_col <- find_col(
    raw_core,
    c("drug_key", "study_drug_key", "study_drug", "drug_name_clean", "drug"),
    required = TRUE,
    label = "drug key in raw checkpoint"
  )
  
  report_col <- find_col(
    raw_core,
    c(
      "report_uid_04o",
      "report_uid",
      "report_id",
      "faers_report_uid",
      "primaryid",
      "caseid_primaryid",
      "case_primaryid"
    ),
    required = TRUE,
    label = "report UID in raw checkpoint"
  )
  
  add_colmap("raw_core_checkpoint", "drug_key_for_denominator", drug_col, "Used to rebuild n_reports_drug_any.")
  add_colmap("raw_core_checkpoint", "report_uid_for_denominator", report_col, "Used to rebuild n_reports_drug_any.")
  
  denom <- raw_core[
    clean_chr(get(drug_col)) %in% valid_drugs,
    .(n_reports_drug_any = as.numeric(uniqueN(clean_chr(get(report_col))))),
    by = .(drug_key = clean_chr(get(drug_col)))
  ]
  
  if (nrow(denom) != length(valid_drugs)) {
    missing_drugs <- setdiff(valid_drugs, denom$drug_key)
    extra_drugs <- setdiff(denom$drug_key, valid_drugs)
    
    diag <- data.table(
      issue = c(
        rep("missing_in_raw_checkpoint_denominator", length(missing_drugs)),
        rep("extra_in_raw_checkpoint_denominator", length(extra_drugs))
      ),
      drug_key = c(missing_drugs, extra_drugs)
    )
    
    diag_file <- write_diag(diag, "06a_raw_checkpoint_denominator_drug_mismatch_v1.csv")
    fatal("Raw checkpoint denominator rebuild did not recover all study drugs. Diagnostic: %s", diag_file)
  }
  
  denom[, denominator_source := paste0("04o_raw_core_checkpoint_v1_unique_", report_col, "_per_", drug_col)]
  denom[]
}

validate_denominator <- function(denom, positive_std, source_label) {
  max_a <- positive_std[
    ,
    .(max_event_count_for_drug = as.numeric(max(a_input, na.rm = TRUE))),
    by = drug_key
  ]
  
  x <- merge(max_a, denom, by = "drug_key", all.x = TRUE, sort = FALSE)
  
  bad <- x[
    is.na(n_reports_drug_any) |
      n_reports_drug_any <= 0 |
      max_event_count_for_drug > n_reports_drug_any
  ]
  
  if (nrow(bad) > 0L) {
    diag_file <- write_diag(
      bad,
      paste0("06a_invalid_denominator_", gsub("[^A-Za-z0-9]+", "_", source_label), "_v1.csv")
    )
    return(list(valid = FALSE, diagnostic = diag_file, table = x))
  }
  
  list(valid = TRUE, diagnostic = NA_character_, table = x)
}

matrix_denom_candidates <- extract_matrix_denominator_candidates(
  list(pt = pt_raw, family = family_raw, organ = organ_raw)
)

denominator_source_used <- NA_character_

if (nrow(matrix_denom_candidates) > 0L) {
  denom_conflicts <- matrix_denom_candidates[
    ,
    .(n_unique_denominators = uniqueN(n_reports_drug_any)),
    by = drug_key
  ][n_unique_denominators > 1L]
  
  if (nrow(denom_conflicts) == 0L) {
    matrix_denom <- matrix_denom_candidates[
      ,
      .(
        n_reports_drug_any = as.numeric(unique(n_reports_drug_any)[1L]),
        denominator_source = paste(unique(paste(denominator_source_level, denominator_column, sep = ":")), collapse = "; ")
      ),
      by = drug_key
    ]
    
    val <- validate_denominator(matrix_denom, all_std_positive, "matrix_exact_n_reports_drug_any")
    
    if (val$valid) {
      drug_denom <- matrix_denom
      denominator_source_used <- "matrix_exact_n_reports_drug_any"
      add_qc("drug_denominator_source", "PASS", denominator_source_used, "valid n_reports_drug_any", "FATAL", "Accepted exact matrix denominator.")
      msg("Drug denominator source accepted: matrix exact n_reports_drug_any")
    } else {
      add_qc(
        "matrix_denominator_validity",
        "FAIL",
        "event_count_exceeded_matrix_denominator",
        "max event count <= denominator",
        "WARNING",
        paste0("Matrix denominator invalid. Falling back to raw checkpoint. Diagnostic: ", val$diagnostic)
      )
      msg("Matrix n_reports_drug_any invalid. Falling back to raw checkpoint. Diagnostic: %s", val$diagnostic)
      drug_denom <- build_denominator_from_raw_core(drug_master_meta$drug_key)
      denominator_source_used <- "raw_checkpoint_unique_report_uid_per_drug"
    }
  } else {
    diag_file <- write_diag(
      merge(denom_conflicts, matrix_denom_candidates, by = "drug_key", all.x = TRUE),
      "06a_matrix_denominator_conflicts_v1.csv"
    )
    add_qc("matrix_denominator_conflicts", "FAIL", nrow(denom_conflicts), 0, "WARNING", paste0("Falling back to raw checkpoint. Diagnostic: ", diag_file))
    msg("Conflicting matrix denominators. Falling back to raw checkpoint. Diagnostic: %s", diag_file)
    drug_denom <- build_denominator_from_raw_core(drug_master_meta$drug_key)
    denominator_source_used <- "raw_checkpoint_unique_report_uid_per_drug"
  }
} else {
  add_qc("matrix_denominator_available", "FAIL", "no exact n_reports_drug_any column", "available or fallback", "WARNING", "Falling back to raw checkpoint.")
  msg("No exact n_reports_drug_any column found in matrices. Falling back to raw checkpoint.")
  drug_denom <- build_denominator_from_raw_core(drug_master_meta$drug_key)
  denominator_source_used <- "raw_checkpoint_unique_report_uid_per_drug"
}

val_final <- validate_denominator(drug_denom, all_std_positive, denominator_source_used)

if (!val_final$valid) {
  fatal("Final denominator validation failed. Diagnostic: %s", val_final$diagnostic)
}

drug_master <- merge(
  drug_master_meta,
  drug_denom[, .(drug_key, n_reports_drug_any, denominator_source)],
  by = "drug_key",
  all.x = TRUE,
  sort = FALSE
)

drug_master[, n_reports_drug_any := as.numeric(n_reports_drug_any)]

if (drug_master[is.na(n_reports_drug_any) | n_reports_drug_any <= 0, .N] > 0L) {
  diag_file <- write_diag(drug_master[is.na(n_reports_drug_any) | n_reports_drug_any <= 0], "06a_missing_final_drug_denominator_v1.csv")
  fatal("Missing final denominator after denominator rebuild. Diagnostic: %s", diag_file)
}

add_qc("drug_denominators_final_valid", "PASS", nrow(drug_master), EXPECTED_N_DRUGS, "FATAL", paste0("Final denominator source: ", denominator_source_used))

fwrite(drug_master, file.path(DIR_QC, "06a_drug_denominator_master_v1.csv"), na = "")

msg("Final drug denominator source: %s", denominator_source_used)
msg("Total report-drug denominator across study drugs: %s", format(sum(drug_master$n_reports_drug_any), big.mark = ","))

# -----------------------------
# 9. Attach denominator
# -----------------------------

attach_denom <- function(std_dt, level_name) {
  out <- merge(
    std_dt,
    drug_master[, .(drug_key, n_reports_drug_any, denominator_source)],
    by = "drug_key",
    all.x = TRUE,
    sort = FALSE
  )
  
  out[, n_reports_drug_any := as.numeric(n_reports_drug_any)]
  out[, a_input := as.numeric(a_input)]
  
  if (out[is.na(n_reports_drug_any) | n_reports_drug_any <= 0, .N] > 0L) {
    diag_file <- write_diag(
      out[is.na(n_reports_drug_any) | n_reports_drug_any <= 0],
      paste0("06a_", level_name, "_missing_denominator_after_attach_v1.csv")
    )
    fatal("%s missing denominator after attach. Diagnostic: %s", level_name, diag_file)
  }
  
  bad <- out[a_input > n_reports_drug_any]
  
  if (nrow(bad) > 0L) {
    diag_file <- write_diag(
      bad,
      paste0("06a_", level_name, "_event_count_exceeds_drug_denominator_v1.csv")
    )
    fatal("%s matrix has event counts exceeding final drug denominator. Diagnostic: %s", level_name, diag_file)
  }
  
  out[]
}

pt_std <- attach_denom(pt_std, "pt")
family_std <- attach_denom(family_std, "family")
organ_std <- attach_denom(organ_std, "organ")

n_organs <- uniqueN(organ_std$event_key)
add_qc("organ_system_count", ifelse(n_organs == EXPECTED_N_ORGANS, "PASS", "FAIL"), n_organs, EXPECTED_N_ORGANS, "FATAL", "Organ-system count in organ matrix.")

family_raw_label_dup <- family_std[, .N, by = .(drug_key, event_phenotype_family)][N > 1L & !is.na(event_phenotype_family), .N]

add_qc(
  "family_raw_label_duplicate_groups",
  "PASS",
  family_raw_label_dup,
  "allowed because signal key is used",
  "WARNING",
  "Duplicate raw phenotype_family labels are not fatal because phenotype_family_signal_key is used."
)

# -----------------------------
# 10. Disproportionality
# -----------------------------

compute_disproportionality <- function(std_dt, level_name, min_a_exploratory, min_a_highconf) {
  msg("Computing %s-level disproportionality...", level_name)
  
  event_totals <- std_dt[
    ,
    .(
      total_event_reports_all_drugs = as.numeric(sum(a_input, na.rm = TRUE)),
      n_drugs_with_event_positive = as.integer(uniqueN(drug_key))
    ),
    by = event_key
  ]
  
  event_meta <- std_dt[
    ,
    .(
      event_label = first_nonempty(event_label),
      event_organ_system = first_nonempty(event_organ_system),
      event_phenotype_family = first_nonempty(event_phenotype_family)
    ),
    by = event_key
  ]
  
  drug_meta <- unique(std_dt[
    ,
    .(
      drug_key,
      drug_label,
      target_class,
      target_class_display,
      n_reports_drug_any,
      denominator_source
    )
  ])
  
  if (INCLUDE_FULL_DRUG_EVENT_GRID) {
    grid <- CJ(
      drug_key = sort(unique(drug_meta$drug_key)),
      event_key = sort(unique(event_meta$event_key)),
      unique = TRUE
    )
  } else {
    grid <- unique(std_dt[, .(drug_key, event_key)])
  }
  
  grid <- merge(grid, drug_meta, by = "drug_key", all.x = TRUE, sort = FALSE)
  grid <- merge(grid, event_meta, by = "event_key", all.x = TRUE, sort = FALSE)
  
  positive_counts <- std_dt[
    ,
    .(a = as.numeric(sum(a_input, na.rm = TRUE))),
    by = .(drug_key, event_key)
  ]
  
  grid <- merge(grid, positive_counts, by = c("drug_key", "event_key"), all.x = TRUE, sort = FALSE)
  grid[is.na(a), a := 0]
  
  grid <- merge(grid, event_totals, by = "event_key", all.x = TRUE, sort = FALSE)
  
  total_reports_all_drugs <- as.numeric(sum(drug_meta$n_reports_drug_any))
  
  grid[, analysis_level := level_name]
  grid[, total_reports_all_drugs := total_reports_all_drugs]
  grid[, total_other_drug_reports := total_reports_all_drugs - n_reports_drug_any]
  
  grid[, b := n_reports_drug_any - a]
  grid[, c := total_event_reports_all_drugs - a]
  grid[, d := total_other_drug_reports - c]
  
  negative_cells <- grid[a < -1e-9 | b < -1e-9 | c < -1e-9 | d < -1e-9]
  
  if (nrow(negative_cells) > 0L) {
    diag_file <- write_diag(negative_cells, paste0("06a_", level_name, "_negative_2x2_cells_v1.csv"))
    fatal("%s-level 2x2 table contains negative cells. Diagnostic: %s", level_name, diag_file)
  }
  
  for (cell in c("a", "b", "c", "d")) {
    grid[get(cell) < 0 & get(cell) > -1e-9, (cell) := 0]
  }
  
  grid[, continuity_correction_applied := (a == 0 | b == 0 | c == 0 | d == 0)]
  
  grid[, a_cc := fifelse(continuity_correction_applied, a + 0.5, a)]
  grid[, b_cc := fifelse(continuity_correction_applied, b + 0.5, b)]
  grid[, c_cc := fifelse(continuity_correction_applied, c + 0.5, c)]
  grid[, d_cc := fifelse(continuity_correction_applied, d + 0.5, d)]
  
  grid[, log_ror_natural := log((a_cc * d_cc) / (b_cc * c_cc))]
  grid[, se_log_ror := sqrt((1 / a_cc) + (1 / b_cc) + (1 / c_cc) + (1 / d_cc))]
  
  grid[, ror := exp(log_ror_natural)]
  grid[, log2_ror := log_ror_natural / log(2)]
  grid[, ror025 := exp(log_ror_natural - 1.96 * se_log_ror)]
  grid[, ror975 := exp(log_ror_natural + 1.96 * se_log_ror)]
  
  grid[, prr := (a_cc / (a_cc + b_cc)) / (c_cc / (c_cc + d_cc))]
  grid[, log2_prr := log(prr) / log(2)]
  
  grid[, p_value := 2 * stats::pnorm(-abs(log_ror_natural / se_log_ror))]
  grid[, p_value_method := "wald_z_from_log_ROR_with_Haldane_Anscombe_for_zero_cells"]
  
  grid[, fdr_bh := stats::p.adjust(p_value, method = "BH")]
  grid[, fdr_scope := paste0("BH correction within ", level_name, "-level full drug-event grid")]
  grid[, n_tests_in_fdr_scope := .N]
  
  grid[, event_rate_per_1000_drug_reports := 1000 * a / n_reports_drug_any]
  grid[, background_event_rate_per_1000_other_drugs := fifelse(
    total_other_drug_reports > 0,
    1000 * c / total_other_drug_reports,
    NA_real_
  )]
  
  grid[, signal_threshold_min_a_exploratory := min_a_exploratory]
  grid[, signal_threshold_min_a_high_confidence := min_a_highconf]
  grid[, signal_threshold_ror025 := ROR_LCL_THRESHOLD]
  grid[, signal_threshold_fdr := FDR_ALPHA]
  
  grid[, signal_exploratory := (
    a >= min_a_exploratory &
      ror025 > ROR_LCL_THRESHOLD
  )]
  
  grid[, signal_supported := (
    a >= min_a_exploratory &
      ror025 > ROR_LCL_THRESHOLD &
      fdr_bh < FDR_ALPHA
  )]
  
  grid[, signal_high_confidence := (
    a >= min_a_highconf &
      ror025 > ROR_LCL_THRESHOLD &
      fdr_bh < FDR_ALPHA
  )]
  
  grid[, signal_rank_score := fifelse(
    signal_high_confidence,
    log2(ror025) * log10(a + 1),
    NA_real_
  )]
  
  preferred_order <- c(
    "analysis_level",
    "drug_key",
    "drug_label",
    "target_class",
    "target_class_display",
    "event_key",
    "event_label",
    "event_organ_system",
    "event_phenotype_family",
    "a",
    "b",
    "c",
    "d",
    "a_cc",
    "b_cc",
    "c_cc",
    "d_cc",
    "n_reports_drug_any",
    "denominator_source",
    "total_event_reports_all_drugs",
    "n_drugs_with_event_positive",
    "total_other_drug_reports",
    "total_reports_all_drugs",
    "event_rate_per_1000_drug_reports",
    "background_event_rate_per_1000_other_drugs",
    "ror",
    "log2_ror",
    "ror025",
    "ror975",
    "prr",
    "log2_prr",
    "se_log_ror",
    "p_value",
    "p_value_method",
    "fdr_bh",
    "fdr_scope",
    "n_tests_in_fdr_scope",
    "continuity_correction_applied",
    "signal_exploratory",
    "signal_supported",
    "signal_high_confidence",
    "signal_rank_score",
    "signal_threshold_min_a_exploratory",
    "signal_threshold_min_a_high_confidence",
    "signal_threshold_ror025",
    "signal_threshold_fdr"
  )
  
  setcolorder(grid, c(preferred_order, setdiff(names(grid), preferred_order)))
  
  grid[]
}

pt_sig <- compute_disproportionality(pt_std, "pt", MIN_A_EXPLORATORY_PT, MIN_A_HIGHCONF_PT)
family_sig <- compute_disproportionality(family_std, "family", MIN_A_EXPLORATORY_FAMILY, MIN_A_HIGHCONF_FAMILY)
organ_sig <- compute_disproportionality(organ_std, "organ", MIN_A_EXPLORATORY_ORGAN, MIN_A_HIGHCONF_ORGAN)

# -----------------------------
# 11. Signal QC
# -----------------------------

qc_signal_table <- function(sig_dt, level_name) {
  dup_n <- sig_dt[, .N, by = .(drug_key, event_key)][N > 1L, .N]
  add_qc(paste0(level_name, "_output_duplicate_drug_event_keys"), ifelse(dup_n == 0L, "PASS", "FAIL"), dup_n, 0, "FATAL", "One row per drug x event_key.")
  
  missing_key_n <- sig_dt[is.na(drug_key) | is.na(event_key), .N]
  add_qc(paste0(level_name, "_output_missing_key_fields"), ifelse(missing_key_n == 0L, "PASS", "FAIL"), missing_key_n, 0, "FATAL", "No missing drug_key/event_key.")
  
  missing_denom_n <- sig_dt[is.na(n_reports_drug_any) | n_reports_drug_any <= 0, .N]
  add_qc(paste0(level_name, "_output_missing_denominators"), ifelse(missing_denom_n == 0L, "PASS", "FAIL"), missing_denom_n, 0, "FATAL", "No missing/non-positive denominators.")
  
  neg_cell_n <- sig_dt[a < 0 | b < 0 | c < 0 | d < 0, .N]
  add_qc(paste0(level_name, "_negative_2x2_cells"), ifelse(neg_cell_n == 0L, "PASS", "FAIL"), neg_cell_n, 0, "FATAL", "No negative 2x2 cells.")
  
  nonfinite_metric_n <- sig_dt[
    !is.finite(ror) |
      !is.finite(log2_ror) |
      !is.finite(ror025) |
      !is.finite(ror975) |
      !is.finite(prr) |
      !is.finite(log2_prr),
    .N
  ]
  add_qc(paste0(level_name, "_nonfinite_effect_metrics"), ifelse(nonfinite_metric_n == 0L, "PASS", "FAIL"), nonfinite_metric_n, 0, "FATAL", "Finite ROR/PRR metrics after correction.")
  
  nonfinite_p_n <- sig_dt[!is.finite(p_value), .N]
  add_qc(paste0(level_name, "_nonfinite_p_values"), ifelse(nonfinite_p_n == 0L, "PASS", "FAIL"), nonfinite_p_n, 0, "FATAL", "Finite p-values.")
  
  fdr_bad_n <- sig_dt[is.na(fdr_bh) | fdr_bh < 0 | fdr_bh > 1, .N]
  add_qc(paste0(level_name, "_fdr_range"), ifelse(fdr_bad_n == 0L, "PASS", "FAIL"), fdr_bad_n, 0, "FATAL", "FDR within [0, 1].")
  
  a_gt_denom_n <- sig_dt[a > n_reports_drug_any, .N]
  add_qc(paste0(level_name, "_a_not_exceeding_drug_denominator"), ifelse(a_gt_denom_n == 0L, "PASS", "FAIL"), a_gt_denom_n, 0, "FATAL", "a <= denominator.")
  
  add_qc(paste0(level_name, "_n_tests"), "PASS", nrow(sig_dt), "documented", "INFO", unique(sig_dt$fdr_scope)[1L])
  add_qc(paste0(level_name, "_high_confidence_signal_count"), "PASS", sig_dt[signal_high_confidence == TRUE, .N], "documented", "INFO", "High-confidence signal count.")
  add_qc(paste0(level_name, "_continuity_correction_count"), "PASS", sig_dt[continuity_correction_applied == TRUE, .N], "documented", "INFO", "Rows with continuity correction.")
}

qc_signal_table(pt_sig, "pt")
qc_signal_table(family_sig, "family")
qc_signal_table(organ_sig, "organ")

family_key_guard <- family_sig[, .N, by = .(drug_key, event_key)][N > 1L, .N]

add_qc(
  "family_level_uses_phenotype_family_signal_key",
  ifelse(family_key_guard == 0L, "PASS", "FAIL"),
  family_key_guard,
  0,
  "FATAL",
  "Family-level signal table uses phenotype_family_signal_key as event_key."
)

# -----------------------------
# 12. Summaries
# -----------------------------

msg("Building top-signal summaries...")

combined_sig <- rbindlist(list(pt_sig, family_sig, organ_sig), use.names = TRUE, fill = TRUE)

top_by_drug <- combined_sig[
  signal_high_confidence == TRUE
][
  order(analysis_level, drug_key, -signal_rank_score, -log2_ror, -a)
][
  ,
  head(.SD, 10L),
  by = .(analysis_level, drug_key)
]

class_sizes <- drug_master[
  ,
  .(
    n_drugs_in_target_class = as.integer(uniqueN(drug_key)),
    total_reports_in_target_class = as.numeric(sum(n_reports_drug_any, na.rm = TRUE))
  ),
  by = .(target_class, target_class_display)
]

top_by_target_class <- combined_sig[
  ,
  .(
    n_drugs_tested_in_class = as.integer(uniqueN(drug_key)),
    n_drugs_high_confidence = as.integer(uniqueN(drug_key[signal_high_confidence == TRUE])),
    n_drugs_supported = as.integer(uniqueN(drug_key[signal_supported == TRUE])),
    event_reports_in_class = as.numeric(sum(a, na.rm = TRUE)),
    high_confidence_event_reports_in_class = as.numeric(sum(a[signal_high_confidence == TRUE], na.rm = TRUE)),
    max_log2_ror = as.numeric(suppressWarnings(max(log2_ror, na.rm = TRUE))),
    max_ror025 = as.numeric(suppressWarnings(max(ror025, na.rm = TRUE))),
    median_log2_ror_high_confidence = as.numeric(suppressWarnings(stats::median(log2_ror[signal_high_confidence == TRUE], na.rm = TRUE))),
    max_signal_rank_score = as.numeric(suppressWarnings(max(signal_rank_score, na.rm = TRUE)))
  ),
  by = .(
    analysis_level,
    target_class,
    target_class_display,
    event_key,
    event_label,
    event_organ_system,
    event_phenotype_family
  )
]

top_by_target_class <- merge(
  top_by_target_class,
  class_sizes,
  by = c("target_class", "target_class_display"),
  all.x = TRUE,
  sort = FALSE
)

for (cc in c("max_log2_ror", "max_ror025", "median_log2_ror_high_confidence", "max_signal_rank_score")) {
  top_by_target_class[is.infinite(get(cc)), (cc) := NA_real_]
}

top_by_target_class[, multi_drug_high_confidence_candidate := n_drugs_high_confidence >= 2L]

top_by_target_class <- top_by_target_class[
  n_drugs_high_confidence > 0L
][
  order(
    analysis_level,
    -multi_drug_high_confidence_candidate,
    -n_drugs_high_confidence,
    -high_confidence_event_reports_in_class,
    -max_signal_rank_score
  )
]

params <- data.table(
  parameter = c(
    "analysis_unit",
    "comparator",
    "zero_event_pairs_included",
    "drug_denominator_source",
    "effect_measure_primary",
    "effect_measure_secondary",
    "confidence_interval",
    "zero_cell_correction",
    "p_value_method",
    "multiple_testing",
    "pt_min_a_exploratory",
    "pt_min_a_high_confidence",
    "family_min_a_exploratory",
    "family_min_a_high_confidence",
    "organ_min_a_exploratory",
    "organ_min_a_high_confidence",
    "ror_lcl_threshold",
    "fdr_alpha",
    "family_event_key",
    "claim_guardrail"
  ),
  value = c(
    "report-drug-event level",
    "same event in all other study drugs",
    as.character(INCLUDE_FULL_DRUG_EVENT_GRID),
    denominator_source_used,
    "Reporting odds ratio (ROR)",
    "Proportional reporting ratio (PRR)",
    "Wald 95% CI for log ROR",
    "Haldane-Anscombe 0.5 correction when any 2x2 cell is zero",
    "two-sided Wald z-test from log ROR",
    "Benjamini-Hochberg FDR within each analysis level",
    as.character(MIN_A_EXPLORATORY_PT),
    as.character(MIN_A_HIGHCONF_PT),
    as.character(MIN_A_EXPLORATORY_FAMILY),
    as.character(MIN_A_HIGHCONF_FAMILY),
    as.character(MIN_A_EXPLORATORY_ORGAN),
    as.character(MIN_A_HIGHCONF_ORGAN),
    as.character(ROR_LCL_THRESHOLD),
    as.character(FDR_ALPHA),
    "phenotype_family_signal_key",
    "Signals represent relative reporting enrichment, not incidence, prevalence, risk, causality, or comparative clinical safety."
  )
)

methods_note <- c(
  "# 06a Signal-mining methods note",
  "",
  "Drug-event disproportionality was calculated at PT, phenotype-family signal-key, and organ-system levels using the locked v1.4 phenotype architecture.",
  "",
  "For each analysis level, a full study-drug by event-key grid was constructed. The observed cell `a` represented the number of report-drug-event records for a given study drug and event.",
  "",
  "The drug denominator was `n_reports_drug_any`. If an exact and valid matrix-level denominator was unavailable, `n_reports_drug_any` was reconstructed from `04o_raw_core_checkpoint_v1.rds` as the number of unique report identifiers per `drug_key`; in this run the checkpoint report identifier column was detected from the available schema.",
  "",
  "The 2x2 table was defined as:",
  "",
  "- `a`: reports with the drug and event",
  "- `b`: reports with the drug and not the event",
  "- `c`: reports with the event and other study drugs",
  "- `d`: reports with neither the drug nor the event among other study drugs",
  "",
  "Reporting odds ratios (ROR), log2 ROR, 95% confidence intervals, PRR, Wald p-values, and Benjamini-Hochberg FDR were calculated within each analysis level. Haldane-Anscombe continuity correction was applied when any 2x2 cell was zero.",
  "",
  "Family-level analysis used `phenotype_family_signal_key`, not raw `phenotype_family`, to avoid known family-label collisions.",
  "",
  "Interpretation guardrail: These outputs represent FAERS-derived reporting-burden enrichment signals. They must not be described as incidence, prevalence, causal risk, or comparative clinical safety."
)

# -----------------------------
# 13. Write outputs
# -----------------------------

msg("Writing outputs...")

fwrite(pt_sig, file.path(DIR_SIGNAL, "06a_pt_disproportionality_v1.csv"), na = "")
fwrite(family_sig, file.path(DIR_SIGNAL, "06a_family_disproportionality_v1.csv"), na = "")
fwrite(organ_sig, file.path(DIR_SIGNAL, "06a_organ_disproportionality_v1.csv"), na = "")

saveRDS(pt_sig, file.path(DIR_SIGNAL, "06a_pt_disproportionality_v1.rds"))
saveRDS(family_sig, file.path(DIR_SIGNAL, "06a_family_disproportionality_v1.rds"))
saveRDS(organ_sig, file.path(DIR_SIGNAL, "06a_organ_disproportionality_v1.rds"))

fwrite(top_by_drug, file.path(DIR_SIGNAL, "06a_top_signals_by_drug_v1.csv"), na = "")
fwrite(top_by_target_class, file.path(DIR_SIGNAL, "06a_top_signals_by_target_class_v1.csv"), na = "")

fwrite(params, file.path(DIR_TABLES, "tableS6_signal_mining_parameter_summary_v1.csv"), na = "")
fwrite(column_map, file.path(DIR_QC, "06a_signal_mining_column_map_v1.csv"), na = "")
writeLines(methods_note, file.path(DIR_DOCS, "methods_signal_mining_06a_v1.md"))

event_totals_diag <- rbindlist(
  list(
    pt_sig[
      ,
      .(
        n_drugs_tested = as.integer(uniqueN(drug_key)),
        total_event_reports_all_drugs = as.numeric(first(total_event_reports_all_drugs)),
        n_drugs_with_event_positive = as.integer(first(n_drugs_with_event_positive))
      ),
      by = .(analysis_level, event_key, event_label, event_organ_system, event_phenotype_family)
    ],
    family_sig[
      ,
      .(
        n_drugs_tested = as.integer(uniqueN(drug_key)),
        total_event_reports_all_drugs = as.numeric(first(total_event_reports_all_drugs)),
        n_drugs_with_event_positive = as.integer(first(n_drugs_with_event_positive))
      ),
      by = .(analysis_level, event_key, event_label, event_organ_system, event_phenotype_family)
    ],
    organ_sig[
      ,
      .(
        n_drugs_tested = as.integer(uniqueN(drug_key)),
        total_event_reports_all_drugs = as.numeric(first(total_event_reports_all_drugs)),
        n_drugs_with_event_positive = as.integer(first(n_drugs_with_event_positive))
      ),
      by = .(analysis_level, event_key, event_label, event_organ_system, event_phenotype_family)
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(event_totals_diag, file.path(DIR_QC, "06a_event_totals_diagnostic_v1.csv"), na = "")

denom_summary <- drug_master[
  ,
  .(
    n_drugs = as.integer(.N),
    total_report_drug_denominator = as.numeric(sum(n_reports_drug_any, na.rm = TRUE)),
    min_drug_denominator = as.numeric(min(n_reports_drug_any, na.rm = TRUE)),
    median_drug_denominator = as.numeric(stats::median(n_reports_drug_any, na.rm = TRUE)),
    max_drug_denominator = as.numeric(max(n_reports_drug_any, na.rm = TRUE)),
    denominator_source = as.character(first_nonempty(denominator_source))
  ),
  by = .(target_class, target_class_display)
][order(target_class)]

fwrite(denom_summary, file.path(DIR_QC, "06a_denominator_summary_by_target_class_v1.csv"), na = "")

summary_table <- data.table(
  analysis_level = c("pt", "family", "organ"),
  input_positive_rows = as.integer(c(nrow(pt_raw), nrow(family_raw), nrow(organ_raw))),
  output_test_rows = as.integer(c(nrow(pt_sig), nrow(family_sig), nrow(organ_sig))),
  unique_events = as.integer(c(uniqueN(pt_sig$event_key), uniqueN(family_sig$event_key), uniqueN(organ_sig$event_key))),
  unique_drugs = as.integer(c(uniqueN(pt_sig$drug_key), uniqueN(family_sig$drug_key), uniqueN(organ_sig$drug_key))),
  high_confidence_signals = as.integer(c(
    pt_sig[signal_high_confidence == TRUE, .N],
    family_sig[signal_high_confidence == TRUE, .N],
    organ_sig[signal_high_confidence == TRUE, .N]
  )),
  supported_signals = as.integer(c(
    pt_sig[signal_supported == TRUE, .N],
    family_sig[signal_supported == TRUE, .N],
    organ_sig[signal_supported == TRUE, .N]
  )),
  continuity_corrected_rows = as.integer(c(
    pt_sig[continuity_correction_applied == TRUE, .N],
    family_sig[continuity_correction_applied == TRUE, .N],
    organ_sig[continuity_correction_applied == TRUE, .N]
  ))
)

fwrite(summary_table, file.path(DIR_QC, "06a_signal_mining_console_summary_v1.csv"), na = "")

# -----------------------------
# 14. Final fatal gate
# -----------------------------

fatal_qc <- qc_log[status == "FAIL" & severity == "FATAL"]

if (nrow(fatal_qc) > 0L) {
  fwrite(qc_log, file.path(DIR_QC, "06a_signal_mining_qc_v1.csv"), na = "")
  msg("06a QC FAILED. Fatal checks:")
  print(fatal_qc)
  fatal("06a failed fatal QC. Review results/qc/06a_signal_mining_qc_v1.csv")
}

add_qc(
  "06a_gate",
  "PASS",
  "fatal failures: 0",
  "fatal failures: 0",
  "FATAL",
  "06a signal mining completed and passed fatal QC."
)

fwrite(qc_log, file.path(DIR_QC, "06a_signal_mining_qc_v1.csv"), na = "")

# -----------------------------
# 15. Console summary
# -----------------------------

msg("Done. 06a gate passed.")
msg("Console summary:")
print(summary_table)

msg("Main outputs:")
msg("  %s", file.path(DIR_SIGNAL, "06a_pt_disproportionality_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06a_family_disproportionality_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06a_organ_disproportionality_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06a_top_signals_by_drug_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06a_top_signals_by_target_class_v1.csv"))
msg("  %s", file.path(DIR_QC, "06a_signal_mining_qc_v1.csv"))
msg("  %s", file.path(DIR_QC, "06a_drug_denominator_master_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS6_signal_mining_parameter_summary_v1.csv"))

msg("Interpretation guardrail: reporting enrichment only; not incidence, risk, prevalence, causality, or comparative clinical safety.")