# ============================================================
# 06b_target_class_signal_enrichment_summary_v1.R
# Project: Anticancer Drug Toxicity Prediction
# Version: 06b-v1.0
#
# Purpose:
#   Build target-class-level signal enrichment summaries from 06a outputs.
#
# Inputs:
#   - 06a_pt_disproportionality_v1.csv
#   - 06a_family_disproportionality_v1.csv
#   - 06a_organ_disproportionality_v1.csv
#   - 06a_drug_denominator_master_v1.csv
#   - 06a_signal_mining_qc_v1.csv
#   - 06a_review_gate_log_v1.csv
#
# Output logic:
#   - Re-aggregate drug-level signal mining results into target-class x event tables.
#   - Compute class-level 2x2 disproportionality versus all other target classes.
#   - Prioritize multi-drug class signatures.
#   - Treat organ-level results as toxicity-burden axes, not specific mechanistic claims.
#   - Keep PT-level results as detail/supplementary candidates.
#
# Scientific guardrail:
#   This script does NOT produce incidence, clinical risk, causality, or comparative safety.
#   It produces FAERS-derived class-level reporting enrichment signatures.
# ============================================================

options(stringsAsFactors = FALSE)
options(scipen = 999)

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required before running 06b.", call. = FALSE)
  }
  library(data.table)
})

# -----------------------------
# 0. Configuration
# -----------------------------

SCRIPT_ID <- "06b-v1.0"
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

FDR_ALPHA <- 0.05
CLASS_ROR_LCL_THRESHOLD <- 1

MIN_CLASS_A_EXPLORATORY <- 10
MIN_CLASS_A_HIGH_CONFIDENCE <- 20

MIN_MULTI_DRUG_HIGH_CONFIDENCE <- 2
DOMINANCE_SHARE_FLAG <- 0.80
PT_STRICT_DOMINANCE_SHARE <- 0.75

EXPECTED_ANALYSIS_LEVELS <- c("pt", "family", "organ")

# -----------------------------
# 1. Utility functions
# -----------------------------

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

to_bool <- function(x) {
  if (is.logical(x)) return(x)
  y <- toupper(trimws(as.character(x)))
  y %in% c("TRUE", "T", "1", "YES", "Y")
}

first_nonempty <- function(x) {
  y <- clean_chr(x)
  y <- y[!is.na(y) & nzchar(y)]
  if (length(y) == 0L) return(NA_character_)
  y[1L]
}

write_diag <- function(dt, file_name) {
  out <- file.path(DIR_QC, file_name)
  fwrite(dt, out, na = "")
  out
}

safe_read <- function(fp, required = TRUE) {
  if (!file.exists(fp)) {
    if (required) fatal("Missing required file: %s", fp)
    return(NULL)
  }
  fread(fp, showProgress = FALSE)
}

safe_log2_pos <- function(x) {
  y <- suppressWarnings(log2(x))
  y[!is.finite(y)] <- NA_real_
  y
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
    "06a_pt_signal",
    "06a_family_signal",
    "06a_organ_signal",
    "06a_drug_denominator_master",
    "06a_signal_qc",
    "06a_review_gate",
    "06a_review_level_summary",
    "06a_parameter_summary"
  ),
  file_path = c(
    file.path(DIR_SIGNAL, "06a_pt_disproportionality_v1.csv"),
    file.path(DIR_SIGNAL, "06a_family_disproportionality_v1.csv"),
    file.path(DIR_SIGNAL, "06a_organ_disproportionality_v1.csv"),
    file.path(DIR_QC, "06a_drug_denominator_master_v1.csv"),
    file.path(DIR_QC, "06a_signal_mining_qc_v1.csv"),
    file.path(DIR_QC, "06a_review_gate_log_v1.csv"),
    file.path(DIR_QC, "06a_review_signal_sanity_by_level_v1.csv"),
    file.path(DIR_TABLES, "tableS6_signal_mining_parameter_summary_v1.csv")
  )
)

files[, exists := file.exists(file_path)]
fwrite(files, file.path(DIR_QC, "06b_input_file_manifest_v1.csv"), na = "")

missing_files <- files[exists == FALSE]
if (nrow(missing_files) > 0L) {
  add_qc(
    "required_06a_outputs_exist",
    "FAIL",
    paste(missing_files$file_role, collapse = "; "),
    "all required 06a outputs present",
    "FATAL",
    "06b cannot run until 06a outputs and review files exist."
  )
  fwrite(qc_log, file.path(DIR_QC, "06b_target_class_enrichment_qc_v1.csv"), na = "")
  fatal("Missing required 06a output files. See results/qc/06b_input_file_manifest_v1.csv")
}

add_qc(
  "required_06a_outputs_exist",
  "PASS",
  nrow(files),
  nrow(files),
  "FATAL",
  "All required 06a outputs and review files found."
)

# -----------------------------
# 3. Load inputs
# -----------------------------

msg("Loading 06a outputs...")

pt_sig <- safe_read(file.path(DIR_SIGNAL, "06a_pt_disproportionality_v1.csv"))
family_sig <- safe_read(file.path(DIR_SIGNAL, "06a_family_disproportionality_v1.csv"))
organ_sig <- safe_read(file.path(DIR_SIGNAL, "06a_organ_disproportionality_v1.csv"))

drug_master <- safe_read(file.path(DIR_QC, "06a_drug_denominator_master_v1.csv"))
qc_06a <- safe_read(file.path(DIR_QC, "06a_signal_mining_qc_v1.csv"))
review_06a <- safe_read(file.path(DIR_QC, "06a_review_gate_log_v1.csv"))
review_level <- safe_read(file.path(DIR_QC, "06a_review_signal_sanity_by_level_v1.csv"))
params_06a <- safe_read(file.path(DIR_TABLES, "tableS6_signal_mining_parameter_summary_v1.csv"))

msg("Loaded PT rows: %s", format(nrow(pt_sig), big.mark = ","))
msg("Loaded family rows: %s", format(nrow(family_sig), big.mark = ","))
msg("Loaded organ rows: %s", format(nrow(organ_sig), big.mark = ","))

# -----------------------------
# 4. Validate 06a gates
# -----------------------------

if (!all(c("status", "severity") %in% names(qc_06a))) {
  fatal("06a_signal_mining_qc_v1.csv lacks expected columns: status, severity")
}

if (!all(c("status", "severity") %in% names(review_06a))) {
  fatal("06a_review_gate_log_v1.csv lacks expected columns: status, severity")
}

fatal_06a <- qc_06a[toupper(status) == "FAIL" & toupper(severity) == "FATAL"]
fatal_review <- review_06a[toupper(status) == "FAIL" & toupper(severity) == "FATAL"]

add_qc(
  "06a_fatal_qc_failures",
  ifelse(nrow(fatal_06a) == 0L, "PASS", "FAIL"),
  nrow(fatal_06a),
  0,
  "FATAL",
  "06a original fatal QC must be clean."
)

add_qc(
  "06a_review_fatal_failures",
  ifelse(nrow(fatal_review) == 0L, "PASS", "FAIL"),
  nrow(fatal_review),
  0,
  "FATAL",
  "06a review fatal QC must be clean."
)

warning_review <- review_06a[toupper(status) == "WARN" | toupper(severity) == "WARNING"]
add_qc(
  "06a_review_warnings_present",
  "PASS",
  nrow(warning_review),
  "documented",
  "WARNING",
  "Warnings are allowed but must inform 06b prioritization guardrails."
)

# -----------------------------
# 5. Standardize 06a signal tables
# -----------------------------

required_signal_cols <- c(
  "analysis_level",
  "drug_key",
  "drug_label",
  "target_class",
  "target_class_display",
  "event_key",
  "event_label",
  "a",
  "b",
  "c",
  "d",
  "n_reports_drug_any",
  "total_event_reports_all_drugs",
  "total_reports_all_drugs",
  "ror",
  "log2_ror",
  "ror025",
  "ror975",
  "p_value",
  "fdr_bh",
  "continuity_correction_applied",
  "signal_supported",
  "signal_high_confidence"
)

standardize_signal <- function(dt, expected_level) {
  missing_cols <- setdiff(required_signal_cols, names(dt))
  if (length(missing_cols) > 0L) {
    fatal(
      "%s signal table is missing required columns: %s",
      expected_level,
      paste(missing_cols, collapse = ", ")
    )
  }
  
  out <- copy(dt)
  
  out[, analysis_level := clean_chr(analysis_level)]
  out[, drug_key := clean_chr(drug_key)]
  out[, drug_label := clean_chr(drug_label)]
  out[, target_class := clean_chr(target_class)]
  out[, target_class_display := clean_chr(target_class_display)]
  out[, event_key := clean_chr(event_key)]
  out[, event_label := clean_chr(event_label)]
  
  if ("event_organ_system" %in% names(out)) {
    out[, event_organ_system := clean_chr(event_organ_system)]
  } else {
    out[, event_organ_system := NA_character_]
  }
  
  if ("event_phenotype_family" %in% names(out)) {
    out[, event_phenotype_family := clean_chr(event_phenotype_family)]
  } else {
    out[, event_phenotype_family := NA_character_]
  }
  
  out[is.na(target_class) | target_class == "", target_class := "UNCLASSIFIED_OR_MISSING"]
  out[is.na(target_class_display) | target_class_display == "", target_class_display := target_class]
  out[is.na(drug_label) | drug_label == "", drug_label := drug_key]
  out[is.na(event_label) | event_label == "", event_label := event_key]
  
  numeric_cols <- c(
    "a", "b", "c", "d",
    "n_reports_drug_any",
    "total_event_reports_all_drugs",
    "total_reports_all_drugs",
    "ror",
    "log2_ror",
    "ror025",
    "ror975",
    "p_value",
    "fdr_bh"
  )
  
  for (cc in numeric_cols) {
    out[, (cc) := as_num(get(cc))]
  }
  
  out[, continuity_correction_applied := to_bool(continuity_correction_applied)]
  out[, signal_supported := to_bool(signal_supported)]
  out[, signal_high_confidence := to_bool(signal_high_confidence)]
  
  if (out[analysis_level != expected_level, .N] > 0L) {
    diag_file <- write_diag(out[analysis_level != expected_level], paste0("06b_", expected_level, "_wrong_analysis_level_rows_v1.csv"))
    fatal("%s table contains rows with unexpected analysis_level. Diagnostic: %s", expected_level, diag_file)
  }
  
  dup_n <- out[, .N, by = .(drug_key, event_key)][N > 1L, .N]
  if (dup_n > 0L) {
    diag_file <- write_diag(out[, .N, by = .(drug_key, event_key)][N > 1L], paste0("06b_", expected_level, "_duplicate_drug_event_rows_v1.csv"))
    fatal("%s table has duplicate drug-event rows. Diagnostic: %s", expected_level, diag_file)
  }
  
  bad_n <- out[
    is.na(drug_key) |
      is.na(event_key) |
      is.na(target_class) |
      is.na(a) |
      is.na(n_reports_drug_any) |
      n_reports_drug_any <= 0 |
      a < 0 |
      a > n_reports_drug_any,
    .N
  ]
  
  if (bad_n > 0L) {
    diag_file <- write_diag(
      out[
        is.na(drug_key) |
          is.na(event_key) |
          is.na(target_class) |
          is.na(a) |
          is.na(n_reports_drug_any) |
          n_reports_drug_any <= 0 |
          a < 0 |
          a > n_reports_drug_any
      ],
      paste0("06b_", expected_level, "_invalid_standardized_rows_v1.csv")
    )
    fatal("%s table has invalid standardized rows. Diagnostic: %s", expected_level, diag_file)
  }
  
  out[]
}

pt_sig <- standardize_signal(pt_sig, "pt")
family_sig <- standardize_signal(family_sig, "family")
organ_sig <- standardize_signal(organ_sig, "organ")

combined_sig <- rbindlist(
  list(pt_sig, family_sig, organ_sig),
  use.names = TRUE,
  fill = TRUE
)

add_qc(
  "combined_signal_levels",
  ifelse(setequal(sort(unique(combined_sig$analysis_level)), EXPECTED_ANALYSIS_LEVELS), "PASS", "FAIL"),
  paste(sort(unique(combined_sig$analysis_level)), collapse = "; "),
  paste(EXPECTED_ANALYSIS_LEVELS, collapse = "; "),
  "FATAL",
  "06b should use PT, family, and organ 06a outputs."
)

# -----------------------------
# 6. Drug and class metadata validation
# -----------------------------

if (!all(c("drug_key", "target_class", "target_class_display", "n_reports_drug_any") %in% names(drug_master))) {
  fatal("06a_drug_denominator_master_v1.csv lacks required columns.")
}

drug_master[, drug_key := clean_chr(drug_key)]
drug_master[, target_class := clean_chr(target_class)]
drug_master[, target_class_display := clean_chr(target_class_display)]
drug_master[, n_reports_drug_any := as_num(n_reports_drug_any)]

drug_master[is.na(target_class) | target_class == "", target_class := "UNCLASSIFIED_OR_MISSING"]
drug_master[is.na(target_class_display) | target_class_display == "", target_class_display := target_class]

drug_conflicts <- unique(drug_master[, .(drug_key, target_class, target_class_display, n_reports_drug_any)])[
  ,
  .(
    n_target_classes = uniqueN(target_class),
    n_denominators = uniqueN(n_reports_drug_any)
  ),
  by = drug_key
][n_target_classes > 1L | n_denominators > 1L]

if (nrow(drug_conflicts) > 0L) {
  diag_file <- write_diag(drug_conflicts, "06b_drug_metadata_conflicts_v1.csv")
  fatal("Drug metadata conflicts detected. Diagnostic: %s", diag_file)
}

drug_meta <- unique(drug_master[, .(drug_key, target_class, target_class_display, n_reports_drug_any)])

class_sizes <- drug_meta[
  ,
  .(
    n_drugs_in_target_class = as.integer(uniqueN(drug_key)),
    class_report_drug_denominator = as.numeric(sum(n_reports_drug_any, na.rm = TRUE)),
    min_drug_denominator_in_class = as.numeric(min(n_reports_drug_any, na.rm = TRUE)),
    median_drug_denominator_in_class = as.numeric(stats::median(n_reports_drug_any, na.rm = TRUE)),
    max_drug_denominator_in_class = as.numeric(max(n_reports_drug_any, na.rm = TRUE))
  ),
  by = .(target_class, target_class_display)
][order(target_class)]

fwrite(class_sizes, file.path(DIR_QC, "06b_target_class_size_denominator_summary_v1.csv"), na = "")

add_qc(
  "drug_count_in_denominator_master",
  ifelse(uniqueN(drug_meta$drug_key) == 110L, "PASS", "FAIL"),
  uniqueN(drug_meta$drug_key),
  110,
  "FATAL",
  "06b expects the locked 110-drug universe."
)

add_qc(
  "target_class_count_detected",
  "PASS",
  uniqueN(drug_meta$target_class),
  "documented",
  "INFO",
  "Target classes are detected from 06a drug denominator master, not guessed."
)

unclassified_n <- drug_meta[target_class == "UNCLASSIFIED_OR_MISSING", uniqueN(drug_key)]

add_qc(
  "unclassified_or_missing_target_class_drugs",
  "PASS",
  unclassified_n,
  "documented",
  "WARNING",
  "UNCLASSIFIED_OR_MISSING is retained but must be interpreted cautiously."
)

# -----------------------------
# 7. Class-level enrichment computation
# -----------------------------

compute_class_enrichment <- function(dt, level_name) {
  msg("Computing target-class enrichment for %s level...", level_name)
  
  dt_level <- copy(dt[analysis_level == level_name])
  
  if (nrow(dt_level) == 0L) {
    fatal("No rows for analysis level: %s", level_name)
  }
  
  # Event metadata and totals must be unique per event.
  event_meta <- dt_level[
    ,
    .(
      event_label = first_nonempty(event_label),
      event_organ_system = first_nonempty(event_organ_system),
      event_phenotype_family = first_nonempty(event_phenotype_family),
      total_event_reports_all_drugs = as.numeric(unique(total_event_reports_all_drugs)[1L]),
      total_reports_all_drugs = as.numeric(unique(total_reports_all_drugs)[1L])
    ),
    by = event_key
  ]
  
  event_total_conflicts <- dt_level[
    ,
    .(
      n_total_event_values = uniqueN(total_event_reports_all_drugs),
      n_total_report_values = uniqueN(total_reports_all_drugs)
    ),
    by = event_key
  ][n_total_event_values > 1L | n_total_report_values > 1L]
  
  if (nrow(event_total_conflicts) > 0L) {
    diag_file <- write_diag(event_total_conflicts, paste0("06b_", level_name, "_event_total_conflicts_v1.csv"))
    fatal("%s event totals are not unique by event_key. Diagnostic: %s", level_name, diag_file)
  }
  
  class_event <- dt_level[
    ,
    {
      idx_top <- which.max(a)
      if (length(idx_top) == 0L || is.na(idx_top)) idx_top <- 1L
      
      .(
        class_event_reports = as.numeric(sum(a, na.rm = TRUE)),
        n_drugs_in_class_observed = as.integer(uniqueN(drug_key)),
        n_drugs_with_positive_event = as.integer(uniqueN(drug_key[a > 0])),
        n_drugs_supported = as.integer(uniqueN(drug_key[signal_supported == TRUE])),
        n_drugs_high_confidence = as.integer(uniqueN(drug_key[signal_high_confidence == TRUE])),
        n_drugs_exploratory_positive_ror = as.integer(uniqueN(drug_key[a > 0 & ror025 > 1])),
        top_drug_event_reports = as.numeric(max(a, na.rm = TRUE)),
        top_drug_key = as.character(drug_key[idx_top][1L]),
        top_drug_label = as.character(drug_label[idx_top][1L]),
        top_drug_log2_ror = as.numeric(log2_ror[idx_top][1L]),
        top_drug_ror025 = as.numeric(ror025[idx_top][1L]),
        median_drug_a_positive = as.numeric(stats::median(a[a > 0], na.rm = TRUE)),
        median_drug_log2_ror_high_confidence = as.numeric(stats::median(log2_ror[signal_high_confidence == TRUE], na.rm = TRUE)),
        median_drug_ror025_high_confidence = as.numeric(stats::median(ror025[signal_high_confidence == TRUE], na.rm = TRUE)),
        max_drug_log2_ror = as.numeric(max(log2_ror, na.rm = TRUE)),
        max_drug_ror025 = as.numeric(max(ror025, na.rm = TRUE)),
        min_drug_fdr_high_confidence = as.numeric(min(fdr_bh[signal_high_confidence == TRUE], na.rm = TRUE))
      )
    },
    by = .(analysis_level, target_class, target_class_display, event_key)
  ]
  
  for (cc in c(
    "median_drug_a_positive",
    "median_drug_log2_ror_high_confidence",
    "median_drug_ror025_high_confidence",
    "max_drug_log2_ror",
    "max_drug_ror025",
    "min_drug_fdr_high_confidence"
  )) {
    class_event[is.infinite(get(cc)), (cc) := NA_real_]
  }
  
  class_event <- merge(
    class_event,
    class_sizes,
    by = c("target_class", "target_class_display"),
    all.x = TRUE,
    sort = FALSE
  )
  
  class_event <- merge(
    class_event,
    event_meta,
    by = "event_key",
    all.x = TRUE,
    sort = FALSE
  )
  
  # Class-level 2x2:
  # A = target class + event
  # B = target class + not event
  # C = all other classes + event
  # D = all other classes + not event
  class_event[, A := as.numeric(class_event_reports)]
  class_event[, B := as.numeric(class_report_drug_denominator - A)]
  class_event[, C := as.numeric(total_event_reports_all_drugs - A)]
  class_event[, other_class_report_drug_denominator := as.numeric(total_reports_all_drugs - class_report_drug_denominator)]
  class_event[, D := as.numeric(other_class_report_drug_denominator - C)]
  
  negative_cells <- class_event[A < -1e-9 | B < -1e-9 | C < -1e-9 | D < -1e-9]
  
  if (nrow(negative_cells) > 0L) {
    diag_file <- write_diag(negative_cells, paste0("06b_", level_name, "_negative_class_2x2_cells_v1.csv"))
    fatal("%s class-level 2x2 has negative cells. Diagnostic: %s", level_name, diag_file)
  }
  
  for (cell in c("A", "B", "C", "D")) {
    class_event[get(cell) < 0 & get(cell) > -1e-9, (cell) := 0]
  }
  
  class_event[, class_continuity_correction_applied := (A == 0 | B == 0 | C == 0 | D == 0)]
  
  class_event[, A_cc := fifelse(class_continuity_correction_applied, A + 0.5, A)]
  class_event[, B_cc := fifelse(class_continuity_correction_applied, B + 0.5, B)]
  class_event[, C_cc := fifelse(class_continuity_correction_applied, C + 0.5, C)]
  class_event[, D_cc := fifelse(class_continuity_correction_applied, D + 0.5, D)]
  
  class_event[, class_log_ror_natural := log((A_cc * D_cc) / (B_cc * C_cc))]
  class_event[, class_se_log_ror := sqrt((1 / A_cc) + (1 / B_cc) + (1 / C_cc) + (1 / D_cc))]
  
  class_event[, class_ror := exp(class_log_ror_natural)]
  class_event[, class_log2_ror := class_log_ror_natural / log(2)]
  class_event[, class_ror025 := exp(class_log_ror_natural - 1.96 * class_se_log_ror)]
  class_event[, class_ror975 := exp(class_log_ror_natural + 1.96 * class_se_log_ror)]
  
  class_event[, class_prr := (A_cc / (A_cc + B_cc)) / (C_cc / (C_cc + D_cc))]
  class_event[, class_log2_prr := log(class_prr) / log(2)]
  
  class_event[, class_p_value := 2 * stats::pnorm(-abs(class_log_ror_natural / class_se_log_ror))]
  class_event[, class_fdr_bh := stats::p.adjust(class_p_value, method = "BH"), by = analysis_level]
  
  class_event[, class_event_rate_per_1000_reports := 1000 * A / class_report_drug_denominator]
  class_event[, comparator_event_rate_per_1000_reports := fifelse(
    other_class_report_drug_denominator > 0,
    1000 * C / other_class_report_drug_denominator,
    NA_real_
  )]
  
  class_event[, positive_drug_fraction := n_drugs_with_positive_event / n_drugs_in_target_class]
  class_event[, supported_drug_fraction := n_drugs_supported / n_drugs_in_target_class]
  class_event[, high_confidence_drug_fraction := n_drugs_high_confidence / n_drugs_in_target_class]
  class_event[, top_drug_event_share := fifelse(A > 0, top_drug_event_reports / A, NA_real_)]
  
  class_event[, top_drug_dominance_flag := !is.na(top_drug_event_share) & top_drug_event_share >= DOMINANCE_SHARE_FLAG]
  
  class_event[, class_enrichment_exploratory := (
    A >= MIN_CLASS_A_EXPLORATORY &
      class_ror025 > CLASS_ROR_LCL_THRESHOLD
  )]
  
  class_event[, class_enrichment_supported := (
    A >= MIN_CLASS_A_EXPLORATORY &
      class_ror025 > CLASS_ROR_LCL_THRESHOLD &
      class_fdr_bh < FDR_ALPHA
  )]
  
  class_event[, class_enrichment_high_confidence := (
    A >= MIN_CLASS_A_HIGH_CONFIDENCE &
      class_ror025 > CLASS_ROR_LCL_THRESHOLD &
      class_fdr_bh < FDR_ALPHA
  )]
  
  class_event[, multi_drug_high_confidence_support := n_drugs_high_confidence >= MIN_MULTI_DRUG_HIGH_CONFIDENCE]
  class_event[, multi_drug_supported_support := n_drugs_supported >= MIN_MULTI_DRUG_HIGH_CONFIDENCE]
  
  class_event[, class_size_tier := fcase(
    n_drugs_in_target_class >= 8L, "large_class_8plus_drugs",
    n_drugs_in_target_class >= 4L, "medium_class_4to7_drugs",
    n_drugs_in_target_class >= 2L, "small_class_2to3_drugs",
    n_drugs_in_target_class == 1L, "single_drug_class",
    default = "unknown_class_size"
  )]
  
  # Score:
  # - class_ror025 anchors conservative effect.
  # - event reports anchor stability.
  # - number of high-confidence drugs anchors within-class breadth.
  # - dominance penalty downweights single-drug dominated signatures.
  class_event[, base_signature_score := pmax(0, safe_log2_pos(class_ror025)) *
                log10(A + 1) *
                log2(n_drugs_high_confidence + 1)]
  
  class_event[, dominance_penalty := fifelse(
    is.na(top_drug_event_share),
    1,
    pmax(0.05, 1 - top_drug_event_share)
  )]
  
  class_event[, dominance_penalized_signature_score := base_signature_score * dominance_penalty]
  
  class_event[, class_signal_tier := fcase(
    analysis_level == "family" &
      class_enrichment_high_confidence == TRUE &
      multi_drug_high_confidence_support == TRUE &
      top_drug_dominance_flag == FALSE,
    "Tier1_multi_drug_family_signature",
    
    analysis_level == "family" &
      class_enrichment_high_confidence == TRUE &
      multi_drug_high_confidence_support == TRUE &
      top_drug_dominance_flag == TRUE,
    "Tier2_dominance_flagged_family_signature",
    
    analysis_level == "family" &
      class_enrichment_supported == TRUE &
      multi_drug_supported_support == TRUE,
    "Tier3_supported_family_enrichment",
    
    analysis_level == "organ" &
      class_enrichment_high_confidence == TRUE &
      n_drugs_high_confidence >= pmax(2L, ceiling(0.30 * n_drugs_in_target_class)) &
      positive_drug_fraction >= 0.50 &
      top_drug_dominance_flag == FALSE,
    "Tier1_organ_burden_axis",
    
    analysis_level == "organ" &
      class_enrichment_high_confidence == TRUE &
      n_drugs_high_confidence >= 2L,
    "Tier2_organ_burden_axis",
    
    analysis_level == "pt" &
      class_enrichment_high_confidence == TRUE &
      multi_drug_high_confidence_support == TRUE &
      !is.na(top_drug_event_share) &
      top_drug_event_share < PT_STRICT_DOMINANCE_SHARE,
    "Tier1_multi_drug_pt_detail",
    
    analysis_level == "pt" &
      class_enrichment_high_confidence == TRUE &
      multi_drug_high_confidence_support == TRUE,
    "Tier2_dominance_flagged_pt_detail",
    
    class_enrichment_supported == TRUE &
      n_drugs_supported >= 1L,
    "Exploratory_class_enrichment",
    
    default = "No_prioritized_signal"
  )]
  
  class_event[, interpretation_layer := fcase(
    analysis_level == "family", "primary_target_class_signature_layer",
    analysis_level == "organ", "toxicity_burden_axis_layer_not_specific_claim",
    analysis_level == "pt", "supplementary_detail_layer",
    default = "unknown_layer"
  )]
  
  class_event[, unclassified_target_class_flag := target_class == "UNCLASSIFIED_OR_MISSING"]
  
  preferred_order <- c(
    "analysis_level",
    "interpretation_layer",
    "target_class",
    "target_class_display",
    "unclassified_target_class_flag",
    "class_size_tier",
    "n_drugs_in_target_class",
    "event_key",
    "event_label",
    "event_organ_system",
    "event_phenotype_family",
    "class_signal_tier",
    "class_enrichment_exploratory",
    "class_enrichment_supported",
    "class_enrichment_high_confidence",
    "multi_drug_high_confidence_support",
    "multi_drug_supported_support",
    "A",
    "B",
    "C",
    "D",
    "class_report_drug_denominator",
    "other_class_report_drug_denominator",
    "total_event_reports_all_drugs",
    "total_reports_all_drugs",
    "class_event_rate_per_1000_reports",
    "comparator_event_rate_per_1000_reports",
    "class_ror",
    "class_log2_ror",
    "class_ror025",
    "class_ror975",
    "class_prr",
    "class_log2_prr",
    "class_p_value",
    "class_fdr_bh",
    "class_se_log_ror",
    "class_continuity_correction_applied",
    "n_drugs_with_positive_event",
    "n_drugs_supported",
    "n_drugs_high_confidence",
    "n_drugs_exploratory_positive_ror",
    "positive_drug_fraction",
    "supported_drug_fraction",
    "high_confidence_drug_fraction",
    "top_drug_key",
    "top_drug_label",
    "top_drug_event_reports",
    "top_drug_event_share",
    "top_drug_dominance_flag",
    "top_drug_log2_ror",
    "top_drug_ror025",
    "median_drug_a_positive",
    "median_drug_log2_ror_high_confidence",
    "median_drug_ror025_high_confidence",
    "max_drug_log2_ror",
    "max_drug_ror025",
    "min_drug_fdr_high_confidence",
    "base_signature_score",
    "dominance_penalty",
    "dominance_penalized_signature_score"
  )
  
  setcolorder(class_event, c(preferred_order, setdiff(names(class_event), preferred_order)))
  
  class_event[]
}

class_pt <- compute_class_enrichment(combined_sig, "pt")
class_family <- compute_class_enrichment(combined_sig, "family")
class_organ <- compute_class_enrichment(combined_sig, "organ")

class_all <- rbindlist(
  list(class_pt, class_family, class_organ),
  use.names = TRUE,
  fill = TRUE
)

# -----------------------------
# 8. QC for class-level outputs
# -----------------------------

qc_class_level <- function(dt, level_name) {
  x <- dt[analysis_level == level_name]
  
  n_classes <- uniqueN(x$target_class)
  n_events <- uniqueN(x$event_key)
  expected_rows <- n_classes * n_events
  observed_rows <- nrow(x)
  
  add_qc(
    paste0(level_name, "_class_event_grid_complete"),
    ifelse(observed_rows == expected_rows, "PASS", "FAIL"),
    observed_rows,
    expected_rows,
    "FATAL",
    "Target-class x event grid should be complete."
  )
  
  dup_n <- x[, .N, by = .(target_class, event_key)][N > 1L, .N]
  add_qc(
    paste0(level_name, "_duplicate_class_event_rows"),
    ifelse(dup_n == 0L, "PASS", "FAIL"),
    dup_n,
    0,
    "FATAL",
    "One row per target_class x event_key."
  )
  
  neg_n <- x[A < 0 | B < 0 | C < 0 | D < 0, .N]
  add_qc(
    paste0(level_name, "_negative_class_2x2_cells"),
    ifelse(neg_n == 0L, "PASS", "FAIL"),
    neg_n,
    0,
    "FATAL",
    "Class-level 2x2 cells must not be negative."
  )
  
  bad_fdr_n <- x[is.na(class_fdr_bh) | class_fdr_bh < 0 | class_fdr_bh > 1, .N]
  add_qc(
    paste0(level_name, "_class_fdr_range"),
    ifelse(bad_fdr_n == 0L, "PASS", "FAIL"),
    bad_fdr_n,
    0,
    "FATAL",
    "Class-level BH FDR must be within [0, 1]."
  )
  
  nonfinite_n <- x[
    !is.finite(class_ror) |
      !is.finite(class_log2_ror) |
      !is.finite(class_ror025) |
      !is.finite(class_ror975),
    .N
  ]
  
  add_qc(
    paste0(level_name, "_class_nonfinite_effect_metrics"),
    ifelse(nonfinite_n == 0L, "PASS", "FAIL"),
    nonfinite_n,
    0,
    "FATAL",
    "Class-level ROR metrics must be finite."
  )
  
  add_qc(
    paste0(level_name, "_tier1_count"),
    "PASS",
    x[grepl("^Tier1", class_signal_tier), .N],
    "documented",
    "INFO",
    "Tier1 candidate count."
  )
  
  add_qc(
    paste0(level_name, "_prioritized_count"),
    "PASS",
    x[class_signal_tier != "No_prioritized_signal", .N],
    "documented",
    "INFO",
    "All prioritized class-event candidate count."
  )
}

qc_class_level(class_all, "pt")
qc_class_level(class_all, "family")
qc_class_level(class_all, "organ")

organ_tier1_n <- class_all[analysis_level == "organ" & class_signal_tier == "Tier1_organ_burden_axis", .N]
add_qc(
  "organ_tier1_burden_axes_present",
  "PASS",
  organ_tier1_n,
  "documented",
  "WARNING",
  "Organ Tier1 rows are burden axes, not specific mechanistic claims."
)

unclassified_prioritized_n <- class_all[
  target_class == "UNCLASSIFIED_OR_MISSING" &
    class_signal_tier != "No_prioritized_signal",
  .N
]

add_qc(
  "unclassified_prioritized_rows",
  "PASS",
  unclassified_prioritized_n,
  "documented",
  "WARNING",
  "UNCLASSIFIED_OR_MISSING rows are retained but should not drive main biological claims."
)

# -----------------------------
# 9. Candidate tables
# -----------------------------

family_candidates <- class_all[
  analysis_level == "family" &
    class_signal_tier != "No_prioritized_signal"
][
  order(
    target_class,
    factor(
      class_signal_tier,
      levels = c(
        "Tier1_multi_drug_family_signature",
        "Tier2_dominance_flagged_family_signature",
        "Tier3_supported_family_enrichment",
        "Exploratory_class_enrichment"
      )
    ),
    -dominance_penalized_signature_score,
    -class_ror025,
    -A
  )
]

organ_candidates <- class_all[
  analysis_level == "organ" &
    class_signal_tier != "No_prioritized_signal"
][
  order(
    target_class,
    factor(
      class_signal_tier,
      levels = c(
        "Tier1_organ_burden_axis",
        "Tier2_organ_burden_axis",
        "Exploratory_class_enrichment"
      )
    ),
    -dominance_penalized_signature_score,
    -class_ror025,
    -A
  )
]

pt_candidates <- class_all[
  analysis_level == "pt" &
    class_signal_tier %in% c(
      "Tier1_multi_drug_pt_detail",
      "Tier2_dominance_flagged_pt_detail"
    )
][
  order(
    target_class,
    factor(
      class_signal_tier,
      levels = c(
        "Tier1_multi_drug_pt_detail",
        "Tier2_dominance_flagged_pt_detail"
      )
    ),
    -dominance_penalized_signature_score,
    -class_ror025,
    -A
  )
]

# Main-figure-limited versions.
family_heatmap_long <- family_candidates[
  class_signal_tier %in% c(
    "Tier1_multi_drug_family_signature",
    "Tier2_dominance_flagged_family_signature",
    "Tier3_supported_family_enrichment"
  )
][
  order(target_class, -dominance_penalized_signature_score)
][
  ,
  head(.SD, 25L),
  by = target_class
]

organ_burden_long <- organ_candidates[
  class_signal_tier %in% c(
    "Tier1_organ_burden_axis",
    "Tier2_organ_burden_axis"
  )
][
  order(target_class, -dominance_penalized_signature_score)
][
  ,
  head(.SD, 10L),
  by = target_class
]

pt_detail_top <- pt_candidates[
  order(target_class, -dominance_penalized_signature_score)
][
  ,
  head(.SD, 30L),
  by = target_class
]

# Wide family heatmap score matrix.
family_heatmap_score <- copy(family_heatmap_long)

family_heatmap_score[, heatmap_score := dominance_penalized_signature_score]
family_heatmap_score[, heatmap_score := round(heatmap_score, 4)]

family_heatmap_wide <- dcast(
  family_heatmap_score,
  event_key + event_label + event_organ_system ~ target_class,
  value.var = "heatmap_score",
  fun.aggregate = max,
  fill = NA_real_
)

# Wide family heatmap tier matrix.
family_heatmap_tier <- copy(family_heatmap_long)

family_heatmap_tier[, heatmap_tier := class_signal_tier]

family_heatmap_tier_wide <- dcast(
  family_heatmap_tier,
  event_key + event_label + event_organ_system ~ target_class,
  value.var = "heatmap_tier",
  fun.aggregate = function(x) {
    x <- unique(x[!is.na(x)])
    if (length(x) == 0L) return(NA_character_)
    paste(x, collapse = "; ")
  },
  fill = NA_character_
)

# -----------------------------
# 10. Target-class burden summaries
# -----------------------------

tier_summary <- class_all[
  ,
  .(
    n_class_event_tests = .N,
    n_exploratory_or_higher = sum(class_signal_tier != "No_prioritized_signal"),
    n_tier1 = sum(grepl("^Tier1", class_signal_tier)),
    n_tier2 = sum(grepl("^Tier2", class_signal_tier)),
    n_tier3 = sum(grepl("^Tier3", class_signal_tier)),
    n_exploratory = sum(class_signal_tier == "Exploratory_class_enrichment"),
    total_A_all_events = as.numeric(sum(A, na.rm = TRUE)),
    total_A_prioritized_events = as.numeric(sum(A[class_signal_tier != "No_prioritized_signal"], na.rm = TRUE)),
    median_class_log2_ror_prioritized = as.numeric(stats::median(class_log2_ror[class_signal_tier != "No_prioritized_signal"], na.rm = TRUE)),
    median_class_ror025_prioritized = as.numeric(stats::median(class_ror025[class_signal_tier != "No_prioritized_signal"], na.rm = TRUE)),
    median_high_confidence_drug_fraction_prioritized = as.numeric(stats::median(high_confidence_drug_fraction[class_signal_tier != "No_prioritized_signal"], na.rm = TRUE))
  ),
  by = .(
    analysis_level,
    interpretation_layer,
    target_class,
    target_class_display,
    n_drugs_in_target_class,
    class_size_tier,
    unclassified_target_class_flag
  )
][order(analysis_level, -n_tier1, -n_exploratory_or_higher)]

for (cc in c(
  "median_class_log2_ror_prioritized",
  "median_class_ror025_prioritized",
  "median_high_confidence_drug_fraction_prioritized"
)) {
  tier_summary[is.infinite(get(cc)), (cc) := NA_real_]
}

main_claim_readiness <- class_all[
  analysis_level == "family",
  .(
    tier1_family_signatures = sum(class_signal_tier == "Tier1_multi_drug_family_signature"),
    tier2_family_signatures = sum(class_signal_tier == "Tier2_dominance_flagged_family_signature"),
    tier3_family_signatures = sum(class_signal_tier == "Tier3_supported_family_enrichment"),
    exploratory_family_enrichments = sum(class_signal_tier == "Exploratory_class_enrichment"),
    n_unique_family_events_tier1 = uniqueN(event_key[class_signal_tier == "Tier1_multi_drug_family_signature"]),
    n_target_classes_with_tier1_family = uniqueN(target_class[class_signal_tier == "Tier1_multi_drug_family_signature"]),
    n_unclassified_tier1_family = sum(
      target_class == "UNCLASSIFIED_OR_MISSING" &
        class_signal_tier == "Tier1_multi_drug_family_signature"
    )
  )
]

claim_guardrails <- data.table(
  guardrail_id = c(
    "06b_G1",
    "06b_G2",
    "06b_G3",
    "06b_G4",
    "06b_G5",
    "06b_G6",
    "06b_G7"
  ),
  guardrail = c(
    "Use family-level Tier1 signatures as the primary target-class signal layer.",
    "Use organ-level Tier1/Tier2 rows only as toxicity-burden axes.",
    "Use PT-level Tier1/Tier2 rows as supplementary detail, not main mechanistic claims.",
    "Do not use UNCLASSIFIED_OR_MISSING as a main biological target-class claim.",
    "Flag dominance-driven signals where top_drug_event_share >= 0.80.",
    "Prioritize multi-drug support over single-drug extreme ROR.",
    "All claims must say reporting enrichment/signature, not incidence/risk/causality."
  ),
  rationale = c(
    "Family-level is the best compromise between specificity and stability.",
    "Organ-level high-confidence signal burden is broad and can inflate claims.",
    "PT-level signal lists are too granular and reporting-artifact-prone for main claims.",
    "The class is operationally retained but mechanistically heterogeneous.",
    "Single-drug dominance can reflect label/reporting artifacts.",
    "JTRM-grade translational signal requires class-level reproducibility.",
    "FAERS cannot estimate incidence or causal risk from spontaneous reports."
  )
)

# -----------------------------
# 11. Write outputs
# -----------------------------

msg("Writing 06b outputs...")

fwrite(class_all, file.path(DIR_SIGNAL, "06b_target_class_enrichment_all_levels_v1.csv"), na = "")
fwrite(family_candidates, file.path(DIR_SIGNAL, "06b_family_signature_candidates_v1.csv"), na = "")
fwrite(organ_candidates, file.path(DIR_SIGNAL, "06b_organ_burden_candidates_v1.csv"), na = "")
fwrite(pt_candidates, file.path(DIR_SIGNAL, "06b_pt_detail_candidates_v1.csv"), na = "")

fwrite(family_heatmap_long, file.path(DIR_SIGNAL, "06b_main_figure_family_heatmap_long_v1.csv"), na = "")
fwrite(family_heatmap_wide, file.path(DIR_SIGNAL, "06b_main_figure_family_heatmap_wide_score_v1.csv"), na = "")
fwrite(family_heatmap_tier_wide, file.path(DIR_SIGNAL, "06b_main_figure_family_heatmap_wide_tier_v1.csv"), na = "")
fwrite(organ_burden_long, file.path(DIR_SIGNAL, "06b_main_figure_organ_burden_long_v1.csv"), na = "")
fwrite(pt_detail_top, file.path(DIR_SIGNAL, "06b_top_pt_detail_by_target_class_v1.csv"), na = "")

fwrite(tier_summary, file.path(DIR_SIGNAL, "06b_target_class_tier_summary_v1.csv"), na = "")
fwrite(main_claim_readiness, file.path(DIR_QC, "06b_main_claim_readiness_summary_v1.csv"), na = "")
fwrite(claim_guardrails, file.path(DIR_QC, "06b_claim_guardrails_v1.csv"), na = "")

parameter_summary <- data.table(
  parameter = c(
    "class_level_comparator",
    "class_level_primary_effect",
    "class_level_secondary_effect",
    "class_level_fdr_scope",
    "min_class_A_exploratory",
    "min_class_A_high_confidence",
    "class_ror025_threshold",
    "class_fdr_alpha",
    "min_multi_drug_high_confidence_support",
    "dominance_share_flag",
    "pt_strict_dominance_share",
    "primary_signature_layer",
    "organ_layer_interpretation",
    "pt_layer_interpretation",
    "unclassified_class_handling",
    "claim_guardrail"
  ),
  value = c(
    "Target class versus all other target classes within the 110-drug study universe",
    "Class-level reporting odds ratio (class ROR)",
    "Class-level PRR",
    "Benjamini-Hochberg FDR within each analysis level",
    as.character(MIN_CLASS_A_EXPLORATORY),
    as.character(MIN_CLASS_A_HIGH_CONFIDENCE),
    as.character(CLASS_ROR_LCL_THRESHOLD),
    as.character(FDR_ALPHA),
    as.character(MIN_MULTI_DRUG_HIGH_CONFIDENCE),
    as.character(DOMINANCE_SHARE_FLAG),
    as.character(PT_STRICT_DOMINANCE_SHARE),
    "family",
    "toxicity burden axis only, not specific mechanistic claim",
    "supplementary/detail layer",
    "retained and flagged; not used as main biological target-class claim",
    "reporting enrichment/signature only; not incidence, prevalence, clinical risk, causality, or comparative safety"
  )
)

fwrite(parameter_summary, file.path(DIR_TABLES, "tableS7_target_class_enrichment_parameter_summary_v1.csv"), na = "")

methods_note <- c(
  "# 06b Target-class signal enrichment methods note",
  "",
  "Target-class enrichment was calculated from the drug-level 06a disproportionality outputs. For each analysis level, target-class by event tables were generated by summing report-drug-event counts across all drugs in a target class.",
  "",
  "For each target class and event, the class-level 2x2 table was defined as:",
  "",
  "- `A`: report-drug-event count for the target class and event",
  "- `B`: report-drug count for the target class without the event",
  "- `C`: report-drug-event count for all other target classes with the event",
  "- `D`: report-drug count for all other target classes without the event",
  "",
  "Class-level ROR, PRR, Wald 95% confidence intervals, p-values, and Benjamini-Hochberg FDR were calculated within each analysis level.",
  "",
  "Candidate signatures were prioritized using class-level enrichment strength, FDR support, event burden, multi-drug support within the class, and a dominance flag for signals driven primarily by one drug.",
  "",
  "Family-level signatures are treated as the primary target-class signal layer. Organ-level outputs are interpreted as toxicity-burden axes, not specific mechanistic claims. PT-level outputs are retained mainly as supplementary detail.",
  "",
  "The `UNCLASSIFIED_OR_MISSING` target class is retained for transparency but should not be used as a main biological target-class claim.",
  "",
  "Interpretation guardrail: 06b outputs represent FAERS-derived reporting enrichment signatures, not incidence, prevalence, causal risk, or comparative clinical safety."
)

writeLines(methods_note, file.path(DIR_DOCS, "methods_target_class_enrichment_06b_v1.md"))

# -----------------------------
# 12. Final QC gate
# -----------------------------

fatal_qc <- qc_log[status == "FAIL" & severity == "FATAL"]

if (nrow(fatal_qc) > 0L) {
  fwrite(qc_log, file.path(DIR_QC, "06b_target_class_enrichment_qc_v1.csv"), na = "")
  msg("06b fatal QC failures:")
  print(fatal_qc)
  fatal("06b failed fatal QC. See results/qc/06b_target_class_enrichment_qc_v1.csv")
}

add_qc(
  "06b_gate",
  "PASS",
  "fatal failures: 0",
  "fatal failures: 0",
  "FATAL",
  "06b target-class enrichment completed and passed fatal QC."
)

fwrite(qc_log, file.path(DIR_QC, "06b_target_class_enrichment_qc_v1.csv"), na = "")

# -----------------------------
# 13. Console summaries
# -----------------------------

console_summary <- data.table(
  analysis_level = c("pt", "family", "organ"),
  class_event_rows = c(
    class_all[analysis_level == "pt", .N],
    class_all[analysis_level == "family", .N],
    class_all[analysis_level == "organ", .N]
  ),
  n_target_classes = c(
    class_all[analysis_level == "pt", uniqueN(target_class)],
    class_all[analysis_level == "family", uniqueN(target_class)],
    class_all[analysis_level == "organ", uniqueN(target_class)]
  ),
  n_events = c(
    class_all[analysis_level == "pt", uniqueN(event_key)],
    class_all[analysis_level == "family", uniqueN(event_key)],
    class_all[analysis_level == "organ", uniqueN(event_key)]
  ),
  n_prioritized = c(
    class_all[analysis_level == "pt" & class_signal_tier != "No_prioritized_signal", .N],
    class_all[analysis_level == "family" & class_signal_tier != "No_prioritized_signal", .N],
    class_all[analysis_level == "organ" & class_signal_tier != "No_prioritized_signal", .N]
  ),
  n_tier1 = c(
    class_all[analysis_level == "pt" & grepl("^Tier1", class_signal_tier), .N],
    class_all[analysis_level == "family" & grepl("^Tier1", class_signal_tier), .N],
    class_all[analysis_level == "organ" & grepl("^Tier1", class_signal_tier), .N]
  ),
  n_tier2 = c(
    class_all[analysis_level == "pt" & grepl("^Tier2", class_signal_tier), .N],
    class_all[analysis_level == "family" & grepl("^Tier2", class_signal_tier), .N],
    class_all[analysis_level == "organ" & grepl("^Tier2", class_signal_tier), .N]
  ),
  n_dominance_flagged_prioritized = c(
    class_all[analysis_level == "pt" & class_signal_tier != "No_prioritized_signal" & top_drug_dominance_flag == TRUE, .N],
    class_all[analysis_level == "family" & class_signal_tier != "No_prioritized_signal" & top_drug_dominance_flag == TRUE, .N],
    class_all[analysis_level == "organ" & class_signal_tier != "No_prioritized_signal" & top_drug_dominance_flag == TRUE, .N]
  ),
  n_unclassified_prioritized = c(
    class_all[analysis_level == "pt" & class_signal_tier != "No_prioritized_signal" & target_class == "UNCLASSIFIED_OR_MISSING", .N],
    class_all[analysis_level == "family" & class_signal_tier != "No_prioritized_signal" & target_class == "UNCLASSIFIED_OR_MISSING", .N],
    class_all[analysis_level == "organ" & class_signal_tier != "No_prioritized_signal" & target_class == "UNCLASSIFIED_OR_MISSING", .N]
  )
)

fwrite(console_summary, file.path(DIR_QC, "06b_console_summary_v1.csv"), na = "")

msg("06b gate passed.")
msg("Console summary:")
print(console_summary)

msg("Main claim readiness summary:")
print(main_claim_readiness)

msg("Top family signatures:")
print(
  family_candidates[
    class_signal_tier == "Tier1_multi_drug_family_signature"
  ][
    order(-dominance_penalized_signature_score)
  ][
    ,
    .(
      target_class,
      event_key,
      event_label,
      A,
      class_ror025,
      class_fdr_bh,
      n_drugs_high_confidence,
      top_drug_event_share,
      dominance_penalized_signature_score
    )
  ][1:min(.N, 20)]
)

msg("Top organ burden axes:")
print(
  organ_candidates[
    class_signal_tier %in% c("Tier1_organ_burden_axis", "Tier2_organ_burden_axis")
  ][
    order(-dominance_penalized_signature_score)
  ][
    ,
    .(
      target_class,
      event_key,
      event_label,
      A,
      class_ror025,
      class_fdr_bh,
      n_drugs_high_confidence,
      positive_drug_fraction,
      top_drug_event_share,
      dominance_penalized_signature_score
    )
  ][1:min(.N, 20)]
)

msg("Outputs:")
msg("  %s", file.path(DIR_SIGNAL, "06b_target_class_enrichment_all_levels_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_family_signature_candidates_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_organ_burden_candidates_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_pt_detail_candidates_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_main_figure_family_heatmap_long_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_main_figure_family_heatmap_wide_score_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_main_figure_family_heatmap_wide_tier_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_main_figure_organ_burden_long_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_top_pt_detail_by_target_class_v1.csv"))
msg("  %s", file.path(DIR_SIGNAL, "06b_target_class_tier_summary_v1.csv"))
msg("  %s", file.path(DIR_QC, "06b_target_class_enrichment_qc_v1.csv"))
msg("  %s", file.path(DIR_QC, "06b_claim_guardrails_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS7_target_class_enrichment_parameter_summary_v1.csv"))

msg("Interpretation guardrail: class-level reporting enrichment signatures only; not incidence/risk/causality.")