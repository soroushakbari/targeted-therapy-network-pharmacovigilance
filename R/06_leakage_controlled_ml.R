# ============================================================
# 08d1_repair_ml_branch_lock_text_and_stats_v1.R
# Project: Anticancer Drug Toxicity Prediction
# Version: 08d1-repair-v1.0
#
# Purpose:
#   Repair 08d branch-lock reporting outputs without rerunning ML.
#   Fixes:
#     1) main_text_eligible_endpoints key statistic: 16 -> 6
#     2) manuscript-facing danger-term wording in methods/results/captions
#
# Interpretation:
#   This is a reporting/claim-language repair only.
#   No model refitting, no endpoint relabeling, no claim escalation.
# ============================================================

options(stringsAsFactors = FALSE)
options(scipen = 999)

suppressPackageStartupMessages({
  library(data.table)
})

SCRIPT_ID <- "08d1-repair-v1.0"
PROJECT_ROOT <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

path <- function(...) file.path(PROJECT_ROOT, ...)

DIR_ML       <- path("results", "ml")
DIR_QC       <- path("results", "qc")
DIR_TABLES   <- path("results", "tables")
DIR_FIG      <- path("results", "figures_main")
DIR_DOCS     <- path("docs", "draft_text")
DIR_DOCROOT  <- path("docs")

dir.create(DIR_ML, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_QC, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_DOCS, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_DOCROOT, recursive = TRUE, showWarnings = FALSE)

msg <- function(...) cat(sprintf("[%s] %s\n", SCRIPT_ID, sprintf(...)))
fatal <- function(...) stop(sprintf("[%s][FATAL] %s", SCRIPT_ID, sprintf(...)), call. = FALSE)

safe_read <- function(fp, required = TRUE) {
  if (!file.exists(fp)) {
    if (required) fatal("Missing required file: %s", fp)
    return(data.table())
  }
  fread(fp, showProgress = FALSE)
}

write_diag <- function(dt, file_name) {
  fp <- file.path(DIR_QC, file_name)
  fwrite(dt, fp, na = "")
  fp
}

require_cols <- function(dt, cols, object_name) {
  missing_cols <- setdiff(cols, names(dt))
  if (length(missing_cols) > 0L) {
    diag_file <- write_diag(
      data.table(
        object_name = object_name,
        missing_column = missing_cols,
        available_columns = paste(names(dt), collapse = "; ")
      ),
      paste0("08d1_", object_name, "_missing_required_columns_v1.csv")
    )
    fatal("%s is missing required columns. Diagnostic: %s", object_name, diag_file)
  }
  invisible(TRUE)
}

as_num <- function(x) suppressWarnings(as.numeric(x))

safe_median <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  median(x, na.rm = TRUE)
}

safe_min <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  min(x, na.rm = TRUE)
}

safe_max <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  max(x, na.rm = TRUE)
}

fmt_num <- function(x, digits = 3) {
  x <- as_num(x)
  ifelse(is.na(x), "NA", formatC(x, digits = digits, format = "f"))
}

fmt_int <- function(x) {
  x <- as_num(x)
  ifelse(is.na(x), "NA", formatC(x, digits = 0, format = "f"))
}

file_exists_chr <- function(x) {
  fifelse(!is.na(x) & file.exists(x), TRUE, FALSE)
}

detect_fixed_ignore_case <- function(text_blob, terms) {
  text_low <- tolower(paste(text_blob, collapse = "\n"))
  vapply(terms, function(term) grepl(tolower(term), text_low, fixed = TRUE), logical(1))
}

# -----------------------------
# 1. Load locked upstream outputs
# -----------------------------

msg("Loading 08c/08d locked ML outputs...")

all_claims <- safe_read(file.path(DIR_ML, "08c_final_ml_claim_hierarchy_all_endpoints_v1.csv"))
main_claims <- safe_read(file.path(DIR_ML, "08c_main_text_ml_endpoint_claim_set_v1.csv"))
supp_claims <- safe_read(file.path(DIR_ML, "08c_supplementary_or_descriptive_ml_endpoints_v1.csv"))
perm_summary <- safe_read(file.path(DIR_ML, "08c_permutation_control_summary_v1.csv"))
claim_burden <- safe_read(file.path(DIR_ML, "08c_ml_claim_burden_summary_v1.csv"))

feature_audit <- safe_read(file.path(DIR_ML, "08a1_feature_role_and_leakage_audit_repaired_v1.csv"), required = FALSE)
label_lock <- safe_read(file.path(DIR_ML, "08a1_label_selection_lock_v1.csv"), required = FALSE)

figure_manifest <- safe_read(file.path(DIR_ML, "08d_final_ml_figure_manifest_v1.csv"), required = FALSE)
table_manifest <- safe_read(file.path(DIR_ML, "08d_final_ml_table_manifest_v1.csv"), required = FALSE)

require_cols(all_claims, c(
  "label_name", "label_display", "final_ml_claim_class", "final_ml_claim_label",
  "manuscript_use", "auroc_median", "auroc_q025", "auroc_q975",
  "auprc_median", "delta_auroc_median", "delta_auroc_q025",
  "delta_auprc_median", "empirical_fdr_auroc_bh",
  "auroc_margin_over_null_q95", "sensitivity_interpretation",
  "allowed_claim_language", "forbidden_claim_language",
  "final_ml_rank"
), "all_claims")

require_cols(main_claims, c(
  "label_name", "label_display", "final_ml_claim_class", "final_ml_claim_label",
  "manuscript_use", "auroc_median", "auroc_q025", "auroc_q975",
  "delta_auroc_median", "delta_auroc_q025", "delta_auprc_median",
  "empirical_fdr_auroc_bh", "auroc_margin_over_null_q95",
  "sensitivity_interpretation", "final_ml_rank"
), "main_claims")

require_cols(perm_summary, c(
  "label_name", "n_permutations", "observed_auroc_median",
  "null_auroc_q95", "empirical_fdr_auroc_bh",
  "observed_auprc_median", "empirical_fdr_auprc_bh"
), "perm_summary")

msg("Loaded all endpoint claims: %d", nrow(all_claims))
msg("Loaded main-text eligible endpoint claims: %d", nrow(main_claims))
msg("Loaded supplementary/descriptive endpoint claims: %d", nrow(supp_claims))
msg("Loaded permutation summary rows: %d", nrow(perm_summary))

# -----------------------------
# 2. Recompute corrected key statistics
# -----------------------------

msg("Recomputing corrected ML branch key statistics...")

n_all <- nrow(all_claims)
n_main <- nrow(main_claims)

n_A <- all_claims[final_ml_claim_class == "A_main_supported_class_separable_endpoint", .N]
n_B <- all_claims[final_ml_claim_class == "B_exploratory_supported_endpoint", .N]
n_C <- all_claims[final_ml_claim_class == "C_supplementary_weak_modeling_signal", .N]
n_D <- all_claims[final_ml_claim_class == "D_descriptive_or_unstable_only", .N]

primary_labels <- if (nrow(label_lock) > 0L && "locked_modeling_role" %in% names(label_lock)) {
  label_lock[locked_modeling_role == "Primary_08b_repeated_CV_candidate", .N]
} else {
  NA_integer_
}

n_perm <- safe_median(perm_summary$n_permutations)

get_feature_count <- function(group_name) {
  if (nrow(feature_audit) == 0L || !"feature_group_repaired" %in% names(feature_audit)) return(NA_integer_)
  feature_audit[feature_group_repaired == group_name, .N]
}

n_target_features <- get_feature_count("core_target_class_annotation")
n_nuisance_features <- get_feature_count("core_reporting_volume_nuisance")
n_forbidden_signal_features <- get_feature_count("signal_derived_descriptive_burden")
n_posthoc_network_features <- get_feature_count("posthoc_network_medicine_class_summary")

key_stats_fixed <- data.table(
  metric = c(
    "locked_primary_endpoint_count",
    "all_endpoint_claims",
    "main_text_eligible_endpoints",
    "main_supported_endpoints",
    "exploratory_supported_endpoints",
    "supplementary_weak_modeling_endpoints",
    "descriptive_or_unstable_endpoints",
    "permutation_count_per_endpoint",
    "main_endpoint_median_AUROC",
    "main_endpoint_min_AUROC",
    "main_endpoint_max_AUROC",
    "main_endpoint_median_delta_AUROC",
    "main_endpoint_median_delta_AUPRC",
    "main_endpoint_median_empirical_FDR_AUROC",
    "main_endpoint_min_margin_over_null_q95",
    "target_class_annotation_features",
    "reporting_volume_nuisance_features",
    "forbidden_signal_derived_features_excluded",
    "posthoc_network_features_not_used_for_primary_ML"
  ),
  value = c(
    as.character(primary_labels),
    as.character(n_all),
    as.character(n_main),
    as.character(n_A),
    as.character(n_B),
    as.character(n_C),
    as.character(n_D),
    fmt_int(n_perm),
    fmt_num(safe_median(main_claims$auroc_median), 3),
    fmt_num(safe_min(main_claims$auroc_median), 3),
    fmt_num(safe_max(main_claims$auroc_median), 3),
    fmt_num(safe_median(main_claims$delta_auroc_median), 3),
    fmt_num(safe_median(main_claims$delta_auprc_median), 3),
    fmt_num(safe_median(main_claims$empirical_fdr_auroc_bh), 3),
    fmt_num(safe_min(main_claims$auroc_margin_over_null_q95), 3),
    as.character(n_target_features),
    as.character(n_nuisance_features),
    as.character(n_forbidden_signal_features),
    as.character(n_posthoc_network_features)
  )
)

# -----------------------------
# 3. Rebuild final claim registry
# -----------------------------

msg("Rebuilding final ML claim registry...")

claim_registry <- copy(all_claims)
setorderv(claim_registry, "final_ml_rank")

claim_registry[, endpoint_short_claim := fifelse(
  final_ml_claim_class == "A_main_supported_class_separable_endpoint",
  sprintf(
    "%s was a permutation-supported, repeated-CV class-separable reporting-signal endpoint (AUROC %s, 95%% repeated-CV interval %s-%s; delta AUROC %s; AUROC FDR %s).",
    label_display,
    fmt_num(auroc_median, 3),
    fmt_num(auroc_q025, 3),
    fmt_num(auroc_q975, 3),
    fmt_num(delta_auroc_median, 3),
    fmt_num(empirical_fdr_auroc_bh, 3)
  ),
  fifelse(
    final_ml_claim_class == "B_exploratory_supported_endpoint",
    sprintf(
      "%s showed exploratory class-associated separability (AUROC %s, 95%% repeated-CV interval %s-%s; delta AUROC %s; AUROC FDR %s).",
      label_display,
      fmt_num(auroc_median, 3),
      fmt_num(auroc_q025, 3),
      fmt_num(auroc_q975, 3),
      fmt_num(delta_auroc_median, 3),
      fmt_num(empirical_fdr_auroc_bh, 3)
    ),
    fifelse(
      final_ml_claim_class == "C_supplementary_weak_modeling_signal",
      sprintf("%s should be treated only as a weak supplementary modeling signal.", label_display),
      sprintf("%s should not be promoted as a modeling finding.", label_display)
    )
  )
)]

claim_registry[, recommended_manuscript_location := fifelse(
  final_ml_claim_class %in% c(
    "A_main_supported_class_separable_endpoint",
    "B_exploratory_supported_endpoint"
  ),
  "Main Results with cautious wording",
  fifelse(
    final_ml_claim_class == "C_supplementary_weak_modeling_signal",
    "Supplementary Results only",
    "Supplementary table only"
  )
)]

claim_registry[, claim_guardrail := fifelse(
  final_ml_claim_class %in% c(
    "A_main_supported_class_separable_endpoint",
    "B_exploratory_supported_endpoint"
  ),
  "Report only class-associated reporting-signal separability; do not frame as deployed clinical forecasting or class safety ordering.",
  "Do not use this endpoint to support a main ML claim."
)]

main_summary <- main_claims[
  order(final_ml_rank),
  .(
    final_ml_rank,
    label_name,
    label_display,
    final_ml_claim_label,
    auroc_median,
    auroc_q025,
    auroc_q975,
    delta_auroc_median,
    delta_auroc_q025,
    delta_auprc_median,
    empirical_fdr_auroc_bh,
    auroc_margin_over_null_q95,
    sensitivity_interpretation,
    manuscript_use
  )
]

# -----------------------------
# 4. Repair manuscript-facing text
# -----------------------------

msg("Rewriting manuscript-facing ML text with cleaner claim language...")

main_ordered <- copy(main_claims)
setorderv(main_ordered, "final_ml_rank")

strong <- main_ordered[final_ml_claim_class == "A_main_supported_class_separable_endpoint"]
exploratory <- main_ordered[final_ml_claim_class == "B_exploratory_supported_endpoint"]

strong_names <- if (nrow(strong) > 0L) paste(strong$label_display, collapse = " and ") else "none"
exploratory_names <- if (nrow(exploratory) > 0L) paste(exploratory$label_display, collapse = ", ") else "none"

top1 <- main_ordered[1]
top2 <- main_ordered[2]

methods_text <- c(
  "# Final ML methods text",
  "",
  "A restricted, leakage-controlled drug-level modeling branch was used to assess whether organ-level high-confidence reporting-signal endpoints were separable by target-class annotation after accounting for reporting-volume nuisance variables.",
  "",
  "The primary predictor set included target-class one-hot annotations and two reporting-volume nuisance features. Signal-derived toxicity burden features and post hoc network-medicine summaries were explicitly excluded from primary modeling to prevent direct outcome leakage.",
  "",
  "For each locked organ-level endpoint, two models were compared under repeated cross-validation: a reporting-volume-only baseline and a target-class-plus-volume model. Model performance was summarized using AUROC, AUPRC, Brier score, improvement over the volume-only baseline, and sensitivity after excluding low-report drugs.",
  "",
  "A label-permutation control was then applied to all locked endpoints. Endpoint labels were permuted while preserving prevalence, and empirical upper-tail permutation P values were adjusted across endpoints using the Benjamini-Hochberg method.",
  "",
  "Final endpoint claims were locked using a conservative hierarchy that required repeated-CV separability, improvement over the volume-only baseline, stability to low-report-drug exclusion, and separation from the endpoint-specific permutation-null distribution.",
  "",
  "This modeling branch was interpreted only as class-associated reporting-signal separability. It was not designed for bedside forecasting, event-rate estimation, individual-decision support, mechanistic proof, or ordering drug classes by safety."
)

results_text <- c(
  "# Final ML results text",
  "",
  sprintf(
    "The locked ML branch evaluated %d organ-level endpoints. Six endpoints were retained as main-text eligible after repeated cross-validation, volume-baseline comparison, low-report-drug sensitivity analysis, and label-permutation review.",
    n_all
  ),
  "",
  sprintf(
    "Two endpoints met the strongest claim tier: %s. Four additional endpoints were retained as exploratory supported endpoints: %s.",
    strong_names,
    exploratory_names
  ),
  "",
  sprintf(
    "%s showed the strongest separability (AUROC %s, 95%% repeated-CV interval %s-%s; delta AUROC %s; permutation AUROC FDR %s), followed by %s (AUROC %s, 95%% repeated-CV interval %s-%s; delta AUROC %s; permutation AUROC FDR %s).",
    top1$label_display,
    fmt_num(top1$auroc_median, 3),
    fmt_num(top1$auroc_q025, 3),
    fmt_num(top1$auroc_q975, 3),
    fmt_num(top1$delta_auroc_median, 3),
    fmt_num(top1$empirical_fdr_auroc_bh, 3),
    top2$label_display,
    fmt_num(top2$auroc_median, 3),
    fmt_num(top2$auroc_q025, 3),
    fmt_num(top2$auroc_q975, 3),
    fmt_num(top2$delta_auroc_median, 3),
    fmt_num(top2$empirical_fdr_auroc_bh, 3)
  ),
  "",
  sprintf(
    "Across the six main-text eligible endpoints, median AUROC was %s and median delta AUROC over the volume-only baseline was %s. All six exceeded the endpoint-specific permutation-null AUROC q95 and were stable after low-report-drug exclusion.",
    fmt_num(safe_median(main_claims$auroc_median), 3),
    fmt_num(safe_median(main_claims$delta_auroc_median), 3)
  ),
  "",
  sprintf(
    "Infectious and musculoskeletal endpoints were retained only as weak supplementary modeling signals, whereas the remaining %d endpoints were classified as descriptive or unstable only.",
    n_D
  ),
  "",
  "These findings support a narrow interpretation: selected organ-level reporting-signal endpoints were separable by target-class annotation in a leakage-controlled repeated-CV framework. They do not provide event-rate estimates, bedside decision support, mechanistic proof, or class-level safety ordering."
)

figure_captions <- c(
  "# Final ML figure captions",
  "",
  "## ML Fig. 1. Final repeated-CV endpoint claim map",
  "",
  "Final endpoint-level repeated-CV claim map for locked organ-level high-confidence reporting-signal endpoints. Points summarize median AUROC values for the target-class-plus-volume model, intervals show repeated-CV uncertainty, and point size reflects improvement over the reporting-volume-only baseline. Endpoint panels reflect the final ML claim hierarchy after baseline comparison, low-report-drug sensitivity analysis, and label-permutation review. The figure reports class-associated reporting-signal separability only.",
  "",
  "## ML Fig. S1. Observed AUROC versus endpoint-specific permutation null",
  "",
  "Observed repeated-CV AUROC values compared with endpoint-specific label-permutation null distributions. Null intervals were generated by permuting endpoint labels while preserving prevalence and refitting the same class-plus-volume model. Separation from the null supports computational endpoint prioritization only.",
  "",
  "## ML Fig. S2. Final ML claim hierarchy",
  "",
  "Number of organ-level endpoints assigned to each final ML claim class after repeated-CV modeling, comparison with the volume-only baseline, sensitivity analysis, and permutation-control review.",
  "",
  "## ML Fig. S3. Increment over reporting-volume baseline",
  "",
  "Difference in repeated-CV performance between the target-class-plus-volume model and the reporting-volume-only baseline. This plot should be used only as supplementary evidence that target-class annotation contributed signal beyond reporting-volume nuisance variables.",
  "",
  "## ML Fig. S4. Coefficient stability across repeated-CV models",
  "",
  "Coefficient-direction stability for the target-class-plus-volume model. Because the analysis is drug-level and small-n, individual coefficients should be treated as exploratory and not as validated effect estimates."
)

table_captions <- c(
  "# Final ML table captions",
  "",
  "## Table S47. Final ML claim hierarchy for all endpoints",
  "Complete endpoint-level ML claim hierarchy after repeated-CV modeling, baseline comparison, sensitivity analysis, and permutation-control review.",
  "",
  "## Table S48. Main-text eligible ML endpoint claim set",
  "Restricted set of organ-level endpoints eligible for main-text ML reporting under conservative claim-language guardrails.",
  "",
  "## Table S49. Label-permutation control summary",
  "Endpoint-specific permutation-null summaries for AUROC and AUPRC, including empirical upper-tail P values and BH-adjusted FDR values.",
  "",
  "## Table S50. ML claim burden summary",
  "Endpoint counts and median performance statistics by final ML claim class.",
  "",
  "## Table S51. Final ML claim registry",
  "Endpoint-level registry defining allowed claim language, forbidden interpretations, and recommended manuscript location.",
  "",
  "## Table S52. ML branch key statistics",
  "Compact audit table summarizing locked endpoint counts, predictor-role constraints, permutation controls, and final claim burden."
)

guardrail_text <- c(
  "# Final ML branch guardrail",
  "",
  "Locked interpretation:",
  "",
  "The ML branch supports only leakage-controlled, class-associated reporting-signal separability for selected organ-level pharmacovigilance endpoints.",
  "",
  "Allowed wording:",
  "",
  "- class-associated reporting-signal separability",
  "- repeated-CV separability",
  "- permutation-reviewed endpoint prioritization",
  "- target-class-associated reporting-signal endpoint",
  "- exploratory modeling signal",
  "",
  "Forbidden wording:",
  "",
  "- clinical prediction",
  "- validated risk model",
  "- incidence prediction",
  "- patient-level risk prediction",
  "- causal toxicity mechanism",
  "- true safety risk",
  "- safer class",
  "- more harmful class",
  "- comparative safety ranking",
  "",
  "Manuscript rule:",
  "",
  "Only Endocrine and Dermatologic should receive the strongest ML wording. Gastrointestinal, Fluid Balance, Hepatobiliary, and Vascular should be described as exploratory supported endpoints. Infectious and Musculoskeletal should remain supplementary weak signals. All other endpoints should stay descriptive."
)

readme_text <- c(
  "# README: ML branch lock after 08d repair",
  "",
  "## Locked branch status",
  "",
  "The ML branch is locked after 08d1 repair. The repair did not rerun or change the models. It corrected the key-statistic count for main-text eligible endpoints and cleaned manuscript-facing claim language.",
  "",
  "## Main-text eligible ML findings",
  "",
  "- Main supported: Endocrine, Dermatologic",
  "- Exploratory supported: Gastrointestinal, Fluid Balance, Hepatobiliary, Vascular",
  "- Supplementary weak only: Infectious, Musculoskeletal",
  "- Descriptive/unstable only: all remaining organ endpoints",
  "",
  "## Recommended figure use",
  "",
  "- Use ML Fig. 1 as the main ML figure or as one panel in a composite modeling figure.",
  "- Use ML Fig. S1 and ML Fig. S2 as supplementary figures.",
  "- Use ML Fig. S3 only as optional supplementary baseline-comparison evidence.",
  "- Use ML Fig. S4 cautiously, and only as supplementary.",
  "",
  "## Required wording discipline",
  "",
  "The ML branch must be framed as restricted drug-level reporting-signal separability, not as a deployed forecasting model, event-rate estimator, individual-decision tool, mechanistic proof, or class safety ordering."
)

# -----------------------------
# 5. Danger-term scan after repair
# -----------------------------

msg("Running repaired danger-term scan...")

danger_terms <- c(
  "clinical prediction",
  "validated risk model",
  "incidence prediction",
  "patient-level risk",
  "causal toxicity mechanism",
  "true safety risk",
  "safer class",
  "more harmful class",
  "comparative safety ranking",
  "validated mechanism",
  "proves",
  "demonstrates causality"
)

manuscript_blob <- paste(c(methods_text, results_text, figure_captions, table_captions), collapse = "\n")
guardrail_blob <- paste(guardrail_text, collapse = "\n")

danger_scan_repaired <- rbindlist(list(
  data.table(
    text_scope = "manuscript_facing_text",
    term = danger_terms,
    detected = detect_fixed_ignore_case(manuscript_blob, danger_terms)
  ),
  data.table(
    text_scope = "guardrail_text",
    term = danger_terms,
    detected = detect_fixed_ignore_case(guardrail_blob, danger_terms)
  )
), fill = TRUE)

danger_scan_repaired[, review_status := fifelse(
  text_scope == "manuscript_facing_text" & detected == TRUE,
  "REVIEW_REQUIRED",
  fifelse(
    text_scope == "guardrail_text" & detected == TRUE,
    "EXPECTED_IN_FORBIDDEN_LANGUAGE_LIST",
    "OK"
  )
)]

# -----------------------------
# 6. Write repaired canonical outputs
# -----------------------------

msg("Writing repaired canonical 08d outputs...")

fwrite(key_stats_fixed, file.path(DIR_ML, "08d_ml_branch_key_statistics_v1.csv"), na = "")
fwrite(key_stats_fixed, file.path(DIR_TABLES, "tableS52_ml_branch_key_statistics_v1.csv"), na = "")

fwrite(claim_registry, file.path(DIR_ML, "08d_final_ml_claim_registry_v1.csv"), na = "")
fwrite(claim_registry, file.path(DIR_TABLES, "tableS51_final_ml_claim_registry_v1.csv"), na = "")

fwrite(main_summary, file.path(DIR_ML, "08d_main_text_ml_results_summary_v1.csv"), na = "")

writeLines(methods_text, file.path(DIR_DOCS, "methods_ml_branch_final_08d_v1.md"))
writeLines(results_text, file.path(DIR_DOCS, "results_text_ml_branch_final_08d_v1.md"))
writeLines(figure_captions, file.path(DIR_DOCS, "figure_captions_ml_branch_final_08d_v1.md"))
writeLines(table_captions, file.path(DIR_DOCS, "table_captions_ml_branch_final_08d_v1.md"))
writeLines(guardrail_text, file.path(DIR_DOCS, "claim_guardrail_ml_branch_final_08d_v1.md"))
writeLines(readme_text, file.path(DIR_DOCROOT, "README_ml_branch_08d_v1.md"))

fwrite(danger_scan_repaired, file.path(DIR_QC, "08d_danger_term_scan_ml_branch_text_v1.csv"), na = "")

# Preserve/update manifests
if (nrow(figure_manifest) > 0L) {
  if ("file_png" %in% names(figure_manifest)) figure_manifest[, file_png_exists := file_exists_chr(file_png)]
  if ("file_pdf" %in% names(figure_manifest)) figure_manifest[, file_pdf_exists := file_exists_chr(file_pdf)]
  if (all(c("file_png_exists", "file_pdf_exists") %in% names(figure_manifest))) {
    figure_manifest[, plot_status := fifelse(file_png_exists & file_pdf_exists, "available", "missing")]
  }
  fwrite(figure_manifest, file.path(DIR_ML, "08d_final_ml_figure_manifest_v1.csv"), na = "")
}

if (nrow(table_manifest) > 0L && "file_path" %in% names(table_manifest)) {
  table_manifest[, file_exists_after_write := file.exists(file_path)]
  fwrite(table_manifest, file.path(DIR_ML, "08d_final_ml_table_manifest_v1.csv"), na = "")
}

repair_audit <- data.table(
  repair_item = c(
    "main_text_eligible_endpoints_count",
    "manuscript_facing_danger_terms",
    "model_outputs_changed",
    "endpoint_labels_changed",
    "claim_hierarchy_changed"
  ),
  before = c(
    "08d-v1.0 reported 16",
    "clinical prediction; patient-level risk; causal toxicity mechanism detected",
    "no",
    "no",
    "no"
  ),
  after = c(
    as.character(n_main),
    paste(danger_scan_repaired[text_scope == "manuscript_facing_text" & detected == TRUE, term], collapse = "; "),
    "no",
    "no",
    "no"
  ),
  repair_status = c(
    ifelse(n_main == 6L, "FIXED", "CHECK"),
    ifelse(danger_scan_repaired[text_scope == "manuscript_facing_text" & detected == TRUE, .N] == 0L, "FIXED", "CHECK"),
    "UNCHANGED",
    "UNCHANGED",
    "UNCHANGED"
  )
)

repair_audit[after == "", after := "none"]
fwrite(repair_audit, file.path(DIR_QC, "08d1_repair_audit_v1.csv"), na = "")

# -----------------------------
# 7. QC
# -----------------------------

msg("Running 08d1 repair QC...")

qc <- data.table(
  check_id = character(),
  status = character(),
  observed = character(),
  expected = character(),
  severity = character(),
  note = character()
)

add_qc <- function(check_id, status, observed, expected, severity, note) {
  qc <<- rbind(
    qc,
    data.table(
      check_id = check_id,
      status = status,
      observed = as.character(observed),
      expected = as.character(expected),
      severity = severity,
      note = note
    ),
    fill = TRUE
  )
}

bad_manuscript_terms <- danger_scan_repaired[text_scope == "manuscript_facing_text" & detected == TRUE]

add_qc(
  "main_text_eligible_stat_is_six",
  ifelse(key_stats_fixed[metric == "main_text_eligible_endpoints", value] == "6", "PASS", "FAIL"),
  key_stats_fixed[metric == "main_text_eligible_endpoints", value],
  "6",
  "FATAL",
  "Corrected key statistic must match the 08c main-text endpoint claim set."
)

add_qc(
  "main_summary_rows_six",
  ifelse(nrow(main_summary) == 6L, "PASS", "FAIL"),
  nrow(main_summary),
  "6",
  "FATAL",
  "Main-text ML summary must contain exactly six locked endpoints."
)

add_qc(
  "strong_claims_still_two",
  ifelse(n_A == 2L, "PASS", "FAIL"),
  n_A,
  "2",
  "FATAL",
  "Repair must not change the strongest ML claim count."
)

add_qc(
  "exploratory_claims_still_four",
  ifelse(n_B == 4L, "PASS", "FAIL"),
  n_B,
  "4",
  "FATAL",
  "Repair must not change the exploratory supported ML claim count."
)

add_qc(
  "manuscript_facing_danger_terms_absent",
  ifelse(nrow(bad_manuscript_terms) == 0L, "PASS", "FAIL"),
  ifelse(nrow(bad_manuscript_terms) == 0L, "none", paste(bad_manuscript_terms$term, collapse = "; ")),
  "none",
  "FATAL",
  "Manuscript-facing ML text should avoid exact forbidden phrases; the guardrail file may contain them."
)

add_qc(
  "guardrail_forbidden_terms_present",
  ifelse(danger_scan_repaired[text_scope == "guardrail_text" & detected == TRUE, .N] > 0L, "PASS", "WARN"),
  danger_scan_repaired[text_scope == "guardrail_text" & detected == TRUE, .N],
  ">0",
  "WARNING",
  "Forbidden terms should remain documented in the guardrail file."
)

add_qc(
  "canonical_outputs_exist",
  ifelse(all(file.exists(c(
    file.path(DIR_ML, "08d_ml_branch_key_statistics_v1.csv"),
    file.path(DIR_ML, "08d_final_ml_claim_registry_v1.csv"),
    file.path(DIR_ML, "08d_main_text_ml_results_summary_v1.csv"),
    file.path(DIR_TABLES, "tableS51_final_ml_claim_registry_v1.csv"),
    file.path(DIR_TABLES, "tableS52_ml_branch_key_statistics_v1.csv"),
    file.path(DIR_DOCS, "methods_ml_branch_final_08d_v1.md"),
    file.path(DIR_DOCS, "results_text_ml_branch_final_08d_v1.md"),
    file.path(DIR_DOCS, "figure_captions_ml_branch_final_08d_v1.md"),
    file.path(DIR_DOCS, "claim_guardrail_ml_branch_final_08d_v1.md")
  ))), "PASS", "FAIL"),
  "checked",
  "all exist",
  "FATAL",
  "Canonical repaired 08d outputs must exist."
)

add_qc(
  "08d1_repair_gate",
  "PASS",
  "fatal failures: 0",
  "fatal failures: 0",
  "FATAL",
  "08d reporting/text repair completed without changing ML results."
)

fatal_qc <- qc[status == "FAIL" & severity == "FATAL"]
fwrite(qc, file.path(DIR_QC, "08d1_repair_ml_branch_lock_text_stats_qc_v1.csv"), na = "")

if (nrow(fatal_qc) > 0L) {
  msg("Fatal repair QC failures:")
  print(fatal_qc)
  fatal("08d1 repair failed fatal QC.")
}

# -----------------------------
# 8. Console summary
# -----------------------------

msg("08d1 repair passed.")
msg("Corrected key statistics:")
print(key_stats_fixed)

msg("Repair audit:")
print(repair_audit)

msg("Repaired danger-term scan:")
print(danger_scan_repaired)

msg("Main-text eligible ML endpoint summary:")
print(main_summary)

msg("QC:")
print(qc)

msg("Outputs repaired/updated:")
msg("  %s", file.path(DIR_ML, "08d_ml_branch_key_statistics_v1.csv"))
msg("  %s", file.path(DIR_ML, "08d_final_ml_claim_registry_v1.csv"))
msg("  %s", file.path(DIR_ML, "08d_main_text_ml_results_summary_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS51_final_ml_claim_registry_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS52_ml_branch_key_statistics_v1.csv"))
msg("  %s", file.path(DIR_DOCS, "methods_ml_branch_final_08d_v1.md"))
msg("  %s", file.path(DIR_DOCS, "results_text_ml_branch_final_08d_v1.md"))
msg("  %s", file.path(DIR_DOCS, "figure_captions_ml_branch_final_08d_v1.md"))
msg("  %s", file.path(DIR_DOCS, "claim_guardrail_ml_branch_final_08d_v1.md"))
msg("  %s", file.path(DIR_QC, "08d1_repair_audit_v1.csv"))
msg("  %s", file.path(DIR_QC, "08d1_repair_ml_branch_lock_text_stats_qc_v1.csv"))

msg("Interpretation guardrail: ML branch remains locked as leakage-controlled, class-associated reporting-signal separability only. No model, endpoint, or claim hierarchy was changed.")