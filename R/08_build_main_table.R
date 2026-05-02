
suppressPackageStartupMessages({
  library(data.table)
})

VERSION <- "10i3-v1.0"

msg <- function(...) {
  cat(sprintf("[%s] %s\n", VERSION, sprintf(...)))
}

fatal <- function(...) {
  stop(sprintf("[%s][FATAL] %s", VERSION, sprintf(...)), call. = FALSE)
}

project_root <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

in_csv <- file.path(
  project_root,
  "results/tables/main_table1_integrated_target_class_summary_publication_compact_v1.csv"
)

out_csv <- file.path(
  project_root,
  "results/tables/main_table1_integrated_target_class_summary_publication_compact_FINAL_v1.csv"
)

out_md <- file.path(
  project_root,
  "docs/manuscript/main_table1_integrated_target_class_summary_publication_compact_FINAL_v1.md"
)

out_xlsx <- file.path(
  project_root,
  "results/tables/main_table1_integrated_target_class_summary_publication_compact_FINAL_v1.xlsx"
)

out_qc <- file.path(
  project_root,
  "results/qc/10i3_main_table1_publication_wording_patch_qc_v1.csv"
)

out_note <- file.path(
  project_root,
  "docs/table_design/main_table1_publication_wording_patch_10i3_v1.md"
)

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_md), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_qc), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_note), recursive = TRUE, showWarnings = FALSE)

if (!file.exists(in_csv)) {
  fatal("Input 10i2 CSV not found: %s", in_csv)
}

tab <- fread(in_csv)

if (!"Network bridge evidence" %in% names(tab)) {
  fatal("Column 'Network bridge evidence' not found.")
}

msg("Loaded table: %d rows x %d columns", nrow(tab), ncol(tab))

tab[, `Network bridge evidence` := gsub(
  "additional PPI-supported",
  "PPI-rescued",
  `Network bridge evidence`,
  fixed = TRUE
)]

## Write final CSV
fwrite(tab, out_csv)

## Write final Markdown
md_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("\\|", "/", x)
  x
}

con <- file(out_md, open = "w", encoding = "UTF-8")
writeLines("# Main Table 1. Integrated target-class reporting and prioritization summary", con)
writeLines("", con)
writeLines(
  paste(
    "Rows summarize target-class reporting signatures, computational network-bridge evidence,",
    "and overlap with ML-separable organ-axis endpoints. The table is intended for interpretive",
    "prioritization only and does not estimate incidence, clinical risk, causality, patient-level risk,",
    "or comparative class safety."
  ),
  con
)
writeLines("", con)

writeLines(paste0("| ", paste(md_escape(names(tab)), collapse = " | "), " |"), con)
writeLines(paste0("| ", paste(rep("---", ncol(tab)), collapse = " | "), " |"), con)

for (i in seq_len(nrow(tab))) {
  vals <- vapply(tab[i], function(z) md_escape(as.character(z)), character(1))
  writeLines(paste0("| ", paste(vals, collapse = " | "), " |"), con)
}

writeLines("", con)
writeLines(
  paste(
    "Abbreviations: ML, machine learning; PPI, protein-protein interaction.",
    "Primary network evidence denotes seed-overlap plus FDR-supported PPI proximity;",
    "PPI-rescued denotes cross-axis bridge evidence supported by external PPI context.",
    "Dash indicates no retained main interpretive evidence from that layer."
  ),
  con
)

close(con)

## Write final XLSX if openxlsx is available
xlsx_status <- "SKIPPED_openxlsx_not_installed"

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Main Table 1")
  
  openxlsx::writeData(
    wb,
    sheet = "Main Table 1",
    x = tab,
    startRow = 1,
    startCol = 1,
    withFilter = FALSE
  )
  
  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    halign = "center",
    valign = "center",
    wrapText = TRUE,
    border = "Bottom"
  )
  
  body_style <- openxlsx::createStyle(
    valign = "top",
    wrapText = TRUE
  )
  
  openxlsx::addStyle(
    wb,
    sheet = "Main Table 1",
    style = header_style,
    rows = 1,
    cols = seq_len(ncol(tab)),
    gridExpand = TRUE
  )
  
  openxlsx::addStyle(
    wb,
    sheet = "Main Table 1",
    style = body_style,
    rows = 2:(nrow(tab) + 1),
    cols = seq_len(ncol(tab)),
    gridExpand = TRUE
  )
  
  openxlsx::setColWidths(
    wb,
    sheet = "Main Table 1",
    cols = seq_len(ncol(tab)),
    widths = c(24, 46, 30, 42, 38, 24)
  )
  
  openxlsx::freezePane(wb, sheet = "Main Table 1", firstRow = TRUE)
  
  openxlsx::saveWorkbook(wb, out_xlsx, overwrite = TRUE)
  xlsx_status <- "WRITTEN"
}

## QC without grepl ignore.case/fixed warning
table_text <- paste(unlist(tab), collapse = " ")
table_text_lower <- tolower(table_text)

danger_terms <- tolower(c(
  "clinical prediction",
  "validated risk model",
  "incidence prediction",
  "patient-level risk",
  "causal toxicity mechanism",
  "true safety risk",
  "safer class",
  "more harmful class",
  "comparative safety ranking",
  "demonstrates causality",
  "proves causality",
  "clinical risk",
  "incidence"
))

internal_terms <- tolower(c(
  "branch-lock",
  "pipeline",
  "QC",
  "manuscript-facing",
  "claim-language registry",
  "internal_convergence_sort_score",
  "table_display_order",
  "AUROC",
  "additional PPI-supported"
))

danger_detected <- danger_terms[vapply(
  danger_terms,
  function(tt) grepl(tt, table_text_lower, fixed = TRUE),
  logical(1)
)]

internal_detected <- internal_terms[vapply(
  internal_terms,
  function(tt) grepl(tt, table_text_lower, fixed = TRUE),
  logical(1)
)]

qc <- data.table(
  check_id = c(
    "input_csv_available",
    "final_csv_written",
    "final_markdown_written",
    "final_xlsx_written_or_gracefully_skipped",
    "all_11_rows_retained",
    "six_columns_retained",
    "additional_ppi_supported_removed",
    "ppi_rescued_wording_present_when_needed",
    "no_exact_danger_terms",
    "no_internal_pipeline_terms",
    "10i3_wording_patch_gate"
  ),
  status = c(
    ifelse(file.exists(in_csv), "PASS", "FAIL"),
    ifelse(file.exists(out_csv), "PASS", "FAIL"),
    ifelse(file.exists(out_md), "PASS", "FAIL"),
    ifelse(xlsx_status %in% c("WRITTEN", "SKIPPED_openxlsx_not_installed"), "PASS", "FAIL"),
    ifelse(nrow(tab) == 11, "PASS", "FAIL"),
    ifelse(ncol(tab) == 6, "PASS", "FAIL"),
    ifelse(!grepl("additional PPI-supported", table_text, fixed = TRUE), "PASS", "FAIL"),
    ifelse(grepl("PPI-rescued", table_text, fixed = TRUE), "PASS", "FAIL"),
    ifelse(length(danger_detected) == 0, "PASS", "FAIL"),
    ifelse(length(internal_detected) == 0, "PASS", "FAIL"),
    "PENDING"
  ),
  observed = c(
    file.exists(in_csv),
    file.exists(out_csv),
    file.exists(out_md),
    xlsx_status,
    nrow(tab),
    ncol(tab),
    ifelse(grepl("additional PPI-supported", table_text, fixed = TRUE), "detected", "none"),
    ifelse(grepl("PPI-rescued", table_text, fixed = TRUE), "present", "absent"),
    ifelse(length(danger_detected) == 0, "none", paste(danger_detected, collapse = "; ")),
    ifelse(length(internal_detected) == 0, "none", paste(internal_detected, collapse = "; ")),
    NA_character_
  ),
  expected = c(
    "TRUE",
    "TRUE",
    "TRUE",
    "WRITTEN or graceful skip",
    "11",
    "6",
    "none",
    "present",
    "none",
    "none",
    "fatal failures: 0"
  ),
  severity = c(
    "FATAL",
    "FATAL",
    "FATAL",
    "WARNING",
    "FATAL",
    "FATAL",
    "FATAL",
    "WARNING",
    "FATAL",
    "FATAL",
    "FATAL"
  ),
  note = c(
    "The 10i2 publication compact table must exist.",
    "Final patched CSV must be written.",
    "Final patched Markdown must be written.",
    "XLSX is preferred but optional if openxlsx is unavailable.",
    "All target classes must remain represented.",
    "Final main table should remain compact.",
    "Ambiguous wording should be removed.",
    "PPI-rescued wording should be used for cross-axis PPI-supported evidence.",
    "Final table must avoid overclaiming language.",
    "Final table must avoid workflow/internal language.",
    "Final wording patch gate."
  )
)

fatal_failures <- qc[severity == "FATAL" & status == "FAIL", .N]
qc[check_id == "10i3_wording_patch_gate", status := ifelse(fatal_failures == 0, "PASS", "FAIL")]
qc[check_id == "10i3_wording_patch_gate", observed := paste0("fatal failures: ", fatal_failures)]

fwrite(qc, out_qc)

writeLines(c(
  "# Main Table 1 wording patch — 10i3",
  "",
  "This patch modifies only the reader-facing wording of the compact Main Table 1.",
  "",
  "Change applied:",
  "- `additional PPI-supported` was replaced with `PPI-rescued`.",
  "",
  "Rationale:",
  "The word `additional` is misleading when a target class has zero primary network bridges.",
  "The term `PPI-rescued` better matches the locked network evidence hierarchy.",
  "",
  "No scientific result, score, tier, or class assignment was changed."
), out_note, useBytes = TRUE)

msg("Final patched Main Table 1 preview:")
print(tab)

msg("QC:")
print(qc)

msg("Outputs:")
msg("  %s", out_csv)
msg("  %s", out_xlsx)
msg("  %s", out_md)
msg("  %s", out_qc)
msg("  %s", out_note)

if (fatal_failures > 0) {
  fatal("10i3 wording patch failed with %d fatal failure(s).", fatal_failures)
}

msg("10i3 wording patch passed.")
msg("Main Table 1 is now ready for final caption writing.")