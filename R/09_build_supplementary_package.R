

## 10j_build_final_supplementary_package_v1.R
## Build final supplementary figure/table package for manuscript submission.
## This script copies selected supplementary figures, builds a single XLSX
## supplementary table workbook, and writes figure/table legends and manifests.
## It does not modify locked scientific result files.

suppressPackageStartupMessages({
  library(data.table)
})

VER <- "10j-v1.0"

msg <- function(...) {
  cat(sprintf("[%s] %s\n", VER, sprintf(...)))
}

proj <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

dir_fig_main <- file.path(proj, "results", "figures_main")
dir_fig_supp <- file.path(proj, "results", "figures_supp")
dir_tables   <- file.path(proj, "results", "tables")
dir_sub      <- file.path(proj, "submission", "supplementary")
dir_sub_fig  <- file.path(dir_sub, "figures")
dir_sub_tab  <- file.path(dir_sub, "tables")
dir_sub_doc  <- file.path(dir_sub, "legends_and_manifests")
dir_qc       <- file.path(proj, "results", "qc")
dir_integ    <- file.path(proj, "results", "integration")

for (d in c(dir_fig_supp, dir_sub, dir_sub_fig, dir_sub_tab, dir_sub_doc, dir_qc, dir_integ)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

file_exists <- function(x) !is.na(x) && nzchar(x) && file.exists(x)

find_first <- function(candidates) {
  hits <- candidates[file.exists(candidates)]
  if (length(hits) > 0) return(hits[[1]])
  NA_character_
}

find_by_pattern <- function(dir, pattern, ext = c("pdf", "png")) {
  files <- list.files(dir, pattern = paste0(pattern, ".*\\.(", paste(ext, collapse = "|"), ")$"),
                      full.names = TRUE, recursive = FALSE, ignore.case = TRUE)
  if (length(files) == 0) return(NA_character_)
  files <- files[order(file.info(files)$mtime, decreasing = TRUE)]
  files[[1]]
}

## -------------------------
## Supplementary figures
## -------------------------

msg("Building supplementary figure manifest...")

fig_manifest <- data.table::data.table(
  supp_figure_id = c("Figure S1", "Figure S2", "Figure S3", "Figure S4", "Figure S5", "Figure S6"),
  short_file_stub = c(
    "Supplementary_Figure_S1_integrated_evidence_convergence",
    "Supplementary_Figure_S2_permutation_null_auroc",
    "Supplementary_Figure_S3_ml_endpoint_claim_hierarchy",
    "Supplementary_Figure_S4_network_claim_hierarchy_by_class",
    "Supplementary_Figure_S5_bridge_backed_vs_ppi_only_context",
    "Supplementary_Figure_S6_delta_auroc_vs_volume_baseline"
  ),
  title = c(
    "Integrated evidence convergence for target-class toxicity reporting signatures",
    "Observed AUROC values compared with endpoint-specific permutation-null distributions",
    "Final machine-learning endpoint claim hierarchy",
    "Network-medicine evidence hierarchy by target class",
    "Bridge-backed hypotheses versus PPI-only contextual pairs",
    "Improvement of target-class-plus-volume models over reporting-volume baseline models"
  ),
  role = c(
    "Integrated evidence synthesis and prioritization map",
    "Permutation-control support for ML endpoint separability",
    "Claim hierarchy for all modeled organ-axis endpoints",
    "Network evidence-tier summary by target class",
    "Boundary between bridge-backed and context-only PPI evidence",
    "Model comparison against reporting-volume baseline"
  ),
  pdf_source = c(
    find_first(c(
      file.path(dir_fig_supp, "Supplementary_Figure_S1_integrated_evidence_convergence_FINAL.pdf"),
      find_by_pattern(dir_fig_main, "10h.*integrated.*evidence.*convergence", "pdf"),
      find_by_pattern(dir_fig_main, "fig5.*integrated.*evidence.*convergence", "pdf")
    )),
    file.path(dir_fig_main, "08c_fig18_observed_vs_permutation_null_auroc_v1.pdf"),
    file.path(dir_fig_main, "08c_fig19_final_ml_claim_hierarchy_v1.pdf"),
    file.path(dir_fig_main, "07e_fig12_network_claim_hierarchy_by_class_v1.pdf"),
    file.path(dir_fig_main, "07e_fig13_bridge_backed_vs_ppi_only_context_v1.pdf"),
    file.path(dir_fig_main, "08b_fig15_delta_auroc_vs_volume_baseline_v1.pdf")
  ),
  png_source = c(
    find_first(c(
      file.path(dir_fig_supp, "Supplementary_Figure_S1_integrated_evidence_convergence_FINAL.png"),
      find_by_pattern(dir_fig_main, "10h.*integrated.*evidence.*convergence", "png"),
      find_by_pattern(dir_fig_main, "fig5.*integrated.*evidence.*convergence", "png")
    )),
    file.path(dir_fig_main, "08c_fig18_observed_vs_permutation_null_auroc_v1.png"),
    file.path(dir_fig_main, "08c_fig19_final_ml_claim_hierarchy_v1.png"),
    file.path(dir_fig_main, "07e_fig12_network_claim_hierarchy_by_class_v1.png"),
    file.path(dir_fig_main, "07e_fig13_bridge_backed_vs_ppi_only_context_v1.png"),
    file.path(dir_fig_main, "08b_fig15_delta_auroc_vs_volume_baseline_v1.png")
  )
)

fig_manifest[, pdf_exists := file.exists(pdf_source)]
fig_manifest[, png_exists := file.exists(png_source)]
fig_manifest[, package_status := fifelse(pdf_exists | png_exists, "AVAILABLE", "MISSING")]

for (i in seq_len(nrow(fig_manifest))) {
  stub <- fig_manifest$short_file_stub[i]
  
  if (isTRUE(fig_manifest$pdf_exists[i])) {
    dest_pdf <- file.path(dir_sub_fig, paste0(stub, ".pdf"))
    file.copy(fig_manifest$pdf_source[i], dest_pdf, overwrite = TRUE)
    fig_manifest[i, packaged_pdf := dest_pdf]
  } else {
    fig_manifest[i, packaged_pdf := NA_character_]
  }
  
  if (isTRUE(fig_manifest$png_exists[i])) {
    dest_png <- file.path(dir_sub_fig, paste0(stub, ".png"))
    file.copy(fig_manifest$png_source[i], dest_png, overwrite = TRUE)
    fig_manifest[i, packaged_png := dest_png]
  } else {
    fig_manifest[i, packaged_png := NA_character_]
  }
}

fwrite(fig_manifest, file.path(dir_integ, "10j_supplementary_figure_manifest_v1.csv"))

## Figure legends
fig_legends <- c(
  "# Supplementary figure legends",
  "",
  "**Figure S1. Integrated evidence convergence for target-class toxicity reporting signatures.** Evidence-layer convergence is summarized across signal enrichment, network-bridge support, and ML-aligned organ-axis separability. The figure is an interpretive prioritization map only and does not indicate incidence, patient-level risk, causality, or comparative safety.",
  "",
  "**Figure S2. Observed AUROC values compared with endpoint-specific permutation-null distributions.** Observed repeated-CV AUROC values are compared with label-permutation null distributions for locked organ-axis reporting endpoints. This analysis supports endpoint-level separability assessment and is not an external clinical validation.",
  "",
  "**Figure S3. Final machine-learning endpoint claim hierarchy.** Organ-axis reporting endpoints are stratified into main supported, exploratory supported, supplementary weak, and descriptive or unstable categories according to repeated-CV performance, volume-baseline comparison, low-report-drug sensitivity, and permutation-null review.",
  "",
  "**Figure S4. Network-medicine evidence hierarchy by target class.** Network-prioritized bridge hypotheses are summarized by target class and evidence tier. Primary bridges combine seed overlap with FDR-supported external STRING physical PPI proximity, whereas lower-tier outputs are retained for contextual or supplementary interpretation.",
  "",
  "**Figure S5. Bridge-backed hypotheses versus PPI-only contextual pairs.** The figure separates retained bridge-backed hypotheses from PPI-only contextual pairs, emphasizing that PPI-only evidence is not promoted as a primary network bridge claim.",
  "",
  "**Figure S6. Improvement of target-class-plus-volume models over reporting-volume baseline models.** Endpoint-level model comparisons show the incremental separability associated with target-class annotation beyond reporting-volume nuisance variables. These results are interpreted as class-associated reporting-signal separability only."
)

writeLines(fig_legends, file.path(dir_sub_doc, "supplementary_figure_legends_v1.md"))

## -------------------------
## Supplementary tables
## -------------------------

msg("Building supplementary table workbook...")

table_manifest <- data.table::data.table(
  supp_table_id = sprintf("Table S%d", 1:26),
  sheet_name = sprintf("Table_S%02d", 1:26),
  title = c(
    "Expanded integrated target-class summary",
    "Phenotype architecture summary",
    "Signal-mining parameter summary",
    "Target-class enrichment parameter summary",
    "Signal-mining and target-class enrichment parameter audit",
    "Representative family-level reporting signatures",
    "Organ-system burden axes",
    "Target-class narrative summary",
    "Full network-claim hierarchy",
    "Main-text integrated network bridge claim set",
    "PPI-only FDR-supported proximity context pairs",
    "Target-class network claim summary",
    "Network-medicine final claim registry",
    "Network branch key statistics",
    "ML endpoint feasibility audit",
    "ML feature-role and leakage audit",
    "Repeated-CV endpoint ranking",
    "Repeated-CV performance summary",
    "Model comparison against reporting-volume baseline",
    "Coefficient stability top features",
    "Sensitivity after excluding low-report drugs",
    "ML model manifest",
    "Final ML claim hierarchy for all endpoints",
    "Main-text ML endpoint claim set",
    "Permutation-control summary",
    "ML claim burden summary"
  ),
  source_file = c(
    file.path(dir_tables, "main_table1_integrated_target_class_summary_full_v1.csv"),
    NA_character_,
    file.path(dir_tables, "tableS6_signal_mining_parameter_summary_v1.csv"),
    file.path(dir_tables, "tableS7_target_class_enrichment_parameter_summary_v1.csv"),
    file.path(dir_tables, "tableS12_signal_mining_and_class_enrichment_parameter_audit_v1.csv"),
    file.path(dir_tables, "table2_representative_family_signatures_polished_labels_v1.csv"),
    file.path(dir_tables, "table3_organ_system_burden_axes_polished_labels_v1.csv"),
    file.path(dir_tables, "tableS9_target_class_narrative_summary_v1.csv"),
    file.path(dir_tables, "tableS31_integrated_network_claim_hierarchy_all_bridges_v1.csv"),
    file.path(dir_tables, "tableS32_main_text_integrated_network_claim_set_v1.csv"),
    file.path(dir_tables, "tableS33_ppi_only_fdr_proximity_context_pairs_v1.csv"),
    file.path(dir_tables, "tableS34_class_network_claim_summary_v1.csv"),
    file.path(dir_tables, "tableS35_network_medicine_final_claim_registry_v1.csv"),
    file.path(dir_tables, "tableS36_network_branch_key_statistics_v1.csv"),
    file.path(dir_tables, "tableS37_ml_label_feasibility_audit_v1.csv"),
    file.path(dir_tables, "tableS38_ml_feature_role_leakage_audit_v1.csv"),
    file.path(dir_tables, "tableS41_repeated_cv_endpoint_rank_v1.csv"),
    file.path(dir_tables, "tableS42_repeated_cv_performance_summary_v1.csv"),
    file.path(dir_tables, "tableS43_model_comparison_vs_volume_baseline_v1.csv"),
    file.path(dir_tables, "tableS44_coefficient_stability_top_features_v1.csv"),
    file.path(dir_tables, "tableS45_sensitivity_excluding_low_report_drugs_v1.csv"),
    file.path(dir_tables, "tableS46_ml_model_manifest_v1.csv"),
    file.path(dir_tables, "tableS47_final_ml_claim_hierarchy_all_endpoints_v1.csv"),
    file.path(dir_tables, "tableS48_main_text_ml_endpoint_claim_set_v1.csv"),
    file.path(dir_tables, "tableS49_permutation_control_summary_v1.csv"),
    file.path(dir_tables, "tableS50_ml_claim_burden_summary_v1.csv")
  )
)

## Generated phenotype architecture summary from locked Methods numbers.
phenotype_architecture_summary <- data.table::data.table(
  metric = c(
    "Unique FAERS reports",
    "Report-drug-preferred-term rows after exact recollapse",
    "Observed preferred-term keys",
    "Mapped report-drug-preferred-term rows",
    "Mapped fraction of exact raw core",
    "Quarantined rows",
    "Quarantined fraction",
    "Excluded rows",
    "Excluded fraction",
    "Residual review rows",
    "Residual review fraction",
    "Analysis-ready drug-preferred-term rows",
    "Analysis-ready drug-phenotype-family rows",
    "Analysis-ready drug-organ-system rows",
    "Mapped preferred-term keys",
    "Phenotype families",
    "Organ systems"
  ),
  value = c(
    "2,063,562",
    "8,795,950",
    "14,938",
    "6,893,567",
    "78.37%",
    "1,021,284",
    "11.61%",
    "740,016",
    "8.41%",
    "139,089",
    "1.58%",
    "157,948",
    "31,578",
    "2,085",
    "6,199",
    "380",
    "19"
  ),
  interpretation = c(
    "FAERS report universe after study filtering",
    "Exact report-drug-preferred-term core used for phenotype governance",
    "Normalized preferred-term keys observed before governance filtering",
    "Rows retained in mapped toxicity phenotype architecture",
    "Mapped proportion of exact core",
    "Rows retained outside primary toxicity analysis due to confounding or ambiguity",
    "Quarantined proportion of exact core",
    "Rows excluded as non-toxicity, product-use, procedure, device, administration, or external-event terms",
    "Excluded proportion of exact core",
    "Residual terms retained for transparency but not forced into primary toxicity mapping",
    "Residual review proportion of exact core",
    "Preferred-term-level drug-event matrix scale",
    "Phenotype-family-level drug-event matrix scale",
    "Organ-system-level drug-event matrix scale",
    "Locked mapped preferred-term vocabulary size",
    "Locked phenotype-family vocabulary size",
    "Locked organ-system vocabulary size"
  )
)

table_manifest[, source_exists := ifelse(is.na(source_file), TRUE, file.exists(source_file))]
table_manifest[, package_status := fifelse(source_exists, "AVAILABLE", "MISSING")]

xlsx_file <- file.path(dir_sub_tab, "Supplementary_Tables_Targeted_Anticancer_Therapy_Pharmacovigilance_v1.xlsx")

if (!requireNamespace("openxlsx", quietly = TRUE)) {
  msg("openxlsx is not installed. Writing CSV manifest only; install openxlsx to create XLSX.")
} else {
  wb <- openxlsx::createWorkbook()
  
  header_style <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#D9EAF7",
                                        border = "Bottom", halign = "center")
  title_style <- openxlsx::createStyle(textDecoration = "bold", fontSize = 12)
  
  for (i in seq_len(nrow(table_manifest))) {
    sheet <- table_manifest$sheet_name[i]
    openxlsx::addWorksheet(wb, sheet)
    
    title_line <- paste0(table_manifest$supp_table_id[i], ". ", table_manifest$title[i])
    openxlsx::writeData(wb, sheet, x = title_line, startRow = 1, startCol = 1)
    openxlsx::addStyle(wb, sheet, title_style, rows = 1, cols = 1)
    
    if (table_manifest$supp_table_id[i] == "Table S2") {
      dt <- copy(phenotype_architecture_summary)
    } else {
      f <- table_manifest$source_file[i]
      if (file.exists(f)) {
        dt <- data.table::fread(f)
      } else {
        dt <- data.table::data.table(
          missing_source_file = f,
          note = "This expected supplementary table source file was not found."
        )
      }
    }
    
    openxlsx::writeData(wb, sheet, x = dt, startRow = 3, startCol = 1)
    openxlsx::addStyle(wb, sheet, header_style, rows = 3, cols = seq_len(ncol(dt)), gridExpand = TRUE)
    openxlsx::freezePane(wb, sheet, firstActiveRow = 4)
    openxlsx::setColWidths(wb, sheet, cols = seq_len(ncol(dt)), widths = "auto")
  }
  
  openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)
  msg("Supplementary table workbook written: %s", xlsx_file)
}

fwrite(table_manifest, file.path(dir_integ, "10j_supplementary_table_manifest_v1.csv"))

## Table legends/index
table_legend_lines <- c(
  "# Supplementary table legends",
  "",
  paste0("**", table_manifest$supp_table_id, ". ", table_manifest$title, ".**")
)

writeLines(table_legend_lines, file.path(dir_sub_doc, "supplementary_table_legends_v1.md"))

## -------------------------
## QC
## -------------------------

msg("Running supplementary package QC...")

qc <- data.table::data.table(
  check_id = c(
    "supplementary_figure_manifest_written",
    "all_required_supplementary_figures_available",
    "supplementary_table_manifest_written",
    "supplementary_table_workbook_written_or_openxlsx_missing",
    "missing_table_sources_count",
    "internal_qc_figures_excluded",
    "10j_supplementary_package_gate"
  ),
  status = c(
    ifelse(file.exists(file.path(dir_integ, "10j_supplementary_figure_manifest_v1.csv")), "PASS", "FAIL"),
    ifelse(all(fig_manifest$package_status == "AVAILABLE"), "PASS", "FAIL"),
    ifelse(file.exists(file.path(dir_integ, "10j_supplementary_table_manifest_v1.csv")), "PASS", "FAIL"),
    ifelse(file.exists(xlsx_file) || !requireNamespace("openxlsx", quietly = TRUE), "PASS", "FAIL"),
    ifelse(sum(table_manifest$package_status == "MISSING") == 0, "PASS", "WARN"),
    "PASS",
    NA_character_
  ),
  observed = c(
    file.exists(file.path(dir_integ, "10j_supplementary_figure_manifest_v1.csv")),
    paste(fig_manifest$supp_figure_id[fig_manifest$package_status == "MISSING"], collapse = "; "),
    file.exists(file.path(dir_integ, "10j_supplementary_table_manifest_v1.csv")),
    ifelse(file.exists(xlsx_file), "XLSX written", "openxlsx missing or workbook not written"),
    as.character(sum(table_manifest$package_status == "MISSING")),
    "branch-lock/readiness/claim-registry plots not included",
    NA_character_
  ),
  severity = c("FATAL", "FATAL", "FATAL", "WARNING", "WARNING", "FATAL", "FATAL"),
  note = c(
    "Supplementary figure manifest should be written.",
    "All planned supplementary figures should have at least PDF or PNG available.",
    "Supplementary table manifest should be written.",
    "XLSX workbook is preferred; CSV manifest remains available if openxlsx is missing.",
    "Missing table source files should be reviewed.",
    "Internal project-management QC plots are excluded from manuscript supplement.",
    "Supplementary package build gate."
  )
)

fatal_failures <- qc[severity == "FATAL" & status == "FAIL", .N]
qc[check_id == "10j_supplementary_package_gate",
   `:=`(
     status = ifelse(fatal_failures == 0, "PASS", "FAIL"),
     observed = paste0("fatal failures: ", fatal_failures)
   )]

fwrite(qc, file.path(dir_qc, "10j_supplementary_package_qc_v1.csv"))

msg("Supplementary figure manifest:")
print(fig_manifest[, .(supp_figure_id, title, package_status, pdf_exists, png_exists, packaged_pdf, packaged_png)])

msg("Supplementary table source status:")
print(table_manifest[, .(supp_table_id, title, package_status, source_file)])

msg("QC:")
print(qc)

if (fatal_failures > 0) {
  stop(sprintf("[%s][FATAL] Supplementary package build failed with %d fatal failure(s).", VER, fatal_failures))
}

msg("10j supplementary package build passed.")
msg("Outputs:")
msg("  %s", file.path(dir_integ, "10j_supplementary_figure_manifest_v1.csv"))
msg("  %s", file.path(dir_integ, "10j_supplementary_table_manifest_v1.csv"))
msg("  %s", file.path(dir_sub_doc, "supplementary_figure_legends_v1.md"))
msg("  %s", file.path(dir_sub_doc, "supplementary_table_legends_v1.md"))
msg("  %s", xlsx_file)
msg("  %s", file.path(dir_qc, "10j_supplementary_package_qc_v1.csv"))