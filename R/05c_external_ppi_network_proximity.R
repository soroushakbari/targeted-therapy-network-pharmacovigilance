# ============================================================
# 07c_external_ppi_network_proximity_v1.R
# Project: Anticancer Drug Toxicity Prediction
# Version: 07c-v1.0
#
# Purpose:
#   Add an external PPI/network-proximity layer to the repaired
#   07a seed mapping and refined 07b bridge prioritization.
#
# What this script does:
#   1. Loads 07a seed dictionaries and 07b-review bridge outputs.
#   2. Searches for a local external PPI edge list.
#   3. If no PPI exists, writes import templates and stops cleanly.
#   4. If PPI exists, computes class-toxicity-axis network proximity:
#        - seed coverage in PPI
#        - direct seed overlap
#        - direct PPI inter-set edges
#        - mean minimum shortest-path distance
#        - degree-bin matched randomization
#        - empirical p-values, z-scores, and BH-FDR
#   5. Integrates PPI support with 07b bridge categories.
#   6. Exports manuscript tables, draft figures, and Cytoscape files.
#
# Expected local PPI file:
#   Preferred:
#     data/raw/external_networks/ppi_edges_symbol_v1.csv
#
#   Required columns:
#     gene_a, gene_b
#
#   Optional columns:
#     source, score
#
#   TSV is also accepted:
#     data/raw/external_networks/ppi_edges_symbol_v1.tsv
#
# Guardrail:
#   07c is computational network-proximity prioritization.
#   It is NOT experimental validation and does NOT prove causality.
# ============================================================

options(stringsAsFactors = FALSE)
options(scipen = 999)

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required before running 07c.", call. = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required before running 07c.", call. = FALSE)
  }
  
  library(data.table)
  library(ggplot2)
})

SCRIPT_ID <- "07c-v1.0"
PROJECT_ROOT <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

path <- function(...) file.path(PROJECT_ROOT, ...)

DIR_RAW_EXT <- path("data", "raw", "external_networks")
DIR_PROC    <- path("data", "processed", "network_medicine")
DIR_QC      <- path("results", "qc")
DIR_TABLES  <- path("results", "tables")
DIR_NET     <- path("results", "network_medicine")
DIR_FIG     <- path("results", "figures_main")
DIR_SUPPFIG <- path("results", "figures_supp")
DIR_DOCS    <- path("docs", "draft_text")

dir.create(DIR_RAW_EXT, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_PROC, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_QC, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_NET, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_SUPPFIG, recursive = TRUE, showWarnings = FALSE)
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

clean_gene <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y == "" | y == "NA" | is.na(y)] <- NA_character_
  y
}

as_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

as_bool <- function(x) {
  if (is.logical(x)) return(x)
  y <- tolower(trimws(as.character(x)))
  y %in% c("true", "t", "1", "yes", "y")
}

safe_median <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(stats::median(x, na.rm = TRUE))
}

safe_mean <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

safe_sd <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) <= 1L) return(NA_real_)
  as.numeric(stats::sd(x, na.rm = TRUE))
}

safe_max <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(max(x, na.rm = TRUE))
}

safe_min <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(min(x, na.rm = TRUE))
}

safe_quantile <- function(x, p) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(stats::quantile(x, p, na.rm = TRUE, names = FALSE))
}

fmt_num <- function(x, digits = 3) {
  x <- as_num(x)
  ifelse(is.na(x), "NA", format(round(x, digits), nsmall = digits, trim = TRUE))
}

collapse_clean <- function(x, sep = "; ") {
  y <- clean_chr(x)
  y <- y[!is.na(y) & nzchar(y) & toupper(y) != "NA"]
  y <- unique(y)
  if (length(y) == 0L) return(NA_character_)
  paste(sort(y), collapse = sep)
}

collapse_genes <- function(x, sep = "; ") {
  y <- clean_gene(x)
  y <- y[!is.na(y)]
  y <- unique(y)
  if (length(y) == 0L) return(NA_character_)
  paste(sort(y), collapse = sep)
}

split_genes <- function(x) {
  if (length(x) == 0L || is.na(x) || !nzchar(x)) return(character())
  y <- unlist(strsplit(as.character(x), ";\\s*"))
  y <- clean_gene(y)
  y <- y[!is.na(y)]
  unique(y)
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
# 2. Parameters
# -----------------------------

N_PERM <- as.integer(Sys.getenv("PPI_N_PERM", "500"))
if (is.na(N_PERM) || N_PERM < 100L) N_PERM <- 500L

RANDOM_SEED <- as.integer(Sys.getenv("PPI_RANDOM_SEED", "20260430"))
if (is.na(RANDOM_SEED)) RANDOM_SEED <- 20260430L

MIN_COVERAGE_FRACTION <- as.numeric(Sys.getenv("PPI_MIN_COVERAGE_FRACTION", "0.50"))
if (is.na(MIN_COVERAGE_FRACTION) || MIN_COVERAGE_FRACTION <= 0 || MIN_COVERAGE_FRACTION > 1) {
  MIN_COVERAGE_FRACTION <- 0.50
}

PPI_MIN_SCORE_ENV <- Sys.getenv("PPI_MIN_SCORE", "")
PPI_MIN_SCORE <- suppressWarnings(as.numeric(PPI_MIN_SCORE_ENV))
if (is.na(PPI_MIN_SCORE)) PPI_MIN_SCORE <- NA_real_

set.seed(RANDOM_SEED)

params <- data.table(
  parameter = c(
    "N_PERM",
    "RANDOM_SEED",
    "MIN_COVERAGE_FRACTION",
    "PPI_MIN_SCORE"
  ),
  value = c(
    as.character(N_PERM),
    as.character(RANDOM_SEED),
    as.character(MIN_COVERAGE_FRACTION),
    ifelse(is.na(PPI_MIN_SCORE), "not_applied", as.character(PPI_MIN_SCORE))
  )
)

fwrite(params, file.path(DIR_QC, "07c_parameter_audit_v1.csv"), na = "")

# -----------------------------
# 3. Input manifest for 07a/07b outputs
# -----------------------------

files_required <- data.table(
  file_role = c(
    "07a_target_seed_dictionary",
    "07a_toxicity_axis_seed_dictionary",
    "07b_all_annotated_bridges",
    "07b_review_refined_module_dotmap",
    "07b_review_class_07c_decision",
    "07b_review_refined_gene_set",
    "07b_review_qc",
    "07b_07c_decision_summary"
  ),
  file_path = c(
    file.path(DIR_NET, "07a_target_class_gene_seed_dictionary_v1.csv"),
    file.path(DIR_NET, "07a_toxicity_axis_gene_seed_dictionary_v1.csv"),
    file.path(DIR_NET, "07b_all_mechanistic_bridges_annotated_v1.csv"),
    file.path(DIR_NET, "07b_review_refined_fig5_module_dotmap_long_v1.csv"),
    file.path(DIR_NET, "07b_review_class_07c_need_decision_v1.csv"),
    file.path(DIR_NET, "07b_review_refined_gene_set_for_fig6_v1.csv"),
    file.path(DIR_QC, "07b_review_refine_network_figures_qc_v1.csv"),
    file.path(DIR_QC, "07b_review_07c_decision_summary_v1.csv")
  )
)

files_required[, exists := file.exists(file_path)]
fwrite(files_required, file.path(DIR_QC, "07c_required_input_file_manifest_v1.csv"), na = "")

missing_required <- files_required[exists == FALSE]

if (nrow(missing_required) > 0L) {
  add_qc(
    "required_07a_07b_inputs_exist",
    "FAIL",
    paste(missing_required$file_role, collapse = "; "),
    "all required 07a/07b-review files exist",
    "FATAL",
    "07c requires repaired 07a and reviewed 07b outputs."
  )
  fwrite(qc_log, file.path(DIR_QC, "07c_external_ppi_network_proximity_qc_v1.csv"), na = "")
  fatal("Missing required upstream files. See results/qc/07c_required_input_file_manifest_v1.csv")
}

add_qc(
  "required_07a_07b_inputs_exist",
  "PASS",
  nrow(files_required),
  nrow(files_required),
  "FATAL",
  "All upstream files found."
)

# -----------------------------
# 4. PPI import template and discovery
# -----------------------------

ppi_candidates <- data.table(
  file_role = c(
    "preferred_symbol_ppi_csv",
    "preferred_symbol_ppi_tsv",
    "custom_symbol_ppi_csv",
    "custom_symbol_ppi_tsv",
    "string_symbol_ppi_csv",
    "string_symbol_ppi_tsv",
    "biogrid_symbol_ppi_csv",
    "biogrid_symbol_ppi_tsv"
  ),
  file_path = c(
    file.path(DIR_RAW_EXT, "ppi_edges_symbol_v1.csv"),
    file.path(DIR_RAW_EXT, "ppi_edges_symbol_v1.tsv"),
    file.path(DIR_RAW_EXT, "custom_ppi_edges_symbol_v1.csv"),
    file.path(DIR_RAW_EXT, "custom_ppi_edges_symbol_v1.tsv"),
    file.path(DIR_RAW_EXT, "string_edges_symbol_v1.csv"),
    file.path(DIR_RAW_EXT, "string_edges_symbol_v1.tsv"),
    file.path(DIR_RAW_EXT, "biogrid_edges_symbol_v1.csv"),
    file.path(DIR_RAW_EXT, "biogrid_edges_symbol_v1.tsv")
  )
)

ppi_candidates[, exists := file.exists(file_path)]
fwrite(ppi_candidates, file.path(DIR_QC, "07c_ppi_candidate_file_manifest_v1.csv"), na = "")

ppi_file <- ppi_candidates[exists == TRUE, file_path][1]

template_file <- file.path(DIR_RAW_EXT, "ppi_edges_symbol_v1_TEMPLATE.csv")
template_dt <- data.table(
  gene_a = c("TP53", "EGFR", "KDR"),
  gene_b = c("MDM2", "ERBB2", "VEGFA"),
  source = c("example_only", "example_only", "example_only"),
  score = c(999, 999, 999)
)
fwrite(template_dt, template_file, na = "")

ppi_readme <- c(
  "# External PPI input required for 07c",
  "",
  "07c requires a local human PPI/network edge list with gene symbols.",
  "",
  "Preferred file path:",
  "",
  "`data/raw/external_networks/ppi_edges_symbol_v1.csv`",
  "",
  "Required columns:",
  "",
  "- `gene_a`",
  "- `gene_b`",
  "",
  "Optional columns:",
  "",
  "- `source`",
  "- `score`",
  "",
  "Accepted alternative filenames:",
  "",
  "- `custom_ppi_edges_symbol_v1.csv` or `.tsv`",
  "- `string_edges_symbol_v1.csv` or `.tsv`",
  "- `biogrid_edges_symbol_v1.csv` or `.tsv`",
  "",
  "Important:",
  "",
  "The file must already use gene symbols, not STRING protein IDs. If you use STRING, map proteins to preferred gene names first.",
  "",
  "After placing the PPI file, rerun:",
  "",
  "`source(\"D:/Research/My Articles/Anticancer Drug Toxicity Prediction/code/R/07c_external_ppi_network_proximity_v1.R\")`",
  "",
  "This script intentionally stops if no external PPI file is found. Do not fake this layer with the curated seed-overlap network."
)

writeLines(ppi_readme, file.path(DIR_RAW_EXT, "README_external_ppi_input_for_07c.md"))

if (is.na(ppi_file) || length(ppi_file) == 0L) {
  add_qc(
    "external_ppi_file_present",
    "FAIL",
    "no local PPI file found",
    "one accepted PPI edge list in data/raw/external_networks",
    "FATAL",
    "07c cannot be run honestly without an external PPI/network resource."
  )
  
  fwrite(qc_log, file.path(DIR_QC, "07c_external_ppi_network_proximity_qc_v1.csv"), na = "")
  
  msg("No external PPI file found.")
  msg("Template written: %s", template_file)
  msg("README written: %s", file.path(DIR_RAW_EXT, "README_external_ppi_input_for_07c.md"))
  fatal("External PPI file is required for 07c. Add a symbol-level PPI edge list and rerun.")
}

add_qc(
  "external_ppi_file_present",
  "PASS",
  ppi_file,
  "accepted local PPI edge list",
  "FATAL",
  "External PPI file found."
)

# -----------------------------
# 5. Load upstream outputs
# -----------------------------

msg("Loading upstream seed and bridge outputs...")

target_seed <- safe_read(file.path(DIR_NET, "07a_target_class_gene_seed_dictionary_v1.csv"))
tox_seed <- safe_read(file.path(DIR_NET, "07a_toxicity_axis_gene_seed_dictionary_v1.csv"))
bridge <- safe_read(file.path(DIR_NET, "07b_all_mechanistic_bridges_annotated_v1.csv"))
module_long <- safe_read(file.path(DIR_NET, "07b_review_refined_fig5_module_dotmap_long_v1.csv"))
class_07c_decision <- safe_read(file.path(DIR_NET, "07b_review_class_07c_need_decision_v1.csv"))
refined_gene_set <- safe_read(file.path(DIR_NET, "07b_review_refined_gene_set_for_fig6_v1.csv"))
qc_07b_review <- safe_read(file.path(DIR_QC, "07b_review_refine_network_figures_qc_v1.csv"))
decision_07c <- safe_read(file.path(DIR_QC, "07b_review_07c_decision_summary_v1.csv"))

msg("Loaded target seed rows: %s", format(nrow(target_seed), big.mark = ","))
msg("Loaded toxicity seed rows: %s", format(nrow(tox_seed), big.mark = ","))
msg("Loaded bridge rows: %s", format(nrow(bridge), big.mark = ","))
msg("Loaded class-axis module rows: %s", format(nrow(module_long), big.mark = ","))

if (!all(c("status", "severity") %in% names(qc_07b_review))) {
  fatal("07b-review QC lacks expected columns: status, severity")
}

fatal_07b_review <- qc_07b_review[toupper(status) == "FAIL" & toupper(severity) == "FATAL"]

add_qc(
  "07b_review_fatal_failures",
  ifelse(nrow(fatal_07b_review) == 0L, "PASS", "FAIL"),
  nrow(fatal_07b_review),
  0,
  "FATAL",
  "07b review must have no fatal failures before 07c."
)

# -----------------------------
# 6. Validate upstream columns
# -----------------------------

required_target_seed <- c("target_class", "gene_symbol")
required_tox_seed <- c("toxicity_axis", "gene_symbol")
required_module <- c(
  "target_class",
  "target_class_label",
  "toxicity_axis",
  "toxicity_axis_label",
  "max_network_bridge_score",
  "max_direct_overlap_n",
  "n_features",
  "n_direct_features",
  "n_expected_axis",
  "n_cross_axis",
  "n_external_needed",
  "top_feature",
  "top_overlap_genes"
)
required_bridge <- c(
  "target_class",
  "target_class_label",
  "toxicity_axis",
  "toxicity_axis_label",
  "feature_label",
  "event_key",
  "network_bridge_score",
  "mechanistic_caution_flag",
  "mechanism_priority_tier",
  "direct_overlap_n",
  "direct_overlap_genes"
)

missing_target <- setdiff(required_target_seed, names(target_seed))
missing_tox <- setdiff(required_tox_seed, names(tox_seed))
missing_module <- setdiff(required_module, names(module_long))
missing_bridge <- setdiff(required_bridge, names(bridge))

if (length(missing_target) > 0L) {
  diag_file <- write_diag(data.table(missing_col = missing_target), "07c_target_seed_missing_columns_v1.csv")
  fatal("Target seed dictionary missing required columns. Diagnostic: %s", diag_file)
}

if (length(missing_tox) > 0L) {
  diag_file <- write_diag(data.table(missing_col = missing_tox), "07c_toxicity_seed_missing_columns_v1.csv")
  fatal("Toxicity seed dictionary missing required columns. Diagnostic: %s", diag_file)
}

if (length(missing_module) > 0L) {
  diag_file <- write_diag(data.table(missing_col = missing_module), "07c_module_matrix_missing_columns_v1.csv")
  fatal("07b module matrix missing required columns. Diagnostic: %s", diag_file)
}

if (length(missing_bridge) > 0L) {
  diag_file <- write_diag(data.table(missing_col = missing_bridge), "07c_bridge_missing_columns_v1.csv")
  fatal("07b bridge table missing required columns. Diagnostic: %s", diag_file)
}

# -----------------------------
# 7. Standardize seed/bridge inputs
# -----------------------------

target_seed[, target_class := clean_chr(target_class)]
target_seed[, gene_symbol := clean_gene(gene_symbol)]
target_seed <- unique(target_seed[!is.na(target_class) & !is.na(gene_symbol)])

tox_seed[, toxicity_axis := clean_chr(toxicity_axis)]
tox_seed[, gene_symbol := clean_gene(gene_symbol)]
tox_seed <- unique(tox_seed[!is.na(toxicity_axis) & !is.na(gene_symbol)])

for (cc in names(module_long)) {
  if (is.character(module_long[[cc]])) module_long[, (cc) := clean_chr(get(cc))]
}

module_numeric <- c(
  "max_network_bridge_score",
  "max_direct_overlap_n",
  "n_features",
  "n_direct_features",
  "n_expected_axis",
  "n_cross_axis",
  "n_external_needed"
)
for (cc in intersect(module_numeric, names(module_long))) {
  module_long[, (cc) := as_num(get(cc))]
}

for (cc in names(bridge)) {
  if (is.character(bridge[[cc]])) bridge[, (cc) := clean_chr(get(cc))]
}

bridge_numeric <- c("network_bridge_score", "direct_overlap_n")
for (cc in intersect(bridge_numeric, names(bridge))) {
  bridge[, (cc) := as_num(get(cc))]
}

# -----------------------------
# 8. Load and normalize PPI edge list
# -----------------------------

msg("Loading external PPI file: %s", ppi_file)

ppi_raw <- safe_read(ppi_file)

original_ppi_cols <- names(ppi_raw)
names_lower <- tolower(names(ppi_raw))
setnames(ppi_raw, old = names(ppi_raw), new = names_lower)

gene_pair_candidates <- list(
  c("gene_a", "gene_b"),
  c("gene1", "gene2"),
  c("symbol_a", "symbol_b"),
  c("symbol1", "symbol2"),
  c("protein_a", "protein_b"),
  c("protein1", "protein2"),
  c("node_a", "node_b"),
  c("from", "to"),
  c("source_gene", "target_gene"),
  c("preferredname_a", "preferredname_b")
)

gene_cols <- NULL
for (pair in gene_pair_candidates) {
  if (all(pair %in% names(ppi_raw))) {
    gene_cols <- pair
    break
  }
}

if (is.null(gene_cols)) {
  diag_file <- write_diag(
    data.table(available_columns_original = original_ppi_cols),
    "07c_ppi_missing_gene_pair_columns_v1.csv"
  )
  fatal("PPI file lacks detectable gene-pair columns. Diagnostic: %s", diag_file)
}

score_col_candidates <- c("score", "combined_score", "interaction_score", "confidence", "weight")
score_col <- score_col_candidates[score_col_candidates %in% names(ppi_raw)][1]
if (length(score_col) == 0L || is.na(score_col)) score_col <- NA_character_

source_col_candidates <- c("source", "database", "resource", "evidence")
source_col <- source_col_candidates[source_col_candidates %in% names(ppi_raw)][1]
if (length(source_col) == 0L || is.na(source_col)) source_col <- NA_character_

ppi <- data.table(
  gene_a = clean_gene(ppi_raw[[gene_cols[1]]]),
  gene_b = clean_gene(ppi_raw[[gene_cols[2]]])
)

if (!is.na(score_col)) {
  ppi[, score := as_num(ppi_raw[[score_col]])]
} else {
  ppi[, score := NA_real_]
}

if (!is.na(source_col)) {
  ppi[, source := clean_chr(ppi_raw[[source_col]])]
} else {
  ppi[, source := basename(ppi_file)]
}

ppi <- ppi[
  !is.na(gene_a) &
    !is.na(gene_b) &
    gene_a != gene_b
]

if (!is.na(PPI_MIN_SCORE) && "score" %in% names(ppi)) {
  ppi <- ppi[is.na(score) | score >= PPI_MIN_SCORE]
}

# Canonical undirected ordering
ppi[, gene_min := pmin(gene_a, gene_b)]
ppi[, gene_max := pmax(gene_a, gene_b)]

ppi_clean <- ppi[
  ,
  .(
    score = if (all(is.na(score))) NA_real_ else max(score, na.rm = TRUE),
    source = collapse_clean(source)
  ),
  by = .(gene_a = gene_min, gene_b = gene_max)
]

ppi_clean <- ppi_clean[!is.na(gene_a) & !is.na(gene_b) & gene_a != gene_b]

if (nrow(ppi_clean) == 0L) {
  fatal("PPI edge list is empty after cleaning/filtering.")
}

fwrite(ppi_clean, file.path(DIR_PROC, "07c_clean_external_ppi_edges_symbol_v1.csv"), na = "")

ppi_resource_audit <- data.table(
  metric = c(
    "ppi_file",
    "raw_rows",
    "clean_edges",
    "unique_genes",
    "gene_column_a",
    "gene_column_b",
    "score_column",
    "source_column",
    "ppi_min_score_filter"
  ),
  value = c(
    ppi_file,
    as.character(nrow(ppi_raw)),
    as.character(nrow(ppi_clean)),
    as.character(uniqueN(c(ppi_clean$gene_a, ppi_clean$gene_b))),
    gene_cols[1],
    gene_cols[2],
    ifelse(is.na(score_col), "none", score_col),
    ifelse(is.na(source_col), "none", source_col),
    ifelse(is.na(PPI_MIN_SCORE), "not_applied", as.character(PPI_MIN_SCORE))
  )
)

fwrite(ppi_resource_audit, file.path(DIR_QC, "07c_ppi_resource_audit_v1.csv"), na = "")

add_qc(
  "ppi_clean_edges_nonempty",
  ifelse(nrow(ppi_clean) > 0L, "PASS", "FAIL"),
  nrow(ppi_clean),
  ">0",
  "FATAL",
  "Cleaned external PPI edge list must not be empty."
)

add_qc(
  "ppi_unique_genes_reasonable",
  ifelse(uniqueN(c(ppi_clean$gene_a, ppi_clean$gene_b)) >= 100L, "PASS", "WARN"),
  uniqueN(c(ppi_clean$gene_a, ppi_clean$gene_b)),
  ">=100 preferred",
  "WARNING",
  "Small networks may produce unstable proximity estimates."
)

# -----------------------------
# 9. Build igraph object
# -----------------------------

if (!requireNamespace("igraph", quietly = TRUE)) {
  add_qc(
    "igraph_available",
    "FAIL",
    "not installed",
    "installed",
    "FATAL",
    "igraph is required for shortest-path network proximity."
  )
  fwrite(qc_log, file.path(DIR_QC, "07c_external_ppi_network_proximity_qc_v1.csv"), na = "")
  fatal("Package 'igraph' is required. Install it, then rerun 07c.")
}

suppressPackageStartupMessages(library(igraph))

msg("Building igraph object from cleaned PPI edges...")

edge_df <- ppi_clean[, .(
  from = gene_a,
  to = gene_b,
  score = score,
  source = source
)]

g <- graph_from_data_frame(edge_df, directed = FALSE)
g <- simplify(
  g,
  remove.multiple = TRUE,
  remove.loops = TRUE,
  edge.attr.comb = list(
    score = function(x) suppressWarnings(max(as.numeric(x), na.rm = TRUE)),
    source = function(x) paste(sort(unique(na.omit(as.character(x)))), collapse = "; "),
    "ignore"
  )
)

network_genes <- V(g)$name
degree_vec <- degree(g)
names(degree_vec) <- network_genes

degree_breaks <- unique(stats::quantile(degree_vec, probs = seq(0, 1, by = 0.10), na.rm = TRUE, names = FALSE))
if (length(degree_breaks) < 3L) {
  degree_bin <- rep(1L, length(degree_vec))
  names(degree_bin) <- names(degree_vec)
} else {
  degree_bin <- cut(
    degree_vec,
    breaks = degree_breaks,
    include.lowest = TRUE,
    labels = FALSE
  )
  degree_bin[is.na(degree_bin)] <- 1L
  names(degree_bin) <- names(degree_vec)
}

network_summary <- data.table(
  metric = c(
    "n_vertices",
    "n_edges",
    "median_degree",
    "max_degree",
    "n_connected_components",
    "largest_component_vertices"
  ),
  value = c(
    as.character(vcount(g)),
    as.character(ecount(g)),
    fmt_num(stats::median(degree_vec), 2),
    as.character(max(degree_vec)),
    as.character(components(g)$no),
    as.character(max(components(g)$csize))
  )
)

fwrite(network_summary, file.path(DIR_QC, "07c_ppi_network_summary_v1.csv"), na = "")

# -----------------------------
# 10. Seed coverage audit
# -----------------------------

target_sets <- target_seed[
  ,
  .(
    target_seed_genes = list(unique(gene_symbol)),
    target_seed_gene_string = collapse_genes(gene_symbol),
    n_target_seed_genes = uniqueN(gene_symbol)
  ),
  by = target_class
]

tox_sets <- tox_seed[
  ,
  .(
    toxicity_seed_genes = list(unique(gene_symbol)),
    toxicity_seed_gene_string = collapse_genes(gene_symbol),
    n_toxicity_seed_genes = uniqueN(gene_symbol)
  ),
  by = toxicity_axis
]

target_coverage <- target_seed[
  ,
  .(
    n_seed_genes = uniqueN(gene_symbol),
    n_seed_genes_in_ppi = uniqueN(gene_symbol[gene_symbol %in% network_genes]),
    seed_genes_in_ppi = collapse_genes(gene_symbol[gene_symbol %in% network_genes]),
    seed_genes_missing_ppi = collapse_genes(setdiff(unique(gene_symbol), network_genes))
  ),
  by = target_class
]

target_coverage[, coverage_fraction := round(n_seed_genes_in_ppi / pmax(n_seed_genes, 1), 4)]

tox_coverage <- tox_seed[
  ,
  .(
    n_seed_genes = uniqueN(gene_symbol),
    n_seed_genes_in_ppi = uniqueN(gene_symbol[gene_symbol %in% network_genes]),
    seed_genes_in_ppi = collapse_genes(gene_symbol[gene_symbol %in% network_genes]),
    seed_genes_missing_ppi = collapse_genes(setdiff(unique(gene_symbol), network_genes))
  ),
  by = toxicity_axis
]

tox_coverage[, coverage_fraction := round(n_seed_genes_in_ppi / pmax(n_seed_genes, 1), 4)]

fwrite(target_coverage, file.path(DIR_QC, "07c_target_seed_ppi_coverage_v1.csv"), na = "")
fwrite(tox_coverage, file.path(DIR_QC, "07c_toxicity_seed_ppi_coverage_v1.csv"), na = "")

add_qc(
  "target_seed_median_coverage",
  ifelse(safe_median(target_coverage$coverage_fraction) >= MIN_COVERAGE_FRACTION, "PASS", "WARN"),
  fmt_num(safe_median(target_coverage$coverage_fraction), 3),
  paste0(">=", MIN_COVERAGE_FRACTION),
  "WARNING",
  "Low target-seed PPI coverage weakens proximity interpretation."
)

add_qc(
  "toxicity_seed_median_coverage",
  ifelse(safe_median(tox_coverage$coverage_fraction) >= MIN_COVERAGE_FRACTION, "PASS", "WARN"),
  fmt_num(safe_median(tox_coverage$coverage_fraction), 3),
  paste0(">=", MIN_COVERAGE_FRACTION),
  "WARNING",
  "Low toxicity-seed PPI coverage weakens proximity interpretation."
)

# -----------------------------
# 11. Network proximity functions
# -----------------------------

mean_min_distance <- function(set_a, set_b, graph_obj, exclude_overlap = TRUE) {
  a <- intersect(clean_gene(set_a), V(graph_obj)$name)
  b <- intersect(clean_gene(set_b), V(graph_obj)$name)
  
  a <- unique(a[!is.na(a)])
  b <- unique(b[!is.na(b)])
  
  if (exclude_overlap) {
    ov <- intersect(a, b)
    a <- setdiff(a, ov)
    b <- setdiff(b, ov)
  }
  
  if (length(a) == 0L || length(b) == 0L) {
    return(NA_real_)
  }
  
  d <- suppressWarnings(igraph::distances(graph_obj, v = a, to = b, mode = "all"))
  if (length(d) == 0L) return(NA_real_)
  
  d[!is.finite(d)] <- NA_real_
  
  row_min <- suppressWarnings(apply(d, 1, function(z) {
    z <- z[is.finite(z)]
    if (length(z) == 0L) return(NA_real_)
    min(z)
  }))
  
  col_min <- suppressWarnings(apply(d, 2, function(z) {
    z <- z[is.finite(z)]
    if (length(z) == 0L) return(NA_real_)
    min(z)
  }))
  
  vals <- c(row_min, col_min)
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) return(NA_real_)
  as.numeric(mean(vals))
}

connected_pair_fraction <- function(set_a, set_b, graph_obj, exclude_overlap = TRUE) {
  a <- intersect(clean_gene(set_a), V(graph_obj)$name)
  b <- intersect(clean_gene(set_b), V(graph_obj)$name)
  
  a <- unique(a[!is.na(a)])
  b <- unique(b[!is.na(b)])
  
  if (exclude_overlap) {
    ov <- intersect(a, b)
    a <- setdiff(a, ov)
    b <- setdiff(b, ov)
  }
  
  if (length(a) == 0L || length(b) == 0L) return(NA_real_)
  
  d <- suppressWarnings(igraph::distances(graph_obj, v = a, to = b, mode = "all"))
  if (length(d) == 0L) return(NA_real_)
  
  as.numeric(mean(is.finite(d)))
}

count_interset_edges <- function(set_a, set_b, edge_dt, exclude_overlap = TRUE) {
  a <- clean_gene(set_a)
  b <- clean_gene(set_b)
  a <- unique(a[!is.na(a)])
  b <- unique(b[!is.na(b)])
  
  if (exclude_overlap) {
    ov <- intersect(a, b)
    a <- setdiff(a, ov)
    b <- setdiff(b, ov)
  }
  
  if (length(a) == 0L || length(b) == 0L) return(0L)
  
  as.integer(edge_dt[
    (gene_a %in% a & gene_b %in% b) |
      (gene_a %in% b & gene_b %in% a),
    .N
  ])
}

sample_degree_matched_set <- function(seed_genes, exclude_genes = character()) {
  seed <- intersect(clean_gene(seed_genes), names(degree_bin))
  seed <- unique(seed[!is.na(seed)])
  
  n <- length(seed)
  if (n == 0L) return(character())
  
  exclude_genes <- clean_gene(exclude_genes)
  exclude_genes <- exclude_genes[!is.na(exclude_genes)]
  
  sampled <- character()
  
  for (s in seed) {
    bin_s <- degree_bin[[s]]
    cand <- names(degree_bin)[
      degree_bin == bin_s &
        !(names(degree_bin) %in% c(sampled, exclude_genes))
    ]
    
    if (length(cand) == 0L) {
      cand <- names(degree_bin)[!(names(degree_bin) %in% c(sampled, exclude_genes))]
    }
    
    if (length(cand) == 0L) {
      cand <- names(degree_bin)
    }
    
    sampled <- c(sampled, sample(cand, 1))
  }
  
  sampled <- unique(sampled)
  
  if (length(sampled) < n) {
    remaining <- setdiff(names(degree_bin), c(sampled, exclude_genes))
    if (length(remaining) == 0L) remaining <- names(degree_bin)
    sampled <- unique(c(sampled, sample(remaining, n - length(sampled), replace = length(remaining) < (n - length(sampled)))))
  }
  
  sampled[seq_len(min(length(sampled), n))]
}

proximity_for_pair <- function(target_genes, toxicity_genes, pair_id = NA_character_) {
  t_all <- unique(clean_gene(target_genes))
  x_all <- unique(clean_gene(toxicity_genes))
  t_all <- t_all[!is.na(t_all)]
  x_all <- x_all[!is.na(x_all)]
  
  t_ppi <- intersect(t_all, network_genes)
  x_ppi <- intersect(x_all, network_genes)
  
  overlap <- intersect(t_all, x_all)
  overlap_ppi <- intersect(t_ppi, x_ppi)
  
  t_disjoint_ppi <- setdiff(t_ppi, overlap_ppi)
  x_disjoint_ppi <- setdiff(x_ppi, overlap_ppi)
  
  obs_dist <- mean_min_distance(t_ppi, x_ppi, g, exclude_overlap = TRUE)
  obs_conn_frac <- connected_pair_fraction(t_ppi, x_ppi, g, exclude_overlap = TRUE)
  obs_inter_edges <- count_interset_edges(t_ppi, x_ppi, ppi_clean, exclude_overlap = TRUE)
  
  can_randomize <- is.finite(obs_dist) &&
    !is.na(obs_dist) &&
    length(t_disjoint_ppi) >= 1L &&
    length(x_disjoint_ppi) >= 1L
  
  rand_dist <- rep(NA_real_, N_PERM)
  
  if (can_randomize) {
    for (ii in seq_len(N_PERM)) {
      r_t <- sample_degree_matched_set(t_disjoint_ppi)
      r_x <- sample_degree_matched_set(x_disjoint_ppi, exclude_genes = r_t)
      rand_dist[ii] <- mean_min_distance(r_t, r_x, g, exclude_overlap = FALSE)
    }
  }
  
  rand_finite <- rand_dist[is.finite(rand_dist)]
  
  rand_mean <- safe_mean(rand_finite)
  rand_sd <- safe_sd(rand_finite)
  
  proximity_z <- ifelse(
    is.finite(obs_dist) && is.finite(rand_mean) && is.finite(rand_sd) && rand_sd > 0,
    (obs_dist - rand_mean) / rand_sd,
    NA_real_
  )
  
  empirical_p_lower <- ifelse(
    is.finite(obs_dist) && length(rand_finite) >= 20L,
    (sum(rand_finite <= obs_dist) + 1) / (length(rand_finite) + 1),
    NA_real_
  )
  
  data.table(
    pair_id = pair_id,
    n_target_seed_genes = length(t_all),
    n_toxicity_seed_genes = length(x_all),
    n_target_seed_genes_in_ppi = length(t_ppi),
    n_toxicity_seed_genes_in_ppi = length(x_ppi),
    target_seed_ppi_coverage = round(length(t_ppi) / pmax(length(t_all), 1), 4),
    toxicity_seed_ppi_coverage = round(length(x_ppi) / pmax(length(x_all), 1), 4),
    direct_seed_overlap_n = length(overlap),
    direct_seed_overlap_ppi_n = length(overlap_ppi),
    direct_seed_overlap_genes = collapse_genes(overlap),
    target_genes_in_ppi = collapse_genes(t_ppi),
    toxicity_genes_in_ppi = collapse_genes(x_ppi),
    observed_interset_ppi_edges = obs_inter_edges,
    observed_connected_pair_fraction = round(obs_conn_frac, 4),
    observed_mean_min_distance = round(obs_dist, 4),
    random_mean_min_distance = round(rand_mean, 4),
    random_sd_min_distance = round(rand_sd, 4),
    proximity_z = round(proximity_z, 4),
    empirical_p_lower_distance = empirical_p_lower,
    n_random_permutations_requested = N_PERM,
    n_random_permutations_valid = length(rand_finite),
    randomization_status = ifelse(can_randomize, "completed", "not_run_insufficient_disjoint_ppi_coverage")
  )
}

# -----------------------------
# 12. Build class-axis proximity universe
# -----------------------------

msg("Building class-toxicity-axis proximity universe...")

pair_universe <- unique(module_long[, .(
  target_class,
  target_class_label,
  toxicity_axis,
  toxicity_axis_label,
  max_network_bridge_score,
  max_direct_overlap_n,
  n_features,
  n_direct_features,
  n_expected_axis,
  n_cross_axis,
  n_external_needed,
  top_feature,
  top_overlap_genes
)])

pair_universe[, pair_id := paste(target_class, toxicity_axis, sep = "__")]

pair_universe <- merge(
  pair_universe,
  target_sets,
  by = "target_class",
  all.x = TRUE,
  sort = FALSE
)

pair_universe <- merge(
  pair_universe,
  tox_sets,
  by = "toxicity_axis",
  all.x = TRUE,
  sort = FALSE
)

if (pair_universe[is.na(target_seed_gene_string) | is.na(toxicity_seed_gene_string), .N] > 0L) {
  diag_file <- write_diag(
    pair_universe[is.na(target_seed_gene_string) | is.na(toxicity_seed_gene_string)],
    "07c_pair_universe_missing_seed_sets_v1.csv"
  )
  fatal("Some class-axis pairs lack seed sets. Diagnostic: %s", diag_file)
}

# -----------------------------
# 13. Compute proximity
# -----------------------------

msg("Computing PPI network proximity with degree-bin matched randomization...")
msg("Permutation count per pair: %s", N_PERM)

proximity_list <- vector("list", nrow(pair_universe))

for (ii in seq_len(nrow(pair_universe))) {
  if (ii %% 5L == 0L || ii == 1L || ii == nrow(pair_universe)) {
    msg("Processing class-axis pair %s/%s: %s", ii, nrow(pair_universe), pair_universe$pair_id[ii])
  }
  
  proximity_list[[ii]] <- proximity_for_pair(
    target_genes = unlist(pair_universe$target_seed_genes[[ii]]),
    toxicity_genes = unlist(pair_universe$toxicity_seed_genes[[ii]]),
    pair_id = pair_universe$pair_id[ii]
  )
}

proximity_results <- rbindlist(proximity_list, use.names = TRUE, fill = TRUE)

network_proximity <- merge(
  pair_universe[
    ,
    .(
      pair_id,
      target_class,
      target_class_label,
      toxicity_axis,
      toxicity_axis_label,
      max_network_bridge_score,
      max_direct_overlap_n,
      n_features,
      n_direct_features,
      n_expected_axis,
      n_cross_axis,
      n_external_needed,
      top_feature,
      top_overlap_genes,
      target_seed_gene_string,
      toxicity_seed_gene_string
    )
  ],
  proximity_results,
  by = "pair_id",
  all.x = TRUE,
  sort = FALSE
)

network_proximity[, empirical_fdr_bh := p.adjust(empirical_p_lower_distance, method = "BH")]

network_proximity[, min_seed_coverage := pmin(target_seed_ppi_coverage, toxicity_seed_ppi_coverage)]

network_proximity[, ppi_support_tier := fcase(
  min_seed_coverage < MIN_COVERAGE_FRACTION, "PPI_U_low_seed_coverage",
  !is.na(empirical_fdr_bh) & empirical_fdr_bh <= 0.10 & !is.na(proximity_z) & proximity_z <= -1.00, "PPI_A_FDR_supported_proximity",
  !is.na(empirical_p_lower_distance) & empirical_p_lower_distance <= 0.05 & !is.na(proximity_z) & proximity_z < 0, "PPI_B_nominal_proximity",
  observed_interset_ppi_edges > 0, "PPI_C_direct_interset_edges_only",
  is.na(observed_mean_min_distance), "PPI_D_unconnected_or_unresolved",
  default = "PPI_E_no_positive_proximity_support"
)]

network_proximity[, network_interpretation_guardrail := fcase(
  ppi_support_tier == "PPI_A_FDR_supported_proximity", "network_proximity_supported_hypothesis_not_validation",
  ppi_support_tier == "PPI_B_nominal_proximity", "nominal_network_proximity_hypothesis",
  ppi_support_tier == "PPI_C_direct_interset_edges_only", "direct_ppi_edges_without_empirical_proximity_support",
  ppi_support_tier == "PPI_U_low_seed_coverage", "insufficient_ppi_coverage_for_strong_claim",
  default = "no_external_ppi_support_detected"
)]

network_proximity <- network_proximity[order(
  factor(
    ppi_support_tier,
    levels = c(
      "PPI_A_FDR_supported_proximity",
      "PPI_B_nominal_proximity",
      "PPI_C_direct_interset_edges_only",
      "PPI_E_no_positive_proximity_support",
      "PPI_D_unconnected_or_unresolved",
      "PPI_U_low_seed_coverage"
    )
  ),
  empirical_fdr_bh,
  proximity_z,
  -max_network_bridge_score
)]

fwrite(network_proximity, file.path(DIR_NET, "07c_class_axis_network_proximity_v1.csv"), na = "")

# -----------------------------
# 14. Integrate bridge-level 07b output with PPI support
# -----------------------------

msg("Integrating PPI support with 07b bridges...")

bridge[, pair_id := paste(target_class, toxicity_axis, sep = "__")]

bridge_integrated <- merge(
  bridge,
  network_proximity[
    ,
    .(
      pair_id,
      target_seed_ppi_coverage,
      toxicity_seed_ppi_coverage,
      min_seed_coverage,
      observed_interset_ppi_edges,
      observed_connected_pair_fraction,
      observed_mean_min_distance,
      random_mean_min_distance,
      proximity_z,
      empirical_p_lower_distance,
      empirical_fdr_bh,
      ppi_support_tier,
      network_interpretation_guardrail
    )
  ],
  by = "pair_id",
  all.x = TRUE,
  sort = FALSE
)

bridge_integrated[, integrated_network_priority := fcase(
  mechanism_priority_tier %in% c("Mechanism_A_core_seed_bridge", "Mechanism_B_supported_seed_bridge") &
    ppi_support_tier %in% c("PPI_A_FDR_supported_proximity", "PPI_B_nominal_proximity"),
  "Integrated_A_seed_and_ppi_supported",
  
  mechanism_priority_tier %in% c("Mechanism_A_core_seed_bridge", "Mechanism_B_supported_seed_bridge") &
    ppi_support_tier == "PPI_C_direct_interset_edges_only",
  "Integrated_B_seed_supported_ppi_edges",
  
  mechanistic_caution_flag %in% c("candidate_cross_axis_bridge", "candidate_pulmonary_vascular_bridge") &
    ppi_support_tier %in% c("PPI_A_FDR_supported_proximity", "PPI_B_nominal_proximity", "PPI_C_direct_interset_edges_only"),
  "Integrated_C_cross_axis_with_ppi_context",
  
  mechanistic_caution_flag == "no_direct_seed_overlap_requires_external_network" &
    ppi_support_tier %in% c("PPI_A_FDR_supported_proximity", "PPI_B_nominal_proximity", "PPI_C_direct_interset_edges_only"),
  "Integrated_D_external_context_rescued",
  
  ppi_support_tier == "PPI_U_low_seed_coverage",
  "Integrated_U_low_ppi_coverage",
  
  default = "Integrated_E_seed_only_or_no_ppi_support"
)]

bridge_integrated <- bridge_integrated[order(
  factor(
    integrated_network_priority,
    levels = c(
      "Integrated_A_seed_and_ppi_supported",
      "Integrated_B_seed_supported_ppi_edges",
      "Integrated_C_cross_axis_with_ppi_context",
      "Integrated_D_external_context_rescued",
      "Integrated_E_seed_only_or_no_ppi_support",
      "Integrated_U_low_ppi_coverage"
    )
  ),
  empirical_fdr_bh,
  proximity_z,
  -network_bridge_score
)]

fwrite(bridge_integrated, file.path(DIR_NET, "07c_bridge_network_proximity_integrated_v1.csv"), na = "")

ppi_supported_bridges <- bridge_integrated[
  integrated_network_priority %in% c(
    "Integrated_A_seed_and_ppi_supported",
    "Integrated_B_seed_supported_ppi_edges",
    "Integrated_C_cross_axis_with_ppi_context",
    "Integrated_D_external_context_rescued"
  )
]

external_resolved <- bridge_integrated[
  mechanistic_caution_flag == "no_direct_seed_overlap_requires_external_network",
  .(
    n_external_network_needed_bridges = .N,
    n_rescued_by_ppi_context = sum(
      integrated_network_priority == "Integrated_D_external_context_rescued",
      na.rm = TRUE
    ),
    n_low_coverage = sum(integrated_network_priority == "Integrated_U_low_ppi_coverage", na.rm = TRUE),
    n_unresolved = sum(
      integrated_network_priority %in% c("Integrated_E_seed_only_or_no_ppi_support"),
      na.rm = TRUE
    )
  )
]

if (nrow(external_resolved) == 0L) {
  external_resolved <- data.table(
    n_external_network_needed_bridges = 0L,
    n_rescued_by_ppi_context = 0L,
    n_low_coverage = 0L,
    n_unresolved = 0L
  )
}

external_resolved[, rescued_fraction := round(n_rescued_by_ppi_context / pmax(n_external_network_needed_bridges, 1), 4)]

fwrite(ppi_supported_bridges, file.path(DIR_NET, "07c_ppi_supported_candidate_bridges_v1.csv"), na = "")
fwrite(external_resolved, file.path(DIR_NET, "07c_external_network_needed_resolution_summary_v1.csv"), na = "")

# -----------------------------
# 15. Cytoscape subnetwork export
# -----------------------------

msg("Building Cytoscape-compatible PPI subnetwork exports...")

top_pairs_for_cytoscape <- network_proximity[
  ppi_support_tier %in% c(
    "PPI_A_FDR_supported_proximity",
    "PPI_B_nominal_proximity",
    "PPI_C_direct_interset_edges_only"
  )
][1:min(.N, 15)]

if (nrow(top_pairs_for_cytoscape) == 0L) {
  top_pairs_for_cytoscape <- network_proximity[1:min(.N, 10)]
}

cyto_gene_set <- unique(c(
  unlist(lapply(top_pairs_for_cytoscape$target_genes_in_ppi, split_genes)),
  unlist(lapply(top_pairs_for_cytoscape$toxicity_genes_in_ppi, split_genes)),
  unlist(lapply(top_pairs_for_cytoscape$direct_seed_overlap_genes, split_genes))
))

cyto_gene_set <- unique(cyto_gene_set[!is.na(cyto_gene_set)])

cyto_ppi_edges <- ppi_clean[
  gene_a %in% cyto_gene_set &
    gene_b %in% cyto_gene_set
]

cyto_class_nodes <- unique(top_pairs_for_cytoscape[, .(
  node_id = paste0("CLASS::", target_class),
  node_label = target_class_label,
  node_type = "target_class"
)])

cyto_axis_nodes <- unique(top_pairs_for_cytoscape[, .(
  node_id = paste0("AXIS::", toxicity_axis),
  node_label = toxicity_axis_label,
  node_type = "toxicity_axis"
)])

cyto_gene_nodes <- data.table(
  node_id = paste0("GENE::", cyto_gene_set),
  node_label = cyto_gene_set,
  node_type = "gene"
)

cyto_nodes <- rbindlist(
  list(cyto_class_nodes, cyto_axis_nodes, cyto_gene_nodes),
  use.names = TRUE,
  fill = TRUE
)

cyto_pair_edges <- top_pairs_for_cytoscape[
  ,
  .(
    source = paste0("CLASS::", target_class),
    target = paste0("AXIS::", toxicity_axis),
    edge_type = "class_axis_proximity",
    weight = ifelse(is.na(proximity_z), NA_real_, -proximity_z),
    ppi_support_tier,
    empirical_fdr_bh,
    proximity_z,
    observed_mean_min_distance
  )
]

cyto_gene_edges <- cyto_ppi_edges[
  ,
  .(
    source = paste0("GENE::", gene_a),
    target = paste0("GENE::", gene_b),
    edge_type = "external_ppi_edge",
    weight = score,
    ppi_support_tier = NA_character_,
    empirical_fdr_bh = NA_real_,
    proximity_z = NA_real_,
    observed_mean_min_distance = NA_real_
  )
]

cyto_edges <- rbindlist(
  list(cyto_pair_edges, cyto_gene_edges),
  use.names = TRUE,
  fill = TRUE
)

fwrite(cyto_nodes, file.path(DIR_NET, "07c_cytoscape_nodes_v1.csv"), na = "")
fwrite(cyto_edges, file.path(DIR_NET, "07c_cytoscape_edges_v1.csv"), na = "")

# -----------------------------
# 16. Tables for manuscript/supplement
# -----------------------------

msg("Writing manuscript/supplementary tables...")

fwrite(network_proximity, file.path(DIR_TABLES, "tableS23_class_axis_network_proximity_v1.csv"), na = "")
fwrite(bridge_integrated, file.path(DIR_TABLES, "tableS24_bridge_network_proximity_integrated_v1.csv"), na = "")
fwrite(ppi_supported_bridges, file.path(DIR_TABLES, "tableS25_ppi_supported_candidate_bridges_v1.csv"), na = "")
fwrite(ppi_resource_audit, file.path(DIR_TABLES, "tableS26_external_ppi_resource_audit_v1.csv"), na = "")
fwrite(target_coverage, file.path(DIR_TABLES, "tableS27_target_seed_ppi_coverage_v1.csv"), na = "")
fwrite(tox_coverage, file.path(DIR_TABLES, "tableS28_toxicity_seed_ppi_coverage_v1.csv"), na = "")

# -----------------------------
# 17. Figures
# -----------------------------

msg("Creating 07c draft figures...")

plot_prox <- copy(network_proximity)

class_order <- plot_prox[
  ,
  .(
    best_fdr = safe_min(empirical_fdr_bh),
    best_z = safe_min(proximity_z),
    max_score = safe_max(max_network_bridge_score)
  ),
  by = target_class_label
][order(best_fdr, best_z, -max_score)]$target_class_label

axis_order <- plot_prox[
  ,
  .(
    best_fdr = safe_min(empirical_fdr_bh),
    best_z = safe_min(proximity_z),
    n_classes = uniqueN(target_class_label)
  ),
  by = toxicity_axis_label
][order(best_fdr, best_z, -n_classes)]$toxicity_axis_label

plot_prox[, target_class_label := factor(target_class_label, levels = class_order)]
plot_prox[, toxicity_axis_label := factor(toxicity_axis_label, levels = rev(axis_order))]
plot_prox[, neg_log10_fdr := -log10(pmax(empirical_fdr_bh, 1e-300))]
plot_prox[, plot_proximity := ifelse(is.na(proximity_z), 0, -proximity_z)]
plot_prox[, support_binary := ppi_support_tier %in% c("PPI_A_FDR_supported_proximity", "PPI_B_nominal_proximity")]

p_fig8 <- ggplot(
  plot_prox,
  aes(
    x = target_class_label,
    y = toxicity_axis_label
  )
) +
  geom_point(
    aes(
      size = neg_log10_fdr,
      fill = plot_proximity,
      shape = ppi_support_tier
    ),
    colour = "grey20",
    stroke = 0.35,
    alpha = 0.90
  ) +
  scale_size_continuous(
    name = "-log10(FDR)",
    range = c(1.4, 7.5)
  ) +
  scale_fill_gradient(
    name = "Network closeness\n(-proximity z)",
    low = "#F7FBFF",
    high = "#084594"
  ) +
  labs(
    title = "External PPI network proximity for target-class toxicity axes",
    subtitle = "Degree-bin matched randomization; negative z indicates closer-than-random seed sets",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 10.2) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.2),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 8.2),
    axis.text.y = element_text(size = 8.2),
    panel.grid.major = element_line(linewidth = 0.22, colour = "grey88"),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 8.2),
    legend.text = element_text(size = 7.4)
  )

fig8_png <- file.path(DIR_FIG, "07c_fig8_external_ppi_proximity_dotmap_v1.png")
fig8_pdf <- file.path(DIR_FIG, "07c_fig8_external_ppi_proximity_dotmap_v1.pdf")

ggsave(fig8_png, p_fig8, width = 12.0, height = 7.5, dpi = 300)
ggsave(fig8_pdf, p_fig8, width = 12.0, height = 7.5)

plot_bridge <- copy(bridge_integrated)
plot_bridge[, neg_z := ifelse(is.na(proximity_z), NA_real_, -proximity_z)]
plot_bridge[, neg_log10_fdr := -log10(pmax(empirical_fdr_bh, 1e-300))]
plot_bridge[, bridge_category := fcase(
  integrated_network_priority == "Integrated_A_seed_and_ppi_supported", "Seed + PPI supported",
  integrated_network_priority == "Integrated_B_seed_supported_ppi_edges", "Seed + PPI edge",
  integrated_network_priority == "Integrated_C_cross_axis_with_ppi_context", "Cross-axis + PPI context",
  integrated_network_priority == "Integrated_D_external_context_rescued", "External-needed rescued",
  integrated_network_priority == "Integrated_U_low_ppi_coverage", "Low PPI coverage",
  default = "Seed-only/no PPI support"
)]

p_fig9 <- ggplot(
  plot_bridge,
  aes(
    x = network_bridge_score,
    y = neg_z
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey50") +
  geom_point(
    aes(
      size = direct_overlap_n,
      fill = bridge_category
    ),
    shape = 21,
    colour = "grey20",
    stroke = 0.35,
    alpha = 0.88
  ) +
  scale_size_continuous(
    name = "Direct seed overlap",
    range = c(1.8, 7.0)
  ) +
  labs(
    title = "Integration of seed-overlap bridge score with external PPI proximity",
    subtitle = "Higher y-axis values indicate closer-than-random PPI proximity",
    x = "07b seed-overlap bridge score",
    y = "External PPI closeness (-z)"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.2),
    axis.text = element_text(size = 8.5),
    panel.grid.major = element_line(linewidth = 0.22, colour = "grey88"),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 8.2),
    legend.text = element_text(size = 7.4)
  )

fig9_png <- file.path(DIR_FIG, "07c_fig9_seed_bridge_score_vs_ppi_proximity_v1.png")
fig9_pdf <- file.path(DIR_FIG, "07c_fig9_seed_bridge_score_vs_ppi_proximity_v1.pdf")

ggsave(fig9_png, p_fig9, width = 10.5, height = 6.2, dpi = 300)
ggsave(fig9_pdf, p_fig9, width = 10.5, height = 6.2)

plot_manifest <- data.table(
  plot_name = c(
    "07c_fig8_external_ppi_proximity_dotmap",
    "07c_fig9_seed_bridge_score_vs_ppi_proximity"
  ),
  file_png = c(fig8_png, fig9_png),
  file_pdf = c(fig8_pdf, fig9_pdf),
  status = "created",
  manuscript_role = c(
    "Main or supplementary network-proximity figure.",
    "Integration figure linking 07b seed score to 07c PPI proximity."
  ),
  guardrail = c(
    "Computational PPI proximity only; not causal validation.",
    "Prioritization plot only; not clinical risk ranking."
  )
)

fwrite(plot_manifest, file.path(DIR_QC, "07c_plot_manifest_v1.csv"), na = "")

# -----------------------------
# 18. Draft methods/results/captions
# -----------------------------

msg("Writing 07c manuscript notes...")

top_ppi_pairs <- network_proximity[
  ppi_support_tier %in% c("PPI_A_FDR_supported_proximity", "PPI_B_nominal_proximity", "PPI_C_direct_interset_edges_only")
][1:min(.N, 8)]

top_integrated <- bridge_integrated[
  integrated_network_priority %in% c(
    "Integrated_A_seed_and_ppi_supported",
    "Integrated_B_seed_supported_ppi_edges",
    "Integrated_C_cross_axis_with_ppi_context",
    "Integrated_D_external_context_rescued"
  )
][1:min(.N, 8)]

methods_note <- c(
  "# 07c external PPI/network proximity methods note",
  "",
  paste0("An external PPI edge list was loaded from: `", ppi_file, "`."),
  "",
  paste0(
    "The cleaned network contained ",
    vcount(g),
    " genes and ",
    ecount(g),
    " undirected edges."
  ),
  "",
  paste0(
    "For each target-class/toxicity-axis pair, target-class seed genes and toxicity-axis seed genes were mapped onto the PPI network. Direct seed overlap was recorded separately, and PPI proximity was computed using the mean minimum shortest-path distance between disjoint seed sets."
  ),
  "",
  paste0(
    "Empirical significance was estimated using ",
    N_PERM,
    " degree-bin matched randomizations per class-axis pair. For each randomization, target and toxicity seed sets were replaced by genes sampled from the same degree bins, and the same mean-minimum-distance statistic was recalculated."
  ),
  "",
  "Lower observed distance than random corresponds to negative proximity z-scores. Empirical lower-tail p-values were adjusted across class-axis pairs using the Benjamini-Hochberg method.",
  "",
  "This analysis provides external network-proximity prioritization only. It does not experimentally validate toxicity mechanisms."
)

writeLines(methods_note, file.path(DIR_DOCS, "methods_external_ppi_network_proximity_07c_v1.md"))

results_note <- c(
  "# Draft Results text for 07c external PPI/network proximity",
  "",
  paste0(
    "To add an external network-medicine layer beyond curated seed overlap, we projected target-class and toxicity-axis seed sets onto a local PPI network containing ",
    vcount(g),
    " genes and ",
    ecount(g),
    " undirected interactions."
  ),
  "",
  paste0(
    "Across ",
    nrow(network_proximity),
    " target-class/toxicity-axis pairs, ",
    network_proximity[ppi_support_tier == "PPI_A_FDR_supported_proximity", .N],
    " pairs showed FDR-supported closer-than-random PPI proximity, ",
    network_proximity[ppi_support_tier == "PPI_B_nominal_proximity", .N],
    " showed nominal proximity support, and ",
    network_proximity[ppi_support_tier == "PPI_C_direct_interset_edges_only", .N],
    " showed direct inter-set PPI edges without empirical proximity support."
  ),
  "",
  if (nrow(top_ppi_pairs) > 0L) {
    paste0(
      "The top network-supported class-axis pairs included ",
      paste0(
        top_ppi_pairs$target_class_label,
        "–",
        top_ppi_pairs$toxicity_axis_label,
        " (z=",
        fmt_num(top_ppi_pairs$proximity_z, 2),
        ", FDR=",
        fmt_num(top_ppi_pairs$empirical_fdr_bh, 3),
        ")",
        collapse = "; "
      ),
      "."
    )
  } else {
    "No class-axis pair met predefined PPI-support categories; results should be interpreted as seed-overlap prioritization without external proximity confirmation."
  },
  "",
  paste0(
    "At the bridge level, ",
    bridge_integrated[integrated_network_priority %in% c(
      "Integrated_A_seed_and_ppi_supported",
      "Integrated_B_seed_supported_ppi_edges",
      "Integrated_C_cross_axis_with_ppi_context",
      "Integrated_D_external_context_rescued"
    ), .N],
    " bridges gained some external PPI context. Among bridges originally flagged as requiring external network context, ",
    external_resolved$n_rescued_by_ppi_context[1],
    " of ",
    external_resolved$n_external_network_needed_bridges[1],
    " were supported or contextualized by the PPI layer."
  ),
  "",
  if (nrow(top_integrated) > 0L) {
    paste0(
      "Representative integrated bridge examples included ",
      paste0(
        top_integrated$target_class_label,
        "–",
        top_integrated$feature_label,
        " via ",
        top_integrated$toxicity_axis_label,
        " (",
        top_integrated$integrated_network_priority,
        ")",
        collapse = "; "
      ),
      "."
    )
  } else {
    "No bridge reached integrated PPI-supported categories."
  },
  "",
  "These results should be described as computational network-proximity prioritization, not as causal or experimentally validated mechanisms."
)

writeLines(results_note, file.path(DIR_DOCS, "results_text_external_ppi_network_proximity_07c_v1.md"))

captions_note <- c(
  "# Draft figure captions for 07c",
  "",
  "## Figure 8. External PPI network proximity for target-class toxicity axes",
  "",
  "Dot map showing PPI proximity between target-class seed genes and toxicity-axis seed genes. Point fill represents network closeness, calculated as the negative proximity z-score from degree-bin matched randomization. Point size represents -log10(BH-adjusted empirical p-value). Lower observed shortest-path distance than random indicates closer-than-random network proximity. This figure provides computational prioritization only and does not validate causal mechanisms.",
  "",
  "## Figure 9. Integration of seed-overlap bridge score with external PPI proximity",
  "",
  "Scatter plot integrating the 07b seed-overlap bridge score with 07c external PPI proximity. The x-axis shows the 07b bridge score, while the y-axis shows external PPI closeness. Point size represents direct seed overlap, and point fill indicates integrated support category. This figure separates seed-only hypotheses from bridges gaining external network context."
)

writeLines(captions_note, file.path(DIR_DOCS, "figure_captions_07c_v1.md"))

guardrail_note <- c(
  "# 07c interpretation guardrail",
  "",
  "Allowed wording:",
  "",
  "- external PPI proximity",
  "- network-proximity support",
  "- computationally prioritized bridge",
  "- closer-than-random seed-set proximity",
  "- degree-bin matched randomization",
  "- external network context",
  "",
  "Avoid wording:",
  "",
  "- validated toxicity mechanism",
  "- proven causal mechanism",
  "- confirmed molecular driver",
  "- clinical risk ranking",
  "- safety ranking",
  "",
  "Reason:",
  "",
  "07c uses external PPI/network proximity. It strengthens network-medicine credibility but remains computational and hypothesis-generating."
)

writeLines(guardrail_note, file.path(DIR_DOCS, "claim_guardrail_external_ppi_network_proximity_07c_v1.md"))

# -----------------------------
# 19. QC checks
# -----------------------------

add_qc(
  "network_proximity_rows",
  ifelse(nrow(network_proximity) > 0L, "PASS", "FAIL"),
  nrow(network_proximity),
  ">0",
  "FATAL",
  "Network proximity results must not be empty."
)

add_qc(
  "bridge_integrated_rows",
  ifelse(nrow(bridge_integrated) == nrow(bridge), "PASS", "FAIL"),
  nrow(bridge_integrated),
  nrow(bridge),
  "FATAL",
  "Integrated bridge table must preserve 07b bridge row count."
)

add_qc(
  "randomization_valid_fraction",
  ifelse(
    network_proximity[
      randomization_status == "completed" &
        n_random_permutations_valid >= max(50L, floor(N_PERM * 0.50)),
      .N
    ] / pmax(nrow(network_proximity), 1) >= 0.50,
    "PASS",
    "WARN"
  ),
  fmt_num(
    network_proximity[
      randomization_status == "completed" &
        n_random_permutations_valid >= max(50L, floor(N_PERM * 0.50)),
      .N
    ] / pmax(nrow(network_proximity), 1),
    3
  ),
  ">=0.50 preferred",
  "WARNING",
  "Many pairs without valid randomization weaken PPI proximity interpretation."
)

add_qc(
  "ppi_supported_pairs_exist",
  ifelse(
    network_proximity[
      ppi_support_tier %in% c(
        "PPI_A_FDR_supported_proximity",
        "PPI_B_nominal_proximity",
        "PPI_C_direct_interset_edges_only"
      ),
      .N
    ] > 0L,
    "PASS",
    "WARN"
  ),
  network_proximity[
    ppi_support_tier %in% c(
      "PPI_A_FDR_supported_proximity",
      "PPI_B_nominal_proximity",
      "PPI_C_direct_interset_edges_only"
    ),
    .N
  ],
  ">0 preferred",
  "WARNING",
  "No PPI-supported pairs means 07c does not add strong external support."
)

add_qc(
  "ppi_supported_bridges_exist",
  ifelse(nrow(ppi_supported_bridges) > 0L, "PASS", "WARN"),
  nrow(ppi_supported_bridges),
  ">0 preferred",
  "WARNING",
  "No integrated PPI-supported bridges found."
)

add_qc(
  "cytoscape_exports_created",
  ifelse(
    file.exists(file.path(DIR_NET, "07c_cytoscape_nodes_v1.csv")) &&
      file.exists(file.path(DIR_NET, "07c_cytoscape_edges_v1.csv")),
    "PASS",
    "FAIL"
  ),
  paste(
    file.exists(file.path(DIR_NET, "07c_cytoscape_nodes_v1.csv")),
    file.exists(file.path(DIR_NET, "07c_cytoscape_edges_v1.csv")),
    sep = "; "
  ),
  "TRUE; TRUE",
  "FATAL",
  "Cytoscape node/edge exports should be created."
)

add_qc(
  "figures_created",
  ifelse(all(file.exists(c(fig8_png, fig8_pdf, fig9_png, fig9_pdf))), "PASS", "FAIL"),
  paste(file.exists(c(fig8_png, fig8_pdf, fig9_png, fig9_pdf)), collapse = "; "),
  "all TRUE",
  "FATAL",
  "07c figure files must be created."
)

# -----------------------------
# 20. Final QC gate
# -----------------------------

fatal_qc <- qc_log[status == "FAIL" & severity == "FATAL"]

if (nrow(fatal_qc) > 0L) {
  fwrite(qc_log, file.path(DIR_QC, "07c_external_ppi_network_proximity_qc_v1.csv"), na = "")
  msg("07c fatal QC failures:")
  print(fatal_qc)
  fatal("07c failed fatal QC. See results/qc/07c_external_ppi_network_proximity_qc_v1.csv")
}

add_qc(
  "07c_gate",
  "PASS",
  "fatal failures: 0",
  "fatal failures: 0",
  "FATAL",
  "07c external PPI/network proximity completed and passed fatal QC."
)

fwrite(qc_log, file.path(DIR_QC, "07c_external_ppi_network_proximity_qc_v1.csv"), na = "")

# -----------------------------
# 21. Console summary
# -----------------------------

msg("07c gate passed.")

summary_console <- data.table(
  metric = c(
    "ppi_file",
    "ppi_vertices",
    "ppi_edges",
    "n_class_axis_pairs",
    "n_pairs_fdr_supported",
    "n_pairs_nominal_supported",
    "n_pairs_direct_interset_edges_only",
    "n_integrated_ppi_supported_bridges",
    "n_external_network_needed_bridges",
    "n_external_context_rescued",
    "n_cytoscape_nodes",
    "n_cytoscape_edges"
  ),
  value = c(
    ppi_file,
    as.character(vcount(g)),
    as.character(ecount(g)),
    as.character(nrow(network_proximity)),
    as.character(network_proximity[ppi_support_tier == "PPI_A_FDR_supported_proximity", .N]),
    as.character(network_proximity[ppi_support_tier == "PPI_B_nominal_proximity", .N]),
    as.character(network_proximity[ppi_support_tier == "PPI_C_direct_interset_edges_only", .N]),
    as.character(nrow(ppi_supported_bridges)),
    as.character(external_resolved$n_external_network_needed_bridges[1]),
    as.character(external_resolved$n_rescued_by_ppi_context[1]),
    as.character(nrow(cyto_nodes)),
    as.character(nrow(cyto_edges))
  )
)

msg("Summary:")
print(summary_console)

msg("Top network-proximity pairs:")
print(
  network_proximity[
    ,
    .(
      target_class_label,
      toxicity_axis_label,
      max_network_bridge_score,
      direct_seed_overlap_n,
      observed_interset_ppi_edges,
      observed_mean_min_distance,
      random_mean_min_distance,
      proximity_z,
      empirical_p_lower_distance,
      empirical_fdr_bh,
      ppi_support_tier,
      network_interpretation_guardrail
    )
  ][1:min(.N, 20)]
)

msg("External-network-needed resolution:")
print(external_resolved)

msg("Top integrated bridges:")
print(
  bridge_integrated[
    ,
    .(
      target_class_label,
      feature_label,
      toxicity_axis_label,
      network_bridge_score,
      direct_overlap_n,
      direct_overlap_genes,
      proximity_z,
      empirical_fdr_bh,
      ppi_support_tier,
      integrated_network_priority
    )
  ][1:min(.N, 25)]
)

msg("PPI resource audit:")
print(ppi_resource_audit)

msg("Plot manifest:")
print(plot_manifest)

msg("Outputs:")
msg("  %s", file.path(DIR_PROC, "07c_clean_external_ppi_edges_symbol_v1.csv"))
msg("  %s", file.path(DIR_NET, "07c_class_axis_network_proximity_v1.csv"))
msg("  %s", file.path(DIR_NET, "07c_bridge_network_proximity_integrated_v1.csv"))
msg("  %s", file.path(DIR_NET, "07c_ppi_supported_candidate_bridges_v1.csv"))
msg("  %s", file.path(DIR_NET, "07c_external_network_needed_resolution_summary_v1.csv"))
msg("  %s", file.path(DIR_NET, "07c_cytoscape_nodes_v1.csv"))
msg("  %s", file.path(DIR_NET, "07c_cytoscape_edges_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS23_class_axis_network_proximity_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS24_bridge_network_proximity_integrated_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS25_ppi_supported_candidate_bridges_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS26_external_ppi_resource_audit_v1.csv"))
msg("  %s", fig8_png)
msg("  %s", fig9_png)
msg("  %s", file.path(DIR_DOCS, "methods_external_ppi_network_proximity_07c_v1.md"))
msg("  %s", file.path(DIR_DOCS, "results_text_external_ppi_network_proximity_07c_v1.md"))
msg("  %s", file.path(DIR_DOCS, "figure_captions_07c_v1.md"))
msg("  %s", file.path(DIR_DOCS, "claim_guardrail_external_ppi_network_proximity_07c_v1.md"))
msg("  %s", file.path(DIR_QC, "07c_external_ppi_network_proximity_qc_v1.csv"))
msg("  %s", file.path(DIR_QC, "07c_ppi_resource_audit_v1.csv"))
msg("  %s", file.path(DIR_QC, "07c_plot_manifest_v1.csv"))

msg("Interpretation guardrail: 07c adds external PPI proximity, but remains computational prioritization, not causal validation.")