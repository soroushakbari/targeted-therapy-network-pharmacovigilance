# ============================================================
# 07d_review_refine_external_ppi_outputs_v1.R
# Project: Anticancer Drug Toxicity Prediction
# Version: 07d-v1.1
#
# Purpose:
#   Review, QC, refine, and manuscript-prioritize 07c external
#   STRING physical PPI proximity outputs.
#
#   This script does NOT recompute proximity. It audits and refines:
#     - class-axis PPI proximity results
#     - integrated seed-overlap + PPI bridge results
#     - direct-overlap gene coverage within external PPI
#     - manuscript-facing refined figures and tables
#
# Fix in v1.1:
#   - Removes erroneous merge by `.I`.
#   - Creates explicit `bridge_row_id` before gene-level audit.
#   - Makes the gene coverage merge robust even when no direct-overlap
#     gene rows are available.
#
# Guardrail:
#   07d remains computational network-prioritization.
#   It does not claim validated causal toxicity mechanisms,
#   incidence, risk, prevalence, or clinical safety ranking.
# ============================================================

options(stringsAsFactors = FALSE)
options(scipen = 999)

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required before running 07d.", call. = FALSE)
  }
  library(data.table)
})

SCRIPT_ID <- "07d-v1.1"
PROJECT_ROOT <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

path <- function(...) file.path(PROJECT_ROOT, ...)

DIR_NET     <- path("results", "network_medicine")
DIR_QC      <- path("results", "qc")
DIR_TABLES  <- path("results", "tables")
DIR_FIG     <- path("results", "figures_main")
DIR_DOCS    <- path("docs", "draft_text")
DIR_RAW_EXT <- path("data", "raw", "external_networks")

dir.create(DIR_NET, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_QC, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_DOCS, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1. Utilities
# -----------------------------

msg <- function(...) {
  cat(sprintf("[%s] %s\n", SCRIPT_ID, sprintf(...)))
}

fatal <- function(...) {
  stop(sprintf("[%s][FATAL] %s", SCRIPT_ID, sprintf(...)), call. = FALSE)
}

clean_chr <- function(x) {
  y <- trimws(as.character(x))
  y[y == "" | toupper(y) == "NA"] <- NA_character_
  y
}

clean_gene <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y == "" | toupper(y) == "NA" | is.na(y)] <- NA_character_
  y
}

as_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

safe_read <- function(fp, required = TRUE) {
  if (!file.exists(fp)) {
    if (required) fatal("Missing required file: %s", fp)
    return(NULL)
  }
  fread(fp, showProgress = FALSE)
}

write_diag <- function(dt, file_name) {
  out <- file.path(DIR_QC, file_name)
  fwrite(dt, out, na = "")
  out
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
      paste0("07d_", object_name, "_missing_required_columns_v1.csv")
    )
    fatal("%s is missing required columns. Diagnostic: %s", object_name, diag_file)
  }
  invisible(TRUE)
}

collapse_clean <- function(x, sep = "; ") {
  y <- clean_chr(x)
  y <- y[!is.na(y)]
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

safe_median <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  stats::median(x, na.rm = TRUE)
}

safe_max <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  max(x, na.rm = TRUE)
}

safe_min <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  min(x, na.rm = TRUE)
}

safe_quantile <- function(x, prob = 0.95) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(stats::quantile(x, probs = prob, na.rm = TRUE, names = FALSE, type = 7))
}

split_gene_string <- function(x) {
  if (length(x) == 0L || is.na(x) || !nzchar(as.character(x))) return(character())
  y <- unlist(strsplit(as.character(x), ";|,|\\|", perl = TRUE))
  y <- clean_gene(y)
  y <- y[!is.na(y)]
  unique(y)
}

save_plot_pair <- function(plot_obj, png_file, pdf_file, width, height, dpi = 450) {
  ggplot2::ggsave(png_file, plot_obj, width = width, height = height, dpi = dpi)
  
  pdf_ok <- tryCatch(
    {
      ggplot2::ggsave(pdf_file, plot_obj, width = width, height = height, device = grDevices::cairo_pdf)
      TRUE
    },
    error = function(e) FALSE
  )
  
  if (!pdf_ok) {
    ggplot2::ggsave(pdf_file, plot_obj, width = width, height = height)
  }
  
  invisible(TRUE)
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
# 2. Input paths
# -----------------------------

fp_prox <- file.path(DIR_NET, "07c_class_axis_network_proximity_v1.csv")
fp_integrated <- file.path(DIR_NET, "07c_bridge_network_proximity_integrated_v1.csv")
fp_ppi_supported <- file.path(DIR_NET, "07c_ppi_supported_candidate_bridges_v1.csv")
fp_resolution <- file.path(DIR_NET, "07c_external_network_needed_resolution_summary_v1.csv")
fp_ppi <- file.path(DIR_RAW_EXT, "ppi_edges_symbol_v1.csv")
fp_coverage <- file.path(DIR_QC, "07c0_seed_coverage_preview_v1.csv")
fp_resource <- file.path(DIR_QC, "07c_ppi_resource_audit_v1.csv")

msg("Loading 07c outputs...")

prox <- safe_read(fp_prox)
integrated <- safe_read(fp_integrated)
ppi_supported <- safe_read(fp_ppi_supported)
ppi <- safe_read(fp_ppi)
coverage <- safe_read(fp_coverage, required = FALSE)
resolution <- safe_read(fp_resolution, required = FALSE)
resource <- safe_read(fp_resource, required = FALSE)

msg("Loaded class-axis proximity rows: %s", format(nrow(prox), big.mark = ","))
msg("Loaded integrated bridge rows: %s", format(nrow(integrated), big.mark = ","))
msg("Loaded PPI-supported bridge rows: %s", format(nrow(ppi_supported), big.mark = ","))
msg("Loaded external PPI edges: %s", format(nrow(ppi), big.mark = ","))

require_cols(
  prox,
  c(
    "target_class",
    "target_class_label",
    "toxicity_axis",
    "toxicity_axis_label",
    "max_network_bridge_score",
    "direct_seed_overlap_n",
    "observed_interset_ppi_edges",
    "observed_mean_min_distance",
    "random_mean_min_distance",
    "proximity_z",
    "empirical_p_lower_distance",
    "empirical_fdr_bh",
    "ppi_support_tier"
  ),
  "class_axis_proximity"
)

require_cols(
  integrated,
  c(
    "target_class",
    "target_class_label",
    "feature_label",
    "toxicity_axis",
    "toxicity_axis_label",
    "network_bridge_score",
    "direct_overlap_n",
    "direct_overlap_genes",
    "proximity_z",
    "empirical_fdr_bh",
    "ppi_support_tier",
    "integrated_network_priority"
  ),
  "integrated_bridge"
)

require_cols(ppi, c("gene_a", "gene_b", "source", "score"), "external_ppi")

# -----------------------------
# 3. Clean PPI
# -----------------------------

ppi[, gene_a := clean_gene(gene_a)]
ppi[, gene_b := clean_gene(gene_b)]
ppi[, score := as_num(score)]

ppi <- ppi[
  !is.na(gene_a) &
    !is.na(gene_b) &
    gene_a != gene_b &
    is.finite(score)
]

ppi[, gene_min := pmin(gene_a, gene_b)]
ppi[, gene_max := pmax(gene_a, gene_b)]

ppi <- ppi[
  ,
  .(
    score = max(score, na.rm = TRUE),
    source = collapse_clean(source)
  ),
  by = .(gene_a = gene_min, gene_b = gene_max)
]

ppi_genes <- unique(c(ppi$gene_a, ppi$gene_b))
ppi_genes <- ppi_genes[!is.na(ppi_genes)]

# -----------------------------
# 4. Clean and annotate proximity table
# -----------------------------

prox[, target_class := clean_chr(target_class)]
prox[, target_class_label := clean_chr(target_class_label)]
prox[, toxicity_axis := clean_chr(toxicity_axis)]
prox[, toxicity_axis_label := clean_chr(toxicity_axis_label)]
prox[, ppi_support_tier := clean_chr(ppi_support_tier)]

numeric_prox_cols <- c(
  "max_network_bridge_score",
  "direct_seed_overlap_n",
  "observed_interset_ppi_edges",
  "observed_mean_min_distance",
  "random_mean_min_distance",
  "proximity_z",
  "empirical_p_lower_distance",
  "empirical_fdr_bh"
)

for (cc in numeric_prox_cols) {
  prox[, (cc) := as_num(get(cc))]
}

prox[, network_closeness := -proximity_z]

closeness_cap <- safe_quantile(prox$network_closeness, 0.95)
if (!is.finite(closeness_cap)) closeness_cap <- safe_max(prox$network_closeness)

prox[, network_closeness_capped := pmin(network_closeness, closeness_cap)]

prox[, neg_log10_fdr := -log10(pmax(empirical_fdr_bh, 1e-300))]

fdr_cap <- safe_quantile(prox$neg_log10_fdr, 0.95)
if (!is.finite(fdr_cap)) fdr_cap <- safe_max(prox$neg_log10_fdr)

prox[, neg_log10_fdr_capped := pmin(neg_log10_fdr, fdr_cap)]

prox[, ppi_support_label := fifelse(
  ppi_support_tier == "PPI_A_FDR_supported_proximity",
  "FDR-supported proximity",
  fifelse(
    ppi_support_tier == "PPI_C_direct_interset_edges_only",
    "Direct PPI edges only",
    fifelse(
      ppi_support_tier == "PPI_E_no_positive_proximity_support",
      "No positive proximity support",
      "Other/unclear"
    )
  )
)]

prox[, ppi_claim_tier := fifelse(
  ppi_support_tier == "PPI_A_FDR_supported_proximity" &
    is.finite(empirical_fdr_bh) &
    empirical_fdr_bh <= 0.10 &
    is.finite(proximity_z) &
    proximity_z < 0,
  "PPI_A_FDR_supported_proximity",
  fifelse(
    observed_interset_ppi_edges > 0,
    "PPI_C_direct_interset_edges_only",
    "PPI_E_no_positive_proximity_support"
  )
)]

prox[, manuscript_claim := fifelse(
  ppi_claim_tier == "PPI_A_FDR_supported_proximity",
  "Network-proximity-supported hypothesis",
  fifelse(
    ppi_claim_tier == "PPI_C_direct_interset_edges_only",
    "Direct-PPI-edge context only",
    "No positive PPI-proximity support"
  )
)]

prox[, ppi_support_label := factor(
  ppi_support_label,
  levels = c(
    "FDR-supported proximity",
    "Direct PPI edges only",
    "No positive proximity support",
    "Other/unclear"
  )
)]

class_order <- prox[
  ,
  .(
    max_closeness = safe_max(network_closeness),
    max_seed_bridge_score = safe_max(max_network_bridge_score),
    n_fdr_supported = sum(ppi_claim_tier == "PPI_A_FDR_supported_proximity", na.rm = TRUE)
  ),
  by = target_class_label
][
  order(-n_fdr_supported, -max_closeness, -max_seed_bridge_score, target_class_label)
]$target_class_label

axis_order <- prox[
  ,
  .(
    max_closeness = safe_max(network_closeness),
    max_seed_bridge_score = safe_max(max_network_bridge_score),
    n_fdr_supported = sum(ppi_claim_tier == "PPI_A_FDR_supported_proximity", na.rm = TRUE)
  ),
  by = toxicity_axis_label
][
  order(n_fdr_supported, max_closeness, max_seed_bridge_score, toxicity_axis_label)
]$toxicity_axis_label

prox[, target_class_label := factor(target_class_label, levels = class_order)]
prox[, toxicity_axis_label := factor(toxicity_axis_label, levels = axis_order)]

prox_refined <- copy(prox)
setorder(prox_refined, ppi_claim_tier, empirical_fdr_bh, proximity_z, -max_network_bridge_score)

# -----------------------------
# 5. Clean and annotate integrated bridge table
# -----------------------------

integrated[, bridge_row_id := seq_len(.N)]

integrated[, target_class := clean_chr(target_class)]
integrated[, target_class_label := clean_chr(target_class_label)]
integrated[, feature_label := clean_chr(feature_label)]
integrated[, toxicity_axis := clean_chr(toxicity_axis)]
integrated[, toxicity_axis_label := clean_chr(toxicity_axis_label)]
integrated[, ppi_support_tier := clean_chr(ppi_support_tier)]
integrated[, integrated_network_priority := clean_chr(integrated_network_priority)]

numeric_integrated_cols <- intersect(
  c(
    "network_bridge_score",
    "direct_overlap_n",
    "proximity_z",
    "empirical_fdr_bh",
    "observed_interset_ppi_edges",
    "observed_mean_min_distance",
    "random_mean_min_distance"
  ),
  names(integrated)
)

for (cc in numeric_integrated_cols) {
  integrated[, (cc) := as_num(get(cc))]
}

integrated[, network_closeness := -proximity_z]
integrated[, seed_score_log1p := log1p(pmax(network_bridge_score, 0))]

integrated[, bridge_category_clean := fifelse(
  integrated_network_priority == "Integrated_A_seed_and_ppi_supported",
  "Seed + FDR PPI proximity",
  fifelse(
    integrated_network_priority == "Integrated_B_seed_supported_ppi_edges",
    "Direct PPI edge context",
    fifelse(
      integrated_network_priority == "Integrated_C_cross_axis_with_ppi_context",
      "Cross-axis + PPI context",
      "Seed-only / unresolved"
    )
  )
)]

integrated[, bridge_category_clean := factor(
  bridge_category_clean,
  levels = c(
    "Seed + FDR PPI proximity",
    "Cross-axis + PPI context",
    "Direct PPI edge context",
    "Seed-only / unresolved"
  )
)]

integrated[, manuscript_bridge_tier := fifelse(
  bridge_category_clean == "Seed + FDR PPI proximity",
  "Primary integrated network bridge",
  fifelse(
    bridge_category_clean == "Cross-axis + PPI context",
    "PPI-rescued cross-axis candidate",
    fifelse(
      bridge_category_clean == "Direct PPI edge context",
      "Direct-edge contextual support",
      "Unresolved computational candidate"
    )
  )
)]

integrated[, external_context_rescued := bridge_category_clean == "Cross-axis + PPI context"]

# -----------------------------
# 6. Coverage-aware direct-overlap gene audit
# -----------------------------

msg("Auditing direct-overlap genes against external PPI node coverage...")

gene_audit_list <- vector("list", nrow(integrated))

for (ii in seq_len(nrow(integrated))) {
  genes <- split_gene_string(integrated$direct_overlap_genes[ii])
  
  if (length(genes) == 0L) {
    gene_audit_list[[ii]] <- NULL
    next
  }
  
  gene_audit_list[[ii]] <- data.table(
    bridge_row_id = integrated$bridge_row_id[ii],
    target_class = integrated$target_class[ii],
    target_class_label = integrated$target_class_label[ii],
    feature_label = integrated$feature_label[ii],
    toxicity_axis = integrated$toxicity_axis[ii],
    toxicity_axis_label = integrated$toxicity_axis_label[ii],
    gene_symbol = genes,
    in_external_ppi_node_set = genes %in% ppi_genes,
    network_bridge_score = integrated$network_bridge_score[ii],
    proximity_z = integrated$proximity_z[ii],
    empirical_fdr_bh = integrated$empirical_fdr_bh[ii],
    ppi_support_tier = integrated$ppi_support_tier[ii],
    integrated_network_priority = integrated$integrated_network_priority[ii]
  )
}

gene_audit <- rbindlist(gene_audit_list, fill = TRUE)

if (is.null(gene_audit) || nrow(gene_audit) == 0L) {
  gene_audit <- data.table(
    bridge_row_id = integer(),
    target_class = character(),
    target_class_label = character(),
    feature_label = character(),
    toxicity_axis = character(),
    toxicity_axis_label = character(),
    gene_symbol = character(),
    in_external_ppi_node_set = logical(),
    network_bridge_score = numeric(),
    proximity_z = numeric(),
    empirical_fdr_bh = numeric(),
    ppi_support_tier = character(),
    integrated_network_priority = character()
  )
}

gene_audit_summary <- gene_audit[
  ,
  .(
    n_direct_overlap_genes = uniqueN(gene_symbol),
    n_direct_overlap_genes_in_external_ppi = uniqueN(gene_symbol[in_external_ppi_node_set == TRUE]),
    direct_overlap_genes_in_external_ppi = collapse_genes(gene_symbol[in_external_ppi_node_set == TRUE]),
    direct_overlap_genes_missing_from_external_ppi = collapse_genes(gene_symbol[in_external_ppi_node_set == FALSE])
  ),
  by = .(bridge_row_id)
]

if (nrow(gene_audit_summary) == 0L) {
  gene_audit_summary <- data.table(
    bridge_row_id = integer(),
    n_direct_overlap_genes = integer(),
    n_direct_overlap_genes_in_external_ppi = integer(),
    direct_overlap_genes_in_external_ppi = character(),
    direct_overlap_genes_missing_from_external_ppi = character()
  )
}

integrated_refined <- merge(
  integrated,
  gene_audit_summary,
  by = "bridge_row_id",
  all.x = TRUE,
  sort = FALSE
)

for (cc in c("n_direct_overlap_genes", "n_direct_overlap_genes_in_external_ppi")) {
  integrated_refined[is.na(get(cc)), (cc) := 0]
}

integrated_refined[
  is.na(direct_overlap_genes_in_external_ppi),
  direct_overlap_genes_in_external_ppi := NA_character_
]

integrated_refined[
  is.na(direct_overlap_genes_missing_from_external_ppi),
  direct_overlap_genes_missing_from_external_ppi := NA_character_
]

setorder(integrated_refined, bridge_row_id)

# -----------------------------
# 7. Manuscript-priority tables
# -----------------------------

core_proximity_pairs <- prox_refined[
  ppi_claim_tier == "PPI_A_FDR_supported_proximity"
][
  order(empirical_fdr_bh, proximity_z, -max_network_bridge_score)
]

direct_edge_only_pairs <- prox_refined[
  ppi_claim_tier == "PPI_C_direct_interset_edges_only"
][
  order(proximity_z, -observed_interset_ppi_edges, -max_network_bridge_score)
]

ppi_rescued_bridges <- integrated_refined[
  external_context_rescued == TRUE
][
  order(empirical_fdr_bh, proximity_z, -network_bridge_score)
]

integrated_primary_bridges <- integrated_refined[
  bridge_category_clean == "Seed + FDR PPI proximity"
][
  order(empirical_fdr_bh, proximity_z, -network_bridge_score)
]

class_ppi_summary <- integrated_refined[
  ,
  .(
    n_bridge_features = .N,
    n_primary_integrated_bridges = sum(bridge_category_clean == "Seed + FDR PPI proximity", na.rm = TRUE),
    n_ppi_rescued_cross_axis_bridges = sum(bridge_category_clean == "Cross-axis + PPI context", na.rm = TRUE),
    n_direct_edge_context_bridges = sum(bridge_category_clean == "Direct PPI edge context", na.rm = TRUE),
    n_seed_only_unresolved = sum(bridge_category_clean == "Seed-only / unresolved", na.rm = TRUE),
    max_network_bridge_score = safe_max(network_bridge_score),
    min_empirical_fdr_bh = safe_min(empirical_fdr_bh),
    median_ppi_closeness = safe_median(network_closeness),
    top_toxicity_axes = collapse_clean(toxicity_axis_label),
    ppi_supported_overlap_genes = collapse_genes(unlist(lapply(direct_overlap_genes_in_external_ppi, split_gene_string)))
  ),
  by = .(target_class, target_class_label)
][
  order(-n_primary_integrated_bridges, -n_ppi_rescued_cross_axis_bridges, min_empirical_fdr_bh)
]

# -----------------------------
# 8. Summary statistics
# -----------------------------

n_pairs <- nrow(prox_refined)
n_pairs_fdr <- prox_refined[ppi_claim_tier == "PPI_A_FDR_supported_proximity", .N]
n_pairs_direct_only <- prox_refined[ppi_claim_tier == "PPI_C_direct_interset_edges_only", .N]
n_pairs_no_support <- prox_refined[ppi_claim_tier == "PPI_E_no_positive_proximity_support", .N]

n_integrated <- nrow(integrated_refined)
n_integrated_primary <- integrated_refined[bridge_category_clean == "Seed + FDR PPI proximity", .N]
n_integrated_rescued <- integrated_refined[bridge_category_clean == "Cross-axis + PPI context", .N]
n_integrated_direct <- integrated_refined[bridge_category_clean == "Direct PPI edge context", .N]
n_integrated_unresolved <- integrated_refined[bridge_category_clean == "Seed-only / unresolved", .N]

coverage_median <- NA_real_
coverage_min <- NA_real_

if (!is.null(coverage) && nrow(coverage) > 0L && "coverage_fraction" %in% names(coverage)) {
  coverage[, coverage_fraction := as_num(coverage_fraction)]
  coverage_median <- safe_median(coverage$coverage_fraction)
  coverage_min <- safe_min(coverage$coverage_fraction)
}

summary_stats <- data.table(
  metric = c(
    "external_ppi_edges",
    "external_ppi_unique_genes",
    "seed_coverage_median",
    "seed_coverage_min",
    "class_axis_pairs_tested",
    "class_axis_pairs_fdr_supported",
    "class_axis_pairs_direct_edge_only",
    "class_axis_pairs_no_positive_support",
    "integrated_bridge_rows",
    "integrated_primary_seed_ppi_bridges",
    "integrated_ppi_rescued_cross_axis_bridges",
    "integrated_direct_edge_context_bridges",
    "integrated_seed_only_unresolved_bridges",
    "direct_overlap_gene_rows",
    "direct_overlap_genes_missing_from_external_ppi"
  ),
  value = c(
    as.character(nrow(ppi)),
    as.character(uniqueN(ppi_genes)),
    sprintf("%.3f", coverage_median),
    sprintf("%.3f", coverage_min),
    as.character(n_pairs),
    as.character(n_pairs_fdr),
    as.character(n_pairs_direct_only),
    as.character(n_pairs_no_support),
    as.character(n_integrated),
    as.character(n_integrated_primary),
    as.character(n_integrated_rescued),
    as.character(n_integrated_direct),
    as.character(n_integrated_unresolved),
    as.character(nrow(gene_audit)),
    as.character(gene_audit[in_external_ppi_node_set == FALSE, .N])
  )
)

# -----------------------------
# 9. QC checks
# -----------------------------

add_qc(
  "external_ppi_nonempty",
  ifelse(nrow(ppi) > 0L, "PASS", "FAIL"),
  nrow(ppi),
  ">0",
  "FATAL",
  "External PPI edge list must not be empty."
)

add_qc(
  "external_ppi_gene_coverage",
  ifelse(uniqueN(ppi_genes) >= 1000L, "PASS", "WARN"),
  uniqueN(ppi_genes),
  ">=1000 preferred",
  "WARNING",
  "Small PPI network would weaken proximity interpretation."
)

add_qc(
  "class_axis_proximity_nonempty",
  ifelse(nrow(prox_refined) > 0L, "PASS", "FAIL"),
  nrow(prox_refined),
  ">0",
  "FATAL",
  "07c class-axis proximity output must be nonempty."
)

add_qc(
  "integrated_bridge_nonempty",
  ifelse(nrow(integrated_refined) > 0L, "PASS", "FAIL"),
  nrow(integrated_refined),
  ">0",
  "FATAL",
  "07c integrated bridge output must be nonempty."
)

add_qc(
  "fdr_supported_pairs_present",
  ifelse(n_pairs_fdr > 0L, "PASS", "FAIL"),
  n_pairs_fdr,
  ">0",
  "FATAL",
  "At least one FDR-supported PPI proximity pair is expected."
)

add_qc(
  "ppi_rescued_cross_axis_bridges_present",
  ifelse(n_integrated_rescued > 0L, "PASS", "WARN"),
  n_integrated_rescued,
  ">0 preferred",
  "WARNING",
  "No cross-axis bridge was rescued by external PPI context."
)

if (!is.na(coverage_median)) {
  add_qc(
    "seed_coverage_median_reasonable",
    ifelse(coverage_median >= 0.90, "PASS", "WARN"),
    sprintf("%.3f", coverage_median),
    ">=0.90 preferred",
    "WARNING",
    "Low median seed coverage would weaken network-proximity claims."
  )
}

if (!is.na(coverage_min)) {
  add_qc(
    "seed_coverage_min_reasonable",
    ifelse(coverage_min >= 0.50, "PASS", "WARN"),
    sprintf("%.3f", coverage_min),
    ">=0.50 preferred",
    "WARNING",
    "At least one seed group has low PPI node coverage."
  )
}

add_qc(
  "direct_overlap_missing_gene_audit_completed",
  "PASS",
  gene_audit[in_external_ppi_node_set == FALSE, .N],
  "audited",
  "INFO",
  "Genes absent from the external PPI node set should not be overclaimed as PPI-supported genes."
)

fatal_qc <- qc_log[status == "FAIL" & severity == "FATAL"]

# -----------------------------
# 10. Write refined tables
# -----------------------------

msg("Writing refined 07d tables...")

out_prox <- file.path(DIR_NET, "07d_class_axis_ppi_proximity_refined_v1.csv")
out_integrated <- file.path(DIR_NET, "07d_integrated_seed_ppi_bridge_refined_v1.csv")
out_core <- file.path(DIR_NET, "07d_core_fdr_supported_ppi_proximity_pairs_v1.csv")
out_direct <- file.path(DIR_NET, "07d_direct_ppi_edge_only_pairs_v1.csv")
out_rescued <- file.path(DIR_NET, "07d_ppi_rescued_cross_axis_bridges_v1.csv")
out_primary <- file.path(DIR_NET, "07d_primary_integrated_seed_ppi_bridges_v1.csv")
out_gene_audit <- file.path(DIR_NET, "07d_direct_overlap_gene_coverage_audit_v1.csv")
out_class_summary <- file.path(DIR_NET, "07d_class_ppi_integration_summary_v1.csv")

fwrite(prox_refined, out_prox, na = "")
fwrite(integrated_refined, out_integrated, na = "")
fwrite(core_proximity_pairs, out_core, na = "")
fwrite(direct_edge_only_pairs, out_direct, na = "")
fwrite(ppi_rescued_bridges, out_rescued, na = "")
fwrite(integrated_primary_bridges, out_primary, na = "")
fwrite(gene_audit, out_gene_audit, na = "")
fwrite(class_ppi_summary, out_class_summary, na = "")

fwrite(prox_refined, file.path(DIR_TABLES, "tableS27_class_axis_ppi_proximity_refined_v1.csv"), na = "")
fwrite(integrated_refined, file.path(DIR_TABLES, "tableS28_integrated_seed_ppi_bridge_refined_v1.csv"), na = "")
fwrite(gene_audit, file.path(DIR_TABLES, "tableS29_direct_overlap_gene_coverage_audit_v1.csv"), na = "")
fwrite(class_ppi_summary, file.path(DIR_TABLES, "tableS30_class_ppi_integration_summary_v1.csv"), na = "")
fwrite(summary_stats, file.path(DIR_QC, "07d_external_ppi_refinement_summary_v1.csv"), na = "")

if (nrow(fatal_qc) > 0L) {
  fwrite(qc_log, file.path(DIR_QC, "07d_external_ppi_refinement_qc_v1.csv"), na = "")
  msg("Fatal QC failures:")
  print(fatal_qc)
  fatal("07d failed fatal QC. See results/qc/07d_external_ppi_refinement_qc_v1.csv")
}

add_qc(
  "07d_gate",
  "PASS",
  "fatal failures: 0",
  "fatal failures: 0",
  "FATAL",
  "07d external PPI refinement completed successfully."
)

fwrite(qc_log, file.path(DIR_QC, "07d_external_ppi_refinement_qc_v1.csv"), na = "")

# -----------------------------
# 11. Figures
# -----------------------------

plot_manifest <- data.table(
  plot_name = character(),
  file_png = character(),
  file_pdf = character(),
  status = character(),
  manuscript_role = character(),
  guardrail = character()
)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  suppressPackageStartupMessages(library(ggplot2))
  
  msg("ggplot2 detected. Creating refined 07d figures...")
  
  fig8 <- ggplot(
    prox_refined,
    aes(
      x = target_class_label,
      y = toxicity_axis_label
    )
  ) +
    geom_point(
      aes(
        size = neg_log10_fdr_capped,
        fill = network_closeness_capped,
        shape = ppi_support_label
      ),
      color = "grey20",
      stroke = 0.35,
      alpha = 0.92
    ) +
    scale_shape_manual(
      values = c(
        "FDR-supported proximity" = 21,
        "Direct PPI edges only" = 24,
        "No positive proximity support" = 22,
        "Other/unclear" = 23
      ),
      drop = FALSE,
      name = "PPI support"
    ) +
    scale_size_continuous(
      range = c(1.5, 7.2),
      name = "-log10(FDR)\n(capped)"
    ) +
    scale_fill_gradient(
      low = "#f7fbff",
      high = "#08306b",
      name = "PPI closeness\n(-z, capped)"
    ) +
    labs(
      title = "External PPI proximity for target-class toxicity axes",
      subtitle = "Degree-bin matched randomization; higher PPI closeness indicates shorter-than-random network distance",
      x = "Target class",
      y = "Toxicity axis"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )
  
  fig8_png <- file.path(DIR_FIG, "07d_refined_fig8_external_ppi_proximity_dotmap_v1.png")
  fig8_pdf <- file.path(DIR_FIG, "07d_refined_fig8_external_ppi_proximity_dotmap_v1.pdf")
  
  save_plot_pair(fig8, fig8_png, fig8_pdf, width = 13.5, height = 8.5)
  
  plot_manifest <- rbind(
    plot_manifest,
    data.table(
      plot_name = "07d_refined_fig8_external_ppi_proximity_dotmap",
      file_png = fig8_png,
      file_pdf = fig8_pdf,
      status = "created",
      manuscript_role = "Main or supplementary external PPI proximity map.",
      guardrail = "Computational PPI proximity only; not causal validation."
    ),
    fill = TRUE
  )
  
  fig9_dt <- copy(integrated_refined)
  fig9_dt <- fig9_dt[is.finite(seed_score_log1p) & is.finite(network_closeness)]
  
  fig9 <- ggplot(
    fig9_dt,
    aes(
      x = seed_score_log1p,
      y = network_closeness
    )
  ) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey45") +
    geom_point(
      aes(
        size = pmax(direct_overlap_n, 0),
        fill = bridge_category_clean
      ),
      shape = 21,
      color = "grey20",
      stroke = 0.35,
      alpha = 0.88
    ) +
    scale_size_continuous(
      range = c(1.5, 8),
      name = "Direct seed overlap"
    ) +
    scale_fill_manual(
      values = c(
        "Seed + FDR PPI proximity" = "#1b9e77",
        "Cross-axis + PPI context" = "#d95f02",
        "Direct PPI edge context" = "#7570b3",
        "Seed-only / unresolved" = "#bdbdbd"
      ),
      drop = FALSE,
      name = "Integrated bridge class"
    ) +
    labs(
      title = "Integration of seed-overlap bridge score with external PPI proximity",
      subtitle = "Higher y-axis values indicate closer-than-random PPI proximity; x-axis uses log1p(seed bridge score)",
      x = "log1p(07b seed-overlap bridge score)",
      y = "External PPI closeness (-z)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(size = 11),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )
  
  fig9_png <- file.path(DIR_FIG, "07d_refined_fig9_seed_bridge_score_vs_ppi_proximity_v1.png")
  fig9_pdf <- file.path(DIR_FIG, "07d_refined_fig9_seed_bridge_score_vs_ppi_proximity_v1.pdf")
  
  save_plot_pair(fig9, fig9_png, fig9_pdf, width = 12.5, height = 8.0)
  
  plot_manifest <- rbind(
    plot_manifest,
    data.table(
      plot_name = "07d_refined_fig9_seed_bridge_score_vs_ppi_proximity",
      file_png = fig9_png,
      file_pdf = fig9_pdf,
      status = "created",
      manuscript_role = "Integration plot linking seed-overlap score to external PPI proximity.",
      guardrail = "Prioritization plot only; not clinical risk ranking."
    ),
    fill = TRUE
  )
  
  fig10_dt <- integrated_refined[
    ,
    .N,
    by = .(target_class_label, bridge_category_clean)
  ]
  
  class_fig10_order <- class_ppi_summary[
    order(
      -n_primary_integrated_bridges,
      -n_ppi_rescued_cross_axis_bridges,
      -n_direct_edge_context_bridges,
      n_seed_only_unresolved,
      target_class_label
    )
  ]$target_class_label
  
  fig10_dt[, target_class_label := factor(target_class_label, levels = rev(class_fig10_order))]
  
  fig10 <- ggplot(
    fig10_dt,
    aes(
      x = N,
      y = target_class_label,
      fill = bridge_category_clean
    )
  ) +
    geom_col(width = 0.72, color = "white", linewidth = 0.25) +
    scale_fill_manual(
      values = c(
        "Seed + FDR PPI proximity" = "#1b9e77",
        "Cross-axis + PPI context" = "#d95f02",
        "Direct PPI edge context" = "#7570b3",
        "Seed-only / unresolved" = "#bdbdbd"
      ),
      drop = FALSE,
      name = "Bridge class"
    ) +
    labs(
      title = "Class-level integration of seed bridges with external PPI context",
      subtitle = "Distribution of bridge evidence classes after external STRING physical PPI proximity analysis",
      x = "Number of bridge features",
      y = "Target class"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(size = 11),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )
  
  fig10_png <- file.path(DIR_FIG, "07d_refined_fig10_class_level_ppi_integration_balance_v1.png")
  fig10_pdf <- file.path(DIR_FIG, "07d_refined_fig10_class_level_ppi_integration_balance_v1.pdf")
  
  save_plot_pair(fig10, fig10_png, fig10_pdf, width = 12.0, height = 7.2)
  
  plot_manifest <- rbind(
    plot_manifest,
    data.table(
      plot_name = "07d_refined_fig10_class_level_ppi_integration_balance",
      file_png = fig10_png,
      file_pdf = fig10_pdf,
      status = "created",
      manuscript_role = "Optional supplementary figure summarizing PPI integration balance by class.",
      guardrail = "Evidence-balance visualization only; not clinical safety ranking."
    ),
    fill = TRUE
  )
  
} else {
  msg("ggplot2 not available. Skipping refined figure generation.")
  
  plot_manifest <- rbind(
    plot_manifest,
    data.table(
      plot_name = c(
        "07d_refined_fig8_external_ppi_proximity_dotmap",
        "07d_refined_fig9_seed_bridge_score_vs_ppi_proximity",
        "07d_refined_fig10_class_level_ppi_integration_balance"
      ),
      file_png = NA_character_,
      file_pdf = NA_character_,
      status = "skipped_ggplot2_not_available",
      manuscript_role = c(
        "Main or supplementary external PPI proximity map.",
        "Integration plot linking seed-overlap score to external PPI proximity.",
        "Optional supplementary PPI integration balance figure."
      ),
      guardrail = "Computational PPI proximity only; not causal validation."
    ),
    fill = TRUE
  )
}

fwrite(plot_manifest, file.path(DIR_QC, "07d_refined_plot_manifest_v1.csv"), na = "")

# -----------------------------
# 12. Manuscript text notes
# -----------------------------

methods_text <- c(
  "# Methods draft: external PPI refinement and manuscript prioritization",
  "",
  "The external PPI proximity layer was reviewed using the class-axis proximity output generated in 07c from the STRING physical interaction network. Class and toxicity-axis seed sets were evaluated using degree-bin matched randomization. Lower observed mean shortest-path distances relative to degree-matched random seed sets were summarized as negative proximity z-scores; for visualization, network closeness was represented as `-proximity_z`.",
  "",
  "The 07d refinement step did not recompute proximity statistics. Instead, it harmonized support tiers, audited direct-overlap genes against the external PPI node universe, separated FDR-supported proximity from direct-edge-only support, and generated manuscript-facing refined figures and supplementary tables.",
  "",
  "Interpretation guardrail: this analysis provides computational network-prioritization support only. It does not establish validated causal mechanisms, toxicity incidence, comparative clinical risk, or clinical safety ranking."
)

results_text <- c(
  "# Results draft: refined external PPI network proximity",
  "",
  sprintf(
    "The external STRING physical PPI layer contained %s unique symbol-level edges across %s genes.",
    format(nrow(ppi), big.mark = ","),
    format(uniqueN(ppi_genes), big.mark = ",")
  ),
  sprintf(
    "Seed coverage was high across target-class and toxicity-axis seed sets, with a median coverage fraction of %.3f and a minimum coverage fraction of %.3f.",
    coverage_median,
    coverage_min
  ),
  sprintf(
    "Across %d class–toxicity-axis pairs, %d pairs showed FDR-supported closer-than-random PPI proximity, while %d pairs retained only direct PPI-edge context and %d pairs lacked positive proximity support.",
    n_pairs,
    n_pairs_fdr,
    n_pairs_direct_only,
    n_pairs_no_support
  ),
  sprintf(
    "At the integrated bridge level, %d bridges were classified as primary seed-plus-PPI-supported bridges, %d cross-axis candidates were rescued by external PPI context, %d retained direct-edge-only context, and %d remained seed-only or unresolved.",
    n_integrated_primary,
    n_integrated_rescued,
    n_integrated_direct,
    n_integrated_unresolved
  ),
  "",
  "The strongest manuscript-facing interpretation should focus on externally supported network hypotheses rather than raw disproportionality alone. In particular, FDR-supported PPI proximity strengthens the biological plausibility of selected class–axis pairings, whereas direct-edge-only and unresolved pairs should remain secondary or supplementary."
)

caption_text <- c(
  "# Figure captions: refined 07d PPI figures",
  "",
  "## Refined Fig. 8. External PPI proximity for target-class toxicity axes",
  "Dot map of target-class by toxicity-axis pairs evaluated using the external STRING physical PPI network. Dot fill encodes PPI closeness, defined as `-proximity_z`, where larger values indicate shorter-than-random network distance under degree-bin matched randomization. Dot size encodes `-log10(FDR)`, capped for visualization. Shapes distinguish FDR-supported proximity from direct PPI-edge-only context and pairs without positive proximity support. This figure summarizes computational network support and does not imply causal validation.",
  "",
  "## Refined Fig. 9. Integration of seed-overlap bridge score with external PPI proximity",
  "Scatter plot integrating the 07b seed-overlap bridge score with external PPI closeness from 07c. The x-axis shows `log1p` seed-overlap bridge score, and the y-axis shows PPI closeness (`-proximity_z`). Bridge classes distinguish primary seed-plus-PPI-supported bridges, cross-axis candidates rescued by PPI context, direct-edge contextual bridges, and unresolved seed-only candidates.",
  "",
  "## Refined Fig. 10. Class-level integration of seed bridges with external PPI context",
  "Stacked bar chart summarizing how bridge features within each target class were classified after external PPI integration. The panel is intended as an evidence-balance summary, not as a clinical safety ranking."
)

guardrail_text <- c(
  "# Claim guardrail: 07d external PPI refinement",
  "",
  "Allowed claims:",
  "",
  "- External STRING physical PPI proximity supports selected target-class/toxicity-axis network hypotheses.",
  "- FDR-supported proximity suggests that some class and toxicity-axis seed sets are closer in the external PPI network than expected under degree-bin matched randomization.",
  "- Cross-axis candidates rescued by PPI context can be prioritized for mechanistic discussion or future validation.",
  "",
  "Forbidden claims:",
  "",
  "- Do not claim causality.",
  "- Do not claim incidence, risk, prevalence, or clinical safety ranking.",
  "- Do not imply that all direct-overlap genes are present in the external PPI network unless confirmed by the 07d gene coverage audit.",
  "- Do not treat direct PPI-edge-only support as equivalent to FDR-supported network proximity.",
  "",
  "Manuscript wording should use phrases such as `network-prioritized`, `PPI-supported hypothesis`, `computationally supported`, and `candidate mechanistic bridge`, not `validated mechanism`."
)

writeLines(methods_text, file.path(DIR_DOCS, "methods_external_ppi_refinement_07d_v1.md"))
writeLines(results_text, file.path(DIR_DOCS, "results_text_external_ppi_refinement_07d_v1.md"))
writeLines(caption_text, file.path(DIR_DOCS, "figure_captions_07d_v1.md"))
writeLines(guardrail_text, file.path(DIR_DOCS, "claim_guardrail_external_ppi_refinement_07d_v1.md"))

# -----------------------------
# 13. Console summary
# -----------------------------

msg("07d gate passed.")
msg("Summary:")
print(summary_stats)

msg("Top FDR-supported class-axis proximity pairs:")
print(
  core_proximity_pairs[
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
      empirical_fdr_bh,
      ppi_support_tier
    )
  ][1:min(.N, 20)]
)

msg("Top PPI-rescued cross-axis bridges:")
if (nrow(ppi_rescued_bridges) > 0L) {
  print(
    ppi_rescued_bridges[
      ,
      .(
        target_class_label,
        feature_label,
        toxicity_axis_label,
        network_bridge_score,
        direct_overlap_n,
        direct_overlap_genes_in_external_ppi,
        direct_overlap_genes_missing_from_external_ppi,
        proximity_z,
        empirical_fdr_bh,
        integrated_network_priority
      )
    ][1:min(.N, 20)]
  )
} else {
  msg("  None.")
}

msg("Direct-overlap gene coverage audit summary:")
print(
  gene_audit[
    ,
    .(
      n_rows = .N,
      n_unique_genes = uniqueN(gene_symbol),
      n_genes_in_external_ppi = uniqueN(gene_symbol[in_external_ppi_node_set == TRUE]),
      n_genes_missing_external_ppi = uniqueN(gene_symbol[in_external_ppi_node_set == FALSE])
    )
  ]
)

msg("Plot manifest:")
print(plot_manifest)

msg("Outputs:")
msg("  %s", out_prox)
msg("  %s", out_integrated)
msg("  %s", out_core)
msg("  %s", out_direct)
msg("  %s", out_rescued)
msg("  %s", out_primary)
msg("  %s", out_gene_audit)
msg("  %s", out_class_summary)
msg("  %s", file.path(DIR_TABLES, "tableS27_class_axis_ppi_proximity_refined_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS28_integrated_seed_ppi_bridge_refined_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS29_direct_overlap_gene_coverage_audit_v1.csv"))
msg("  %s", file.path(DIR_TABLES, "tableS30_class_ppi_integration_summary_v1.csv"))
msg("  %s", file.path(DIR_QC, "07d_external_ppi_refinement_summary_v1.csv"))
msg("  %s", file.path(DIR_QC, "07d_external_ppi_refinement_qc_v1.csv"))
msg("  %s", file.path(DIR_QC, "07d_refined_plot_manifest_v1.csv"))
msg("  %s", file.path(DIR_DOCS, "methods_external_ppi_refinement_07d_v1.md"))
msg("  %s", file.path(DIR_DOCS, "results_text_external_ppi_refinement_07d_v1.md"))
msg("  %s", file.path(DIR_DOCS, "figure_captions_07d_v1.md"))
msg("  %s", file.path(DIR_DOCS, "claim_guardrail_external_ppi_refinement_07d_v1.md"))

msg("Interpretation guardrail: 07d refines external PPI support for network-prioritized hypotheses only; no causal validation or clinical safety ranking is claimed.")