# ============================================================
# 07c0_prepare_string_physical_ppi_symbol_edges_v1.R
# Project: Anticancer Drug Toxicity Prediction
# Version: 07c0-v1.3
#
# Purpose:
#   Prepare an external human STRING physical PPI edge list
#   in the exact symbol-level format required by 07c:
#
#     data/raw/external_networks/ppi_edges_symbol_v1.csv
#
# Required output columns:
#   gene_a, gene_b, source, score
#
# Fix in v1.3:
#   - Fixes data.table seed coverage grouping bug.
#   - Adds cache validation so the already-created PPI edge file
#     can be reused instead of re-running expensive aggregation.
#
# Guardrail:
#   This script prepares an external STRING PPI layer.
#   It must not use project-derived seed-overlap edges as fake PPI.
# ============================================================

options(stringsAsFactors = FALSE)
options(scipen = 999)
options(timeout = max(1200, getOption("timeout")))

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required before running 07c0.", call. = FALSE)
  }
  library(data.table)
})

SCRIPT_ID <- "07c0-v1.3"
PROJECT_ROOT <- "D:/Research/My Articles/Anticancer Drug Toxicity Prediction"

path <- function(...) file.path(PROJECT_ROOT, ...)

DIR_RAW_EXT <- path("data", "raw", "external_networks")
DIR_PROC    <- path("data", "processed", "network_medicine")
DIR_QC      <- path("results", "qc")
DIR_TABLES  <- path("results", "tables")
DIR_DOCS    <- path("docs", "draft_text")

dir.create(DIR_RAW_EXT, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_PROC, recursive = TRUE, showWarnings = FALSE)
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

safe_median <- function(x) {
  x <- as_num(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(stats::median(x, na.rm = TRUE))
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

normalize_names <- function(nms) {
  out <- tolower(gsub("^#", "", nms))
  out <- gsub("\\s+", "_", out)
  out <- gsub("[^a-z0-9_]+", "_", out)
  out <- gsub("_+", "_", out)
  out <- gsub("^_|_$", "", out)
  out
}

detect_col <- function(dt, candidates, label) {
  found <- candidates[candidates %in% names(dt)][1]
  if (length(found) == 0L || is.na(found)) {
    diag_file <- write_diag(
      data.table(
        label = label,
        expected_candidates = paste(candidates, collapse = "; "),
        available_columns = paste(names(dt), collapse = "; ")
      ),
      paste0("07c0_missing_", label, "_column_v1.csv")
    )
    fatal("Could not detect required column for %s. Diagnostic: %s", label, diag_file)
  }
  found
}

read_gz_first_line <- function(fp) {
  con_local <- gzfile(fp, open = "rt")
  on.exit(try(close(con_local), silent = TRUE), add = TRUE)
  readLines(con_local, n = 1, warn = FALSE)
}

read_gz_with_base <- function(fp, sep_value) {
  con_local <- gzfile(fp, open = "rt")
  on.exit(try(close(con_local), silent = TRUE), add = TRUE)
  
  as.data.table(utils::read.table(
    con_local,
    header = TRUE,
    sep = sep_value,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    quote = "",
    fill = TRUE
  ))
}

read_gz_table_robust <- function(fp, expected_type = c("links", "info")) {
  expected_type <- match.arg(expected_type)
  
  msg("Reading compressed table: %s", basename(fp))
  
  first_line <- tryCatch(
    read_gz_first_line(fp),
    error = function(e) NA_character_
  )
  
  if (is.na(first_line) || !nzchar(first_line)) {
    fatal("Could not read header line from: %s", fp)
  }
  
  preferred_sep <- if (grepl("\t", first_line, fixed = TRUE)) "\t" else ""
  
  dt <- tryCatch(
    fread(fp, showProgress = TRUE),
    error = function(e) NULL
  )
  
  malformed_one_col <- FALSE
  if (!is.null(dt)) {
    malformed_one_col <- ncol(dt) == 1L && grepl("\\s+", names(dt)[1])
  }
  
  if (is.null(dt) || malformed_one_col) {
    if (is.null(dt)) {
      msg("fread() could not read gz directly; falling back to gzfile/read.table().")
    } else {
      msg("fread() produced one malformed column; falling back to gzfile/read.table().")
    }
    
    dt <- tryCatch(
      read_gz_with_base(fp, preferred_sep),
      error = function(e) NULL
    )
    
    if (is.null(dt) || ncol(dt) == 1L) {
      msg("Preferred separator failed; forcing whitespace-separated parsing.")
      dt <- tryCatch(
        read_gz_with_base(fp, ""),
        error = function(e) {
          fatal("Could not parse gz table %s. Error: %s", fp, conditionMessage(e))
        }
      )
    }
  }
  
  names(dt) <- normalize_names(names(dt))
  
  if (expected_type == "links" && ncol(dt) < 3L) {
    diag_file <- write_diag(
      data.table(
        file = fp,
        first_line = first_line,
        n_columns = ncol(dt),
        columns = paste(names(dt), collapse = "; ")
      ),
      "07c0_links_parse_failure_v1.csv"
    )
    fatal("STRING links file parsing failed. Diagnostic: %s", diag_file)
  }
  
  if (expected_type == "info" && ncol(dt) < 2L) {
    diag_file <- write_diag(
      data.table(
        file = fp,
        first_line = first_line,
        n_columns = ncol(dt),
        columns = paste(names(dt), collapse = "; ")
      ),
      "07c0_info_parse_failure_v1.csv"
    )
    fatal("STRING protein.info file parsing failed. Diagnostic: %s", diag_file)
  }
  
  msg("Parsed columns: %s", paste(names(dt), collapse = "; "))
  
  dt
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

STRING_VERSION <- Sys.getenv("STRING_VERSION", "12.0")
STRING_SPECIES <- Sys.getenv("STRING_SPECIES", "9606")

STRING_MIN_COMBINED_SCORE <- suppressWarnings(as.numeric(Sys.getenv("STRING_MIN_COMBINED_SCORE", "700")))
if (is.na(STRING_MIN_COMBINED_SCORE)) STRING_MIN_COMBINED_SCORE <- 700

NETWORK_MODE <- Sys.getenv("STRING_NETWORK_MODE", "physical")
if (!NETWORK_MODE %in% c("physical", "functional")) {
  NETWORK_MODE <- "physical"
}

FORCE_REBUILD <- tolower(Sys.getenv("FORCE_REBUILD_STRING_PPI", "false")) %in% c("true", "1", "yes", "y")

params <- data.table(
  parameter = c(
    "STRING_VERSION",
    "STRING_SPECIES",
    "STRING_MIN_COMBINED_SCORE",
    "STRING_NETWORK_MODE",
    "FORCE_REBUILD_STRING_PPI"
  ),
  value = c(
    STRING_VERSION,
    STRING_SPECIES,
    as.character(STRING_MIN_COMBINED_SCORE),
    NETWORK_MODE,
    as.character(FORCE_REBUILD)
  )
)

fwrite(params, file.path(DIR_QC, "07c0_string_ppi_parameter_audit_v1.csv"), na = "")

# -----------------------------
# 3. STRING URLs and local paths
# -----------------------------

if (NETWORK_MODE == "physical") {
  links_folder <- sprintf("protein.physical.links.v%s", STRING_VERSION)
  links_file_name <- sprintf("%s.protein.physical.links.v%s.txt.gz", STRING_SPECIES, STRING_VERSION)
  source_label <- sprintf("STRING_v%s_physical_score_ge_%s", STRING_VERSION, STRING_MIN_COMBINED_SCORE)
} else {
  links_folder <- sprintf("protein.links.v%s", STRING_VERSION)
  links_file_name <- sprintf("%s.protein.links.v%s.txt.gz", STRING_SPECIES, STRING_VERSION)
  source_label <- sprintf("STRING_v%s_functional_score_ge_%s", STRING_VERSION, STRING_MIN_COMBINED_SCORE)
}

info_folder <- sprintf("protein.info.v%s", STRING_VERSION)
info_file_name <- sprintf("%s.protein.info.v%s.txt.gz", STRING_SPECIES, STRING_VERSION)

base_url <- "https://stringdb-downloads.org/download"

links_url <- sprintf("%s/%s/%s", base_url, links_folder, links_file_name)
info_url  <- sprintf("%s/%s/%s", base_url, info_folder, info_file_name)

links_gz <- file.path(DIR_RAW_EXT, links_file_name)
info_gz  <- file.path(DIR_RAW_EXT, info_file_name)

preferred_output <- file.path(DIR_RAW_EXT, "ppi_edges_symbol_v1.csv")
string_specific_output <- file.path(DIR_RAW_EXT, "string_physical_ppi_edges_symbol_v1.csv")

url_manifest <- data.table(
  file_role = c("STRING_links", "STRING_protein_info"),
  url = c(links_url, info_url),
  local_file = c(links_gz, info_gz)
)

fwrite(url_manifest, file.path(DIR_QC, "07c0_string_download_manifest_v1.csv"), na = "")

# -----------------------------
# 4. Download helper
# -----------------------------

download_if_missing <- function(url, destfile) {
  if (file.exists(destfile) && file.info(destfile)$size > 0) {
    msg("File already exists, skipping download: %s", destfile)
    return(invisible(TRUE))
  }
  
  msg("Downloading: %s", basename(destfile))
  msg("Source URL: %s", url)
  
  ok <- FALSE
  err_msg <- NA_character_
  
  methods_to_try <- c("libcurl", "auto", "wininet")
  
  for (m in methods_to_try) {
    if (ok) break
    
    try_result <- tryCatch(
      {
        utils::download.file(
          url = url,
          destfile = destfile,
          mode = "wb",
          method = m,
          quiet = FALSE
        )
        TRUE
      },
      error = function(e) {
        err_msg <<- conditionMessage(e)
        FALSE
      }
    )
    
    if (isTRUE(try_result) && file.exists(destfile) && file.info(destfile)$size > 0) {
      ok <- TRUE
    }
  }
  
  if (!ok) {
    if (file.exists(destfile)) suppressWarnings(file.remove(destfile))
    
    readme <- c(
      "# Manual STRING download required",
      "",
      "Automatic download failed in R.",
      "",
      "Download these files manually from STRING and place them in:",
      "",
      paste0("- `", DIR_RAW_EXT, "`"),
      "",
      "Required files:",
      "",
      paste0("- `", links_file_name, "`"),
      paste0("- `", info_file_name, "`"),
      "",
      "URLs used by the script:",
      "",
      paste0("- ", links_url),
      paste0("- ", info_url),
      "",
      "After placing the files, rerun:",
      "",
      "`source(\"D:/Research/My Articles/Anticancer Drug Toxicity Prediction/code/R/07c0_prepare_string_physical_ppi_symbol_edges_v1.R\")`"
    )
    
    writeLines(readme, file.path(DIR_RAW_EXT, "README_manual_string_download_for_07c0.md"))
    
    fatal(
      "Download failed for %s. Last error: %s. Manual README written: %s",
      basename(destfile),
      err_msg,
      file.path(DIR_RAW_EXT, "README_manual_string_download_for_07c0.md")
    )
  }
  
  invisible(TRUE)
}

# -----------------------------
# 5. Cache check
# -----------------------------

cache_valid <- FALSE
ppi_for_07c <- NULL
ppi_symbol_final <- NULL

if (!FORCE_REBUILD && file.exists(preferred_output) && file.info(preferred_output)$size > 0) {
  msg("Existing PPI output detected. Validating cache: %s", preferred_output)
  
  cache_try <- tryCatch(
    fread(preferred_output, showProgress = FALSE),
    error = function(e) NULL
  )
  
  if (!is.null(cache_try)) {
    names(cache_try) <- normalize_names(names(cache_try))
    
    required_cache_cols <- c("gene_a", "gene_b", "source", "score")
    
    cache_valid <- all(required_cache_cols %in% names(cache_try)) &&
      nrow(cache_try) > 0L &&
      all(!is.na(clean_gene(cache_try$gene_a))) &&
      all(!is.na(clean_gene(cache_try$gene_b))) &&
      suppressWarnings(min(as_num(cache_try$score), na.rm = TRUE) >= STRING_MIN_COMBINED_SCORE)
    
    if (cache_valid) {
      ppi_for_07c <- cache_try[, .(
        gene_a = clean_gene(gene_a),
        gene_b = clean_gene(gene_b),
        source = clean_chr(source),
        score = as_num(score)
      )]
      
      ppi_for_07c <- ppi_for_07c[
        !is.na(gene_a) &
          !is.na(gene_b) &
          gene_a != gene_b &
          is.finite(score)
      ]
      
      msg("Cache accepted. Reusing existing symbol-level PPI with %s edges.", format(nrow(ppi_for_07c), big.mark = ","))
      add_qc(
        "ppi_cache_reused",
        "PASS",
        nrow(ppi_for_07c),
        ">0",
        "INFO",
        "Existing ppi_edges_symbol_v1.csv was valid and reused."
      )
    } else {
      msg("Existing PPI cache is invalid or incompatible; rebuilding from STRING gz files.")
      add_qc(
        "ppi_cache_reused",
        "WARN",
        "cache invalid",
        "valid gene_a/gene_b/source/score table",
        "WARNING",
        "Cache rejected; rebuilding."
      )
    }
  }
}

# -----------------------------
# 6. Build PPI from STRING if needed
# -----------------------------

if (!cache_valid) {
  msg("Preparing STRING external PPI input for 07c...")
  msg("Network mode: %s", NETWORK_MODE)
  msg("Minimum combined score: %s", STRING_MIN_COMBINED_SCORE)
  
  download_if_missing(links_url, links_gz)
  download_if_missing(info_url, info_gz)
  
  add_qc(
    "string_files_downloaded_or_present",
    ifelse(file.exists(links_gz) && file.exists(info_gz), "PASS", "FAIL"),
    paste(file.exists(links_gz), file.exists(info_gz), sep = "; "),
    "TRUE; TRUE",
    "FATAL",
    "STRING links and protein.info files must be present."
  )
  
  links_raw <- read_gz_table_robust(links_gz, expected_type = "links")
  info_raw <- read_gz_table_robust(info_gz, expected_type = "info")
  
  msg("STRING links raw rows: %s", format(nrow(links_raw), big.mark = ","))
  msg("STRING protein.info raw rows: %s", format(nrow(info_raw), big.mark = ","))
  
  info_id_col <- detect_col(
    info_raw,
    c("string_protein_id", "protein_external_id", "protein_id", "string_id"),
    "protein_info_id"
  )
  
  info_symbol_col <- detect_col(
    info_raw,
    c("preferred_name", "preferredname", "gene_name", "symbol", "gene_symbol"),
    "protein_info_symbol"
  )
  
  protein_map <- info_raw[
    ,
    .(
      string_protein_id = clean_chr(get(info_id_col)),
      gene_symbol = clean_gene(get(info_symbol_col))
    )
  ]
  
  protein_map <- unique(protein_map[!is.na(string_protein_id) & !is.na(gene_symbol)])
  
  if (nrow(protein_map) == 0L) {
    fatal("STRING protein.info mapping is empty after cleaning.")
  }
  
  protein_map <- protein_map[
    order(string_protein_id, gene_symbol)
  ][
    ,
    .(gene_symbol = gene_symbol[1]),
    by = string_protein_id
  ]
  
  fwrite(protein_map, file.path(DIR_PROC, "07c0_string_protein_to_symbol_map_v1.csv"), na = "")
  
  links_p1_col <- detect_col(
    links_raw,
    c("protein1", "protein_a", "string_protein_id_a", "node1"),
    "links_protein1"
  )
  
  links_p2_col <- detect_col(
    links_raw,
    c("protein2", "protein_b", "string_protein_id_b", "node2"),
    "links_protein2"
  )
  
  score_col <- detect_col(
    links_raw,
    c("combined_score", "score", "interaction_score", "confidence"),
    "links_score"
  )
  
  links <- links_raw[
    ,
    .(
      string_protein_a = clean_chr(get(links_p1_col)),
      string_protein_b = clean_chr(get(links_p2_col)),
      score = as_num(get(score_col))
    )
  ]
  
  links <- links[
    !is.na(string_protein_a) &
      !is.na(string_protein_b) &
      string_protein_a != string_protein_b &
      is.finite(score)
  ]
  
  links[, pass_score_filter := score >= STRING_MIN_COMBINED_SCORE]
  links_filtered <- links[pass_score_filter == TRUE]
  
  if (nrow(links_filtered) == 0L) {
    fatal(
      "No STRING edges remained after score filter >= %s. Lower STRING_MIN_COMBINED_SCORE and rerun.",
      STRING_MIN_COMBINED_SCORE
    )
  }
  
  setkey(protein_map, string_protein_id)
  
  links_mapped <- merge(
    links_filtered,
    protein_map,
    by.x = "string_protein_a",
    by.y = "string_protein_id",
    all.x = TRUE,
    sort = FALSE
  )
  setnames(links_mapped, "gene_symbol", "gene_a")
  
  links_mapped <- merge(
    links_mapped,
    protein_map,
    by.x = "string_protein_b",
    by.y = "string_protein_id",
    all.x = TRUE,
    sort = FALSE
  )
  setnames(links_mapped, "gene_symbol", "gene_b")
  
  links_mapped[, gene_a := clean_gene(gene_a)]
  links_mapped[, gene_b := clean_gene(gene_b)]
  
  mapping_audit <- data.table(
    metric = c(
      "raw_links",
      "links_after_basic_cleaning",
      "links_after_score_filter",
      "links_with_gene_a",
      "links_with_gene_b",
      "links_with_both_genes"
    ),
    value = c(
      as.character(nrow(links_raw)),
      as.character(nrow(links)),
      as.character(nrow(links_filtered)),
      as.character(links_mapped[!is.na(gene_a), .N]),
      as.character(links_mapped[!is.na(gene_b), .N]),
      as.character(links_mapped[!is.na(gene_a) & !is.na(gene_b), .N])
    )
  )
  
  fwrite(mapping_audit, file.path(DIR_QC, "07c0_string_mapping_audit_v1.csv"), na = "")
  
  ppi_symbol <- links_mapped[
    !is.na(gene_a) &
      !is.na(gene_b) &
      gene_a != gene_b,
    .(
      gene_a,
      gene_b,
      score,
      source = source_label,
      string_protein_a,
      string_protein_b
    )
  ]
  
  if (nrow(ppi_symbol) == 0L) {
    fatal("No symbol-level STRING PPI edges remained after mapping.")
  }
  
  ppi_symbol[, gene_min := pmin(gene_a, gene_b)]
  ppi_symbol[, gene_max := pmax(gene_a, gene_b)]
  
  msg("Collapsing duplicate STRING protein-level edges to unique symbol-level edges...")
  
  ppi_symbol_final <- ppi_symbol[
    ,
    .(
      score = max(score, na.rm = TRUE),
      source = collapse_clean(source),
      string_protein_a_examples = collapse_clean(head(unique(string_protein_a), 3)),
      string_protein_b_examples = collapse_clean(head(unique(string_protein_b), 3))
    ),
    by = .(gene_a = gene_min, gene_b = gene_max)
  ]
  
  ppi_symbol_final <- ppi_symbol_final[
    !is.na(gene_a) &
      !is.na(gene_b) &
      gene_a != gene_b
  ][
    order(-score, gene_a, gene_b)
  ]
  
  if (nrow(ppi_symbol_final) == 0L) {
    fatal("Final symbol-level PPI edge list is empty.")
  }
  
  ppi_for_07c <- ppi_symbol_final[
    ,
    .(
      gene_a,
      gene_b,
      source,
      score
    )
  ]
  
  fwrite(ppi_for_07c, preferred_output, na = "")
  fwrite(ppi_symbol_final, string_specific_output, na = "")
}

# -----------------------------
# 7. Seed coverage preview
# -----------------------------

msg("Computing seed coverage preview...")

target_seed_fp <- path("results", "network_medicine", "07a_target_class_gene_seed_dictionary_v1.csv")
tox_seed_fp <- path("results", "network_medicine", "07a_toxicity_axis_gene_seed_dictionary_v1.csv")

coverage_summary <- data.table(
  seed_type = character(),
  seed_group = character(),
  n_seed_genes = integer(),
  n_seed_genes_in_ppi = integer(),
  coverage_fraction = numeric(),
  missing_genes = character()
)

ppi_genes <- unique(c(clean_gene(ppi_for_07c$gene_a), clean_gene(ppi_for_07c$gene_b)))
ppi_genes <- ppi_genes[!is.na(ppi_genes)]

if (file.exists(target_seed_fp)) {
  target_seed <- safe_read(target_seed_fp)
  if (all(c("target_class", "gene_symbol") %in% names(target_seed))) {
    target_seed[, target_class := clean_chr(target_class)]
    target_seed[, gene_symbol := clean_gene(gene_symbol)]
    
    target_cov <- target_seed[
      !is.na(target_class) & !is.na(gene_symbol),
      .(
        n_seed_genes = uniqueN(gene_symbol),
        n_seed_genes_in_ppi = uniqueN(gene_symbol[gene_symbol %in% ppi_genes]),
        missing_genes = collapse_genes(setdiff(unique(gene_symbol), ppi_genes))
      ),
      by = .(seed_group = target_class)
    ]
    
    target_cov[, seed_type := "target_class"]
    target_cov[, coverage_fraction := round(n_seed_genes_in_ppi / pmax(n_seed_genes, 1), 4)]
    
    setcolorder(
      target_cov,
      c("seed_type", "seed_group", "n_seed_genes", "n_seed_genes_in_ppi", "coverage_fraction", "missing_genes")
    )
    
    coverage_summary <- rbind(coverage_summary, target_cov, fill = TRUE)
  }
}

if (file.exists(tox_seed_fp)) {
  tox_seed <- safe_read(tox_seed_fp)
  if (all(c("toxicity_axis", "gene_symbol") %in% names(tox_seed))) {
    tox_seed[, toxicity_axis := clean_chr(toxicity_axis)]
    tox_seed[, gene_symbol := clean_gene(gene_symbol)]
    
    tox_cov <- tox_seed[
      !is.na(toxicity_axis) & !is.na(gene_symbol),
      .(
        n_seed_genes = uniqueN(gene_symbol),
        n_seed_genes_in_ppi = uniqueN(gene_symbol[gene_symbol %in% ppi_genes]),
        missing_genes = collapse_genes(setdiff(unique(gene_symbol), ppi_genes))
      ),
      by = .(seed_group = toxicity_axis)
    ]
    
    tox_cov[, seed_type := "toxicity_axis"]
    tox_cov[, coverage_fraction := round(n_seed_genes_in_ppi / pmax(n_seed_genes, 1), 4)]
    
    setcolorder(
      tox_cov,
      c("seed_type", "seed_group", "n_seed_genes", "n_seed_genes_in_ppi", "coverage_fraction", "missing_genes")
    )
    
    coverage_summary <- rbind(coverage_summary, tox_cov, fill = TRUE)
  }
}

if (nrow(coverage_summary) > 0L) {
  fwrite(coverage_summary, file.path(DIR_QC, "07c0_seed_coverage_preview_v1.csv"), na = "")
} else {
  add_qc(
    "seed_coverage_preview_available",
    "WARN",
    "0 rows",
    ">0 rows preferred",
    "WARNING",
    "Could not compute seed coverage preview; upstream seed files may be absent or malformed."
  )
}

# -----------------------------
# 8. Resource note
# -----------------------------

resource_note <- c(
  "# 07c0 STRING physical PPI preparation note",
  "",
  paste0("STRING version: ", STRING_VERSION),
  paste0("Species: ", STRING_SPECIES),
  paste0("Network mode: ", NETWORK_MODE),
  paste0("Minimum combined score: ", STRING_MIN_COMBINED_SCORE),
  "",
  "Output generated for 07c:",
  "",
  paste0("`", preferred_output, "`"),
  "",
  "This file contains symbol-level undirected PPI edges with columns:",
  "",
  "- `gene_a`",
  "- `gene_b`",
  "- `source`",
  "- `score`",
  "",
  "The script uses STRING protein.info to map STRING protein IDs to preferred gene names.",
  "",
  "Guardrail:",
  "",
  "This is an external PPI preparation step. It does not use project-derived seed-overlap edges as the PPI network."
)

writeLines(resource_note, file.path(DIR_DOCS, "methods_string_ppi_preparation_07c0_v1.md"))

# -----------------------------
# 9. QC
# -----------------------------

resource_audit <- data.table(
  metric = c(
    "string_version",
    "string_species",
    "network_mode",
    "score_threshold",
    "symbol_level_unique_edges",
    "symbol_level_unique_genes",
    "preferred_output",
    "string_specific_output",
    "ppi_cache_used",
    "median_seed_coverage_preview"
  ),
  value = c(
    STRING_VERSION,
    STRING_SPECIES,
    NETWORK_MODE,
    as.character(STRING_MIN_COMBINED_SCORE),
    as.character(nrow(ppi_for_07c)),
    as.character(uniqueN(ppi_genes)),
    preferred_output,
    string_specific_output,
    as.character(cache_valid),
    ifelse(nrow(coverage_summary) > 0L, sprintf("%.3f", safe_median(coverage_summary$coverage_fraction)), "not_computed")
  )
)

fwrite(resource_audit, file.path(DIR_QC, "07c0_string_ppi_resource_audit_v1.csv"), na = "")
fwrite(resource_audit, file.path(DIR_TABLES, "tableS26a_string_ppi_resource_audit_v1.csv"), na = "")

add_qc(
  "final_ppi_file_created",
  ifelse(file.exists(preferred_output), "PASS", "FAIL"),
  preferred_output,
  "file exists",
  "FATAL",
  "Preferred 07c PPI file must be created."
)

add_qc(
  "final_ppi_has_required_columns",
  ifelse(all(c("gene_a", "gene_b", "source", "score") %in% names(ppi_for_07c)), "PASS", "FAIL"),
  paste(names(ppi_for_07c), collapse = "; "),
  "gene_a; gene_b; source; score",
  "FATAL",
  "07c requires these columns."
)

add_qc(
  "final_ppi_nonempty",
  ifelse(nrow(ppi_for_07c) > 0L, "PASS", "FAIL"),
  nrow(ppi_for_07c),
  ">0",
  "FATAL",
  "Final PPI edge list must not be empty."
)

add_qc(
  "final_ppi_unique_genes_reasonable",
  ifelse(uniqueN(ppi_genes) >= 1000L, "PASS", "WARN"),
  uniqueN(ppi_genes),
  ">=1000 preferred",
  "WARNING",
  "Small PPI network may weaken 07c proximity results."
)

add_qc(
  "score_threshold_applied",
  ifelse(min(ppi_for_07c$score, na.rm = TRUE) >= STRING_MIN_COMBINED_SCORE, "PASS", "FAIL"),
  min(ppi_for_07c$score, na.rm = TRUE),
  paste0(">=", STRING_MIN_COMBINED_SCORE),
  "FATAL",
  "All exported edges should satisfy STRING score threshold."
)

if (nrow(coverage_summary) > 0L) {
  add_qc(
    "seed_coverage_preview_reasonable",
    ifelse(safe_median(coverage_summary$coverage_fraction) >= 0.50, "PASS", "WARN"),
    sprintf("%.3f", safe_median(coverage_summary$coverage_fraction)),
    ">=0.50 preferred",
    "WARNING",
    "Low seed coverage will weaken 07c proximity interpretation."
  )
}

fatal_qc <- qc_log[status == "FAIL" & severity == "FATAL"]

if (nrow(fatal_qc) > 0L) {
  fwrite(qc_log, file.path(DIR_QC, "07c0_string_ppi_preparation_qc_v1.csv"), na = "")
  msg("Fatal QC failures:")
  print(fatal_qc)
  fatal("07c0 failed fatal QC. See results/qc/07c0_string_ppi_preparation_qc_v1.csv")
}

add_qc(
  "07c0_gate",
  "PASS",
  "fatal failures: 0",
  "fatal failures: 0",
  "FATAL",
  "STRING physical PPI symbol edge list prepared successfully."
)

fwrite(qc_log, file.path(DIR_QC, "07c0_string_ppi_preparation_qc_v1.csv"), na = "")

# -----------------------------
# 10. Console summary
# -----------------------------

msg("07c0 gate passed.")
msg("STRING physical PPI edge list is ready for 07c.")

msg("Resource audit:")
print(resource_audit)

msg("PPI preview:")
print(ppi_for_07c[1:min(.N, 20)])

if (nrow(coverage_summary) > 0L) {
  msg("Seed coverage preview:")
  print(coverage_summary[order(coverage_fraction)][1:min(.N, 25)])
}

msg("Outputs:")
msg("  %s", preferred_output)
msg("  %s", string_specific_output)
msg("  %s", file.path(DIR_PROC, "07c0_string_protein_to_symbol_map_v1.csv"))
msg("  %s", file.path(DIR_QC, "07c0_string_download_manifest_v1.csv"))
msg("  %s", file.path(DIR_QC, "07c0_string_mapping_audit_v1.csv"))
msg("  %s", file.path(DIR_QC, "07c0_string_ppi_resource_audit_v1.csv"))
msg("  %s", file.path(DIR_QC, "07c0_seed_coverage_preview_v1.csv"))
msg("  %s", file.path(DIR_QC, "07c0_string_ppi_preparation_qc_v1.csv"))
msg("  %s", file.path(DIR_DOCS, "methods_string_ppi_preparation_07c0_v1.md"))

msg("Next step:")
msg("  source(\"D:/Research/My Articles/Anticancer Drug Toxicity Prediction/code/R/07c_external_ppi_network_proximity_v1.R\")")