# =========================================================
# 01_faers_download_preprocess.R
# Phase 1A: Download, unzip, locate, and preprocess FAERS ASCII quarterly files
# Target window: 2014Q1 to 2025Q4
# Output: per-quarter RDS files for DEMO/DRUG/REAC/OUTC/INDI
# =========================================================

source("code/R/_config_project.R")

# -----------------------------
# Parameters
# -----------------------------
FAERS_YEAR_START <- 2014L
FAERS_YEAR_END   <- 2025L
TABLES_KEEP      <- c("demo", "drug", "reac", "outc", "indi")

DIR_FAERS_ZIPS   <- file.path(DIR_RAW_FAERS, "zips")
DIR_FAERS_UNZIP  <- file.path(DIR_RAW_FAERS, "unzipped")
DIR_FAERS_QRDS   <- file.path(DIR_PROC_FAERS, "quarterly_rds")
DIR_FAERS_MANIF  <- file.path(DIR_PROC_FAERS, "manifests")

dir.create(DIR_FAERS_ZIPS,  recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FAERS_UNZIP, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FAERS_QRDS,  recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FAERS_MANIF, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Packages
# -----------------------------
pkg_needed <- c("data.table", "stringr", "fs")
to_install <- pkg_needed[!vapply(pkg_needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(to_install)) install.packages(to_install)

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(fs)
})

options(timeout = max(600, getOption("timeout")))

# -----------------------------
# Utility functions
# -----------------------------
make_quarter_grid <- function(year_start, year_end) {
  dt <- CJ(year = year_start:year_end, quarter = 1:4)
  dt[, quarter_id := paste0(year, "Q", quarter)]
  dt[, zip_name := paste0("faers_ascii_", year, "Q", quarter, ".zip")]
  dt[, zip_url  := paste0("https://fis.fda.gov/content/Exports/", zip_name)]
  dt[, zip_path := file.path(DIR_FAERS_ZIPS, zip_name)]
  dt[, extract_dir := file.path(DIR_FAERS_UNZIP, quarter_id)]
  dt[]
}

safe_download <- function(url, destfile) {
  if (file.exists(destfile) && file.info(destfile)$size > 0) {
    return(list(ok = TRUE, msg = "already_exists"))
  }
  tryCatch({
    download.file(url = url, destfile = destfile, mode = "wb", quiet = FALSE)
    list(ok = file.exists(destfile) && file.info(destfile)$size > 0, msg = "downloaded")
  }, error = function(e) {
    list(ok = FALSE, msg = conditionMessage(e))
  })
}

safe_unzip <- function(zip_path, extract_dir) {
  marker <- file.path(extract_dir, ".unzipped_ok")
  if (file.exists(marker)) {
    return(list(ok = TRUE, msg = "already_unzipped"))
  }
  dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
  tryCatch({
    unzip(zipfile = zip_path, exdir = extract_dir)
    file.create(marker)
    list(ok = TRUE, msg = "unzipped")
  }, error = function(e) {
    list(ok = FALSE, msg = conditionMessage(e))
  })
}

find_table_file <- function(extract_dir, token) {
  files <- dir_ls(extract_dir, recurse = TRUE, type = "file")
  if (!length(files)) return(NA_character_)
  
  b <- basename(files)
  idx <- grepl(paste0("(?i)", token), b, perl = TRUE) &
    grepl("\\.(txt|TXT)$", b)
  
  if (!any(idx)) return(NA_character_)
  files[which(idx)[1]]
}

drop_junk_cols <- function(dt) {
  if (!ncol(dt)) return(dt)
  
  junk_idx <- which(
    names(dt) %in% c("", "x", "x_") &
      vapply(dt, function(x) all(is.na(x) | x == ""), logical(1))
  )
  
  if (length(junk_idx)) {
    dt[, (junk_idx) := NULL]
  }
  dt
}

normalize_names <- function(nm) {
  nm <- tolower(nm)
  nm <- gsub("[^a-z0-9]+", "_", nm)
  nm <- gsub("^_+|_+$", "", nm)
  nm
}

read_faers_ascii <- function(path, quarter_id, table_name) {
  dt <- fread(
    file = path,
    sep = "$",
    header = TRUE,
    quote = "",
    fill = TRUE,
    na.strings = c("", "NULL"),
    showProgress = TRUE,
    encoding = "Latin-1"
  )
  
  setDT(dt)
  setnames(dt, normalize_names(names(dt)))
  dt <- drop_junk_cols(dt)
  
  # force common IDs to character if present
  for (id_col in c("primaryid", "caseid", "isr")) {
    if (id_col %in% names(dt)) {
      dt[, (id_col) := as.character(get(id_col))]
    }
  }
  
  dt[, source_quarter := quarter_id]
  dt[, source_table   := table_name]
  
  dt[]
}

save_quarter_table <- function(dt, quarter_id, table_name) {
  qdir <- file.path(DIR_FAERS_QRDS, quarter_id)
  dir.create(qdir, recursive = TRUE, showWarnings = FALSE)
  
  out_rds <- file.path(qdir, paste0(table_name, ".rds"))
  saveRDS(dt, out_rds, compress = "xz")
  out_rds
}

# -----------------------------
# Build quarter manifest
# -----------------------------
qdt <- make_quarter_grid(FAERS_YEAR_START, FAERS_YEAR_END)
qdt[, `:=`(
  download_ok = FALSE,
  download_msg = NA_character_,
  unzip_ok = FALSE,
  unzip_msg = NA_character_
)]

cat("Planned FAERS quarters:", nrow(qdt), "\n")
print(qdt[, .(quarter_id, zip_name)][1:8])

# -----------------------------
# Download and unzip
# -----------------------------
for (i in seq_len(nrow(qdt))) {
  qid <- qdt$quarter_id[i]
  cat("\n============================\n")
  cat("Quarter:", qid, "\n")
  cat("============================\n")
  
  dl <- safe_download(qdt$zip_url[i], qdt$zip_path[i])
  qdt$download_ok[i]  <- isTRUE(dl$ok)
  qdt$download_msg[i] <- dl$msg
  cat("Download:", dl$msg, "\n")
  
  if (!isTRUE(dl$ok)) next
  
  uz <- safe_unzip(qdt$zip_path[i], qdt$extract_dir[i])
  qdt$unzip_ok[i]  <- isTRUE(uz$ok)
  qdt$unzip_msg[i] <- uz$msg
  cat("Unzip:", uz$msg, "\n")
}

# save download/unzip manifest
fwrite(qdt, file.path(DIR_FAERS_MANIF, "faers_download_unzip_manifest.csv"))

# -----------------------------
# Locate core ASCII tables
# -----------------------------
table_manifest <- rbindlist(lapply(seq_len(nrow(qdt)), function(i) {
  qid <- qdt$quarter_id[i]
  edir <- qdt$extract_dir[i]
  
  out <- data.table(
    quarter_id = qid,
    table_name = TABLES_KEEP,
    file_path = NA_character_
  )
  
  if (!isTRUE(qdt$unzip_ok[i])) {
    return(out)
  }
  
  for (j in seq_along(TABLES_KEEP)) {
    out$file_path[j] <- find_table_file(edir, TABLES_KEEP[j])
  }
  out
}), fill = TRUE)

table_manifest[, exists_file := !is.na(file_path) & file.exists(file_path)]
fwrite(table_manifest, file.path(DIR_FAERS_MANIF, "faers_table_file_manifest.csv"))

cat("\nTable file availability summary:\n")
print(table_manifest[, .(
  n_quarters = .N,
  n_found = sum(exists_file, na.rm = TRUE)
), by = table_name])

# -----------------------------
# Read and save per-quarter processed tables
# -----------------------------
process_log <- rbindlist(lapply(seq_len(nrow(table_manifest)), function(i) {
  qid   <- table_manifest$quarter_id[i]
  tname <- table_manifest$table_name[i]
  fpath <- table_manifest$file_path[i]
  
  out <- data.table(
    quarter_id = qid,
    table_name = tname,
    file_path = fpath,
    exists_file = isTRUE(table_manifest$exists_file[i]),
    read_ok = FALSE,
    save_path = NA_character_,
    n_rows = NA_integer_,
    n_cols = NA_integer_,
    error_msg = NA_character_
  )
  
  if (!isTRUE(out$exists_file)) {
    out$error_msg <- "file_not_found"
    return(out)
  }
  
  cat("\n[READ] ", qid, " :: ", tname, "\n", sep = "")
  
  tryCatch({
    dt <- read_faers_ascii(fpath, qid, tname)
    sp <- save_quarter_table(dt, qid, tname)
    
    out$read_ok   <- TRUE
    out$save_path <- sp
    out$n_rows    <- nrow(dt)
    out$n_cols    <- ncol(dt)
    
    rm(dt)
    gc()
    
    out
  }, error = function(e) {
    out$error_msg <- conditionMessage(e)
    out
  })
}), fill = TRUE)

fwrite(process_log, file.path(DIR_FAERS_MANIF, "faers_quarter_process_log.csv"))

# -----------------------------
# QC summary
# -----------------------------
qc_summary <- process_log[, .(
  quarters_total = uniqueN(quarter_id),
  quarters_ok    = uniqueN(quarter_id[read_ok == TRUE]),
  files_ok       = sum(read_ok, na.rm = TRUE),
  total_rows     = sum(n_rows, na.rm = TRUE)
), by = table_name]

fwrite(qc_summary, file.path(DIR_FAERS_MANIF, "faers_qc_summary.csv"))

cat("\n============================\n")
cat("FAERS preprocessing summary\n")
cat("============================\n")
print(qc_summary)

cat("\nFailed entries (if any):\n")
print(process_log[read_ok == FALSE, .(quarter_id, table_name, error_msg)][1:30])

cat("\nKey output files:\n")
cat(" -", file.path(DIR_FAERS_MANIF, "faers_download_unzip_manifest.csv"), "\n")
cat(" -", file.path(DIR_FAERS_MANIF, "faers_table_file_manifest.csv"), "\n")
cat(" -", file.path(DIR_FAERS_MANIF, "faers_quarter_process_log.csv"), "\n")
cat(" -", file.path(DIR_FAERS_MANIF, "faers_qc_summary.csv"), "\n")
cat(" - per-quarter RDSs under:", DIR_FAERS_QRDS, "\n")