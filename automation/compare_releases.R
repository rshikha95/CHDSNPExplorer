# compare_releases.R
# Keeps a dated copy of every pipeline build and shows what changed between two releases,
# including the number of NON-CODING variants (GWAS and ClinVar) and their 150 bp BED windows.
#
# Step 1 (every run): call archive_release() right after build_final_database()
# Step 2 (from the second release on): call compare_releases(old_db, new_db)
#
# Table and column names follow your build_final_database() function:
#   S2_GWAS_SNPs (SNPS), S3_ClinVar_SNPs ("RS# (dbSNP)"), S4_Putative_Enhancers_Detailed
#   (Enhancer_Coord, rs_ID), S5_TFBS_Motifs (sequence_name), S6_Conservation, S7_eQTL_Overlaps

suppressPackageStartupMessages({
  library(DBI)
  library(RSQLite)
  library(dplyr)
  library(readr)
  library(here)
})

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Reads the last "Found N non-coding GWAS/ClinVar variants" lines of the pipeline log
parse_noncoding_counts <- function(log_path = here::here("pipeline_run.log")) {
  out <- c(gwas = NA_integer_, clinvar = NA_integer_)
  if (!file.exists(log_path)) return(out)
  lines <- readLines(log_path, warn = FALSE)
  last_number <- function(pattern) {
    hit <- grep(pattern, lines, value = TRUE)
    if (!length(hit)) return(NA_integer_)
    as.integer(sub(".*Found ([0-9]+) non-coding.*", "\\1", tail(hit, 1)))
  }
  out[["gwas"]]    <- last_number("Found [0-9]+ non-coding GWAS variants")
  out[["clinvar"]] <- last_number("Found [0-9]+ non-coding ClinVar variants")
  out
}

n_lines <- function(f) if (file.exists(f)) length(readLines(f, warn = FALSE)) else NA_integer_

norm_rs <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != "" & x != "-1"]
  unique(ifelse(grepl("^rs", x), x, paste0("rs", x)))
}

get_keys <- function(con, sql) {
  x <- tryCatch(dbGetQuery(con, sql)[[1]], error = function(e) NULL)
  if (is.null(x)) return(NULL)
  unique(x[!is.na(x) & x != ""])
}

# BED file to a set of "chr:start:end" keys
bed_keys <- function(f) {
  if (!file.exists(f)) return(NULL)
  x <- readLines(f, warn = FALSE)
  x <- x[nzchar(x)]
  unique(vapply(strsplit(x, "\t"), function(p) paste(p[1:3], collapse = ":"), ""))
}

# ---------------------------------------------------------------------------
# Step 1: archive the current build (the next run overwrites the originals)
# ---------------------------------------------------------------------------
# noncoding_counts: optional, for example c(gwas = 3844, clinvar = 3114). If NULL the numbers are
# read from pipeline_run.log.
archive_release <- function(db_path   = here::here("processed_data", "chd_supplementary_data.sqlite"),
                            bed_gwas  = here::here("processed_data", "gwas_noncoding_uniq_expanded_coords.bed"),
                            bed_clin  = here::here("processed_data", "clinvar_noncoding_uniq_expand_coords.bed"),
                            log_path  = here::here("pipeline_run.log"),
                            release_dir = here::here("releases"),
                            noncoding_counts = NULL,
                            overwrite = FALSE,
                            stamp = format(Sys.Date(), "%Y-%m-%d")) {
  stopifnot(file.exists(db_path))
  dir.create(release_dir, showWarnings = FALSE, recursive = TRUE)
  base  <- file.path(release_dir, paste0("chd_", stamp))

  copy_file <- function(from, to) {
    if (!file.exists(from)) { message("Not found, not archived: ", from); return(invisible(FALSE)) }
    if (file.exists(to) && !overwrite) { message("Already archived: ", basename(to)); return(invisible(TRUE)) }
    file.copy(from, to, overwrite = TRUE)
    message("Archived: ", basename(to))
    invisible(TRUE)
  }
  copy_file(db_path,  paste0(base, ".sqlite"))
  copy_file(bed_gwas, paste0(base, "_gwas_noncoding.bed"))
  copy_file(bed_clin, paste0(base, "_clinvar_noncoding.bed"))

  # One row of key numbers per release, read from the archived copies
  nc <- if (is.null(noncoding_counts)) parse_noncoding_counts(log_path) else noncoding_counts
  con <- dbConnect(SQLite(), paste0(base, ".sqlite"), flags = SQLITE_RO)
  on.exit(dbDisconnect(con), add = TRUE)
  q1 <- function(sql) tryCatch(as.integer(dbGetQuery(con, sql)[[1]]), error = function(e) NA_integer_)

  row <- data.frame(
    release                   = stamp,
    gwas_chd_snps             = q1("SELECT COUNT(DISTINCT SNPS) FROM S2_GWAS_SNPs"),
    clinvar_chd_rows          = q1("SELECT COUNT(*) FROM S3_ClinVar_SNPs"),
    gwas_noncoding_found      = as.integer(nc[["gwas"]]),
    clinvar_noncoding_found   = as.integer(nc[["clinvar"]]),
    gwas_noncoding_windows    = n_lines(paste0(base, "_gwas_noncoding.bed")),
    clinvar_noncoding_windows = n_lines(paste0(base, "_clinvar_noncoding.bed")),
    enhancers                 = q1("SELECT COUNT(DISTINCT Enhancer_Coord) FROM S4_Putative_Enhancers_Detailed"),
    enhancer_snp_pairs        = q1("SELECT COUNT(*) FROM (SELECT DISTINCT rs_ID, Enhancer_Coord FROM S4_Putative_Enhancers_Detailed)"),
    enhancers_with_eqtl       = q1("SELECT COUNT(DISTINCT Enhancer_Coord) FROM S7_eQTL_Overlaps"),
    stringsAsFactors = FALSE
  )

  log_file <- file.path(release_dir, "release_log.tsv")
  old <- NULL
  if (file.exists(log_file)) {
    old <- read_tsv(log_file, col_types = cols(release = col_character(), .default = col_integer()),
                    show_col_types = FALSE)
    old <- old[old$release != stamp, ]          # a rerun on the same day replaces its row
  }
  write_tsv(bind_rows(old, row), log_file)
  message("Release log updated: ", log_file)
  print(as.data.frame(row), row.names = FALSE)
  invisible(row)
}

show_release_log <- function(release_dir = here::here("releases")) {
  f <- file.path(release_dir, "release_log.tsv")
  if (!file.exists(f)) stop("No release log yet. Run archive_release() first.")
  as.data.frame(read_tsv(f, col_types = cols(release = col_character(), .default = col_integer()),
                         show_col_types = FALSE))
}

# ---------------------------------------------------------------------------
# Step 2: compare two releases
# ---------------------------------------------------------------------------
compare_releases <- function(old_db,
                             new_db,
                             out_dir = here::here("release_reports"),
                             clinsig_col = "ClinicalSignificance") {
  stopifnot(file.exists(old_db), file.exists(new_db))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  old_tag <- sub("^chd_(.*)\\.sqlite$", "\\1", basename(old_db))
  new_tag <- sub("^chd_(.*)\\.sqlite$", "\\1", basename(new_db))
  tag <- paste0(old_tag, "_vs_", new_tag)

  old <- dbConnect(SQLite(), old_db, flags = SQLITE_RO)
  new <- dbConnect(SQLite(), new_db, flags = SQLITE_RO)
  on.exit({ dbDisconnect(old); dbDisconnect(new) }, add = TRUE)

  layer_row <- function(nm, o, n) {
    added   <- setdiff(n, o)
    removed <- setdiff(o, n)
    if (length(added))   write_lines(sort(added),   file.path(out_dir, paste0(tag, "_", nm, "_added.txt")))
    if (length(removed)) write_lines(sort(removed), file.path(out_dir, paste0(tag, "_", nm, "_removed.txt")))
    tibble(layer = nm, old = length(o), new = length(n),
           added = length(added), removed = length(removed),
           pct_change = round(100 * (length(n) - length(o)) / max(length(o), 1), 1))
  }

  # Layers read from the databases
  db_layers <- list(
    GWAS_SNPs          = "SELECT DISTINCT SNPS FROM S2_GWAS_SNPs",
    ClinVar_SNPs       = "SELECT DISTINCT \"RS# (dbSNP)\" FROM S3_ClinVar_SNPs",
    Enhancers          = "SELECT DISTINCT Enhancer_Coord FROM S4_Putative_Enhancers_Detailed",
    Enhancer_SNP_pairs = "SELECT DISTINCT rs_ID || '|' || Enhancer_Coord FROM S4_Putative_Enhancers_Detailed",
    TFBS_enhancers     = "SELECT DISTINCT sequence_name FROM S5_TFBS_Motifs",
    Conservation_rows  = "SELECT DISTINCT Enhancer_Coord FROM S6_Conservation",
    eQTL_enhancers     = "SELECT DISTINCT Enhancer_Coord FROM S7_eQTL_Overlaps"
  )
  rows <- lapply(names(db_layers), function(nm) {
    o <- get_keys(old, db_layers[[nm]]); n <- get_keys(new, db_layers[[nm]])
    if (is.null(o) || is.null(n)) { message("Skipping layer ", nm, " (table or column not found)"); return(NULL) }
    layer_row(nm, o, n)
  })

  # Layers read from the archived non-coding BED files (150 bp windows)
  sibling <- function(db, suffix) sub("\\.sqlite$", suffix, db)
  bed_layers <- list(NonCoding_GWAS_windows    = "_gwas_noncoding.bed",
                     NonCoding_ClinVar_windows = "_clinvar_noncoding.bed")
  bed_rows <- lapply(names(bed_layers), function(nm) {
    o <- bed_keys(sibling(old_db, bed_layers[[nm]])); n <- bed_keys(sibling(new_db, bed_layers[[nm]]))
    if (is.null(o) || is.null(n)) {
      message("Skipping layer ", nm, " (archived BED file missing for one release; use archive_release())")
      return(NULL)
    }
    layer_row(nm, o, n)
  })
  summary_tbl <- bind_rows(c(rows, bed_rows))

  # Key numbers per release from release_log.tsv (includes the "Found N non-coding variants" counts)
  key_tbl <- NULL
  log_file <- file.path(dirname(old_db), "release_log.tsv")
  if (file.exists(log_file)) {
    lg <- read_tsv(log_file, col_types = cols(release = col_character(), .default = col_integer()),
                   show_col_types = FALSE)
    o <- lg[lg$release == old_tag, ]
    n <- lg[lg$release == new_tag, ]
    if (nrow(o) == 1 && nrow(n) == 1) {
      metrics <- setdiff(names(lg), "release")
      key_tbl <- tibble(metric = metrics, old = unlist(o[metrics]), new = unlist(n[metrics])) %>%
        mutate(change = new - old, pct_change = round(100 * change / pmax(old, 1), 1))
      write_tsv(key_tbl, file.path(out_dir, paste0(tag, "_key_numbers.tsv")))
    } else {
      message("No row for both releases in release_log.tsv (old=", nrow(o), ", new=", nrow(n), ")")
    }
  }

  # New SNPs (GWAS or ClinVar) that land inside enhancers of the new release
  new_gwas <- setdiff(norm_rs(get_keys(new, db_layers$GWAS_SNPs)),    norm_rs(get_keys(old, db_layers$GWAS_SNPs)))
  new_clin <- setdiff(norm_rs(get_keys(new, db_layers$ClinVar_SNPs)), norm_rs(get_keys(old, db_layers$ClinVar_SNPs)))
  enh_snps <- norm_rs(get_keys(new, "SELECT DISTINCT rs_ID FROM S4_Putative_Enhancers_Detailed"))
  landed   <- intersect(union(new_gwas, new_clin), enh_snps)
  if (length(landed)) write_lines(sort(landed), file.path(out_dir, paste0(tag, "_new_SNPs_in_enhancers.txt")))

  # ClinVar reclassification (only ids that have exactly one record in both releases)
  reclass <- NULL
  f_old <- dbListFields(old, "S3_ClinVar_SNPs")
  f_new <- dbListFields(new, "S3_ClinVar_SNPs")
  if (clinsig_col %in% f_old && clinsig_col %in% f_new) {
    q <- sprintf("SELECT DISTINCT \"RS# (dbSNP)\" AS id, \"%s\" AS sig FROM S3_ClinVar_SNPs", clinsig_col)
    a <- dbGetQuery(old, q) %>% group_by(id) %>% filter(n() == 1) %>% ungroup()
    b <- dbGetQuery(new, q) %>% group_by(id) %>% filter(n() == 1) %>% ungroup()
    reclass <- inner_join(a, b, by = "id", suffix = c("_old", "_new")) %>%
      filter(!is.na(sig_old), !is.na(sig_new), sig_old != sig_new)
    write_tsv(reclass, file.path(out_dir, paste0(tag, "_ClinVar_reclassified.tsv")))
  } else {
    message("Column '", clinsig_col, "' not found in S3_ClinVar_SNPs. ",
            "Check dbListFields(con, 'S3_ClinVar_SNPs') and pass the right name in clinsig_col.")
  }

  write_tsv(summary_tbl, file.path(out_dir, paste0(tag, "_summary.tsv")))

  message("\n=== Release comparison: ", tag, " ===")
  if (!is.null(key_tbl)) { message("\nKey numbers per release:"); print(as.data.frame(key_tbl), row.names = FALSE) }
  message("\nWhat changed per layer:")
  print(as.data.frame(summary_tbl), row.names = FALSE)
  message("\nNew SNPs that fall inside enhancers: ", length(landed))
  if (!is.null(reclass)) message("ClinVar variants with a changed classification: ", nrow(reclass))
  message("Files written to: ", out_dir)

  invisible(list(key_numbers = key_tbl, summary = summary_tbl,
                 new_snps_in_enhancers = landed, reclassified = reclass))
}

# ---------------------------------------------------------------------------
# Example
# ---------------------------------------------------------------------------
# Today, with the numbers from your last run (also works without noncoding_counts if the log has them):
# archive_release(noncoding_counts = c(gwas = 3844, clinvar = 3114))
#
# In your scheduler script, after build_final_database():
# source(here::here("automation", "compare_releases.R"))
# archive_release()
#
# After the next run:
# compare_releases(here::here("releases", "chd_2026-11-13.sqlite"),
#                  here::here("releases", "chd_YYYY-MM-DD.sqlite"))
# show_release_log()
