# ==============================================================================
# CHDSNPExplorer: Automation Script (runs every 4 months)
# Start with:  Rscript.exe pipeline_automation_schedular.R
# ==============================================================================
library(here)
setwd(here::here())

# Downloads of GWAS Catalog and ClinVar can be large: allow up to 2 hours
options(timeout = 7200)

# --- Prevent two runs at the same time ---
lock_file <- here::here(".pipeline.lock")
if (file.exists(lock_file) &&
    as.numeric(difftime(Sys.time(), file.info(lock_file)$mtime, units = "hours")) < 72) {
  stop("Another pipeline run seems to be active (", lock_file, "). Delete the file if it is stale.")
}
writeLines(as.character(Sys.time()), lock_file)

# --- Set up logging ---
log_file_path <- here::here("pipeline_run.log")
log_con <- file(log_file_path, open = "a")
sink(log_con, type = "output", append = TRUE)
sink(log_con, type = "message", append = TRUE)

close_logs <- function() {
  if (sink.number(type = "message") != 2) sink(type = "message")
  while (sink.number() > 0) sink()
  try(close(log_con), silent = TRUE)
}

# ------------------------------------------------------------------------------
# Complete Pipeline Function
# ------------------------------------------------------------------------------
run_all <- function() {

  message("\n====================================================================")
  message("   STARTING SCHEDULED 4-MONTH PIPELINE RUN: ", Sys.time())
  message("====================================================================\n")

  # --- Step 0: Load package functions ---
  message("--> Loading package functions...")
  devtools::load_all(quiet = TRUE)

  # --- Define paths ---
  my_annovar_exe <- "C:/Users/vashs/OneDrive/Documents/CHD_Project/computationalPaperDraft/annovar/annotate_variation.pl"
  my_annovar_db  <- "C:/Users/vashs/OneDrive/Documents/CHD_Project/POSTDOC_PROJECT/new_analysis/annovar/humandb"
  my_perl_exe    <- "C:/Strawberry/perl/bin/perl.exe"

  my_server_user        <- "svashisht"
  my_server_ip          <- "10.0.0.73"
  my_server_project_dir <- "/mnt/restricted/isihome/svashisht/CHD_SNPs_pipeline_automation"

  # --- Step 1: Download, filter and annotate (no VPN needed) ---
  message("\n--- [1/8] Running Part 1: Download, filter and annotate SNPs ---")

  gwas_zip   <- here::here("raw_data", "gwas_catalog_download.zip")
  clinvar_gz <- here::here("raw_data", "variant_summary.txt.gz")

  already_downloaded_today <- file.exists(gwas_zip) &&
    file.exists(clinvar_gz) &&
    as.numeric(difftime(Sys.time(), file.info(gwas_zip)$mtime, units = "hours")) < 24

  if (already_downloaded_today) {
    message("--> Data was already downloaded today (< 24 hours ago). Using local files.")
  } else {
    message("--> Data is older than 24 hours or missing. Downloading latest releases...")
  }

  part1_results <- run_pipeline_part1(
    force_download   = !already_downloaded_today,
    annovar_exe_path = my_annovar_exe,
    annovar_db_path  = my_annovar_db,
    perl_exe_path    = my_perl_exe
  )

  # --- Step 2: Server intersections (needs the VPN [Forticlient]) ---
  message("\n--- [2/8] Running Part 2: Automating server-side intersections ---")
  intersection_dir <- run_server_intersections(
    gwas_bed_path      = part1_results$gwas_bed_path,
    clinvar_bed_path   = part1_results$clinvar_bed_path,
    server_user        = my_server_user,
    server_ip          = my_server_ip,
    server_project_dir = my_server_project_dir,
    poll_interval_sec  = 60,
    max_job_wait_hours = 24,
    max_vpn_wait_min   = 720
  )

  # --- Step 3: Tidy epigenetic data ---
  message("\n--- [3/8] Reading and tidying intersection results ---")
  all_hits_gwas    <- read_and_tidy_intersections("gwas")
  all_hits_clinvar <- read_and_tidy_intersections("clinvar")

  # --- Step 4: Summarize enhancers ---
  message("\n--- [4/8] Summarizing and finalizing enhancers ---")
  final_summary_tables <- summarize_and_finalize_enhancers(
    all_hits_gwas    = all_hits_gwas,
    all_hits_clinvar = all_hits_clinvar
  )

  # --- Step 5: TFBS analysis ---
  message("\n--- [5/8] Performing TFBS analysis (FIMO) ---")
  fimo_results_path <- run_tfbs_analysis(
    Master_enhancer_list = final_summary_tables$Master_enhancer_list
  )

  # --- Step 6: Conservation analysis ---
  message("\n--- [6/8] Performing conservation analysis ---")
  path_to_bw <- here::here("raw_data", "hg38.phastCons100way.bw")
  conservation_results <- run_conservation_analysis(
    final_detailed_table = final_summary_tables$final_detailed_table,
    phastcons_bw_path    = path_to_bw
  )

  # --- Step 7: GTEx eQTL intersection ---
  message("\n--- [7/8] Performing GTEx eQTL intersection ---")
  path_to_gtex <- here::here("raw_data", "eQTL")
  gtex_results <- run_gtex_intersection(
    final_detailed_table = final_summary_tables$final_detailed_table,
    path_to_gtex_dir     = path_to_gtex
  )

  # --- Step 8: Build SQLite database ---
  message("\n--- [8/8] Building the final SQLite database ---")
  final_db_path <- build_final_database(project_root_path = here::here())
  message("--> Final database created at: ", final_db_path)

  source(here::here("automation", "compare_releases.R"))
  archive_release()

  # --- Obtain all metrics ---
  try(source(here::here("dev", "complete_metrics.R")), silent = TRUE)

  # --- Step 9: Upload to GitHub Releases (checked, not assumed) ---
  message("\n--- Uploading database to GitHub Releases ---")
  gh_exe <- Sys.which("gh")
  upload_ok <- FALSE

  if (nzchar(gh_exe) && file.exists(final_db_path)) {
    github_repo   <- "rshikha95/CHDSNPExplorer"
    release_tag   <- format(Sys.time(), "data-%Y-%m-%d-%H%M")
    release_title <- paste("Automated 4-Month Data Release:", release_tag)
    release_notes <- paste("Automated pipeline run to update the SQLite database completed on", Sys.Date())

    gh_args <- c(
      "release", "create", release_tag,
      shQuote(final_db_path),
      "--repo", github_repo,
      "--latest",
      "--title", shQuote(release_title),
      "--notes", shQuote(release_notes)
    )

    release_output <- suppressWarnings(system2(gh_exe, args = gh_args, stdout = TRUE, stderr = TRUE))
    gh_status <- attr(release_output, "status")
    upload_ok <- is.null(gh_status) || gh_status == 0
    cat(release_output, sep = "\n")
  } else {
    warning("GitHub CLI ('gh') not found or the database file is missing.")
  }

  message("\n====================================================================")
  if (upload_ok) {
    message("   PIPELINE COMPLETED SUCCESSFULLY, database uploaded: ", Sys.time())
  } else {
    message("   PIPELINE FINISHED, BUT THE GITHUB UPLOAD FAILED: ", Sys.time())
    message("   The database is available locally at: ", final_db_path)
  }
  message("====================================================================\n")

  invisible(upload_ok)
}

# ------------------------------------------------------------------------------
# Run, always release the lock and close the log, and return a proper exit code
# ------------------------------------------------------------------------------
exit_code <- tryCatch({
  ok <- run_all()
  if (isTRUE(ok)) 0L else 2L
}, error = function(e) {
  message("\n!!! PIPELINE FAILED: ", conditionMessage(e), " (", Sys.time(), ")")
  1L
}, finally = {
  unlink(lock_file)
  close_logs()
})

quit(save = "no", status = exit_code)
