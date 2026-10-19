# --- Master Automation Script ---
# This script is designed to be run automatically by a scheduler (cron job).
# It runs the entire pipeline to regenerate the final SQLite database.

# Set the working directory to the project root using here::here()
# This makes all paths robust, regardless of where the script is called from.
setwd(here::here())

# Log all output and messages to a file for debugging scheduled runs.
log_file <- file("pipeline_run.log", open = "a")
sink(log_file, type = "output", append = TRUE)
sink(log_file, type = "message", append = TRUE)

message("\n\n#########################################################")
message("STARTING SCHEDULED PIPELINE RUN AT: ", Sys.time())
message("#########################################################\n")

# --- STEP 0: Load the package ---
# First, install the most recent version of the package from the local source.
# This ensures any updates you've made are included in the run.
# Check for and load the 'remotes' package, bootstrapping if necessary
if (!require("remotes")) {
  message("Installing 'remotes' package...")
  install.packages("remotes", repos = "https://cloud.r-project.org/")
}
library(remotes)

# Set up and use a local library within the project directory.
# This avoids all system-wide permission and PATH issues.
lib_dir <- normalizePath(".library", mustWork = FALSE)
if (!dir.exists(lib_dir)) {
  dir.create(lib_dir)
}
.libPaths(c(lib_dir, .libPaths()))

message("Using local library at: ", lib_dir)

# Use remotes::install_local() which is more robust for scripts.
# It handles dependencies listed in DESCRIPTION automatically.
message("Installing local package 'CHDSNPExplorer' and its dependencies...")
tryCatch({
  # 'upgrade = "never"' prevents it from trying to upgrade system-wide packages.
  remotes::install_local(force = TRUE, upgrade = "never", quiet = TRUE)

  # Now load the package from our local library
  library(CHDSNPExplorer)

  message("SUCCESS: Package installed and loaded.")
}, error = function(e) {
  error_msg <- paste0("FATAL: Failed to install or load CHDSNPExplorer. Error: ", e$message, ". Check that your DESCRIPTION file is correct and all dependencies are available on CRAN/Bioconductor.")
  stop(error_msg)
})

# --- DEFINE GLOBAL PARAMETERS ---
# Define all hard-coded paths and credentials in one place.
# USE ABSOLUTE PATHS to be safe for scheduling.
my_annovar_exe <- "/home/shikha/CHDSNPExplorer/annovar/annotate_variation.pl"
my_annovar_db  <- "/home/shikha/CHDSNPExplorer/annovar/humandb"
my_perl_exe    <- "/home/shikha/miniconda3/bin/perl"

my_server_user        <- "svashisht"
my_server_ip          <- "10.0.0.73"
my_server_project_dir <- "/mnt/restricted/isihome/svashisht/CHD_SNPs_pipeline_automation"


# --- STEP 1: GWAS/ClinVar Processing (gwas_data_processing_new.R) ---
message("\n---[ 1/8 ] Running Part 1: Download, filter, and annotate SNPs...")
part1_results <- run_pipeline_part1(
  force_download = TRUE, # Always get fresh data for a scheduled run
  annovar_exe_path = my_annovar_exe,
  annovar_db_path = my_annovar_db,
  perl_exe_path = my_perl_exe
)

# --- STEP 2: Server Intersections (automate_server_intersection.R) ---
message("\n---[ 2/8 ] Running Part 2: Automating server-side intersections...")
intersection_dir <- run_server_intersections(
  gwas_bed_path = part1_results$gwas_bed_path,
  clinvar_bed_path = part1_results$clinvar_bed_path,
  server_user = my_server_user,
  server_ip = my_server_ip,
  server_project_dir = my_server_project_dir
)

# --- STEP 3: Tidy Epigenetic Data (process_epigenetics_data_b1.R) ---
message("\n---[ 3/8 ] Running Part 3: Reading and tidying intersection results...")
all_hits_gwas <- read_and_tidy_intersections("gwas")
all_hits_clinvar <- read_and_tidy_intersections("clinvar")

# --- STEP 4: Summarize Enhancers (summarize_and_finalize_enhancers_b2.R) ---
message("\n---[ 4/8 ] Running Part 4: Summarizing and finalizing enhancers...")
summary_tables <- summarize_and_finalize_enhancers(
  all_hits_gwas = all_hits_gwas,
  all_hits_clinvar = all_hits_clinvar
)

# --- STEP 5: TFBS Analysis (identify_TFBS.R) ---
message("\n---[ 5/8 ] Running Part 5: Performing TFBS analysis...")
tfbs_results_path <- run_tfbs_analysis(
  Master_enhancer_list = summary_tables$Master_enhancer_list
)

# --- STEP 6: Conservation Analysis (identify_conserved_enhancers.R) ---
message("\n---[ 6/8 ] Running Part 6: Performing conservation analysis...")
conservation_results <- run_conservation_analysis(
  final_detailed_table = summary_tables$final_detailed_table,
  phastcons_bw_path = here::here("raw_data", "hg38.phastCons100way.bw")
)

# --- STEP 7: GTEx eQTL Intersection (intersect_eQTLs.R) ---
message("\n---[ 7/8 ] Running Part 7: Performing GTEx eQTL intersection...")
gtex_results <- run_gtex_intersection(
  final_detailed_table = summary_tables$final_detailed_table, # Assuming this is the correct input
  path_to_gtex_dir = here::here("raw_data", "eQTL")
)

# --- STEP 8: Create Final Database (create_database.R) ---
message("\n---[ 8/8 ] Running Final Step: Building the SQLite database...")
final_db_path <- build_final_database(
  # Pass all the necessary data frames to the build function
  # This is an example, adjust according to your build_final_database function signature
  gwas_data = all_hits_gwas,
  clinvar_data = all_hits_clinvar,
  summary_data = summary_tables,
  conservation_data = conservation_results,
  gtex_data = gtex_results,
  project_root_path = here::here()
)

message("\n\n#########################################################")
message("PIPELINE COMPLETED SUCCESSFULLY!")
message("Database updated at: ", final_db_path)
message("Run finished at: ", Sys.time())
message("#########################################################\n")

# --- CLEANUP: Stop logging to the file ---
sink(type = "message")
sink(type = "output")
close(log_file)
