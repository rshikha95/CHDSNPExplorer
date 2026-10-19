# --- File: dev/run_pipeline_test.R ---

# to install the package and update every changes please run the commands below:
# devtools::document()
# devtools::install()

# Load the package
library(here)
library(CHDSNPExplorer)

# Redirect all console output and messages to a log file for debugging.
log_file <- file(here::here("pipeline_run_windows.log"), open = "a")
sink(log_file, type = "output", append = TRUE)
sink(log_file, type = "message", append = TRUE)

# Define the paths to ANNOVAR installation

my_annovar_exe <- "C:/Users/vashs/OneDrive/Documents/CHD_Project/computationalPaperDraft/annovar/annotate_variation.pl"
my_annovar_db <- "C:/Users/vashs/OneDrive/Documents/CHD_Project/POSTDOC_PROJECT/new_analysis/annovar/humandb"
my_perl_exe <- "C:/Strawberry/perl/bin/perl.exe"
processed_data_dir <- here::here("processed_data")

# Checking if the paths are set

# Call first function from package
# This will run the entire data download, filtering, annotation and BED file creation
# process. It will create 'raw_data', 'processed_data' and 'annovar_processing' folders if
# they don't exist.

message("--- Starting the pipeline ---")
pipeline_part_a_results <- run_pipeline_part1(
  force_download = FALSE, # Set to TRUE to force re-download of GWAS/ClinVar data
  annovar_exe = my_annovar_exe,
  annovar_db = my_annovar_db,
  perl_exe = my_perl_exe
)
message("--- First function has finished ---")

# Inspect the results

message("\n--- Inspecting the first function's output ---")

# The function should return a list with the paths to the final BED files

print(pipeline_part_a_results)

# Verify that the output files were actually created

message("\n--- Verifying output files exist ---")
if (file.exists(pipeline_part_a_results$gwas_bed_path)) {
  message("SUCCESS: GWAS BED file created at: ", pipeline_part_a_results$gwas_bed_path)
} else {
  warning("FAILURE: GWAS BED file was NOT created.")
}

if (file.exists(pipeline_part_a_results$clinvar_bed_path)) {
  message("SUCCESS: ClinVar BED file created at: ", pipeline_part_a_results$clinvar_bed_path)
} else {
  warning("FAILURE: ClinVar BED file was NOT created.")
}


# ==============================================================================
# --- STAGE 2: Automate Server-Side Intersection ---
# ==============================================================================

message("\n\n****** STARTING STAGE 2: Automating Server-Side Intersections ******")
# This function will:
# 1. Upload the BED files from Stage 1 to the server.
# 2. Execute 'run_intersections.sh' on the server.
# 3. Download the results archive 'intersection_results.tar.gz' back to the project root.

# Server details

my_server_user <- "svashisht"
my_server_ip <- "10.0.0.73"
# This is the main project directory on your server where run_intersections.sh is located
my_server_project_dir <- "/mnt/restricted/isihome/svashisht/CHD_SNPs_pipeline_automation"

intersections_archive_path <- run_server_intersections(
  gwas_bed_path = pipeline_part_a_results$gwas_bed_path,
  clinvar_bed_path = pipeline_part_a_results$clinvar_bed_path,
  server_user = my_server_user,
  server_ip = my_server_ip,
  server_project_dir = my_server_project_dir
)
message("--- STAGE 2 COMPLETE. Intersection results downloaded. ---")


## Function B1 : Merging, Reading and Tidying Epigenetic Intersections with SNPs data

message("\n--- RUNNING PIPELINE PART B1: Merging, Reading and Tidying Epigenetic Intersections ---")

# First, check if the intersection folder is located in the given directory

intersections_files_path <- here::here("processed_data","intersection_results")
if (file.exists(intersections_files_path)) {
  message("Start Working on intersection resulted files...")
} else {
  stop("Could not find 'intersection_results'. Please complete the intersections step at server location and transfer the results to local machine.")
}

# Now, call the next function for both GWAS and ClinVar obtained CHD-SNPs

all_hits_gwas <- read_and_tidy_intersections("gwas")
all_hits_clinvar <- read_and_tidy_intersections("clinvar")

# --- Verify the results of function B1 ---

message("\n--- Verifying Results of Part B1 ---")
if (!is.null(all_hits_gwas) && nrow(all_hits_gwas) > 0) {
  message("SUCCESS: Tidied GWAS hits have been created.")
  print(head(all_hits_gwas))
  data.table::fwrite(all_hits_gwas, file = here::here(processed_data_dir, "gwas_all_significant_hits.tsv"), sep = "\t")
} else {
  warning("FAILURE: Tidying GWAS hits resulted in an empty or NULL data frame.")
}

if (!is.null(all_hits_clinvar) && nrow(all_hits_clinvar) > 0) {
  message("SUCCESS: Tidied ClinVar hits have been created.")
  print(head(all_hits_clinvar))
  data.table::fwrite(all_hits_clinvar, file = here::here(processed_data_dir, "clinvar_all_significant_hits.tsv"), sep = "\t")
} else {
  warning("FAILURE: Tidying ClinVar hits resulted in an empty or NULL data frame.")
}

# Call the next function to summerize and finalize enhancers

final_summary_tables <- summarize_and_finalize_enhancers(
  all_hits_gwas = all_hits_gwas,
  all_hits_clinvar = all_hits_clinvar
)

# Call the function to perform TFBS analysis

message("\n--- RUNNING PIPELINE PART C: TFBS Analysis ---")

# Master_enhancer_list is required from the previous step's output

master_list_for_fimo <- final_summary_tables$Master_enhancer_list

# Define paths for the function (these are now parameters)
# IMPORTANT: Make sure meme file (containing motifs from Jasper db) is in the 'raw_data' folder.
meme_file <- "raw_data/vertebrate_2022_CORE_JASPAR2_meme.txt"

# Call the function
fimo_results_path <- run_tfbs_analysis(
  Master_enhancer_list = master_list_for_fimo

)

# Call the next function to perform Conservation Analysis of putative enhancers

message("\n--- RUNNING Conservation Analysis ---")

# Define path to the bigWig file containing PHASTCONS Scores
path_to_bw <- here::here("raw_data", "hg38.phastCons100way.bw")

# Call the function, using the detailed table from the previous step as input
# Extension 'bw' means bigWig file
conservation_results <- run_conservation_analysis(
  final_detailed_table = final_summary_tables$final_detailed_table,
  phastcons_bw_path = path_to_bw
)

# --- 6. Verify the results ---
message("\n--- Verifying Results ---")

if (!is.null(conservation_results) && nrow(conservation_results) > 0) {
  message("SUCCESS: Conservation analysis complete. Results table has ", nrow(conservation_results), " rows.")
  print(head(conservation_results))

  # save the output
   data.table::fwrite(conservation_results, here::here("processed_data", "Conservation_Scores_putEnh.tsv"), sep="\t")

} else {
  warning("FAILURE: Conservation analysis did not produce a results table.")
}

# ==============================================================================
# --- RUN GTEx eQTL data Intersection ---
# ==============================================================================
message("\n--- RUNNING GTEx Intersection ---")

# Define path to external GTEx data
path_to_gtex <- here::here("raw_data", "eQTL")

# Call the function, takes the detailed table from the previous step as input
gtex_overlap_results <- run_gtex_intersection(
  final_detailed_table = final_summary_tables$final_detailed_table,
  path_to_gtex_dir = path_to_gtex
)

# --- Verify the final results ---
message("\n--- Verifying Final Results ---")

if (!is.null(gtex_overlap_results) && nrow(gtex_overlap_results) > 0) {
  message("SUCCESS: GTEx intersection complete. Found ", nrow(gtex_overlap_results), " potential eQTL overlaps.")
  print(head(gtex_overlap_results))

  # final_tables_for_db$S12_GTEx_Overlaps <- gtex_overlap_results

} else {
  message("INFO: GTEx intersection did not find any overlaps or failed to run.")
}


# ==============================================================================
# --- FINAL STEP: Build the SQLite Database ---
# ==============================================================================
final_db_path <- build_final_database(project_root_path = here::here())

message("\n\n****** PIPELINE COMPLETED: Database has been created ******")
message("Final database for Shiny application is located at: ", final_db_path)


# --- UPLOAD DATABASE TO GITHUB RELEASE ---
message("\n--- Upoading updated database to GitHub Release ---")

gh_exe      <- Sys.which("gh")
github_repo <- "rshikha95/CHDSNPExplorer"
release_tag <- format(Sys.time(), "data-%Y-%m-%d-%H%M")
final_db_path <- here::here("processed_data", "chd_supplementary_data.sqlite")

gh_args <- c(
  "release", "create",
  release_tag,
  shQuote(final_db_path),
  "--repo", github_repo,
  "--latest",
  "--title", shQuote(paste("Automated Data Update:", release_tag)),
  "--notes", shQuote("Automated pipeline run to update the SQLite database.")
)

message("Executing GitHub release upload...")
release_output <- system2(gh_exe, args = gh_args, stdout = TRUE, stderr = TRUE)
cat(release_output, sep = "\n")
if (any(grepl("https://github.com/.*/releases/tag/", release_output))) {
  message("SUCCESS: New release created and database uploaded.")
} else {
  warning("FAILURE: GitHub release command failed.")
  warning("Output from gh CLI:")
  cat(release_output, sep = "\n")
}


# --- CLEANUP AND FINAL MESSAGE ---
message("\n\n#########################################################")
message("PIPELINE COMPLETED SUCCESSFULLY!")
message("Run finished at: ", Sys.time())
message("#########################################################\n")

sink(type="message")
sink(type="output")
close(log_file)

