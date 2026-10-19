# --- File: R/run_server_intersections.R ---

#' Automate Server-Side CHD-SNPs and Epigenetic data Intersections
#'
#' This function automates the server-side workflow. It uses `scp` to upload the
#' local BED files, then uses `ssh` to execute the intersection script on the
#' server and finally uses `scp` again to download the results archive.
#'
#' Requires passwordless SSH to be configured for the server.
#'
#' @param gwas_bed_path Path to the local GWAS non-coding BED file to upload.
#' @param clinvar_bed_path Path to the local ClinVar non-coding BED file to upload.
#' @param server_user Your username on the server.
#' @param server_ip The IP address or domain name of your server.
#' @param server_project_dir The absolute path to the project directory on the server.
#'
#' @return The file path to the downloaded `intersection_results.tar.gz` archive.
#' @import here
#' @export

# --- File: R/B_run_server_intersections.R (Corrected for 'screen' and polling) ---

#' Part B: Automate Server-Side Intersections using Screen and Polling
#'
#' This function automates the server-side workflow. It uploads BED files,
#' starts the intersection script in a detached 'screen' session, polls the
#' server for a completion flag, and then downloads the results.
#' Requires passwordless SSH to be configured.
#'
#' @param ... (parameters are the same as before)
#'
#' @return The file path to the downloaded `intersection_results.tar.gz`.
#' @export
run_server_intersections <- function(gwas_bed_path,
                                     clinvar_bed_path,
                                     server_user,
                                     server_ip,
                                     server_project_dir) {

  message("\n--- PIPELINE PART B: Automating Server-Side Intersection ---")

  # --- 1. Define Server Paths ---
  server_info <- paste0(server_user, "@", server_ip)
  server_upload_dir <- file.path(server_project_dir, "updated_CHD_SNPs_data") # Where you put new BEDs
  server_script_to_run <- shQuote(file.path(server_project_dir, "run_intersections.sh"))
  server_results_archive <- file.path(server_project_dir, "intersection_results.tar.gz")
  server_flag_file <- file.path(server_project_dir, "script_finished.flag")
  local_archive_destination <- here::here("intersection_results.tar.gz")

  # --- 2. Upload BED Files to Server ---
  message(" -> Step 1/5: Uploading BED files...")
  system2("ssh", args = c(server_info, "mkdir", "-p", shQuote(server_upload_dir)))
  scp_status_gwas <- system2("scp", args = c(shQuote(gwas_bed_path), paste0(server_info, ":", shQuote(server_upload_dir))))
  scp_status_clinvar <- system2("scp", args = c(shQuote(clinvar_bed_path), paste0(server_info, ":", shQuote(server_upload_dir))))
  if (scp_status_gwas != 0 || scp_status_clinvar != 0) stop("Failed to upload BED files.")
  message(" -> BED files uploaded successfully.")

  # --- 3. Start the Remote Script in a Detached 'screen' Session ---
  message("\n -> Step 2/5: Executing 'run_intersections.sh' on the server...")

  # First, remove any old flag file from a previous run via SSH
  message(" -> Removing old completion flag on server...")
  system2("ssh", args = c(server_info, "rm", "-f", shQuote(server_flag_file)))

  # The command to start the script in a new, detached screen named 'chd_pipeline'
  # We use 'bash -l -c' inside screen to ensure the environment (e.g., conda) is sourced correctly.
  ssh_command_string <- sprintf("screen -S chd_pipeline -d -m bash -l -c %s", server_script_to_run)

  message(" -> Starting remote script in background: ", ssh_command_string)

  # Execute the command ONCE. This should return almost instantly.
  # The return value is the EXIT CODE, not the output.
  start_status <- system2("ssh", args = c(server_info, ssh_command_string))

  # Check if the start command itself failed
  if (start_status != 0) {
    stop("Failed to start the remote script using 'screen'. Check server logs or SSH connection.")
  }
  message(" -> Remote script has been started in the background on the server.")
  message("    (You can manually check its progress by running 'ssh ", server_info, "' and then 'screen -r chd_pipeline')")

  # --- 4. Poll the Server to Check for Completion ---
  message("\n -> Step 3/5: Monitoring server for completion... (Checking every 60 seconds)")

  job_is_done <- FALSE
  while (!job_is_done) {
    # The command to check if the flag file exists on the server.
    # `test -f <file>` returns exit code 0 if the file exists, 1 otherwise.
    check_command <- sprintf("test -f %s", shQuote(server_flag_file))

    # Run the check command via SSH. We don't need its output, just its exit code.
    check_status <- suppressWarnings(system2("ssh", args = c(server_info, check_command)))

    if (check_status == 0) {
      # Exit code 0 means 'test -f' was successful -> the file exists!
      job_is_done <- TRUE
      message("\n -> SUCCESS: 'script_finished.flag' file found. Server process is complete.")
    } else {
      # The file doesn't exist yet, the job is still running.
      cat(".") # Print a dot to the console to show we are still waiting
      Sys.sleep(60) # Wait for 60 seconds before checking again
    }
  }

  # --- 5. Download the Results ---
  message("\n -> Step 4/5: Downloading results archive from server...")

  scp_status_download <- system2("scp", args = c(paste0(server_info, ":", shQuote(server_results_archive)), shQuote(local_archive_destination)))

  if (scp_status_download != 0) stop("Failed to download the results archive from the server.")

  if (file.exists(local_archive_destination)) {
    message(" -> SUCCESS: Results archive downloaded to: ", local_archive_destination)
    return(local_archive_destination)
  } else {
    stop("Download command finished, but the results archive was not found locally.")
  }

message("\n -> Step 5/5: Extracting results from 'intersection_results.tar.gz'...")
# Define the directory where you want to extract the files.
extraction_path <- here::here("processed_data", "intersection_results")

# It's good practice to ensure the directory is clean before extracting.
  if (dir.exists(extraction_path)) {
    message("    -> Removing old extraction directory.")
    unlink(extraction_path, recursive = TRUE)
   }
 untar(local_archive_destination, exdir = extraction_path)
 if (dir.exists(file.path(extraction_path, "gwas")) && dir.exists(file.path(extraction_path, "clinvar"))) {
   message(" -> SUCCESS: Archive extracted to: ", extraction_path)
   # Clean up the downloaded .tar.gz file
   file.remove(local_archive_destination)
   return(extraction_path)
 } else {
   stop("Extraction failed. The 'gwas' or 'clinvar' subdirectories were not found after untar.")
 }
}
