# --- File: R/run_server_intersections.R ---
# Requires the packages: here, processx   (install.packages("processx"))

# ------------------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------------------

.ssh_exe <- function() {
  win <- "C:/Windows/System32/OpenSSH/ssh.exe"
  if (.Platform$OS.type == "windows" && file.exists(win)) win else unname(Sys.which("ssh"))
}

.scp_exe <- function() {
  win <- "C:/Windows/System32/OpenSSH/scp.exe"
  if (.Platform$OS.type == "windows" && file.exists(win)) win else unname(Sys.which("scp"))
}

# Options that stop ssh and scp from hanging:
#  BatchMode             never ask for a password or a yes/no question
#  ConnectTimeout        give up quickly if the server cannot be reached
#  ServerAliveInterval   detect a dead connection (VPN drop) during a transfer
.ssh_opts <- function() {
  c("-o", "BatchMode=yes",
    "-o", "ConnectTimeout=20",
    "-o", "ServerAliveInterval=15",
    "-o", "ServerAliveCountMax=3",
    "-o", "StrictHostKeyChecking=accept-new")
}

# Run an external command with a hard time limit. Never hangs and never throws.
.run_cmd <- function(exe, args, timeout_sec = 120) {
  res <- tryCatch(
    processx::run(exe, args, timeout = timeout_sec, error_on_status = FALSE, echo = FALSE),
    error = function(e) list(status = -1L, stdout = "", stderr = conditionMessage(e))
  )
  if (is.null(res$status) || is.na(res$status)) res$status <- -1L
  res
}

.ssh <- function(server_info, remote_cmd, timeout_sec = 60) {
  .run_cmd(.ssh_exe(), c(.ssh_opts(), server_info, remote_cmd), timeout_sec)
}

.scp <- function(from, to, timeout_sec = 600) {
  .run_cmd(.scp_exe(), c(.ssh_opts(), from, to), timeout_sec)
}

.short <- function(x) substr(gsub("\\s+", " ", trimws(x)), 1, 200)

# Quote a path for the remote (Linux) shell
.rq <- function(x) paste0("'", x, "'")

# Repeat a command until it works
.with_retry <- function(fun, what, tries = 5, wait_sec = 60) {
  for (i in seq_len(tries)) {
    res <- fun()
    if (res$status == 0) return(res)
    message("    ", what, " failed (attempt ", i, " of ", tries, ", status ", res$status, "): ",
            .short(res$stderr))
    if (i < tries) Sys.sleep(wait_sec)
  }
  stop(what, " failed after ", tries, " attempts. The VPN connection is probably down.")
}

# Block until the server answers (VPN is up) or the time limit is reached
.wait_for_server <- function(server_info, max_wait_min = 120, check_every_sec = 60) {
  deadline <- Sys.time() + max_wait_min * 60
  repeat {
    res <- .ssh(server_info, "true", timeout_sec = 45)
    if (res$status == 0) return(invisible(TRUE))
    if (Sys.time() > deadline) {
      stop("Server ", server_info, " was not reachable for ", max_wait_min,
           " minutes. Check the FortiClient VPN connection.")
    }
    message("    Server not reachable (", .short(res$stderr), "). Waiting for the VPN... ",
            format(Sys.time(), "%H:%M:%S"))
    Sys.sleep(check_every_sec)
  }
}

# ------------------------------------------------------------------------------
# Main function
# ------------------------------------------------------------------------------

#' Part B: Automate Server-Side Intersections (robust against VPN drops)
#'
#' Uploads the BED files, starts the intersection script in a detached 'screen'
#' session, monitors the server until a flag file appears, downloads the results
#' archive and extracts it. Every ssh and scp call has a time limit and is
#' retried. If R is stopped or the VPN drops, running the function again
#' resumes monitoring the same server job instead of starting a new one.
#'
#' Requires passwordless SSH to be configured.
#'
#' @param gwas_bed_path Path to the local GWAS non-coding BED file.
#' @param clinvar_bed_path Path to the local ClinVar non-coding BED file.
#' @param server_user Username on the server.
#' @param server_ip IP address or domain name of the server.
#' @param server_project_dir Absolute path to the project directory on the server.
#' @param poll_interval_sec Seconds between completion checks.
#' @param max_job_wait_hours Stop waiting for the server job after this many hours.
#' @param max_vpn_wait_min Stop if the server stays unreachable for this many minutes.
#'
#' @return The path of the folder with the extracted results.
#' @import here
#' @export
run_server_intersections <- function(gwas_bed_path,
                                     clinvar_bed_path,
                                     server_user,
                                     server_ip,
                                     server_project_dir,
                                     poll_interval_sec  = 60,
                                     max_job_wait_hours = 24,
                                     max_vpn_wait_min   = 120) {

  message("\n--- PIPELINE PART B: Automating Server-Side Intersection ---")

  if (!requireNamespace("processx", quietly = TRUE)) {
    stop("Package 'processx' is required. Install it with install.packages('processx').")
  }

  # --- Paths ---
  server_info            <- paste0(server_user, "@", server_ip)
  server_upload_dir      <- file.path(server_project_dir, "updated_CHD_SNPs_data")
  server_script          <- file.path(server_project_dir, "run_intersections.sh")
  server_results_archive <- file.path(server_project_dir, "intersection_results.tar.gz")
  server_flag_file       <- file.path(server_project_dir, "script_finished.flag")
  screen_name            <- "chd_pipeline"

  local_archive   <- here::here("intersection_results.tar.gz")
  local_part      <- paste0(local_archive, ".part")
  extraction_path <- here::here("processed_data", "intersection_results")
  state_file      <- here::here("processed_data", ".server_job_state.rds")
  dir.create(dirname(state_file), showWarnings = FALSE, recursive = TRUE)

  # --- Check.. is there an unfinished job from an earlier run? ---
  resume_job <- FALSE
  if (file.exists(state_file)) {
    st <- tryCatch(readRDS(state_file), error = function(e) NULL)
    if (!is.null(st) &&
        as.numeric(difftime(Sys.time(), st$started, units = "hours")) < max_job_wait_hours + 24) {
      resume_job <- TRUE
      message(" -> Found an earlier server job started at ", format(st$started),
              ". Resuming monitoring, no new upload.")
    } else {
      unlink(state_file)
    }
  }

  # --- Steps 1 and 2: upload and start (skipped when resuming) ---
  if (!resume_job) {
    message(" -> Step 1/5: Waiting for the server and uploading BED files...")
    .wait_for_server(server_info, max_wait_min = max_vpn_wait_min)

    .with_retry(function() .ssh(server_info, paste("mkdir -p", .rq(server_upload_dir))),
                "Creating the upload folder")
    .with_retry(function() .scp(gwas_bed_path, paste0(server_info, ":", server_upload_dir)),
                "Uploading the GWAS BED file")
    .with_retry(function() .scp(clinvar_bed_path, paste0(server_info, ":", server_upload_dir)),
                "Uploading the ClinVar BED file")
    message(" -> BED files uploaded successfully.")

    message("\n -> Step 2/5: Starting 'run_intersections.sh' in a detached screen session...")
    .with_retry(function() .ssh(server_info, paste("rm -f", .rq(server_flag_file))),
                "Removing the old completion flag")

    start_cmd <- sprintf("screen -S %s -d -m bash -l -c %s", screen_name, .rq(server_script))
    .with_retry(function() .ssh(server_info, start_cmd), "Starting the remote script", tries = 3)

    saveRDS(list(started = Sys.time(), server = server_info), state_file)
    message(" -> Remote script started. It keeps running even if the VPN drops.")
  }

  # --- Step 3: monitor ---
  message("\n -> Step 3/5: Monitoring the server (check every ", poll_interval_sec, " seconds)...")

  job_deadline <- Sys.time() + max_job_wait_hours * 3600
  down_since   <- NULL

  status_cmd <- sprintf(
    "if test -f %s; then echo DONE; elif screen -ls | grep -q %s; then echo RUNNING; else echo DEAD; fi",
    .rq(server_flag_file), screen_name)

  repeat {
    if (Sys.time() > job_deadline) {
      stop("The server job did not finish within ", max_job_wait_hours, " hours.")
    }

    chk <- .ssh(server_info, status_cmd, timeout_sec = 45)

    if (chk$status != 0) {
      # Connection problem (VPN drop). The server job is not affected.
      if (is.null(down_since)) down_since <- Sys.time()
      mins_down <- as.numeric(difftime(Sys.time(), down_since, units = "mins"))
      message("    ", format(Sys.time(), "%H:%M:%S"), " connection lost for ",
              round(mins_down), " min (", .short(chk$stderr), ")")
      if (mins_down > max_vpn_wait_min) {
        stop("The server was unreachable for more than ", max_vpn_wait_min,
             " minutes. The server job keeps running. Run the pipeline again to resume monitoring.")
      }
      Sys.sleep(poll_interval_sec)
      next
    }

    down_since <- NULL
    job_state  <- trimws(chk$stdout)

    if (identical(job_state, "DONE")) {
      message("\n -> SUCCESS: 'script_finished.flag' found. The server process is complete.")
      break
    } else if (identical(job_state, "DEAD")) {
      unlink(state_file)
      stop("The screen session '", screen_name, "' ended without creating the completion flag. ",
           "The server script failed. Check the server logs. The next run will start a fresh job.")
    } else {
      message("    ", format(Sys.time(), "%H:%M:%S"), " job is still running...")
      Sys.sleep(poll_interval_sec)
    }
  }

  # --- Step 4: download ---
  message("\n -> Step 4/5: Downloading the results archive...")
  unlink(c(local_part, local_archive))

  .with_retry(function() {
    unlink(local_part)
    .scp(paste0(server_info, ":", server_results_archive), local_part, timeout_sec = 7200)
  }, "Downloading the results archive", tries = 5)

  archive_ok <- tryCatch({ utils::untar(local_part, list = TRUE); TRUE },
                         error = function(e) FALSE, warning = function(w) FALSE)
  if (!archive_ok) {
    unlink(local_part)
    stop("The downloaded archive is damaged. Run the pipeline again to repeat the download.")
  }
  file.rename(local_part, local_archive)
  message(" -> Results archive downloaded to: ", local_archive)

  # --- Step 5: extract ---
  message("\n -> Step 5/5: Extracting 'intersection_results.tar.gz'...")
  if (dir.exists(extraction_path)) {
    message("    Removing the old extraction directory.")
    unlink(extraction_path, recursive = TRUE)
  }
  utils::untar(local_archive, exdir = extraction_path)

  if (dir.exists(file.path(extraction_path, "gwas")) &&
      dir.exists(file.path(extraction_path, "clinvar"))) {
    message(" -> SUCCESS: Archive extracted to: ", extraction_path)
    file.remove(local_archive)
    unlink(state_file)   # the job is fully finished
    return(extraction_path)
  } else {
    stop("Extraction failed. The 'gwas' or 'clinvar' subdirectories were not found after untar.")
  }
}

#' @rdname run_server_intersections
#' @export
cs_intersect_chip <- run_server_intersections
