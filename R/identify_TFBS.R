# --- File: R/run_tfbs_analysis.R ---

#' Part D: Prepare FASTA and Run FIMO for TFBS Analysis
#'
#' Prepares a FASTA file from enhancer sequences and executes the FIMO
#' command-line tool via WSL, capturing its output to diagnose issues.
#' FIMO will create a 'fimo_out' directory in the project's root with its results.
#'
#' @param Master_enhancer_list A data.table/data.frame of putative enhancers.
#' @param processed_data_dir The directory where the input FASTA file will be stored.
#'
#' @return Returns TRUE if the default output directory 'fimo_out' is found after
#'   execution, FALSE otherwise.
#'
#' @import data.table dplyr here BSgenome.Hsapiens.UCSC.hg38 Biostrings GenomicRanges IRanges
#' @export
run_tfbs_analysis <- function(Master_enhancer_list,
                              processed_data_dir = "processed_data") {

  message("\n--- Step D: Preparing Inputs and Running TFBS Analysis (FIMO) ---")

  # --- Prepare FASTA file (Input for FIMO) ---
  if (!exists("Master_enhancer_list") || nrow(Master_enhancer_list) == 0) {
    warning("Master_enhancer_list is empty. Skipping TFBS analysis.")
    return(FALSE)
  }

  message(" -> Preparing FASTA file from Master Enhancer List...")
  # Create the FASTA file
  enh <- Master_enhancer_list
  enh_gr <- GenomicRanges::GRanges(seqnames = enh$enh_chr, ranges = IRanges::IRanges(start = enh$enh_start, end = enh$enh_end))
  sequences_dna <- Biostrings::getSeq(BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38, enh_gr)
  names(sequences_dna) <- enh$Enhancer_Coord
  fasta_output_path <- here::here(processed_data_dir, "putative_cardiac_enhancers.fasta")
  Biostrings::writeXStringSet(sequences_dna, fasta_output_path)

  # --- Define Paths ---
  wsl_executable_path <- "C:/Program Files/WSL/wsl.exe"
  conda_executable_in_wsl <- "/home/shikha/miniconda3/condabin/conda"
  meme_file_path <- here::here("raw_data", "vertebrate_2022_CORE_JASPAR2_meme.txt")

  # Helper function for file path conversion
  win_to_wsl_path <- function(win_path) {
    abs_path <- normalizePath(win_path, mustWork = FALSE); path_no_colon <- gsub(":", "", abs_path)
    path_forward_slash <- gsub("\\\\", "/", path_no_colon); drive_letter <- tolower(substring(path_forward_slash, 1, 1))
    rest_of_path <- substring(path_forward_slash, 2); return(paste0("/mnt/", drive_letter, rest_of_path))
  }

  # Convert the Windows paths of the input files to WSL format
  meme_input_wsl <- win_to_wsl_path(meme_file_path)
  fasta_input_wsl <- win_to_wsl_path(fasta_output_path)

  # --- Construct Arguments and Execute FIMO ---

  wsl_fimo_args <- c(
    conda_executable_in_wsl,
    "run",
    "fimo",
    shQuote(meme_input_wsl),
    shQuote(fasta_input_wsl)
  )

  message(" -> Executing FIMO command in WSL. This may take little longer...")
  message("    Command: ", paste(wsl_fimo_args, collapse = " "))

  # Execute the command and capture its output into an R object.
  # Note: This will cause R to wait (it will seem "stuck") until the command is completely finished.
  fimo_output_log <- system2(wsl_executable_path, args = wsl_fimo_args, stdout = TRUE, stderr = TRUE)

  # --- Check for Success and Print Log ---
  # After the command finishes, print the log to see what happened.
  message("\n--- FIMO Execution Log ---")
  cat(fimo_output_log, sep = "\n")
  message("--- End of FIMO Log ---")

  # Note: The best way to check for success is to see if the output directory was created.
  default_fimo_output_dir <- here::here("fimo_out")

  if (dir.exists(default_fimo_output_dir)) {
    message("\nSUCCESS: FIMO execution complete. Default output directory 'fimo_out' was created.")
    return(TRUE)
  } else {
    warning("\nFAILURE: FIMO execution finished, but the 'fimo_out' directory was NOT found.")
    message("Please review the FIMO Execution Log above for error messages.")
    return(FALSE)
  }
}

#' @rdname run_tfbs_analysis
#' @export
cs_scan_tfbs <- run_tfbs_analysis
