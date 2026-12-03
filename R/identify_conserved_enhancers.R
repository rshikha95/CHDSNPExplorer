# --- File: R/run_conservation_analysis.R ---

#' Run Conservation Analysis on Putative Enhancers
#'
#' This function takes enhancer-SNP table, prepares a specific
#' 4-column BED file with a concatenated metadata name and runs the
#' `bigWigAverageOverBed` command-line tool (via WSL) to calculate average
#' PhastCons and PhyloP conservation scores for each unique enhancer region.
#'
#' @param final_detailed_table A data.frame or data.table containing the detailed
#'   enhancer-SNP association data, the output of the summarization step.
#' @param processed_data_dir The directory where intermediate and final files will be stored.
#' @param wsl_exe_path Full path to the 'wsl.exe' executable on Windows.
#' @param conda_exe_in_wsl Full path to the 'conda' executable inside WSL.
#' @param phastcons_bw_path Full path to the `hg38.phastCons100way.bw` file.
#'
#' @return A data.table containing the PhastCons conservation scores for each enhancer.
#'
#' @import data.table dplyr stringr here tidyr
#' @export
run_conservation_analysis <- function(final_detailed_table,
                                      processed_data_dir = "processed_data",
                                      wsl_exe_path = "C:/Program Files/WSL/wsl.exe",
                                      conda_exe_in_wsl = "/home/shikha/miniconda3/condabin/conda",
                                      phastcons_bw_path) {

  message("\n--- Performing Conservation Analysis ---")

  # --- A. Check Inputs ---
  if (!file.exists(phastcons_bw_path)) {
    stop("PhastCons .bigWig file not found at: ", phastcons_bw_path)
  }
  if (!exists("final_detailed_table") || nrow(final_detailed_table) == 0) {
    warning("`final_detailed_table` is empty. Skipping conservation analysis.")
    return(NULL)
  }

  # --- B. Prepare Input BED File in Specific Format ---
  message(" -> Preparing BED file for conservation scoring from final_detailed_table...")

  conservation_input_df <- final_detailed_table %>%
    # Ensure it's a data.frame for tidyr
    as.data.frame() %>%
    # Extract start and end coordinates from the 'Enhancer_Coord' column
    tidyr::separate(Enhancer_Coord, into = c("temp_chr_del", "start_end"), sep = ":", remove = FALSE) %>%
    tidyr::separate(start_end, into = c("start_enh_new", "end_enh_new"), sep = "-", convert = TRUE) %>%
    # Create clean versions of columns for the name string
    mutate(
      rs_ID_clean = stringr::str_extract(risk_allele, "rs\\d+"),
      gene_clean = stringr::str_replace_all(gene, "[,;\\s()]+", "-"),
      gene_clean = stringr::str_replace_all(gene_clean, "-+", "-"),
      gene_clean = stringr::str_remove(gene_clean, "^-|-$"),
      trait_clean = stringr::str_replace_all(trait, "[^A-Za-z0-9]", "")
    ) %>%
    # Ensure columns for pasting are character and not NA
    mutate(across(c(enh_chr, snp_pos, rs_ID_clean, gene_clean, trait_clean, num_stages, num_marks),
                  ~ tidyr::replace_na(as.character(.), ""))) %>%
    # Create the long name string in your exact format
    mutate(
      custom_name = paste(
        enh_chr, start_enh_new, end_enh_new,
        snp_pos, gene_clean, trait_clean, rs_ID_clean, num_stages, num_marks,
        sep = "-"
      )
    ) %>%
    # Select the final 4 columns for the BED file
    select(enh_chr, start_enh = start_enh_new, end_enh = end_enh_new, custom_name) %>%
    # Take the first unique enhancer region to avoid duplicate scoring
    distinct(enh_chr, start_enh, end_enh, .keep_all = TRUE)

  conservation_input_path <- here::here(processed_data_dir, "putEnhancers_input_conservation.bed")
  data.table::fwrite(conservation_input_df, file = conservation_input_path, sep = "\t", col.names = FALSE)
  message(" -> Custom BED file with ", nrow(conservation_input_df), " unique enhancers created.")

  # --- Run bigWigAverageOverBed via WSL ---
  message(" -> Running bigWigAverageOverBed inside WSL...")

  phastcons_output_path_windows <- here::here(processed_data_dir, "conserved_PutEnh_phastcons.bed")

  # A function for file path format conversion
  win_to_wsl_path <- function(win_path) {
    abs_path <- normalizePath(win_path, mustWork = FALSE)
    path_no_colon <- gsub(":", "", abs_path); path_forward_slash <- gsub("\\\\", "/", path_no_colon)
    drive_letter <- tolower(substring(path_forward_slash, 1, 1)); rest_of_path <- substring(path_forward_slash, 2)
    return(paste0("/mnt/", drive_letter, rest_of_path))
  }

  phastcons_bw_wsl <- win_to_wsl_path(phastcons_bw_path)
  conservation_input_wsl <- win_to_wsl_path(conservation_input_path)
  phastcons_output_wsl <- win_to_wsl_path(phastcons_output_path_windows)

  wsl_bw_args <- c(
    conda_exe_in_wsl, "run", "-n", "base", # Assuming the tool is in my base environment
    "bigWigAverageOverBed", "-minMax",
    phastcons_bw_wsl,
    conservation_input_wsl,
    phastcons_output_wsl
  )

  system2(wsl_exe_path, args = wsl_bw_args)

  # --- Read and Process Results ---
  if (file.exists(phastcons_output_path_windows)) {
    # bigWigAverageOverBed with -minMax produces 7 columns
    phastcons_scores <- data.table::fread(phastcons_output_path_windows,
                                          col.names = c("custom_name", "size", "covered", "sum", "mean_phastcons","mean0_phastcons", "min_phastcons", "max_phastcons"))

  #  phastcons_scores[, Enhancer_Coord := stringr::str_extract(custom_name, "chr[^-]+:\\d+-\\d+")]

    phastcons_scores[, Enhancer_Coord := stringr::str_extract(custom_name, "chr[^-]+-\\d+-\\d+")]

    phastcons_scores[, Enhancer_Coord := stringr::str_replace(Enhancer_Coord, "-", ":")]

    message(" -> PhastCons scores calculated for ", nrow(phastcons_scores), " enhancers.")
    return(phastcons_scores)
  } else {
    warning("Conservation output file not found.")
    return(NULL)
  }
}

#' @rdname run_conservation_analysis
#' @export
cs_score_conservation <- run_conservation_analysis
