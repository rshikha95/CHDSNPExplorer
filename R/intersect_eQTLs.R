# --- File: R/run_gtex_intersection.R ---

#' Find regulatory CHD-SNPs by eQTL Overlaps in GTEx Data
#'
#' This function takes the enhancer-SNP association table and intersects
#' it with GTEx heart tissue egenes data based on genomic position to identify
#' potential regulatory SNPs.
#'
#' @param final_detailed_table A data.frame/data.table containing the enhancer-SNP
#'   associations. Must include 'enh_chr', 'snp_pos' and 'risk_allele' (or 'rs_ID').
#' @param path_to_gtex_dir The directory containing the GTEx heart tissue egenes files.
#'
#' @return A single data.table containing all found eQTL overlaps from all GTEx
#'   tissue files or NULL if no overlaps are found.
#'
#' @import data.table dplyr stringr here
#' @export
run_gtex_intersection <- function(final_detailed_table,
                                  path_to_gtex_dir,
                                  processed_data_dir = "processed_data"){

  message("\n--- Performing GTEx eQTL Data Intersection ---")

  # --- A. Prepare Enhancer SNP Data for Joining ---
  if (!exists("final_detailed_table") || nrow(final_detailed_table) == 0) {
    warning("`final_detailed_table` is empty. Skipping eQTL analysis.")
    return(NULL)
  }

  message(" -> Preparing enhancer SNP data for eQTL join...")

  enhancer_df_for_eqtl <- final_detailed_table %>%
    # Extract rs_ID if it's not a standalone column
    mutate(
      rs_ID = if("risk_allele" %in% names(.)) stringr::str_extract(risk_allele, "rs\\d+") else rs_ID
    ) %>%
    # Ensure data types are correct for joining
    mutate(
      snp_pos = as.numeric(snp_pos)
    ) %>%
    # Select only the columns needed for the join and for context
    select(
      Enhancer_Coord,
      enh_chr,
      snp_pos,
      rs_ID
    ) %>%
    # Remove any rows where we don't have position or rsID info
    filter(!is.na(snp_pos), !is.na(rs_ID))

  # --- B. Find Overlaps with GTEx Files ---
  eqtl_files <- list.files(path_to_gtex_dir, pattern = "\\.v8.egenes\\.txt(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)

  if (length(eqtl_files) > 0) {
    message(" -> Found ", length(eqtl_files), " GTEx eQTL files. Processing overlaps...")

    # Nested function to perform the overlap for one file
    overlap_with_gtex <- function(eqtl_file_path, enhancer_snp_df) {
      tissue <- stringr::str_remove(basename(eqtl_file_path), "\\.v8\\.egenes\\.txt(\\.gz)?")
      message("    -> Processing tissue: ", tissue)

      eqtl_df <- data.table::fread(eqtl_file_path, select = c("gene_name", "variant_pos", "chr", "rs_id_dbSNP151_GRCh38p7"))

      # Merge by chromosome and SNP position
      merged_df <- merge(
        enhancer_snp_df,
        eqtl_df,
        by.x = c("enh_chr", "snp_pos"),
        by.y = c("chr", "variant_pos"),
        all.x = FALSE # Inner join
      )

      if (nrow(merged_df) > 0) {
        merged_df$tissue_source <- tissue
        return(as.data.table(merged_df))
      } else {
        return(NULL)
      }
    }

    # Run the overlap function on all files and combine results
    results_list <- lapply(eqtl_files, function(file) overlap_with_gtex(file, enhancer_df_for_eqtl))
    final_gtex_overlaps <- data.table::rbindlist(results_list, fill = TRUE)

    if (!is.null(final_gtex_overlaps) && nrow(final_gtex_overlaps) > 0) {
      message(" -> Found a total of ", nrow(final_gtex_overlaps), " eQTL overlaps across all tissues.")

      # Save the results to a file
      output_path <- here::here(processed_data_dir, "S12a_GTEx_eQTL_Overlaps.tsv")
      message(" -> Saving GTEx overlap results to: ", output_path)
      data.table::fwrite(final_gtex_overlaps, file = output_path, sep = "\t")

      return(final_gtex_overlaps)
    } else {
      message(" -> No eQTL overlaps found by position in GTEx egenes files.")
      return(NULL)
    }

  } else {
    warning("No GTEx eQTL files (*.egenes.txt or *.egenes.txt.gz) found in '", path_to_gtex_dir, "'.")
    return(NULL)
  }
}

#' @rdname run_gtex_intersection
#' @export
cs_map_eqtl <- run_gtex_intersection
