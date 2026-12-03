# --- File: R/B2_summerize_putative_enhancers.R ---

#' Summerize putative enhancers obtained from epigenetics data Intersections
#'
#' This function takes the tidy data frames of significant intersection hits
#' (one for GWAS, one for ClinVar) and performs the summerization of the putative enhancer
#' elements which were intersected with fetal heart epigenetics data from Cotney's lab.
#' It merges replicates, summarizes by unique enhancer, calculates summary stats
#' (num_stages, num_marks), assigns developmental groups and creates both the
#' final master enhancer list and the detailed enhancer-SNP association table.
#' These summerized tables are used to perform downstream analyses like TFBS and
#' evolutionary conservation check and produce the final data tables.
#
#' @param all_hits_gwas A data.table of tidy, significant GWAS intersection hits,
#'   produced by `read_and_tidy_intersections()`.
#' @param all_hits_clinvar A data.table of tidy, significant ClinVar intersection hits,
#'   produced by `read_and_tidy_intersections()`.
#' @param processed_data_dir The directory where the final summary .tsv files will be saved.
#'
#' @return A list containing two final data.tables: `Master_enhancer_list` and
#'   `final_detailed_table`.
#' @import data.table dplyr readxl stringr here GenomicRanges rtracklayer BSgenome.Hsapiens.UCSC.hg38 Biostrings RSQLite DBI tidyr
#' @export


summarize_and_finalize_enhancers <- function(all_hits_gwas,
                                             all_hits_clinvar,
                                             processed_data_dir = "processed_data") {

  # --- Summarize Enhancers ---
  # Define a nested function for summarization
  summarize_source <- function(significant_hits_dt, source_name) {
    message(paste("\n--- Summarizing hits and merging replicates for:", source_name, "---"))
    if (is.null(significant_hits_dt) || nrow(significant_hits_dt) == 0) {
      warning("Input for summarization is empty. Skipping ", source_name); return(NULL)
    }

    pre_summary <- significant_hits_dt[, .(
      max_pval_signal = max(pval_signal, na.rm = TRUE),
      rs_IDs = paste(sort(unique(rs_ID)), collapse = ";"),
      snp_positions = paste(sort(unique(snp_pos)), collapse = ";")
    ), by = .(enh_chr, enh_start, enh_end, stage, mark, replicate_id)]

    stage_mark_summary <- pre_summary[, .(
      final_pval_signal = max(max_pval_signal, na.rm = TRUE),
      reps_present = paste(sort(unique(replicate_id)), collapse = ","),
      all_rs_IDs = paste(sort(unique(unlist(strsplit(rs_IDs, ";")))), collapse = ";"),
      all_snp_pos = paste(sort(unique(unlist(strsplit(snp_positions, ";")))), collapse = ";")
    ), by = .(enh_chr, enh_start, enh_end, stage, mark)]

    enhancer_summary <- stage_mark_summary[, .(
      rs_IDs = paste(sort(unique(unlist(strsplit(all_rs_IDs, ";")))), collapse = ";"),
      snp_positions = paste(sort(unique(unlist(strsplit(all_snp_pos, ";")))), collapse = ";"),
      CS13 = as.integer("CS13" %in% stage), CS14 = as.integer("CS14" %in% stage),
      CS16 = as.integer("CS16" %in% stage), CS17 = as.integer("CS17" %in% stage),
      CS18 = as.integer("CS18" %in% stage), CS19 = as.integer("CS19" %in% stage),
      CS20 = as.integer("CS20" %in% stage), CS21 = as.integer("CS21" %in% stage),
      CS23 = as.integer("CS23" %in% stage),
      all_histone_marks = paste(sort(unique(mark)), collapse = ","),
      max_overall_signal = max(final_pval_signal, na.rm = TRUE)
    ), by = .(enh_chr, enh_start, enh_end)]

    stage_cols <- paste0("CS", c(13, 14, 16, 17, 18, 19, 20, 21, 23))
    enhancer_summary[, num_stages := rowSums(.SD, na.rm = TRUE), .SDcols = stage_cols]
    enhancer_summary[, num_marks := stringr::str_count(all_histone_marks, ",") + 1]

    message(" -> ", source_name, " summarization complete.")
    return(enhancer_summary)
  }

  gwas_enhancer_summary <- summarize_source(all_hits_gwas, "GWAS")
  clinvar_enhancer_summary <- summarize_source(all_hits_clinvar, "ClinVar")

  # --- Create Final Master Enhancer List ---
  message("\n--- Creating Final Master Enhancer List ---")
  if (is.null(gwas_enhancer_summary) || is.null(clinvar_enhancer_summary)) {
    stop("Cannot create master list because one of the summary tables is missing.")
  }

  master_enhancer_list_dt <- data.table::rbindlist(list(gwas_enhancer_summary, clinvar_enhancer_summary), use.names = TRUE)

  Master_enhancer_list <- master_enhancer_list_dt[, .(
    rs_IDs = paste(sort(unique(unlist(strsplit(rs_IDs, ";")))), collapse = ";"),
    snp_positions = paste(sort(unique(unlist(strsplit(snp_positions, ";")))), collapse = ";"),
    CS13 = max(CS13), CS14 = max(CS14), CS16 = max(CS16), CS17 = max(CS17),
    CS18 = max(CS18), CS19 = max(CS19), CS20 = max(CS20), CS21 = max(CS21), CS23 = max(CS23),
    all_histone_marks = paste(sort(unique(unlist(strsplit(all_histone_marks, ",")))), collapse=","),
    max_overall_signal = max(max_overall_signal)
  ), by = .(enh_chr, enh_start, enh_end)]

  stage_cols <- paste0("CS", c(13, 14, 16, 17, 18, 19, 20, 21, 23))
  Master_enhancer_list[, num_stages := rowSums(.SD, na.rm = TRUE), .SDcols = stage_cols]
  Master_enhancer_list[, num_marks := stringr::str_count(all_histone_marks, ",") + 1]

  Master_enhancer_list[, group := dplyr::case_when(
    CS13 == 1 & CS14 == 1 & CS16 == 1 & CS17 == 1 & CS18 == 1 & CS19 == 1 & CS20 == 1 & CS21 == 1 & CS23 == 1 ~ "always_active", CS13 == 1 & CS14 == 1 & CS16 == 1 & CS17 == 1 & CS18 == 1 & CS19 == 1 ~ "early_intermediate",CS13 == 1 & CS14 == 1 & CS16 == 1 & CS20 == 1 & CS21 == 1 & CS23 == 1 ~ "early_late",CS17 == 1 & CS18 == 1 & CS19 == 1 & CS20 == 1 & CS21 == 1 & CS23 == 1 ~ "intermediate_late",CS13 == 1 & CS14 == 1 & CS16 == 1 ~ "early_only",
    CS17 == 1 & CS18 == 1 & CS19 == 1 ~ "intermediate_only",
    CS20 == 1 & CS21 == 1 & CS23 == 1 ~ "late_only",
    TRUE ~ "mixed_other"
  )]

  Master_enhancer_list[, Enhancer_Coord := paste0(enh_chr, ":", enh_start, "-", enh_end)]
  data.table::setcolorder(Master_enhancer_list, "Enhancer_Coord")

  message(" -> Master enhancer list created with ", nrow(Master_enhancer_list), " final unique enhancers.")
  data.table::fwrite(Master_enhancer_list, file = here::here(processed_data_dir, "S8_Master_Putative_Enhancers.tsv"), sep = "\t")

  # --- Create Detailed Enhancer-SNP Table ---
  message("\n--- Creating Detailed Enhancer-SNP Association Table ---")

  gwas_snp_metadata <- all_hits_gwas[, .( enh_chr, enh_start, enh_end, snp_pos, rs_ID, risk_allele, trait, loci, SNP_genomic_context, annovar_gene_annot, gene, pvalue )] %>% dplyr::distinct()
  clinvar_snp_metadata <- all_hits_clinvar[, .( enh_chr, enh_start, enh_end, snp_pos, rs_ID, risk_allele = NA_character_, trait = trait, loci = NA_character_, SNP_genomic_context, gene = gene, annovar_gene_annot = gene, pvalue = NA_real_, SNV_impact = SNV_impact, codon_change = codon_change, cytogenetic_loc, ref_allele, alt_allele )] %>% dplyr::distinct()

  all_snp_metadata <- dplyr::bind_rows(gwas_snp_metadata, clinvar_snp_metadata) %>%
    dplyr::distinct(enh_chr, enh_start, enh_end, rs_ID, .keep_all = TRUE)

  detailed_enhancer_snp_table <- dplyr::left_join(
    as.data.frame(Master_enhancer_list),
    as.data.frame(all_snp_metadata),
    by = c("enh_chr", "enh_start", "enh_end")
  )

  if ("rs_IDs" %in% names(detailed_enhancer_snp_table)) {
    detailed_enhancer_snp_table <- detailed_enhancer_snp_table %>%
      dplyr::rename(rs_ID_from_enh_summary = rs_IDs)
  }

  message(" -> Created final detailed table with ", nrow(detailed_enhancer_snp_table), " enhancer-SNP associations.")
  data.table::fwrite(detailed_enhancer_snp_table, file = here::here(processed_data_dir, "S8_FINAL_Master_Enhancer_SNP_Table.tsv"), sep = "\t")

  return(list(
    Master_enhancer_list = Master_enhancer_list,
    final_detailed_table = as.data.table(detailed_enhancer_snp_table)
  ))
}

#' @rdname summarize_and_finalize_enhancers
#' @export
cs_define_enhancers <- summarize_and_finalize_enhancers

