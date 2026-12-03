# --- File: R/B1_process_epigenetics_data.R ---

#' Analyze epigenetics data Intersections with SNPs within 150bp expanded elements
#'
#' This function performs the processing of outputs from the intersections between
#' GWAS catalog and clinvar SNPs data with ChIP-seq. It takes the intersection results
#' processes them to create summary tables and runs downstream analyses including
#' Transcription Factor Binding Site (TFBS) identification Conservation analysis
#' and finding eQTLs.
#'
#' @return processed epigenetic fetal heart data (from cotney's lab)
#'
#' @import data.table dplyr readxl stringr here GenomicRanges rtracklayer BSgenome.Hsapiens.UCSC.hg38 Biostrings RSQLite DBI
#' @export


read_and_tidy_intersections <- function(source_name, processed_data_dir = "processed_data") {

  intersections_dir <- here::here("processed_data/intersection_results")


  # Create directories if they don't exist

  dir.create(processed_data_dir, showWarnings = FALSE)

  intersect_dir_path <- file.path(intersections_dir, tolower(source_name))
  message(paste("\n--- Reading and Tidying Intersection Files for:", source_name, "---"))

  intersect_files <- list.files(intersect_dir_path, pattern = "_intersect\\.bed$", full.names = TRUE)
  if (length(intersect_files) == 0) {
    warning("No intersection files found for '", source_name, "' in: ", intersect_dir_path); return(NULL)
  }

  all_intersections_dt <- data.table::rbindlist(lapply(intersect_files, data.table::fread, header = FALSE, sep = "\t"))
  message(" -> Read a total of ", format(nrow(all_intersections_dt), big.mark=","), " raw intersection events.")

  # Column Selection and Rename

  message(" -> Selecting and renaming key columns...")

  tidy_dt <- data.table::data.table() # Initialize empty data.table

  if (source_name == "gwas") {
    # Verify max column index exists before trying to select
    max_col_gwas <- 53 # Based on list (V53)
    if (ncol(all_intersections_dt) < max_col_gwas) {
      warning("GWAS intersection files have fewer than ", max_col_gwas, " columns. Skipping selection.")
      return(NULL)
    }

    tidy_dt <- all_intersections_dt[, .(
      # c(V1:V3, V5) - from Cotney
      cotney_chr = V1, cotney_start = V2, cotney_end = V3, pval_signal = V5,
      # c(V6, V7, V8) - expanded enhancer region
      enh_chr = V6, enh_start = V7, enh_end = V8,
      # V50 - overlap bp
      overlap_bp = V50,
      # V9 - snp_pos
      snp_pos = V9,
      # V33 - rs_ID
      rs_ID = V33,
      # V32 - risk_allele
      risk_allele = V32,
      # V21 - trait
      trait = V21,
      # V24 - loci
      loci = V24,
      # V10 - SNP context
      SNP_genomic_context = V10,
      # V11 - ANNOVAR gene annotation
      annovar_gene_annot = V11,
      # V26, V27, V28 - Gene names/IDs
      gene = V26, ensem_gene1_id = V27, ensem_gene2_id = V28,
      # V39 - p-value
      pvalue = V39,
      # V51, V52, V53 - Metadata from shell script
      stage = V51, mark = V52, replicate_id = V53
    )]

  } else if (source_name == "clinvar") {
    max_col_clinvar <- 45 # Based on list (V45)
    if (ncol(all_intersections_dt) < max_col_clinvar) {
      warning("ClinVar intersection files have fewer than ", max_col_clinvar, " columns. Skipping selection.")
      return(NULL)
    }

    # my list: c(V1:V3, V5:V12, V14, V15, V19, V22, V26, V27, V33, V38, V43:V45)

    tidy_dt <- all_intersections_dt[, .(
      cotney_chr = V1, cotney_start = V2, cotney_end = V3,
      pval_signal = V5,
      enh_chr = V6, enh_start = V7, enh_end = V8, overlap_bp = V42, snp_pos = V7 + 75,
      gene = V9, SNP_genomic_context = V10, ref_allele = V11,
      # Note: I selected V12, V14, V15, V19... I'm giving them placeholder names.
      # I should rename these to what they actually represent.
      alt_allele = V12, SNV = V14, codon_change = V15, SNV_impact = V19,
      rs_ID = V22,
      trait = V26,
      origin = V27,
      cytogenetic_loc = V33,
      clinvar_ids = V38,
      stage = V43, mark = V44, replicate_id = V45
    )]
    tidy_dt[, rs_ID := paste0("rs", rs_ID)]
  }

  # --- Data Type Conversion ---

  message(" -> Converting column types...")
  numeric_cols <- c("cotney_start", "cotney_end", "pval_signal", "enh_start", "enh_end",
                    "snp_pos", "pvalue")

  for (col in numeric_cols) {
    if (col %in% names(tidy_dt)) {
      tidy_dt[, (col) := suppressWarnings(as.numeric(get(col)))]
    }
  }

  # --- Filter for Significant Signals ---

  message(" -> Filtering for significant signals (pval_signal >= 9)...")
  significant_hits <- tidy_dt[!is.na(pval_signal) & pval_signal >= 9]
  message(" -> Found ", format(nrow(significant_hits), big.mark=","), " significant intersection events for ", source_name, ".")

  return(significant_hits)
}


#' @rdname read_and_tidy_intersections
#' @export
cs_tidy_chip <- read_and_tidy_intersections
