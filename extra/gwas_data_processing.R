# --- File: R/A1_pipeline_part1.R ---

#' Run Part 1 of the CHD Analysis Pipeline
#'
#' This function replicates the original RMarkdown script from data download
#' through ANNOVAR annotation and the creation of expanded non-coding BED files.
#'
#' @param force_download Logical. If TRUE, re-downloads raw data. Defaults to FALSE.
#' @param annovar_exe_path A string containing the full path to the 'annotate_variation.pl' script.
#' @param annovar_db_path A string containing the full path to the ANNOVAR 'humandb' directory.
#' @param perl_exe_path A string containing the full path to the 'perl.exe' interpreter.
#'
#' @return A list containing the paths to the two final output BED files: `gwas_bed_path` and `clinvar_bed_path`.
#'
#' @import data.table dplyr readxl stringr here readr ggplot2
#' @export
run_pipeline_part1 <- function(force_download = FALSE,
                               annovar_exe_path,
                               annovar_db_path,
                               perl_exe_path) {

  # Path setup
  message("Initiating the workflow")
  raw_data_dir <- here::here("raw_data")
  processed_data_dir <- here::here("processed_data")
  annovar_dir <- here::here("annovar_processing")
  config_dir <- here::here("config")

  # Create required directories
  dir.create(raw_data_dir, showWarnings = FALSE)
  dir.create(processed_data_dir, showWarnings = FALSE)
  dir.create(annovar_dir, showWarnings = FALSE)
  dir.create(config_dir, showWarnings = FALSE)

  # Download updated SNPs-data from databases (GWAS-catalog and clinVar)
  gwas_catalog_url <- "https://www.ebi.ac.uk/gwas/api/search/downloads/alternative"
  clinvar_url <- "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
  gwas_output_path <- file.path(raw_data_dir, "gwas_catalog_associations.tsv")
  clinvar_output_path <- file.path(raw_data_dir, "variant_summary.txt.gz")
  chd_traits_file_path <- here::here("config", "Table_S1.xlsx")

  message("\nCheck for data updates")
  if (force_download || !file.exists(gwas_output_path) || as.Date(file.info(gwas_output_path)$mtime) < Sys.Date() - 7) {
    message("Downloading GWAS Catalog data...")
    download.file(gwas_catalog_url, destfile = gwas_output_path)
  } else {
    message("GWAS Catalog data is recent. Skipping download.")
  }

  if (force_download || !file.exists(clinvar_output_path) || as.Date(file.info(clinvar_output_path)$mtime) < Sys.Date() - 7) {
    message("Downloading ClinVar data...")
    download.file(clinvar_url, destfile = clinvar_output_path)
  } else {
    message("ClinVar data is recent. Skipping download.")
  }

  # Load & Filter SNPs Data
  message("\n Loading and Filtering Raw Data ")
  message("Reading GWAS Catalog file.")
  gwas_raw <- data.table::fread(gwas_output_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  message("Reading ClinVar file.")
  clinvar_raw <- data.table::fread(clinvar_output_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  clinvar_raw_hg38 <- clinvar_raw[clinvar_raw$Assembly == "GRCh38", ]

  message("Reading CHD traits list...")
  if(!file.exists(chd_traits_file_path)) stop("CHD traits file not found at: ", chd_traits_file_path)
  chd_traits_df <- readxl::read_excel(chd_traits_file_path, sheet = 1, skip = 1)
  chd_traits_strings <- paste(chd_traits_df$Term, collapse = "|")

  exclusion_regex <- "(?i)Asthma|down syndrome|beta blocker|body fat|treatment|hypertension|diabetes|treated|exercise|lipoprotein|postoperative|Perioperative|resting"

  message("Filtering GWAS data for CHD traits...")
  filt_gwas_chd <- gwas_raw %>%
    dplyr::filter(stringr::str_detect(`DISEASE/TRAIT`, stringr::regex(chd_traits_strings, ignore_case = TRUE)) &
                    !stringr::str_detect(`DISEASE/TRAIT`, stringr::regex(exclusion_regex)))
  filt_gwas_chd_uniq <- filt_gwas_chd %>% dplyr::distinct(SNPS, .keep_all = TRUE)
  message(" -> Found ", nrow(filt_gwas_chd_uniq), " unique CHD-related SNPs in GWAS Catalog.")

  message("Filtering ClinVar data for CHD traits...")
  filt_clinvar_chd <- clinvar_raw_hg38 %>%
    dplyr::filter(stringr::str_detect(PhenotypeList, stringr::regex(chd_traits_strings, ignore_case = TRUE)) & !stringr::str_detect(PhenotypeList, stringr::regex(exclusion_regex)))
  filt_clinvar_chd_snv_uniq <- filt_clinvar_chd %>%
    dplyr::filter(Type == "single nucleotide variant") %>%
    dplyr::distinct(`RS# (dbSNP)`, .keep_all = TRUE)
  message(" -> Found ", nrow(filt_clinvar_chd_snv_uniq), " unique CHD-related SNVs in ClinVar.")

  # Save Processed Intermediate Files
  message("\n--- Saving Processed Intermediate Files ---")
  readr::write_tsv(filt_gwas_chd_uniq, file.path(processed_data_dir, "S2_GWAS_CHD_SNPs.tsv"))
  readr::write_tsv(filt_clinvar_chd_snv_uniq, file.path(processed_data_dir, "S3_ClinVar_CHD_SNPs.tsv"))
  message("Filtered SNP lists saved to '", processed_data_dir, "'")

  # --- Prepare ANNOVAR Input ---
  message("\n--- Preparing ANNOVAR Input Files ---")

  # GWAS-catalog
  annovarInput_filt_gwas_chd_uniq <- as.data.frame(filt_gwas_chd_uniq)
  col14 <- as.numeric(annovarInput_filt_gwas_chd_uniq$CHR_POS)
  annovarInput_filt_gwas_chd_uniq$CHR_END <- col14
  annovarInput_filt_gwas_chd_uniq$empty1 <- rep(0, nrow(annovarInput_filt_gwas_chd_uniq))
  annovarInput_filt_gwas_chd_uniq$empty2 <- rep(0, nrow(annovarInput_filt_gwas_chd_uniq))
  annovarInput_filt_gwas_chd_uniq_nw <- annovarInput_filt_gwas_chd_uniq[, c(12:13, 39:41, 1:11, 14:38)]

  # ClinVar Db
  annovar_filt_clinvar_chd_snv_uniq <- as.data.frame(filt_clinvar_chd_snv_uniq)[, c(19:21, 33:34, 1:18, 22:32)]

  # Save the output
  gwas_avinput_path <- here::here("annovar_processing", "annovarInput_gwas_filtered_chd_uniq.txt")
  clinvar_avinput_path <- here::here("annovar_processing", "annovarInput_clinvar_filtered_chd_snv_uniq.txt")
  write.table(annovarInput_filt_gwas_chd_uniq_nw, file = gwas_avinput_path, col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
  write.table(annovar_filt_clinvar_chd_snv_uniq, file = clinvar_avinput_path, col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")


  # --- Run ANNOVAR (using system2) ---
  message("\n--- Running ANNOVAR Annotation ---")

  gwas_annovar_prefix <- here::here(annovar_dir, "gwas_chd_filt_annovar_uniq")
  clinvar_annovar_prefix <- here::here(annovar_dir, "clinvar_chd_filt_SNV_annovar_engGene_uniq")

  gwas_args <- c(shQuote(annovar_exe_path), shQuote(gwas_avinput_path), shQuote(annovar_db_path), "-build", "hg38", "-out", shQuote(gwas_annovar_prefix), "-dbtype", "ensGene")
  clinvar_args <- c(shQuote(annovar_exe_path), shQuote(clinvar_avinput_path), shQuote(annovar_db_path), "-build", "hg38", "-out", shQuote(clinvar_annovar_prefix), "-dbtype", "ensGene")

  message("Running ANNOVAR for GWAS...")
  system2(perl_exe_path, args = gwas_args)
  message("Running ANNOVAR for ClinVar...")
  system2(perl_exe_path, args = clinvar_args)

  # --- Segregate and Create BED files ---
  message("\n--- Segregating Variants and Preparing BED Files for Intersection ---")

  gwas_annovar_prefix <- here::here("annovar_processing", "gwas_chd_filt_annovar_uniq")
  clinvar_annovar_prefix <- here::here("annovar_processing", "clinvar_chd_filt_SNV_annovar_engGene_uniq")

  gwas_annotated_df <- read.delim(paste0(gwas_annovar_prefix, ".variant_function"), header = FALSE, stringsAsFactors = F)
  clinvar_annotated_df <- read.delim(paste0(clinvar_annovar_prefix, ".variant_function"), header = FALSE, stringsAsFactors = F)

  noncoding_terms <- c("downstream", "upstream", "intergenic", "intronic", "ncRNA_intronic", "upstream;downstream")
  coding_terms <- c("exonic", "exonic;splicing", "ncRNA_exonic", "ncRNA_exonic;splicing")

  # --- Process and expand GWAS non-coding CHD-SNPs ---
  noncoding_gwas_df <- gwas_annotated_df %>%
    filter(V1 %in% noncoding_terms)
  message(" -> Found ", nrow(noncoding_gwas_df), " non-coding GWAS variants.")

  if (nrow(noncoding_gwas_df) > 0) {
    gwas_noncoding_df_expand<- noncoding_gwas_df
    gwas_noncoding_df_expand$V3<- paste("chr",gwas_noncoding_df_expand$V3, sep="")
    gwas_noncoding_df_expand$snp_pos<-gwas_noncoding_df_expand$V4
    gwas_noncoding_df_expand$V4<- as.numeric(gwas_noncoding_df_expand$V4)- 75
    gwas_noncoding_df_expand$V5<- as.numeric(gwas_noncoding_df_expand$V5)+ 75
    gwas_noncoding_df_expand <- gwas_noncoding_df_expand %>% select(V3,V4,V5,snp_pos,V1, V2, V6:V43)
    # Write the expanded BED file
    gwas_bed_path <- here::here("processed_data", "gwas_noncoding_uniq_expanded_coords.bed")

    write.table(gwas_noncoding_df_expand, file = gwas_bed_path,
                col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
    message(" -> GWAS non-coding expanded BED file written to: ", gwas_bed_path)
  }

  # --- Process ClinVar non-coding CHD-SNPs ---

  noncoding_clinvar_df<- clinvar_annotated_df %>% filter(V1 %in% noncoding_terms)
  nrow(noncoding_clinvar_df)
  noncoding_clinvar_df<- noncoding_clinvar_df[,c(3:5,2,1,6:36)]

  # Expand ClinVar non-coding CHD-SNPs coordinates

  clinvar_noncoding_df_expand<- noncoding_clinvar_df
  clinvar_noncoding_df_expand$V3<- paste("chr",clinvar_noncoding_df_expand$V3, sep="")
  clinvar_noncoding_df_expand$V4<- as.numeric(clinvar_noncoding_df_expand$V4)- 75
  clinvar_noncoding_df_expand$V5<- as.numeric(clinvar_noncoding_df_expand$V5)+ 75

  clinvar_bed_path <- here::here(processed_data_dir, "clinvar_noncoding_uniq_expand_coords.bed")

  write.table(clinvar_noncoding_df_expand, file = clinvar_bed_path, col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
  message(" -> Cinvar non-coding +-75bp expanded BED file written to: ", clinvar_bed_path)

  # --- Process GWAS CODING CHD-SNPs ---

  coding_gwas_df <- gwas_annotated_df %>%
    filter(V1 %in% coding_terms)
  message(" -> Found ", nrow(coding_gwas_df), " coding GWAS variants.")
  nrow(coding_gwas_df)
  genes_list_gwas<- unique(coding_gwas_df$V2)
  split_genes_gwas <- unlist(strsplit(genes_list_gwas, ","))

  write.table(file="processed_data/exonicCoding_genesList_gwas_uniq.txt",split_genes_gwas, col.names = F, row.names = F, quote = F )

  # --- Process Clinvar CODING CHD-SNPs ---

  coding_clinvar_df<- clinvar_annotated_df %>% filter(V1 %in% coding_terms)
  message(" -> Found ", nrow(coding_clinvar_df), " coding ClinVar variants.")
  nrow(coding_clinvar_df)
  genes_list_clinvar<-unique(coding_clinvar_df$V2)
  split_genes_clinvar <- unlist(strsplit(genes_list_clinvar, ","))
  write.table(file="processed_data/exonic_coding_genesList_Clinvar_uniq.txt",split_genes_clinvar, col.names = F, row.names = F, quote = F )

  return(list(gwas_bed_path = gwas_bed_path, clinvar_bed_path = clinvar_bed_path))
}
