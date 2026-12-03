# --- File: R/pipeline_part1.R ---

#' CHD Analysis Pipeline: Part 1
#'
#' This function performs the SNPs data download,
#' it's ANNOVAR annotation and the creation of expanded non-coding BED CHD-SNP files.
#'
#' @param force_download Logical. If TRUE, forces re-download and fresh extraction of GWAS and ClinVar data. Defaults to FALSE.
#' @param annovar_exe_path Full path to 'annotate_variation.pl' script.
#' @param annovar_db_path Full path to ANNOVAR 'humandb' directory.
#' @param perl_exe_path Full path to the 'perl' executable.
#' @param annovar_exe Alias for annovar_exe_path.
#' @param annovar_db Alias for annovar_db_path.
#' @param perl_exe Alias for perl_exe_path.
#'
#' @return A list containing the paths to the two final output BED files: `gwas_bed_path` and `clinvar_bed_path`.
#'
#' @import data.table dplyr readxl stringr here readr httr
#' @export
run_pipeline_part1 <- function(force_download = FALSE,
                               annovar_exe_path = NULL,
                               annovar_db_path = NULL,
                               perl_exe_path = NULL,
                               annovar_exe = annovar_exe_path,
                               annovar_db = annovar_db_path,
                               perl_exe = perl_exe_path) {

  # Parameter aliases
  if (is.null(annovar_exe)) stop("annovar_exe / annovar_exe_path must be provided.")
  if (is.null(annovar_db))  stop("annovar_db / annovar_db_path must be provided.")
  if (is.null(perl_exe))    stop("perl_exe / perl_exe_path must be provided.")

  message("Initiating the workflow")
  raw_data_dir       <- here::here("raw_data")
  processed_data_dir <- here::here("processed_data")
  annovar_dir        <- here::here("annovar_processing")
  config_dir         <- here::here("config")

  # Create required directories
  dir.create(raw_data_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(processed_data_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(annovar_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(config_dir, showWarnings = FALSE, recursive = TRUE)

  chd_traits_file_path <- file.path(config_dir, "Table_S1.xlsx")

  # Download only if server version is newer or forced otherwise leave it as such
  download_if_newer <- function(url, destfile, force = FALSE) {
    message(paste("\n--- Checking remote updates for:", basename(destfile), "---"))

    if (force) {
      message("DEBUG: `force_download` is TRUE. Forcing download...")
    } else if (!file.exists(destfile)) {
      message("DEBUG: Local file does not exist. Downloading...")
    } else {
      message("DEBUG: Local file exists. Checking server for updates...")
      should_skip_download <- FALSE

      tryCatch({
        response_head <- httr::HEAD(url, httr::timeout(30))

        if (httr::status_code(response_head) == 200) {
          server_size_str <- httr::headers(response_head)[["content-length"]]
          local_size_val  <- file.info(destfile)$size

          if (!is.null(server_size_str)) {
            server_size_val <- as.numeric(server_size_str)
            message("DEBUG: Comparing sizes - Local: ", local_size_val, " | Server: ", server_size_val)

            if (!is.na(server_size_val) && server_size_val == local_size_val) {
              should_skip_download <- TRUE
            }
          }

          if (!should_skip_download) {
            server_date_str <- httr::headers(response_head)[["last-modified"]]
            if (!is.null(server_date_str)) {
              server_date <- strptime(server_date_str, "%a, %d %b %Y %H:%M:%S GMT", tz = "GMT")
              local_date  <- file.info(destfile)$mtime
              if (!is.na(server_date) && server_date <= local_date) {
                should_skip_download <- TRUE
              }
            }
          }
        }
      }, error = function(e) {
        message("DEBUG: HEAD request failed: ", e$message)
      })

      if (should_skip_download) {
        message(" -> Local file is up to date. Skipping download for ", basename(destfile))
        return(invisible(NULL))
      }
    }

    message(" -> Downloading fresh file: ", basename(destfile))
    httr::GET(url, httr::write_disk(destfile, overwrite = TRUE), httr::progress(), httr::timeout(1800))
  }

  # --- 1. Download Data ---
  message("\n--- Checking for Data Updates ---")

  # GWAS Catalog (ZIP)
  gwas_catalog_url <- "https://www.ebi.ac.uk/gwas/api/search/downloads/associations/v1.0.2?split=false"
  gwas_zip_path    <- file.path(raw_data_dir, "gwas_catalog_download.zip")
  download_if_newer(gwas_catalog_url, gwas_zip_path, force = force_download)

  # ClinVar (GZ)
  clinvar_url     <- "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
  clinvar_gz_path <- file.path(raw_data_dir, "variant_summary.txt.gz")
  download_if_newer(clinvar_url, clinvar_gz_path, force = force_download)

  # --- Unzip GWAS Catalog ---
  gwas_tsv_path <- file.path(raw_data_dir, "gwas-catalog-download-associations-alt-full.tsv")

  # If force_download is TRUE, remove the old TSV so we extract the brand new zip!
  if (force_download && file.exists(gwas_tsv_path)) {
    message("DEBUG: `force_download` is TRUE. Removing old unzipped TSV to extract fresh data...")
    file.remove(gwas_tsv_path)
  }

  if (!file.exists(gwas_tsv_path) && file.exists(gwas_zip_path)) {
    message("\n--- Unzipping Fresh GWAS Catalog Data ---")
    zip_contents <- utils::unzip(gwas_zip_path, list = TRUE)
    tsv_file_in_zip <- zip_contents$Name[grepl("\\.tsv$", zip_contents$Name, ignore.case = TRUE)][1]

    if (is.na(tsv_file_in_zip)) {
      stop("Could not find a .tsv file inside the downloaded GWAS zip archive.")
    }

    utils::unzip(gwas_zip_path, files = tsv_file_in_zip, exdir = raw_data_dir, junkpaths = TRUE)
    unzipped_file_path <- file.path(raw_data_dir, basename(tsv_file_in_zip))
    file.rename(unzipped_file_path, gwas_tsv_path)
    message(" -> GWAS TSV file extracted and ready: ", basename(gwas_tsv_path))
  } else {
    message("\nGWAS TSV file is current. Skipping unzip.")
  }

  # --- Load & Filter Raw Data ---
  message("\n--- Loading and Filtering Raw Data ---")
  message("Reading GWAS Catalog file...")
  gwas_raw <- data.table::fread(gwas_tsv_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")

  message("Reading ClinVar file...")
  clinvar_raw <- data.table::fread(clinvar_gz_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  clinvar_raw_hg38 <- clinvar_raw[clinvar_raw$Assembly == "GRCh38", ]

  message("Reading CHD traits list...")
  if (!file.exists(chd_traits_file_path)) stop("CHD traits file not found at: ", chd_traits_file_path)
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
    dplyr::filter(stringr::str_detect(PhenotypeList, stringr::regex(chd_traits_strings, ignore_case = TRUE)) &
                    !stringr::str_detect(PhenotypeList, stringr::regex(exclusion_regex)))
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

  gwas_avinput_path    <- file.path(annovar_dir, "annovarInput_gwas_filtered_chd_uniq.txt")
  clinvar_avinput_path <- file.path(annovar_dir, "annovarInput_clinvar_filtered_chd_snv_uniq.txt")
  write.table(annovarInput_filt_gwas_chd_uniq_nw, file = gwas_avinput_path, col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
  write.table(annovar_filt_clinvar_chd_snv_uniq, file = clinvar_avinput_path, col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")

  # --- Run ANNOVAR Annotation ---
  message("\n--- Running ANNOVAR Annotation ---")
  gwas_annovar_prefix    <- file.path(annovar_dir, "gwas_chd_filt_annovar_uniq")
  clinvar_annovar_prefix <- file.path(annovar_dir, "clinvar_chd_filt_SNV_annovar_engGene_uniq")

  gwas_args    <- c(shQuote(annovar_exe), shQuote(gwas_avinput_path), shQuote(annovar_db), "-build", "hg38", "-out", shQuote(gwas_annovar_prefix), "-dbtype", "ensGene")
  clinvar_args <- c(shQuote(annovar_exe), shQuote(clinvar_avinput_path), shQuote(annovar_db), "-build", "hg38", "-out", shQuote(clinvar_annovar_prefix), "-dbtype", "ensGene")

  message("Running ANNOVAR for GWAS...")
  system2(perl_exe, args = gwas_args)
  message("Running ANNOVAR for ClinVar...")
  system2(perl_exe, args = clinvar_args)

  # --- Segregate Variants and Create Expanded BED Files ---
  message("\n--- Segregating Variants and Preparing BED Files ---")
  gwas_annotated_df    <- read.delim(paste0(gwas_annovar_prefix, ".variant_function"), header = FALSE, stringsAsFactors = FALSE)
  clinvar_annotated_df <- read.delim(paste0(clinvar_annovar_prefix, ".variant_function"), header = FALSE, stringsAsFactors = FALSE)

  noncoding_terms <- c("downstream", "upstream", "intergenic", "intronic", "ncRNA_intronic", "upstream;downstream")
  coding_terms    <- c("exonic", "exonic;splicing", "ncRNA_exonic", "ncRNA_exonic;splicing")

  # Process and expand GWAS non-coding SNPs (+/- 75bp)
  noncoding_gwas_df <- gwas_annotated_df %>% dplyr::filter(V1 %in% noncoding_terms)
  message(" -> Found ", nrow(noncoding_gwas_df), " non-coding GWAS variants.")

  gwas_bed_path <- file.path(processed_data_dir, "gwas_noncoding_uniq_expanded_coords.bed")
  if (nrow(noncoding_gwas_df) > 0) {
    gwas_noncoding_df_expand <- noncoding_gwas_df
    gwas_noncoding_df_expand$V3      <- paste0("chr", gwas_noncoding_df_expand$V3)
    gwas_noncoding_df_expand$snp_pos <- gwas_noncoding_df_expand$V4
    gwas_noncoding_df_expand$V4      <- as.numeric(gwas_noncoding_df_expand$V4) - 75
    gwas_noncoding_df_expand$V5      <- as.numeric(gwas_noncoding_df_expand$V5) + 75
    gwas_noncoding_df_expand <- gwas_noncoding_df_expand %>% dplyr::select(V3, V4, V5, snp_pos, V1, V2, V6:V43)

    write.table(gwas_noncoding_df_expand, file = gwas_bed_path,
                col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
    message(" -> GWAS non-coding expanded BED file written to: ", gwas_bed_path)
  }

  # Process and expand ClinVar non-coding SNVs (+/- 75bp)
  noncoding_clinvar_df <- clinvar_annotated_df %>% dplyr::filter(V1 %in% noncoding_terms)
  message(" -> Found ", nrow(noncoding_clinvar_df), " non-coding ClinVar variants.")

  clinvar_bed_path <- file.path(processed_data_dir, "clinvar_noncoding_uniq_expand_coords.bed")
  if (nrow(noncoding_clinvar_df) > 0) {
    noncoding_clinvar_df <- noncoding_clinvar_df[, c(3:5, 2, 1, 6:36)]
    clinvar_noncoding_df_expand <- noncoding_clinvar_df
    clinvar_noncoding_df_expand$V3 <- paste0("chr", clinvar_noncoding_df_expand$V3)
    clinvar_noncoding_df_expand$V4 <- as.numeric(clinvar_noncoding_df_expand$V4) - 75
    clinvar_noncoding_df_expand$V5 <- as.numeric(clinvar_noncoding_df_expand$V5) + 75

    write.table(clinvar_noncoding_df_expand, file = clinvar_bed_path,
                col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
    message(" -> ClinVar non-coding expanded BED file written to: ", clinvar_bed_path)
  }

  # Save Coding Gene Lists
  coding_gwas_df <- gwas_annotated_df %>% dplyr::filter(V1 %in% coding_terms)
  genes_list_gwas <- unique(coding_gwas_df$V2)
  split_genes_gwas <- unique(unlist(strsplit(genes_list_gwas, ",")))
  write.table(split_genes_gwas, file = file.path(processed_data_dir, "exonicCoding_genesList_gwas_uniq.txt"),
              col.names = FALSE, row.names = FALSE, quote = FALSE)

  coding_clinvar_df <- clinvar_annotated_df %>% dplyr::filter(V1 %in% coding_terms)
  genes_list_clinvar <- unique(coding_clinvar_df$V2)
  split_genes_clinvar <- unique(unlist(strsplit(genes_list_clinvar, ",")))
  write.table(split_genes_clinvar, file = file.path(processed_data_dir, "exonic_coding_genesList_Clinvar_uniq.txt"),
              col.names = FALSE, row.names = FALSE, quote = FALSE)

  message("--- SNPs Data Downloading, filteration and Annotation stage is completed ---")
  return(list(gwas_bed_path = gwas_bed_path, clinvar_bed_path = clinvar_bed_path))
}


#' @rdname run_pipeline_part1
#' @export
cs_prep_snps <- run_pipeline_part1
