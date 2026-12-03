# --- File: R/build_final_database.R ---

#' Download Gene Annotations Directly from an Ensembl BioMart Archive
#'
#' Sends the BioMart XML query with httr and bypasses the biomaRt package
#' (and its cache handling) completely. The archive host is pinned so that
#' the gene coordinates are reproducible.
#'
#' @param host Archive host. Default is the Ensembl release 105 (Dec 2021) archive.
#' @param re-tries Number of attempts before giving up.
#' @return A data.frame with the seven columns that getBM() would return.
#' @keywords internal
get_gene_annotations_archive <- function(host = "https://dec2021.archive.ensembl.org",
                                         retries = 3) {
  attrs <- c("hgnc_symbol", "ensembl_gene_id", "chromosome_name",
             "start_position", "end_position", "strand", "gene_biotype")

  xml <- paste0(
    '<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>',
    '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" count="" datasetConfigVersion="0.6">',
    '<Dataset name="hsapiens_gene_ensembl" interface="default">',
    paste0('<Attribute name="', attrs, '"/>', collapse = ""),
    '</Dataset></Query>'
  )

  url <- paste0(host, "/biomart/martservice")

  for (i in seq_len(retries)) {
    message("    Archive request attempt ", i, " of ", retries, " (", host, ")")
    res <- tryCatch({
      r <- httr::POST(url,
                      body = list(query = xml),
                      encode = "form",
                      httr::timeout(900))
      httr::stop_for_status(r)
      txt <- httr::content(r, as = "text", encoding = "UTF-8")
      if (grepl("^Query ERROR", txt) || nchar(txt) < 1000) {
        stop("Unexpected BioMart response: ", substr(txt, 1, 200))
      }
      as.data.frame(data.table::fread(text = txt, header = FALSE, sep = "\t",
                                      col.names = attrs, na.strings = "",
                                      colClasses = list(character = c(1, 2, 3, 7))))
    }, error = function(e) {
      message("    Attempt ", i, " failed: ", conditionMessage(e))
      NULL
    })
    if (!is.null(res)) return(res)
    Sys.sleep(5 * i)
  }
  NULL
}

#' Fallback: Build Gene Annotations from the Ensembl Release 105 GTF File
#'
#' Needs the packages rtracklayer and GenomicRanges. The file is downloaded
#' once and kept in the config folder.
#'
#' @keywords internal
get_gene_annotations_gtf <- function(config_dir) {
  gtf_url  <- "https://ftp.ensembl.org/pub/release-105/gtf/homo_sapiens/Homo_sapiens.GRCh38.105.gtf.gz"
  gtf_path <- file.path(config_dir, "Homo_sapiens.GRCh38.105.gtf.gz")
  if (!file.exists(gtf_path)) {
    message("    Downloading GTF file (file size is about 50 MB)...")
    options(timeout = max(600, getOption("timeout")))
    utils::download.file(gtf_url, gtf_path, mode = "wb")
  }
  gtf   <- rtracklayer::import(gtf_path)
  genes <- gtf[gtf$type == "gene"]

  data.frame(
    hgnc_symbol     = genes$gene_name,
    ensembl_gene_id = genes$gene_id,
    chromosome_name = as.character(GenomicRanges::seqnames(genes)),
    start_position  = GenomicRanges::start(genes),
    end_position    = GenomicRanges::end(genes),
    strand          = ifelse(as.character(GenomicRanges::strand(genes)) == "+", 1L, -1L),
    gene_biotype    = genes$gene_biotype,
    stringsAsFactors = FALSE
  )
}

#' Build the Final SQLite Database
#'
#' This function takes all the final, processed data tables from the pipeline,
#' reads them and writes them into a single, indexed SQLite database file,
#' which will be later used by the Shiny application.
#'
#' @param project_root_path The root directory of the project, where all the
#'   subdirectories like 'config', 'processed_data' and 'fimo_out' are located.
#'   Defaults to the current project root using `here::here()`.
#' @param refresh_annotations If TRUE the cached gene annotation file is
#'   ignored and downloaded again.
#'
#' @return The file path to the final, completed SQLite database.
#'
#' @import data.table DBI RSQLite readxl here tibble dplyr httr
#' @export

build_final_database <- function(project_root_path = here::here(),
                                 refresh_annotations = FALSE) {

  message("\n--- FINAL STEP: Building the SQLite Database ---")

  # --- 1. Define Paths to All Input Tables ---
  path_table1_traits <- file.path(project_root_path, "config", "Table_S1.xlsx")

  path_table2_gwas <- file.path(project_root_path, "processed_data", "S2_GWAS_CHD_SNPs.tsv")
  path_table3_clinvar <- file.path(project_root_path, "processed_data", "S3_ClinVar_CHD_SNPs.tsv")
  path_table4_putenh <- file.path(project_root_path, "processed_data", "S8_FINAL_Master_Enhancer_SNP_Table.tsv")
  path_table6_conservation <- file.path(project_root_path, "processed_data", "Conservation_Scores_putEnh.tsv")
  path_table7_eqtl <- file.path(project_root_path, "processed_data", "S12a_GTEx_eQTL_Overlaps.tsv")

  path_table5_motifs <- file.path(project_root_path, "fimo_out", "fimo.tsv")

  db_path <- file.path(project_root_path, "processed_data", "chd_supplementary_data.sqlite")

  # Cached copy of the raw gene annotations (so reruns do not need the internet)
  annot_cache <- file.path(project_root_path, "config", "ensembl_r105_gene_annotations_raw.tsv")

  final_tables_list <- list()

  # --- 2. Read All Input Tables ---
  message(" -> Reading all final data tables...")

  tryCatch({
    final_tables_list$S1_CHD_Traits <- readxl::read_excel(path_table1_traits, skip = 1)
    final_tables_list$S2_GWAS_SNPs <- data.table::fread(path_table2_gwas)
    final_tables_list$S3_ClinVar_SNPs <- data.table::fread(path_table3_clinvar)
    final_tables_list$S4_Putative_Enhancers_Detailed <- data.table::fread(path_table4_putenh)

    # Table 5 (TFBS Motifs) - filter for significance level
    fimo_raw_lines <- readLines(path_table5_motifs)
    fimo_clean_lines <- fimo_raw_lines[!startsWith(fimo_raw_lines, "#")]
    fimo_header <- fimo_clean_lines[1]
    fimo_data_lines <- fimo_clean_lines[-1]

    fimo_raw <- data.table::fread(text = fimo_data_lines,
                                  header = FALSE,
                                  sep = "\t",
                                  col.names = strsplit(fimo_header, "\t")[[1]])
    final_tables_list$S5_TFBS_Motifs <- fimo_raw[`q-value` < 0.05]
    final_tables_list$S6_Conservation <- data.table::fread(path_table6_conservation)
    final_tables_list$S7_eQTL_Overlaps <- data.table::fread(path_table7_eqtl)
    message(" -> Successfully read all source tables.")
  }, error = function(e) {
    stop("Failed to read one of the final data tables. Please check paths and file existence. Error: ", e$message)
  })

  # --- 3. Gene Annotations (Ensembl release 105, Dec 2021 archive) ---
  message("\n--- Getting Gene Annotations (Ensembl release 105) ---")

  gene_annotations_raw <- NULL

  # 3a. Use the cached file if it exists
  if (file.exists(annot_cache) && !refresh_annotations) {
    message(" -> Using cached annotations: ", annot_cache)
    gene_annotations_raw <- as.data.frame(
      data.table::fread(annot_cache, colClasses = list(character = c(1, 2, 3, 7)), na.strings = "")
    )
  }

  # Otherwise download directly from the archive (no biomaRt usage required)
  if (is.null(gene_annotations_raw)) {
    message(" -> Downloading from the Dec 2021 archive...")
    gene_annotations_raw <- get_gene_annotations_archive()
  }

  # Last option: GTF file from the Ensembl FTP server if nothing works
  if (is.null(gene_annotations_raw)) {
    message(" -> Archive unavailable, falling back to the GTF file...")
    gene_annotations_raw <- tryCatch(
      get_gene_annotations_gtf(file.path(project_root_path, "config")),
      error = function(e) {
        stop("Could not get gene annotations from the archive or the GTF file. Error: ",
             conditionMessage(e))
      }
    )
  }

  # Save the cache for future runs
  if (!file.exists(annot_cache) || refresh_annotations) {
    dir.create(dirname(annot_cache), showWarnings = FALSE, recursive = TRUE)
    data.table::fwrite(gene_annotations_raw, annot_cache, sep = "\t")
    message(" -> Saved annotation cache to: ", annot_cache)
  }

  # --- 4. Clean and Format Gene Annotations ---
  message("Processing ", nrow(gene_annotations_raw), " raw gene entries...")
  gene_annotations_df <- gene_annotations_raw %>%
    tibble::as_tibble() %>%
    dplyr::rename(
      GeneSymbol = hgnc_symbol, EnsemblID = ensembl_gene_id,
      Chr_unprefixed = chromosome_name, Gene_Start = start_position,
      Gene_End = end_position, Strand_numeric = strand, Gene_Type = gene_biotype
    ) %>%
    dplyr::filter(!is.na(GeneSymbol) & GeneSymbol != "") %>%
    dplyr::filter(Chr_unprefixed %in% c(as.character(1:22), "X", "Y", "MT")) %>%
    dplyr::mutate(Chr = paste0("chr", Chr_unprefixed), Strand = ifelse(Strand_numeric == 1, "+", "-")) %>%
    dplyr::select(GeneSymbol, EnsemblID, Chr, Gene_Start, Gene_End, Strand, Gene_Type) %>%
    dplyr::distinct(GeneSymbol, .keep_all = TRUE)
  message("Processed into ", nrow(gene_annotations_df), " unique gene annotations.")

  final_tables_list$GeneAnnotations <- gene_annotations_df

  # --- Connect and Write to the Database ---
  message("\n--- Writing all tables to database at: ", db_path, " ---")
  db_con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  on.exit(try(DBI::dbDisconnect(db_con), silent = TRUE), add = TRUE)

  for (table_name in names(final_tables_list)) {
    df_to_write <- final_tables_list[[table_name]]
    if (!is.null(df_to_write) && nrow(df_to_write) > 0) {
      message("    Writing table: '", table_name, "' (", nrow(df_to_write), " rows)")
      DBI::dbWriteTable(db_con, table_name, as.data.frame(df_to_write), overwrite = TRUE, row.names = FALSE)
    }
  }

  # --- Create Indexes ---
  message("\n -> Creating final indexes on database tables...")
  index_sql <- c(
    "CREATE INDEX IF NOT EXISTS idx_S2_rsID ON S2_GWAS_SNPs (SNPS);",
    "CREATE INDEX IF NOT EXISTS idx_S3_rsID ON S3_ClinVar_SNPs (`RS# (dbSNP)`);",
    "CREATE INDEX IF NOT EXISTS idx_S4_EnhCoord ON S4_Putative_Enhancers_Detailed (Enhancer_Coord);",
    "CREATE INDEX IF NOT EXISTS idx_S4_rsID ON S4_Putative_Enhancers_Detailed (rs_ID);",
    "CREATE INDEX IF NOT EXISTS idx_S5_EnhCoord ON S5_TFBS_Motifs (sequence_name);",
    "CREATE INDEX IF NOT EXISTS idx_S6_EnhCoord ON S6_Conservation (Enhancer_Coord);",
    "CREATE INDEX IF NOT EXISTS idx_S7_EnhCoord ON S7_eQTL_Overlaps (Enhancer_Coord);",
    "CREATE INDEX IF NOT EXISTS idx_gene_symbol ON GeneAnnotations (GeneSymbol);",
    "CREATE INDEX IF NOT EXISTS idx_gene_ensembl_id ON GeneAnnotations (EnsemblID);",
    "CREATE INDEX IF NOT EXISTS idx_gene_coords ON GeneAnnotations (Chr, Gene_Start, Gene_End);"
  )
  for (sql in index_sql) {
    tryCatch(DBI::dbExecute(db_con, sql),
             error = function(e) message("    Index failed: ", sql, "\n      ", conditionMessage(e)))
  }

  message("\n--- DATABASE CREATION COMPLETE ---")
  return(db_path)
}

# Database check
# con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
# DBI::dbListTables(con)
# DBI::dbListFields(con, "GeneAnnotations")
# DBI::dbGetQuery(con, "SELECT * FROM GeneAnnotations LIMIT 5")
# DBI::dbDisconnect(con)


#' @rdname build_final_database
#' @export
cs_build_db <- build_final_database
