# ==============================================================================
# CARDIOSNP2ENHANCER: METRICS EXTRACTOR
# ==============================================================================
# This script reads output files and database to calculate and
# print all matrices from pipeline.
# ==============================================================================

library(here)
library(data.table)
library(DBI)
library(RSQLite)

cat("\n====================================================================\n")
cat("          CARDIOSNP2ENHANCER          \n")
cat("====================================================================\n\n")

db_file <- here::here("processed_data", "chd_supplementary_data.sqlite")
has_db  <- file.exists(db_file)
if (has_db) con <- DBI::dbConnect(RSQLite::SQLite(), db_file)

# ------------------------------------------------------------------------------
# 1. STAGE 1: PRIMARY VARIANTS & ANNOTATION CASCADE
# ------------------------------------------------------------------------------
cat("--- [1] VARIANT INGESTION & ANNOTATION (STAGE 1) ---\n")

# GWAS
gwas_filt_file <- here::here("processed_data", "S2_GWAS_CHD_SNPs.tsv")
gwas_bed_file  <- here::here("processed_data", "gwas_noncoding_uniq_expanded_coords.bed")
gwas_coding_f  <- here::here("processed_data", "exonicCoding_genesList_gwas_uniq.txt")

n_gwas_filt <- if (file.exists(gwas_filt_file)) nrow(data.table::fread(gwas_filt_file, select = 1L)) else NA
n_gwas_nc   <- if (file.exists(gwas_bed_file))  nrow(data.table::fread(gwas_bed_file, select = 1L)) else NA

cat(sprintf("  • CHD-filtered unique GWAS SNPs            : %s\n", format(n_gwas_filt, big.mark = ",")))
cat(sprintf("  • GWAS Non-coding SNPs (±75 bp expanded)   : %s (%.1f%% of filtered)\n",
            format(n_gwas_nc, big.mark = ","), (n_gwas_nc / n_gwas_filt) * 100))

# ClinVar
clinvar_filt_file <- here::here("processed_data", "S3_ClinVar_CHD_SNPs.tsv")
clinvar_bed_file  <- here::here("processed_data", "clinvar_noncoding_uniq_expand_coords.bed")
clinvar_coding_f  <- here::here("processed_data", "exonic_coding_genesList_Clinvar_uniq.txt")

n_clinvar_filt <- if (file.exists(clinvar_filt_file)) nrow(data.table::fread(clinvar_filt_file, select = 1L)) else NA
n_clinvar_nc   <- if (file.exists(clinvar_bed_file))  nrow(data.table::fread(clinvar_bed_file, select = 1L)) else NA

cat(sprintf("  • CHD-filtered unique ClinVar SNVs         : %s\n", format(n_clinvar_filt, big.mark = ",")))
cat(sprintf("  • ClinVar Non-coding SNVs (±75 bp expanded): %s (%.1f%% of filtered)\n",
            format(n_clinvar_nc, big.mark = ","), (n_clinvar_nc / n_clinvar_filt) * 100))
cat(sprintf("  • TOTAL non-coding candidate windows (BED) : %s\n",
            format(n_gwas_nc + n_clinvar_nc, big.mark = ",")))

# ------------------------------------------------------------------------------
# 2. STAGE 4: CANDIDATE ENHANCERS & TEMPORAL DYNAMICS
# ------------------------------------------------------------------------------
cat("\n--- [2] CANDIDATE CARDIAC ENHANCERS & DYNAMICS (STAGE 4) ---\n")

master_enh_file <- here::here("processed_data", "S8_Master_Putative_Enhancers.tsv")
det_file        <- here::here("processed_data", "S8_FINAL_Master_Enhancer_SNP_Table.tsv")

if (file.exists(master_enh_file)) {
  enh_dt <- data.table::fread(master_enh_file)
  n_unique_enh <- nrow(enh_dt)
  cat(sprintf("  • TOTAL Unique Candidate Enhancers         : %s\n", format(n_unique_enh, big.mark = ",")))

  # Temporal group breakdown
  grp_counts <- table(enh_dt$group)
  cat("  • Developmental Timing Breakdown:\n")
  for (g in names(grp_counts)) {
    dname <- g
    if (g == "mixed_other")   dname <- "stage_dynamic (mixed)"
    if (g == "always_active") dname <- "constitutive (pan-cardiac)"
    cat(sprintf("      - %-28s: %s (%.1f%%)\n", dname,
                format(grp_counts[[g]], big.mark = ","), (grp_counts[[g]] / n_unique_enh) * 100))
  }
} else if (has_db) {
  n_unique_enh <- DBI::dbGetQuery(con, "SELECT COUNT(DISTINCT Enhancer_Coord) as n FROM S4_Putative_Enhancers_Detailed")$n
  cat(sprintf("  • TOTAL Unique Candidate Enhancers (DB)    : %s\n", format(n_unique_enh, big.mark = ",")))
}

if (file.exists(det_file)) {
  det_dt <- data.table::fread(det_file)
  n_associations <- nrow(det_dt)
  n_snps_in_enh  <- length(unique(det_dt$rs_ID[nzchar(det_dt$rs_ID) & !is.na(det_dt$rs_ID)]))
  cat(sprintf("  • Detailed Enhancer-SNP Associations       : %s\n", format(n_associations, big.mark = ",")))
  cat(sprintf("  • Unique CHD SNPs localized in Enhancers   : %s\n", format(n_snps_in_enh, big.mark = ",")))
}

# ------------------------------------------------------------------------------
# 3. STAGE 5: TFBS MOTIF DISRUPTION ANALYSIS (FIXED & CROSS-VERIFIED)
# ------------------------------------------------------------------------------
cat("\n--- [3] TFBS MOTIF DISRUPTION ANALYSIS (STAGE 5 - VERIFIED) ---\n")

fimo_file <- here::here("fimo_out", "fimo.tsv")

# Pull raw FIMO file stats if available
if (file.exists(fimo_file)) {
  fimo_lines  <- readLines(fimo_file)
  clean_lines <- fimo_lines[!startsWith(fimo_lines, "#") & nzchar(trimws(fimo_lines))]
  header      <- strsplit(clean_lines[1], "\t")[[1]]
  fimo_raw    <- data.table::fread(text = clean_lines[-1], sep = "\t", col.names = header)
  cat(sprintf("  • Raw Motif Matches from FIMO (P < 1e-4)   : %s\n", format(nrow(fimo_raw), big.mark = ",")))
}

# Pull Authoritative Significant Motifs from SQLite Database Table S5
if (has_db && "S5_TFBS_Motifs" %in% DBI::dbListTables(con)) {
  tfbs_db <- data.table::as.data.table(DBI::dbGetQuery(con, "SELECT * FROM S5_TFBS_Motifs"))

  # Ensure q-value is strictly numeric
  q_col <- grep("q.?val", names(tfbs_db), value = TRUE, ignore.case = TRUE)[1]
  tfbs_db[, q_val_num := as.numeric(get(q_col))]

  # Canonical significant set (q < 0.05)
  sig_tfbs <- tfbs_db[q_val_num < 0.05]
  n_sig    <- nrow(sig_tfbs)

  # Resolve TF Name (fallback to motif_id if motif_alt_id is empty/NA)
  sig_tfbs[, tf_name := ifelse(is.na(motif_alt_id) | !nzchar(trimws(motif_alt_id)), motif_id, motif_alt_id)]

  n_enh_with_tf <- length(unique(sig_tfbs$sequence_name))
  n_unique_tfs  <- length(unique(sig_tfbs$tf_name))

  cat(sprintf("  • Significant Motif Hits in DB (q < 0.05)   : %s\n", format(n_sig, big.mark = ",")))
  cat(sprintf("  • Candidate Enhancers with >= 1 Motif Hit  : %s (%.1f%% of all %s enhancers)\n",
              format(n_enh_with_tf, big.mark = ","), (n_enh_with_tf / n_unique_enh) * 100, format(n_unique_enh, big.mark = ",")))
  cat(sprintf("  • Unique Transcription Factors Represented : %s\n", format(n_unique_tfs, big.mark = ",")))

  cat("  • Top 10 Most Prevalent Cardiac TFs Disrupted:\n")
  top_tfs <- head(sort(table(sig_tfbs$tf_name), decreasing = TRUE), 10)
  for (tf in names(top_tfs)) {
    cat(sprintf("      - %-18s: %s binding sites\n", tf, format(top_tfs[[tf]], big.mark = ",")))
  }
}

# ------------------------------------------------------------------------------
# 4. STAGE 6: EVOLUTIONARY CONSERVATION (phastCons)
# ------------------------------------------------------------------------------
cat("\n--- [4] EVOLUTIONARY CONSERVATION (STAGE 6) ---\n")

if (has_db && "S6_Conservation" %in% DBI::dbListTables(con)) {
  cons_db <- DBI::dbGetQuery(con, "SELECT mean_phastcons FROM S6_Conservation WHERE mean_phastcons IS NOT NULL")
  scores  <- as.numeric(cons_db$mean_phastcons)
  scores  <- scores[!is.na(scores)]

  cat(sprintf("  • Enhancers Scored for phastCons           : %s\n", format(length(scores), big.mark = ",")))
  cat(sprintf("  • Median phastCons Score                   : %.4f\n", median(scores)))
  cat(sprintf("  • Mean phastCons Score                     : %.4f\n", mean(scores)))
  cat(sprintf("  • Conserved Elements (score >= 0.5)        : %s (%.1f%%)\n",
              format(sum(scores >= 0.5), big.mark = ","), (sum(scores >= 0.5) / length(scores)) * 100))
}

# ------------------------------------------------------------------------------
# 5. STAGE 7: CARDIAC eQTL COLOCALIZATION (GTEx v8)
# ------------------------------------------------------------------------------
cat("\n--- [5] CARDIAC eQTL COLOCALIZATION (STAGE 7) ---\n")

if (has_db && "S7_eQTL_Overlaps" %in% DBI::dbListTables(con)) {
  eqtl_db <- DBI::dbGetQuery(con, "SELECT * FROM S7_eQTL_Overlaps")

  cat(sprintf("  • TOTAL Cardiac eQTL Overlaps Found        : %s\n", format(nrow(eqtl_db), big.mark = ",")))
  cat(sprintf("  • Unique CHD SNPs with eQTL Support        : %s\n", format(length(unique(eqtl_db$rs_ID)), big.mark = ",")))
  cat(sprintf("  • Unique Target Genes Linked to Enhancers  : %s\n", format(length(unique(eqtl_db$gene_name)), big.mark = ",")))

  cat("  • Tissue Breakdown:\n")
  t_counts <- table(eqtl_db$tissue_source)
  for (t in names(t_counts)) {
    cat(sprintf("      - %-26s: %s overlaps\n", t, format(t_counts[[t]], big.mark = ",")))
  }
}

# ------------------------------------------------------------------------------
# 6. STAGE 8: SQLITE DATABASE VERIFICATION
# ------------------------------------------------------------------------------
cat("\n--- [6] FINAL SQLITE DATABASE TABLE ROW COUNTS (STAGE 8) ---\n")

if (has_db) {
  for (tbl in DBI::dbListTables(con)) {
    cnt <- DBI::dbGetQuery(con, paste0("SELECT COUNT(*) as n FROM ", tbl))$n
    cat(sprintf("  • Table %-32s : %s rows\n", paste0("'", tbl, "'"), format(cnt, big.mark = ",")))
  }
  DBI::dbDisconnect(con)
}

cat("\n====================================================================\n")
cat("          METRICS VERIFICATION & EXTRACTION COMPLETE!               \n")
cat("====================================================================\n\n")
