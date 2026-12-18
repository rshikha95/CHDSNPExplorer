# ==============================================================================
# CardioSNP2Enhancer: Interactive R Shiny Web Application
# File: app_final.R
# ==============================================================================

# --- 0. Preamble & Setup ---
library(shiny)
library(shinydashboard)
library(DT)
library(dplyr)
library(DBI)
library(RSQLite)
library(pool)
library(shinyjs)
library(shinycssloaders)
library(stringr)

# --- Database Connection ---
db_candidates <- c(
  here::here("processed_data", "chd_supplementary_data.sqlite"),
  file.path("data", "chd_supplementary_data.sqlite"),
  "chd_supplementary_data.sqlite"
)
database_path <- db_candidates[file.exists(db_candidates)][1]

if (is.na(database_path)) {
  stop(paste("FATAL ERROR: Database file NOT FOUND. Looked in:\n",
             paste(db_candidates, collapse = "\n ")))
}

db_pool <- pool::dbPool(drv = RSQLite::SQLite(), dbname = database_path)
shiny::onStop(function() {
  if (exists("db_pool") && !is.null(db_pool)) pool::poolClose(db_pool)
})

# --- Helper Functions ---
fmt <- function(x) {
  if (length(x) == 0 || is.na(x)) "n/a" else format(x, big.mark = ",", scientific = FALSE)
}

# 1. UCSC Genome Browser URL Generator
generate_ucsc_url <- function(position, track_df = NULL) {
  base_url <- "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38"
  position_str <- paste0("&position=", URLencode(position, reserved = TRUE))

  custom_track_str <- ""
  if (!is.null(track_df) && nrow(track_df) > 0) {
    enh_chr   <- as.character(track_df$chr[1])
    enh_start <- as.numeric(track_df$start[1]) - 1
    enh_end   <- as.numeric(track_df$end[1])

    snp_chr   <- as.character(track_df$chr[2])
    snp_pos   <- as.numeric(track_df$start[2])
    snp_start <- snp_pos - 1
    snp_end   <- snp_pos

    track_header <- paste(
      "track type=bed name=\"CardioSNP2Enhancer\"",
      "description=\"Putative Cardiac Enhancer and CHD-SNP\"",
      "visibility=pack itemRgb=\"On\"",
      sep = " "
    )

    enh_line_col <- paste(enh_chr, enh_start, enh_end, "CHD_enhancer", 0, "+",
                          enh_start, enh_end, "255,165,0", sep = "\t")
    snp_line_col <- paste(snp_chr, snp_start, snp_end, "CHD_SNP", 0, "+",
                          snp_start, snp_end, "255,0,0", sep = "\t")

    full_track_content <- paste(track_header, enh_line_col, snp_line_col, sep = "\n")
    custom_track_str   <- paste0("&hgct_customText=", URLencode(full_track_content, reserved = TRUE))
  }

  paste0(base_url, position_str, custom_track_str)
}

# 2. Safe database query
safe_db_query <- function(query_string, params = list()) {
  tryCatch({
    interpolated_query <- DBI::sqlInterpolate(db_pool, query_string, .dots = params)
    DBI::dbGetQuery(db_pool, interpolated_query) %>% tibble::as_tibble()
  }, error = function(e) {
    warning(paste("DB Query Failed:", query_string, "\nError:", e$message))
    return(tibble::tibble())
  })
}

`%||%` <- function(a, b) {
  if (length(a) > 0 && !is.null(a) && !is.na(a[1]) && a[1] != "") a else b
}

# 3. Clean HTML table renderer for nested details
make_html_table <- function(df, caption = "") {
  if (is.null(df) || nrow(df) == 0) {
    return(p(em("No records found.")))
  }
  tags$div(
    if (nzchar(caption)) h5(strong(caption)),
    tags$table(class = "table table-striped table-bordered table-condensed", style = "font-size: 12px;",
               tags$thead(
                 tags$tr(lapply(names(df), function(col) tags$th(col)))
               ),
               tags$tbody(
                 lapply(seq_len(nrow(df)), function(i) {
                   tags$tr(lapply(df[i, ], function(val) tags$td(as.character(val %||% "n/a"))))
                 })
               )
    )
  )
}

# 4. rsID helpers
extract_gwas_rs <- function(x) stringr::str_extract_all(as.character(x), "rs[0-9]+")
norm_clinvar_rs <- function(x) {
  x <- as.character(x)
  ifelse(is.na(x) | x %in% c("", "-1"), NA_character_, ifelse(grepl("^rs", x), x, paste0("rs", x)))
}

# Database release date
db_build_date <- format(file.info(database_path)$mtime, "%d %B %Y")

# 3 Clean Sources
SNP_SOURCE_CHOICES <- c(
  "Prioritized Cardiac Enhancer SNPs" = "S4_Putative_Enhancers_Detailed",
  "GWAS Catalog CHD-SNPs"             = "S2_GWAS_SNPs",
  "ClinVar CHD-SNPs"                  = "S3_ClinVar_SNPs"
)
SNP_SOURCES <- unname(SNP_SOURCE_CHOICES)

# Curate and limit display columns
curate_display_columns <- function(df, src) {
  if (src == "S4_Putative_Enhancers_Detailed") {
    cols <- c("Enhancer_Coord", "rs_ID", "gene", "trait", "group", "num_stages", "num_marks", "risk_allele")
    df[, intersect(cols, names(df)), drop = FALSE]
  } else if (src == "S2_GWAS_SNPs") {
    cols <- c("SNPS", "CHR_ID", "CHR_POS", "STRONGEST SNP-RISK ALLELE", "DISEASE/TRAIT", "P-VALUE", "MAPPED_GENE", "CONTEXT")
    df[, intersect(cols, names(df)), drop = FALSE]
  } else if (src == "S3_ClinVar_SNPs") {
    cols <- c("RS# (dbSNP)", "Chromosome", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF", "GeneSymbol", "PhenotypeList", "ClinicalSignificance")
    df[, intersect(cols, names(df)), drop = FALSE]
  } else {
    df
  }
}

# ==============================================================================
# 1. User Interface (UI)
# ==============================================================================
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "CardioSNP2Enhancer Data Explorer", titleWidth = 380),
  dashboardSidebar(
    sidebarMenu(
      id = "sidebarMenu",
      menuItem("Home", tabName = "home_view", icon = icon("home")),
      menuItem("Explore by SNP", tabName = "snp_view", icon = icon("dna")),
      menuItem("Search by Gene", tabName = "gene_search_view", icon = icon("search")),
      menuItem("Genomic Region Search", tabName = "region_search_view", icon = icon("search-location")),
      menuItem("About", tabName = "about_view", icon = icon("info-circle"))
    )
  ),
  dashboardBody(
    tags$head(tags$style(HTML("
      .btn-success { margin-top: 25px; }
      .box-title { font-weight: bold; }
    "))),
    useShinyjs(),
    tabItems(

      # --- HOME VIEW ---
      tabItem(tabName = "home_view",
              fluidRow(
                box(
                  title = "Welcome to the CardioSNP2Enhancer Explorer",
                  status = "primary", solidHeader = TRUE, width = 12,
                  h4("A Dynamic Platform for the Functional Prioritization of Non-Coding Variants in Congenital Heart Disease (CHD)"),
                  p("Explore human cardiac enhancers and non-coding CHD variants prioritized through multi-layered epigenomic integration and validated in vivo in zebrafish embryos (Vashisht et al., 2026). Powered by an automated pipeline, the underlying database is periodically refreshed to ensure continuous access to the most up-to-date regulatory genomics data."),
                  p(em(paste("Current Database Release:", db_build_date)))
                )
              ),
              fluidRow(
                box(
                  title = tagList(icon("filter"), "Prioritize Variants"),
                  status = "info", width = 4,
                  p("Map GWAS Catalog and ClinVar non-coding variants to active fetal heart chromatin across nine human embryonic stages.")
                ),
                box(
                  title = tagList(icon("dna"), "Characterize Enhancers"),
                  status = "info", width = 4,
                  p("Inspect predicted transcription factor binding sites (TFBSs) (JASPAR 2022 CORE), 100-way vertebrate phastCons scores and GTEx v8 cardiac eQTL targets.")
                ),
                box(
                  title = tagList(icon("search-location"), "Explore Gene Neighborhoods"),
                  status = "info", width = 4,
                  p("Search candidate cardiac genes (e.g., ACTN2, ZMIZ1, NOS3, MYBPC3) to discover all flanking enhancers within ±1 Mb genomic region.")
                )
              ),
              fluidRow(
                box(title = "Getting Started", status = "success", solidHeader = TRUE, width = 12,
                    p(strong("Select an analysis module from the sidebar:")),
                    tags$ul(
                      tags$li(strong("Explore by SNP:"), " browse prioritized cardiac enhancer variants, GWAS associations or ClinVar variants."),
                      tags$li(strong("Search by Gene:"), " query all enhancers located within flanking distances of a specific gene."),
                      tags$li(strong("Genomic Region Search:"), " search specific genomic coordinates (e.g., chr1:1000000-1200000) or variant rsIDs.")
                    ))
              )
      ),

      # --- EXPLORE BY SNP VIEW ---
      tabItem(tabName = "snp_view",
              fluidRow(
                box(title = "Choose a Variant Set", status = "primary", solidHeader = TRUE, width = 12,
                    column(width = 8,
                           radioButtons("snp_source", "Select Source:",
                                        choices = SNP_SOURCE_CHOICES,
                                        selected = "S4_Putative_Enhancers_Detailed",
                                        inline = TRUE)),
                    column(width = 4, downloadButton("download_snps", "Download Table (CSV)", class = "btn-success pull-right"))
                )
              ),
              fluidRow(
                box(title = textOutput("snp_table_title"), status = "primary", solidHeader = TRUE, width = 12, collapsible = TRUE,
                    p(em("Click on any row below to view its linked cardiac enhancer, motifs, conservation and eQTLs:")),
                    DTOutput("snp_main_table") %>% withSpinner())
              ),
              fluidRow(
                div(id = "snp_linked_info_anchor",
                    box(title = "Selected Variant Details & Linked Regulatory Features", status = "info", solidHeader = TRUE, width = 12, collapsible = TRUE,
                        uiOutput("snp_linked_info_ui") %>% withSpinner()))
              )
      ),

      # --- GENE SEARCH VIEW ---
      tabItem(tabName = "gene_search_view",
              fluidRow(box(title = "Search Enhancers by Gene Name", status = "primary", solidHeader = TRUE, width = 12,
                           column(width = 5, textInput("gene_name_input", "Enter Gene Symbol (e.g., MYBPC3, ACTN2):")),
                           column(width = 4, numericInput("gene_flank_distance", "Flanking Distance (bp):", value = 1000000, min = 0, step = 100000)),
                           column(width = 3, actionButton("run_gene_search_button", "Search Enhancers", icon = icon("play"), class = "btn-success")))),
              fluidRow(box(title = "Enhancers Near Searched Gene (with Details)", status = "info", solidHeader = TRUE, width = 12, collapsible = TRUE,
                           uiOutput("gene_search_enhancer_results_ui") %>% withSpinner()))
      ),

      # --- REGION / RSID SEARCH VIEW ---
      tabItem(tabName = "region_search_view",
              fluidRow(box(title = "Search by Genomic Region or rsID", status = "primary", solidHeader = TRUE, width = 12,
                           column(width = 5, textInput("search_term_input", "Enter Coordinate (e.g., chr1:10738357-10738507) or rsID:")),
                           column(width = 3, selectInput("search_type_input", "Search As:", choices = c("Genomic Coordinates" = "coords", "rsID" = "rsid"))),
                           column(width = 2, actionButton("run_search_button", "Search", icon = icon("play"), class = "btn-success")))),
              fluidRow(box(title = "Search Results (with Details)", status = "info", solidHeader = TRUE, width = 12, collapsible = TRUE,
                           uiOutput("region_search_results_ui") %>% withSpinner()))
      ),

      # --- ABOUT VIEW ---
      # --- ABOUT & USER GUIDE VIEW ---
      tabItem(tabName = "about_view",
              fluidRow(
                box(
                  title = tagList(icon("info-circle"), "About CardioSNP2Enhancer"),
                  status = "primary", solidHeader = TRUE, width = 12,
                  h3("CardioSNP2Enhancer: Decoding Non-Coding Variants in Congenital Heart Disease"),
                  p(class = "lead", "A dynamic, reproducible platform integrating computational functional genomics with in vivo zebrafish developmental assays to prioritize functional cardiac enhancers harboring CHD-associated variants."),
                  p("Over 90% of genetic variants associated with Congenital Heart Disease (CHD) from Genome wide association studies (GWAS) reside within non-coding genomic regions. CardioSNP2Enhancer systematically identifies which of these non-coding variants lie within active cardiac enhancers, predicts their disruption of transcription factor binding sites (TFBS), scores their evolutionary conservation across 100 vertebrate genomes and links them to target genes via cardiac eQTL colocalizations."),
                  p(em(paste("Current Database Release Date:", db_build_date)))
                )
              ),

              # --- USER GUIDE ---
              fluidRow(
                box(
                  title = tagList(icon("book-open"), "User Guide: How to Use the Web Explorer"),
                  status = "success", solidHeader = TRUE, width = 12,

                  h4(strong("1. Explore by Variant (SNP View)")),
                  p("Browse curated catalogs of disease-associated variants and inspect their linked regulatory features:"),
                  tags$ul(
                    tags$li(strong("Select Source:"), " Choose between ", tags$em("Prioritized Cardiac Enhancer SNPs"), " (the core functional enhancer hits), ", tags$em("GWAS Catalog CHD-SNPs"), " (risk loci), or ", tags$em("ClinVar CHD-SNPs"), " (clinical variants)."),
                    tags$li(strong("Search & Filter:"), " Use the column filter boxes or global search bar to isolate traits (e.g., 'Tetralogy of Fallot', 'Septal Defect'), chromosomes, or gene symbols."),
                    tags$li(strong("Inspect Linked Details:"), " Click on any row in the table. The view automatically scrolls down to display the associated cardiac enhancer, disrupted transcription factor motifs (JASPAR 2022 CORE), 100-way vertebrate phastCons conservation scores and GTEx cardiac eQTL target genes."),
                    tags$li(strong("View in UCSC Browser:"), " Click the blue button 'View in UCSC Browser' to launch the UCSC Genome Browser pre-loaded with custom visual tracks for that enhancer and SNP.")
                  ),
                  hr(),

                  h4(strong("2. Search by Candidate Gene")),
                  p("Investigate the cis-regulatory landscape surrounding a specific cardiac gene of interest:"),
                  tags$ul(
                    tags$li(strong("Enter Gene Symbol:"), " Type any official human gene symbol (e.g., ", tags$code("MYBPC3"), ", ", tags$code("ACTN2"), ", ", tags$code("NKX2-5"), ", ", tags$code("TBX5"), ")."),
                    tags$li(strong("Set Flanking Window:"), " Specify the flanking search distance in base pairs (default is 1,000,000 bp for a ±1 Mb regulatory domain)."),
                    tags$li(strong("Review Regulatory Hits:"), " The app returns all candidate enhancers in that window, calculating relative distance and positioning (Upstream, Intronic/Overlapping or Downstream).")
                  ),
                  hr(),

                  h4(strong("3. Genomic Region & rsID Search")),
                  p("Query arbitrary chromosomal intervals or specific variant identifiers:"),
                  tags$ul(
                    tags$li(strong("By Coordinates:"), " Select 'Genomic Coordinates' and enter a region formatted as ", tags$code("chr10:80898707-80899220"), " to retrieve all overlapping enhancers."),
                    tags$li(strong("By rsID:"), " Select 'rsID' and enter any dbSNP accession number (e.g., ", tags$code("rs12724121"), " or ", tags$code("rs1769758"), ").")
                  ),
                  hr(),

                  h4(strong("4. Exporting Data (CSV)")),
                  p("Every search view contains a green ", strong("Download Table (CSV)"), " button. Clicking it immediately exports your filtered, curated table for downstream analysis in Excel, Python, or R.")
                )
              ),

              # --- R PACKAGE INSTALLATION & LOCAL USAGE ---
              fluidRow(
                box(
                  title = tagList(icon("download"), "R Package Installation & Local Use"),
                  status = "primary", solidHeader = TRUE, width = 12,
                  p("For large-scale computational workflows, pipeline re-runs or custom querying, install the ",
                    tags$strong("CardioSNP2Enhancer"), " R package locally from GitHub using any of the methods below:"),

                  fluidRow(
                    # Method 1: pak
                    column(width = 4,
                           h4(strong("Method 1: pak (Fastest")),
                           p("Resolves GitHub, CRAN & Bioconductor dependencies in parallel with fast pre-compiled binaries:"),
                           tags$pre(style = "background-color: #f8f9fa; border: 1px solid #e9ecef; font-size: 11px;",
                                    tags$code(
                                      '# 1. Install pak if needed\nif (!requireNamespace("pak", quietly = TRUE)) {\n  install.packages("pak")\n}\n\n# 2. Fast parallel install\npak::pkg_install("rshikha95/CHDSNPExplorer")'
                                    )
                           )
                    ),
                    # Method 2: BiocManager
                    column(width = 4,
                           h4(strong("Method 2: BiocManager")),
                           p("Standard for Bioconductor users; synchronizes dependencies with your active Bioc release:"),
                           tags$pre(style = "background-color: #f8f9fa; border: 1px solid #e9ecef; font-size: 11px;",
                                    tags$code(
                                      '# 1. Install BiocManager\nif (!requireNamespace("BiocManager", quietly = TRUE)) {\n  install.packages("BiocManager")\n}\n\n# 2. Direct GitHub install\nBiocManager::install("rshikha95/CHDSNPExplorer")'
                                    )
                           )
                    ),
                    # Method 3: remotes
                    column(width = 4,
                           h4(strong("Method 3: remotes")),
                           p("Classic GitHub installation (requires BiocManager for Bioconductor packages):"),
                           tags$pre(style = "background-color: #f8f9fa; border: 1px solid #e9ecef; font-size: 11px;",
                                    tags$code(
                                      '# 1. Install managers\nif (!requireNamespace("BiocManager", quietly = TRUE))\n  install.packages("BiocManager")\nif (!requireNamespace("remotes", quietly = TRUE))\n  install.packages("remotes")\n\n# 2. Install package\nremotes::install_github("rshikha95/CHDSNPExplorer")'
                                    )
                           )
                    )
                  ),

                  # Technical Callout
                  div(class = "alert alert-warning", style = "margin-top: 15px; margin-bottom: 0px;",
                      icon("exclamation-triangle"),
                      strong(" First-Time Installation Notes:"),
                      tags$ul(
                        tags$li(strong("Reference Genome Download: "), "The package imports ", tags$code("BSgenome.Hsapiens.UCSC.hg38"), " for TFBS sequence extraction, which downloads the full human reference genome (~800 MB). Ensure a stable internet connection during initial setup."),
                        tags$li(strong("Full Pipeline Execution: "), "If re-running the raw pipeline from scratch, ensure ", tags$code("bedtools"), ", ", tags$code("perl"), " (for ANNOVAR), and ", tags$code("fimo"), " (MEME Suite) are available in your system ", tags$code("PATH"), ".")
                      )
                  )
                )
              ),

              # --- DATA PROVENANCE & BENCHMARKING ---
              fluidRow(
                box(
                  title = tagList(icon("database"), "Data Provenance & Epigenomic Integration"),
                  status = "info", solidHeader = TRUE, width = 6,
                  tags$ul(
                    tags$li(strong("Primary Variants:"), " NHGRI-EBI GWAS Catalog (P < 5e-8) & NCBI ClinVar (GRCh38)."),
                    tags$li(strong("Fetal Heart Epigenomics:"), " Human embryonic and fetal heart ChIP-seq profiles across 9 Carnegie stages (CS13–CS23; Cotney et al., 2015) for H3K27ac, H3K4me1, and H3K4me3."),
                    tags$li(strong("Motif Disruptions:"), " FIMO (MEME Suite v5.4.1) against 841 vertebrate position weight matrices from the JASPAR 2022 CORE collection (q < 0.05)."),
                    tags$li(strong("Evolutionary Conservation:"), " UCSC 100-way vertebrate alignment phastCons scores."),
                    tags$li(strong("Human Cardiac eQTLs:"), " GTEx project v8 across Heart Left Ventricle, Heart Atrial Appendage, Artery Aorta, and Artery Coronary.")
                  )
                ),
                box(
                  title = tagList(icon("check-double"), "In Vivo Experimental Validation"),
                  status = "info", solidHeader = TRUE, width = 6,
                  p("To confirm predictive accuracy, computational candidates prioritized by this platform were functionally validated ", em("in vivo"), " in transgenic zebrafish embryos across two independent minimal promoter systems (", code("e1b-Tol2-GFP"), " and ", code("pGG4-mRFP"), "):"),
                  tags$ul(
                    tags$li(strong("100% In Vivo Regulatory Activity:"), " All 5 tested candidate enhancers drove robust reporter activity in zebrafish embryos."),
                    tags$li(strong("Cardiac Specificity:"), " 4 of 5 elements (E1 [ACTN2], E3 [CSK], E4 [ZMIZ1], E5 [NOS3]) drove specific expression in the developing heart."),
                    tags$li(strong("Systemic Homeostasis:"), " Enhancer E7 [CCDC97] directed expression specifically to epidermal ionocytes, implicating systemic electrolyte regulation in cardiovascular susceptibility.")
                  )
                )
              ),

              # --- CITATION, CODE & CONTACT ---
              fluidRow(
                box(
                  title = tagList(icon("graduation-cap"), "Citation & Contact Information"),
                  status = "warning", solidHeader = TRUE, width = 12,
                  p("If you use this application or the underlying dataset in your research, please cite:"),
                  tags$blockquote(
                    tags$strong("Vashisht, S., Suryan, A., and Winata, C. (2026)."),
                    " CardioSNP2Enhancer: An R Package and automated pipeline for the integrative analysis of non-coding variants in Congenital Heart Disease.",
                    tags$br(),
                    tags$em("Manuscript submitted.")
                  ),
                  p("Foundational analytical methodology:"),
                  p(tags$strong("Vashisht, S., et al. (2025). "), "Computational analysis of congenital heart disease associated SNPs: unveiling their impact on the gene regulatory system. ", tags$em("BMC Genomics"), ", 26(1):123. DOI: 10.1186/s12864-025-11234-x"),
                  hr(),
                  p(strong("Source Code & Database Releases: "), tags$a(href = "https://github.com/rshikha95/CHDSNPExplorer", "https://github.com/rshikha95/CHDSNPExplorer", target = "_blank")),
                  p(strong("Principal Investigator / Corresponding Author: "), "Cecilia Winata (", tags$a(href = "mailto:cwinata@iimcb.gov.pl", "cwinata@iimcb.gov.pl"), ")"),
                  p(strong("Developer / Maintainer: "), "Shikha Vashisht (", tags$a(href = "mailto:svashisht@iimcb.gov.pl", "svashisht@iimcb.gov.pl"), ")"),
                  p("Laboratory of Zebrafish Developmental Genomics, International Institute of Molecular and Cell Biology in Warsaw (IIMCB), Poland.")
                )
              )
      )
    )
  )
)

# ==============================================================================
# 2. Server Logic
# ==============================================================================
server <- function(input, output, session) {
  search_results_rval <- reactiveVal(NULL)
  gene_search_enh_hits_rval <- reactiveVal(NULL)

  # Query & Curate Main Table
  snp_data <- reactive({
    src <- input$snp_source
    req(src %in% SNP_SOURCES)

    df <- safe_db_query(paste0("SELECT * FROM ", src))
    validate(need(nrow(df) > 0, "No records found in this table."))

    curate_display_columns(df, src)
  })

  output$snp_table_title <- renderText({
    req(input$snp_source)
    names(SNP_SOURCE_CHOICES)[SNP_SOURCE_CHOICES == input$snp_source]
  })

  output$snp_main_table <- renderDT({
    datatable(snp_data(), selection = "single", rownames = FALSE, filter = "top",
              options = list(pageLength = 10, scrollX = TRUE, searchHighlight = TRUE))
  })

  output$download_snps <- downloadHandler(
    filename = function() paste0(input$snp_source, "_curated_", Sys.Date(), ".csv"),
    content = function(file) utils::write.csv(snp_data(), file, row.names = FALSE)
  )

  # Row selection & auto-scroll
  selected_info <- reactive({
    idx <- input$snp_main_table_rows_selected
    req(idx)
    src <- input$snp_source
    df_curr <- snp_data()
    req(idx <= nrow(df_curr))

    # Smooth scroll to details panel
    shinyjs::runjs("$('html, body').animate({scrollTop: $('#snp_linked_info_anchor').offset().top - 70}, 400);")

    if (src == "S4_Putative_Enhancers_Detailed") {
      coord <- df_curr$Enhancer_Coord[idx]
      rs    <- df_curr$rs_ID[idx]
      return(list(coord = coord, rs = rs, src = src))
    } else if (src == "S2_GWAS_SNPs") {
      val <- df_curr$SNPS[idx]
      rs  <- extract_gwas_rs(val)[[1]]
      rs  <- rs[!is.na(rs)]
      return(list(coord = NULL, rs = rs, src = src))
    } else {
      val <- df_curr[["RS# (dbSNP)"]][idx]
      rs  <- norm_clinvar_rs(val)
      rs  <- rs[!is.na(rs)]
      return(list(coord = NULL, rs = rs, src = src))
    }
  })

  output$snp_linked_info_ui <- renderUI({
    if (is.null(input$snp_main_table_rows_selected)) {
      return(div(class = "alert alert-info", style = "margin: 10px 0;",
                 icon("hand-pointer"),
                 strong(" No Selection: "),
                 "Click on any row in the table above to view its linked cardiac enhancer, transcription factor binding motifs, evolutionary conservation scores and eQTLs."))
    }

    info <- selected_info()

    if (info$src == "S4_Putative_Enhancers_Detailed") {
      enh <- safe_db_query("SELECT * FROM S4_Putative_Enhancers_Detailed WHERE Enhancer_Coord = ?c", list(c = info$coord))
      header <- tagList(
        p(strong("Enhancer Coordinate: "), info$coord),
        if (nzchar(info$rs %||% "")) p(strong("Localized CHD-SNP: "), tags$a(href = paste0("https://www.ncbi.nlm.nih.gov/snp/", info$rs), target = "_blank", info$rs))
      )
    } else {
      rs <- info$rs
      if (length(rs) == 0) {
        return(div(class = "alert alert-warning", "The selected row contains no valid rsID for enhancer lookup."))
      }
      links <- lapply(seq_along(rs), function(i) {
        tagList(if (i > 1) ", ", tags$a(href = paste0("https://www.ncbi.nlm.nih.gov/snp/", rs[i]), target = "_blank", rs[i]))
      })
      header <- tagList(p(strong("Selected Variant: "), links, " (dbSNP)"))

      enh_list <- lapply(rs, function(r) {
        safe_db_query("SELECT * FROM S4_Putative_Enhancers_Detailed WHERE rs_ID = ?id OR rs_ID LIKE ?pat",
                      list(id = r, pat = paste0("%", r, "%")))
      })
      enh <- dplyr::bind_rows(enh_list) %>% dplyr::distinct(Enhancer_Coord, .keep_all = TRUE)
    }

    if (nrow(enh) == 0) {
      return(tagList(
        header, hr(),
        div(class = "alert alert-warning", icon("info-circle"),
            " This variant does not overlap any putative cardiac enhancer in the database.")
      ))
    }

    tagList(
      header,
      p(strong("Linked to "), nrow(enh), if (nrow(enh) == 1) " putative cardiac enhancer:" else " putative cardiac enhancers:"),
      hr(),
      lapply(seq_len(nrow(enh)), function(i) {
        box(title = paste("Enhancer:", enh$Enhancer_Coord[i]), width = 12, collapsible = TRUE, collapsed = (i > 1),
            render_full_enhancer_details(enh[i, ], paste0("snp_", i)))
      })
    )
  })

  # --- Gene Search Logic ---
  observeEvent(input$run_gene_search_button, {
    gene_symbol <- trimws(toupper(input$gene_name_input))
    flank       <- input$gene_flank_distance
    gene_search_enh_hits_rval(NULL)
    req(gene_symbol != "")

    gene_info <- safe_db_query("SELECT Chr, Gene_Start, Gene_End, Strand FROM GeneAnnotations WHERE GeneSymbol = ?gs LIMIT 1", list(gs = gene_symbol))
    if (nrow(gene_info) == 0) {
      showNotification(paste("Gene", gene_symbol, "not found."), type = "warning")
      return()
    }

    g_chr    <- gene_info$Chr[1]
    g_start  <- gene_info$Gene_Start[1]
    g_end    <- gene_info$Gene_End[1]
    g_strand <- gene_info$Strand[1]
    search_start <- max(1, g_start - flank)
    search_end   <- g_end + flank

    enh_hits <- safe_db_query(
      "SELECT * FROM S4_Putative_Enhancers_Detailed WHERE enh_chr = ?c AND enh_start <= ?e AND enh_end >= ?s",
      list(c = g_chr, s = search_start, e = search_end)
    )

    if (nrow(enh_hits) > 0) {
      enh_hits <- enh_hits %>%
        mutate(
          Query_Gene = gene_symbol, Query_Gene_Start = g_start, Query_Gene_End = g_end, Query_Gene_Strand = g_strand,
          Relative_Location = case_when(
            (enh_start <= Query_Gene_End & enh_end >= Query_Gene_Start) ~ "Intronic/Overlapping",
            (Query_Gene_Strand == "+" & enh_end < Query_Gene_Start) ~ "Upstream",
            (Query_Gene_Strand == "+" & enh_start > Query_Gene_End) ~ "Downstream",
            (Query_Gene_Strand == "-" & enh_start > Query_Gene_End) ~ "Upstream",
            (Query_Gene_Strand == "-" & enh_end < Query_Gene_Start) ~ "Downstream",
            TRUE ~ "Flanking"
          ),
          Distance_To_Gene = ifelse(Relative_Location %in% c("Upstream", "Downstream"),
                                    pmin(abs(enh_start - Query_Gene_End), abs(enh_end - Query_Gene_Start)), 0)
        )
    }
    gene_search_enh_hits_rval(enh_hits)
  })

  # --- Genomic Region / rsID Search Logic ---
  observeEvent(input$run_search_button, {
    term <- trimws(input$search_term_input)
    type <- input$search_type_input
    search_results_rval(NULL)
    req(term != "")

    results <- tibble()
    if (type == "coords") {
      term <- gsub(",", "", term)
      if (!grepl("^chr\\w+:\\d+-\\d+$", term, ignore.case = TRUE)) {
        showNotification("Please use the format chr1:1000000-1200000", type = "warning")
        return()
      }
      parts1 <- str_split(term, ":", n = 2, simplify = TRUE)
      query_chr <- parts1[1, 1]
      parts2 <- str_split(parts1[1, 2], "-", n = 2, simplify = TRUE)
      query_start <- as.numeric(parts2[1, 1])
      query_end   <- as.numeric(parts2[1, 2])
      results <- safe_db_query(
        "SELECT * FROM S4_Putative_Enhancers_Detailed WHERE enh_chr = ?c AND enh_start <= ?e AND enh_end >= ?s",
        list(c = query_chr, s = query_start, e = query_end)
      )
    } else {
      term <- tolower(term)
      if (grepl("^[0-9]+$", term)) term <- paste0("rs", term)
      results <- safe_db_query(
        "SELECT * FROM S4_Putative_Enhancers_Detailed WHERE rs_ID = ?r OR rs_ID LIKE ?pat",
        list(r = term, pat = paste0("%", term, "%"))
      )
    }
    search_results_rval(results)
  })

  # --- Shared Renderer for Full Enhancer Details ---
  render_full_enhancer_details <- function(enh_hit_data, iteration_id, gene_context_info = NULL) {
    enh_coord <- enh_hit_data$Enhancer_Coord %||% "N/A"
    enh_chr   <- as.character(enh_hit_data$enh_chr)
    enh_start <- as.numeric(enh_hit_data$enh_start)
    enh_end   <- as.numeric(enh_hit_data$enh_end)

    # 1. TFBS Query: Checks chromosome AND coordinate overlap
    s5_data <- safe_db_query(
      "SELECT
         COALESCE(NULLIF(motif_alt_id, ''), motif_id) AS Motif,
         motif_id,
         \"q-value\" AS q_value
       FROM S5_TFBS_Motifs
       WHERE (sequence_name = ?c)
          OR (sequence_name = ?chr AND start <= ?end AND stop >= ?start)
       ORDER BY CAST(\"q-value\" AS REAL) ASC
       LIMIT 5",
      list(c = enh_coord, chr = enh_chr, start = enh_start, end = enh_end)
    )

    if (nrow(s5_data) > 0) {
      s5_data$q_value  <- format(as.numeric(s5_data$q_value), scientific = TRUE, digits = 3)
      s5_data$motif_id <- NULL
    }

    # 2. Conservation Query
    s6_data <- safe_db_query(
      "SELECT mean_phastcons FROM S6_Conservation WHERE Enhancer_Coord = ?c",
      list(c = enh_coord)
    )

    # 3. eQTL Query: Matches by Enhancer_Coord OR coordinate overlap
    s7_data <- safe_db_query(
      "SELECT
         gene_name AS Target_Gene,
         tissue_source AS Tissue
       FROM S7_eQTL_Overlaps
       WHERE Enhancer_Coord = ?c
          OR (enh_chr = ?chr AND snp_pos >= ?start AND snp_pos <= ?end)
       LIMIT 5",
      list(c = enh_coord, chr = enh_chr, start = enh_start, end = enh_end)
    )

    # 4. Generate UCSC Browser URL
    ucsc_button <- NULL
    snp_id  <- enh_hit_data$rs_ID
    snp_pos <- as.numeric(enh_hit_data$snp_pos)

    if (!is.null(enh_chr) && !is.na(enh_chr) && !is.na(enh_start) && !is.na(snp_pos)) {
      view_position <- paste0(enh_chr, ":", max(1, enh_start - 2000), "-", (enh_end + 2000))
      custom_tracks_df <- data.frame(
        chr    = c(enh_chr, enh_chr),
        start  = c(enh_start, snp_pos),
        end    = c(enh_end, snp_pos),
        name   = c(paste("Enhancer:", enh_coord), paste("SNP:", snp_id)),
        score  = c("0", "0"),
        strand = c("+", "+")
      )
      url <- generate_ucsc_url(position = view_position, track_df = custom_tracks_df)
      ucsc_button <- tags$a(
        href = url, target = "_blank",
        class = "btn btn-info pull-right",
        icon("external-link-alt"), " View in UCSC Browser"
      )
    }

    tagList(
      fluidRow(
        column(6,
               p(strong("Localized CHD-SNP: "), enh_hit_data$rs_ID %||% "N/A"),
               p(strong("Associated Clinical Trait: "), enh_hit_data$trait %||% "N/A"),
               p(strong("Developmental Timing: "), enh_hit_data$group %||% "unknown")
        ),
        column(6,
               if (nrow(s6_data) > 0) {
                 p(strong("Evolutionary Conservation: "), "Mean phastCons = ", round(as.numeric(s6_data$mean_phastcons[1]), 3))
               } else {
                 p(em("No conservation score recorded."))
               },
               ucsc_button
        )
      ),
      hr(),
      fluidRow(
        column(6, make_html_table(s5_data, caption = "Top Disrupted TF Motifs (JASPAR 2022 CORE)")),
        column(6, make_html_table(s7_data, caption = "Cardiac eQTL Target Genes (GTEx v8)"))
      )
    )
  }

  # --- Search Results Renderers ---
  output$gene_search_enhancer_results_ui <- renderUI({
    results_df <- gene_search_enh_hits_rval()
    req(results_df)

    if (nrow(results_df) == 0) {
      return(div(class = "alert alert-warning", "No candidate enhancers found within the specified flanking window for this gene."))
    }

    lapply(seq_len(nrow(results_df)), function(i) {
      box(title = paste("Enhancer:", results_df$Enhancer_Coord[i]), width = 12, collapsible = TRUE, collapsed = (i > 1),
          p(strong("Relative Location: "), results_df$Relative_Location[i],
            " (Distance to locus: ~", format(round(results_df$Distance_To_Gene[i]), big.mark = ","), " bp)"),
          hr(),
          render_full_enhancer_details(results_df[i, ], paste0("gene_", i)))
    })
  })

  output$region_search_results_ui <- renderUI({
    results_df <- search_results_rval()
    req(results_df)

    if (nrow(results_df) == 0) {
      return(div(class = "alert alert-warning", "No candidate enhancers found overlapping this query."))
    }

    lapply(seq_len(nrow(results_df)), function(i) {
      box(title = paste("Enhancer:", results_df$Enhancer_Coord[i]), width = 12, collapsible = TRUE, collapsed = (i > 1),
          render_full_enhancer_details(results_df[i, ], paste0("region_", i)))
    })
  })

} # End Server

# --- Launch Application ---
shinyApp(ui = ui, server = server)
