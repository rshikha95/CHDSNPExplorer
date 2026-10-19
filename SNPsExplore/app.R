# --- app.R ---

# --- 0. Preamble & Setup ---
library(shiny)
library(shinydashboard)
library(DT)
library(dplyr)
library(DBI)
library(RSQLite)
library(pool)
library(plotly)
library(shinyjs)
library(shinycssloaders)
library(stringr)

# --- Database Connection ---

# Assumes the DB file is in a 'data' subfolder relative to this app.R file
database_path <- here::here("processed_data", "chd_supplementary_data.sqlite")

if (!file.exists(database_path)) {
  stop(paste("FATAL ERROR: Database file NOT FOUND at:", database_path,
             "\nPlease ensure your database is in the 'data' subfolder."))
}
db_pool <- pool::dbPool(drv = RSQLite::SQLite(), dbname = database_path)
shiny::onStop(function() { if (exists("db_pool") && !is.null(db_pool)) pool::poolClose(db_pool) })

# --- Helper Functions ---
# 1. New function to generate a UCSC Genome Browser URL
generate_ucsc_url <- function(position, track_df = NULL) {
  base_url <- "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38"
  position_str <- paste0("&position=", URLencode(position, reserved = TRUE))

  custom_track_str <- ""
  if (!is.null(track_df) && nrow(track_df) > 0) {

    ## Expect the first row = enhancer, second row = SNP
    enh_chr   <- as.character(track_df$chr[1])
    enh_start <- as.numeric(track_df$start[1]) - 1    # BED 0‑based
    enh_end   <- as.numeric(track_df$end[1])

    snp_chr   <- as.character(track_df$chr[2])
    snp_pos   <- as.numeric(track_df$start[2])        # original 1‑based
    snp_start <- snp_pos - 1                          # show as 1 bp (or small window)
    snp_end   <- snp_pos

    # BED6 lines: chr  start  end  name          score  strand
    enh_line <- paste(
      enh_chr, enh_start, enh_end,
      "CHD_enhancer", 0, "+",
      sep = "\t"
    )

    snp_line <- paste(
      snp_chr, snp_start, snp_end,
      "CHD_SNP", 0, "+",
      sep = "\t"
    )

    # One track with two features; use itemRgb to color them differently
    track_header <- paste(
      "track type=bed name=\"CHD_Explorer_Annotations\"",
      "description=\"Putative Enhancer and SNP\"",
      "visibility=pack itemRgb=\"On\"",
      sep = " "
    )

    # Use BED9 internally so UCSC can color items differently:
    # chr start end name score strand thickStart thickEnd itemRgb
    # Enhancer: orange; SNP: red
    enh_line_col <- paste(
      enh_chr, enh_start, enh_end,
      "CHD_enhancer", 0, "+",
      enh_start, enh_end,
      "255,165,0",                # orange
      sep = "\t"
    )

    snp_line_col <- paste(
      snp_chr, snp_start, snp_end,
      "CHD_SNP", 0, "+",
      snp_start, snp_end,
      "255,0,0",                  # red
      sep = "\t"
    )

    full_track_content <- paste(
      track_header,
      enh_line_col,
      snp_line_col,
      sep = "\n"
    )

    custom_track_str <- paste0(
      "&hgct_customText=",
      URLencode(full_track_content, reserved = TRUE)
    )
  }

  paste0(base_url, position_str, custom_track_str)
}

# 2. #
safe_db_query <- function(query_string, params = list()) {
  tryCatch({
    interpolated_query <- DBI::sqlInterpolate(db_pool, query_string, .dots = params)
    DBI::dbGetQuery(db_pool, interpolated_query) %>% tibble::as_tibble()
  }, error = function(e) {
    warning(paste("DB Query Failed:", query_string, "\nError:", e$message))
    showNotification("A database error occurred. Check R console for details.", type = "error", duration = 10)
    return(tibble::tibble())
  })
}
`%||%` <- function(a, b) if (!is.null(a) && !is.na(a) && a != "" && length(a) > 0) a else b


# --- 1. User Interface (UI) ---
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "CHD SNP/Enhancer Explorer"),
  dashboardSidebar(
    sidebarMenu(
      id = "sidebarMenu",
      menuItem("Home", tabName = "home_view", icon = icon("home")),
      menuItem("Explore by SNP", tabName = "snp_view", icon = icon("dna"),
               selectInput("snp_source_table_db", "Select SNP Source:",
                           choices = c("GWAS Catalog SNPs" = "S2_GWAS_SNPs",
                                       "ClinVar SNPs" = "S3_ClinVar_SNPs"))
      ),
      menuItem("Search by Gene", tabName = "gene_search_view", icon = icon("dna", lib="font-awesome")),
      menuItem("Genomic Region Search", tabName = "region_search_view", icon = icon("search-location")),
      menuItem("About", tabName = "about_view", icon = icon("info-circle"))
    )
  ),
  dashboardBody(
    tags$head(tags$style(HTML(".btn-success {margin-top: 25px;} .box-title {font-weight: bold;}"))),
    useShinyjs(),
    tabItems(

      tabItem(tabName = "home_view",
              fluidRow(
                box(
                  title = "Welcome to the CHD SNP & Enhancer Data Explorer",
                  status = "primary", solidHeader = TRUE, width = 12,
                  h4("A tool for the discovery of regulatory genetics of Congenital Heart Disease"),
                  p("This application provides a user-friendly portal to a comprehensive database of non-coding CHD-SNPs and the putative cardiac enhancers contationing them. The data is generated from a fully automated and reproducible bioinformatics pipeline (Vashisht et al., 2025), which integrates the latest findings from public repositories with fetal heart-specific epigenomic data.")
                )
              ),
              fluidRow(
                box(
                  title = tagList(icon("filter"), "Prioritize Variants"),
                  status = "info", width = 4,
                  p("Start with thousands of statistically associated SNPs from GWAS or clinically relevant variants from ClinVar and quickly identify those that lie within active regulatory regions in the developing heart.")
                ),
                box(
                  title = tagList(icon("dna"), "Characterize Enhancers"),
                  status = "info", width = 4,
                  p("For any identified putative enhancer, view its associated CHD-SNPs, predicted transcription factor binding sites (TFBS), evolutionary conservation and links to gene expression (eQTLs).")
                ),
                box(
                  title = tagList(icon("search-location"), "Explore Gene Neighborhoods"),
                  status = "info", width = 4,
                  p("Input a candidate gene (e.g., NKX2-5, GATA4) to discover all nearby putative enhancers and the CHD-SNPs they contain, providing insight into its potential regulatory landscape.")
                )
              ),
              fluidRow(
                box(
                  title = "Getting Started", status = "success", solidHeader = TRUE, width=12,
                  p(strong("Use the menu on the left to begin your exploration."), "You can browse by SNP source, search for a specific gene, or query by genomic coordinate/rsID.")
                )
              )
      ),

      tabItem(tabName = "snp_view",
              fluidRow(box(title = textOutput("snp_table_title"), status = "primary", solidHeader = TRUE, width = 12, collapsible = TRUE, DTOutput("snp_main_table_db") %>% withSpinner())),
              fluidRow(box(title = "Selected SNP Details & Linked Information", status = "info", solidHeader = TRUE, width = 12, collapsible = TRUE, uiOutput("snp_linked_info_ui_db") %>% withSpinner()))
      ),
      tabItem(tabName = "gene_search_view",
              fluidRow(box(title = "Search Enhancers by Gene Name", status = "primary", solidHeader = TRUE, width = 12, column(width = 5, textInput("gene_name_input", "Enter Gene Symbol (e.g., MYBPC3):")), column(width = 4, numericInput("gene_flank_distance", "Flanking Distance (bp):", value = 1000000, min = 0, step = 100000)), column(width = 3, actionButton("run_gene_search_button", "Search Enhancers", icon = icon("play"), class = "btn-success")))),
              fluidRow(box(title = "Enhancers Near Searched Gene (with Details)", status = "info", solidHeader = TRUE, width = 12, collapsible = TRUE, uiOutput("gene_search_enhancer_results_ui") %>% withSpinner()))
      ),
      tabItem(tabName = "region_search_view",
              fluidRow(box(title = "Search by Genomic Region or rsID", status = "primary", solidHeader = TRUE, width = 12, column(width = 5, textInput("search_term_input", "Enter Coordinate or rsID:")), column(width = 3, selectInput("search_type_input", "Search As:", choices = c("Genomic Coordinates" = "coords", "rsID" = "rsid"))), column(width = 2, actionButton("run_search_button", "Search", icon = icon("play"), class = "btn-success")))),
              fluidRow(box(title = "Search Results (with Details)", status = "info", solidHeader = TRUE, width = 12, collapsible = TRUE, uiOutput("region_search_results_ui") %>% withSpinner()))
      ),
      tabItem(tabName = "about_view",
              h2("About This Application"),
              p("This application was developed based on the computational workflow from the publication:"),
              p(tags$strong("Vashisht et al. (2025). Computational analysis of congenital heart disease associated SNPs: unveiling their impact on the gene regulatory system. BMC Genomics.")),
              p("Contact: svashisht@iimcb.gov.pl"),
              p("Source Code:", tags$a(href="https://github.com/rshikha95/CHD-shiny-app.git", "https://github.com/rshikha95/CHD-shiny-app.git"))
      )
    )
  )
)

# --- 2. Server Logic ---
server <- function(input, output, session) {
  # --- Reactive Values ---
  selected_snp_rval_db <- reactiveVal(NULL)
  search_results_rval <- reactiveVal(NULL)
  gene_search_enh_hits_rval <- reactiveVal(NULL)

  # --- SNP View Logic ---
  current_snp_table_data_db <- reactive({ req(input$snp_source_table_db); safe_db_query(paste("SELECT * FROM", shQuote(input$snp_source_table_db, type="csh"))) })
  output$snp_table_title <- renderText({ paste("Displaying SNPs from:", input$snp_source_table_db) })
  output$snp_main_table_db <- renderDT({ datatable(current_snp_table_data_db(), selection='single', rownames=FALSE, filter='top', options=list(pageLength=10, scrollX=TRUE, searchHighlight=TRUE)) })

  observeEvent(input$snp_main_table_db_rows_selected, {
    req(input$snp_main_table_db_rows_selected)
    row_df <- current_snp_table_data_db()[input$snp_main_table_db_rows_selected, ]
    rsid_val <- NA_character_

    # Use backticks for column names with special characters
    if (input$snp_source_table_db == "S2_GWAS_SNPs" && "SNPS" %in% names(row_df)) {
      rsid_val <- row_df$SNPS
    } else if (input$snp_source_table_db == "S3_ClinVar_SNPs" && "`RS# (dbSNP)`" %in% names(row_df)) {
      rsid_val <- row_df$`RS# (dbSNP)`
    }
    selected_snp_rval_db(list(rs_id = rsid_val))
  })

  output$snp_linked_info_ui_db <- renderUI({
    snp <- selected_snp_rval_db(); req(snp, snp$rs_id)

    enh_data <- safe_db_query("SELECT Enhancer_Coord, gene FROM S4_Putative_Enhancers_Detailed WHERE rs_ID = ?id", list(id=snp$rs_id))
    cons_data <- if(nrow(enh_data)>0) safe_db_query("SELECT mean_phastcons FROM S6_Conservation WHERE Enhancer_Coord = ?ec", list(ec=enh_data$Enhancer_Coord[1])) else tibble()
    eqtl_data <- safe_db_query("SELECT * FROM S7_eQTL_Overlaps WHERE rs_ID = ?id OR `rs_id_dbSNP151_GRCh38p7` = ?id", list(id=snp$rs_id))

    tagList(
      p(strong("Selected SNP: "), snp$rs_id), hr(),
      if(nrow(enh_data) > 0) p(strong("Found in Enhancer: "), enh_data$Enhancer_Coord[1]) else p(em("Not found in a putative enhancer.")),
      if(nrow(cons_data) > 0) p(strong("Enhancer Conservation (S6): "), round(cons_data$mean_phastcons[1], 3)) else p(em("No conservation data.")),
      if(nrow(eqtl_data) > 0) tagList(strong("eQTL Overlap (S7):"), p("Target Gene:", eqtl_data$gene_name[1], " in Tissue:", eqtl_data$tissue_source[1])) else p(em("No eQTL overlap found."))
    )
  })

  # --- Gene Search Logic ---
  observeEvent(input$run_gene_search_button, {
    gene_symbol <- trimws(toupper(input$gene_name_input)); flank <- input$gene_flank_distance
    gene_search_enh_hits_rval(NULL); req(gene_symbol != "")

    gene_info <- safe_db_query("SELECT Chr, Gene_Start, Gene_End, Strand FROM GeneAnnotations WHERE GeneSymbol = ?gs LIMIT 1", list(gs=gene_symbol))
    if (nrow(gene_info) == 0) { showNotification(paste("Gene", gene_symbol, "not found."), type="warning"); return() }

    g_chr <- gene_info$Chr[1]; g_start <- gene_info$Gene_Start[1]; g_end <- gene_info$Gene_End[1]; g_strand <- gene_info$Strand[1]
    search_start <- max(1, g_start - flank); search_end <- g_end + flank

    enh_hits <- safe_db_query("SELECT * FROM S4_Putative_Enhancers_Detailed WHERE enh_chr = ?c AND enh_start <= ?e AND enh_end >= ?s", list(c=g_chr, s=search_start, e=search_end))

    if (nrow(enh_hits)>0) {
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

  # --- Genomic Region Search Logic ---
  observeEvent(input$run_search_button, {
    term <- trimws(input$search_term_input); type <- input$search_type_input; search_results_rval(NULL); req(term != "")
    results <- tibble()
    if(type == "coords") {
      query_chr <- NA; query_start <- NA; query_end <- NA
      if (grepl("^chr\\w+:\\d+-\\d+$", term, ignore.case=TRUE)) {
        parts1 <- str_split(term, ":", n=2, simplify=TRUE); query_chr <- parts1[1,1]
        parts2 <- str_split(parts1[1,2], "-", n=2, simplify=TRUE); query_start <- as.numeric(parts2[1,1]); query_end <- as.numeric(parts2[1,2])
      }
      req(!is.na(query_start))
      results <- safe_db_query("SELECT * FROM S4_Putative_Enhancers_Detailed WHERE enh_chr = ?c AND enh_start <= ?e AND enh_end >= ?s", list(c=query_chr, s=query_start, e=query_end))
    } else {
      results <- safe_db_query("SELECT * FROM S4_Putative_Enhancers_Detailed WHERE rs_ID = ?r", list(r=term))
    }
    search_results_rval(results)
  })

  # --- Shared Renderer for Full Enhancer Details ---
  render_full_enhancer_details <- function(enh_hit_data, iteration_id, gene_context_info = NULL) {
    enh_coord <- enh_hit_data$Enhancer_Coord %||% "N/A"

    s5_data <- safe_db_query("SELECT motif_id, `q-value` FROM S5_TFBS_Motifs WHERE sequence_name = ?c ORDER BY `q-value` ASC LIMIT 5", list(c=enh_coord))
    s6_data <- safe_db_query("SELECT mean_phastcons FROM S6_Conservation WHERE Enhancer_Coord = ?c", list(c=enh_coord))
    s7_data <- safe_db_query("SELECT * FROM S7_eQTL_Overlaps WHERE Enhancer_Coord = ?c LIMIT 5", list(c=enh_coord))


    # --- Logic to Generate the UCSC URL ---
    ucsc_button <- NULL # Initialize as NULL

    # We need chr, start, end, and snp position. These are in S4_Putative_Enhancers_Detailed table
    enh_chr <- enh_hit_data$enh_chr
    enh_start <- enh_hit_data$enh_start
    enh_end <- enh_hit_data$enh_end
    snp_id <- enh_hit_data$rs_ID
    snp_pos <- enh_hit_data$snp_pos

    # Only create the button if we have the necessary coordinate data
    if (!is.null(enh_chr) && !is.na(enh_chr) && !is.na(enh_start) && !is.na(snp_pos)) {
      # Define the region to view (enhancer + 2kb flanking)
      view_position <- paste0(enh_chr, ":", (enh_start - 2000), "-", (enh_end + 2000))

      # Create the data frame for the custom annotation tracks
      custom_tracks_df <- data.frame(
        chr = c(enh_chr, enh_chr),
        start = c(enh_start, snp_pos),
        end = c(enh_end, snp_pos),
        name = c(paste("Enhancer:", enh_coord), paste("SNP:", snp_id)),
        score = c("0", "0"),          # Add the score column
        strand = c("+", "+")          # Add the strand column
      )

      # --- START DEBUGGING ---
      message("--- Inside render_full_enhancer_details ---")
      message("Data frame being sent to generate_ucsc_url:")
      print(custom_tracks_df)
      # --- END DEBUGGING ---

      url <- generate_ucsc_url(position = view_position, track_df = custom_tracks_df)

      ucsc_button <-  # Create the button UI element
        ucsc_button <- actionButton(
          inputId = paste0("ucsc_button_", iteration_id),
          label = "View in UCSC Browser",
          icon = icon("external-link-alt"),
          onclick = paste0("window.open('", url, "', '_blank')"),
          class = "btn-info pull-right" # 'pull-right' aligns it to the right
        )
    }

  # UI Generation
    tagList(
      fluidRow(
        column(6,
               p(strong("SNP in Enhancer: "), enh_hit_data$rs_ID %||% "N/A"),
               p(strong("Associated Trait: "), enh_hit_data$trait %||% "N/A"),
               p(strong("Enhancer Summary: "), "Active in ", enh_hit_data$num_stages %||% "?", " stages (Group: ", enh_hit_data$group %||% "unknown", ")")
        ),
        column(6,
               if(nrow(s6_data)>0) p(strong("Conservation (S6): "), "Mean PhastCons = ", round(s6_data$mean_phastcons[1], 3)) else p(em("No conservation data.")),
               ucsc_button
        )
      ),
      hr(),
      fluidRow(
        column(6,
               if(nrow(s5_data)>0) DT::renderDataTable(datatable(s5_data, caption="Top TFBS (S5)", options=list(dom='t', pageLength=3, searching=FALSE, scrollY="100px", scrollCollapse=TRUE))) else p(em("No TFBS data found (S5)."))
        ),
        column(6,
               if(nrow(s7_data)>0) DT::renderDataTable(datatable(s7_data, caption="eQTLs in this Enhancer (S7)", options=list(dom='t', pageLength=3, searching=FALSE, scrollY="100px", scrollCollapse=TRUE))) else p(em("No eQTL overlaps found in this enhancer (S7)."))
        )
      )
      # You can add your complex UCSC link logic here
    )
  }

  # --- UI Output Renderers for Search Results ---
  output$gene_search_enhancer_results_ui <- renderUI({
    results_df <- gene_search_enh_hits_rval(); req(results_df)
    if(nrow(results_df)==0) {
      if ("Message" %in% names(results_df)) return(p(results_df$Message[1]))
      return(p("No enhancers found for this gene in the specified region."))
    }
    lapply(1:nrow(results_df), function(i) {
      box(title=paste("Enhancer:", results_df[i,]$Enhancer_Coord), width=12, collapsible=TRUE, collapsed=(i>1),
          p(strong("Relative Location: "), results_df[i,]$Relative_Location, " (Distance: ~", round(results_df[i,]$Distance_To_Gene), " bp)"),
          hr(),
          render_full_enhancer_details(results_df[i,], paste0("gene_", i)))
    })
  })

  output$region_search_results_ui <- renderUI({
    results_df <- search_results_rval(); req(results_df)
    if(nrow(results_df)==0) return(p("No enhancers found for this query."))
    lapply(1:nrow(results_df), function(i) {
      box(title=paste("Enhancer:", results_df[i,]$Enhancer_Coord), width=12, collapsible=TRUE, collapsed=(i>1),
          render_full_enhancer_details(results_df[i,], paste0("region_", i)))
    })
  })

} # End Server

# --- Run App ---
shinyApp(ui = ui, server = server)
