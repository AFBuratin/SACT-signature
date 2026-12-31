# SACT scoring app. Launch with SACTscore::run_app(), or deploy this folder to a Shiny server.
library(shiny); library(SACTscore)
if (is.null(getOption("shiny.maxRequestSize")) || getOption("shiny.maxRequestSize") < 1024^3)
  options(shiny.maxRequestSize = 4 * 1024^3)

gold <- "#C8A400"
about <- tags$div(style = "max-width: 820px;",
  h3("Find SACT cells in your single-cell data"),
  p("SACT (stress-associated cytotoxic T cells) is a 36-gene signature found in CD19 CAR-T cells of a patient with B-ALL",
    "and tested in myeloma, lymphoma and a CAR-T atlas. This app scores it in", strong("your own data"),
    "and tells you which clusters are enriched for SACT-high cells."),
  h4("How to use it"),
  tags$ol(
    tags$li("Upload a Seurat or SingleCellExperiment object (.rds) or an AnnData file (.h5ad). Gene symbols as gene names; counts or normalised values both work."),
    tags$li(strong("Reference cells"), " define the SACT-high cut-off: the top 25% of their scores. The original study used post-infusion CD8+ cytotoxic T cells. Choose the column and values that mark comparable cells in your data."),
    tags$li(strong("Clusters"), " are tested for SACT-high enrichment. Add a ", strong("sample"), " column if you have several samples."),
    tags$li("Press ", strong("Score"), ". Large datasets take a few minutes (about 1.5 min per 40,000 cells).")),
  h4("Reading the result"),
  tags$ul(
    tags$li(strong("SACT-enriched:"), " more SACT-high cells than the rest of the data (FDR < 5%), more than expression-matched random gene sets give (specificity check), and, with samples, also against other cells of the same samples."),
    tags$li(strong("Enriched, but random genes too:"), " random gene sets of the same expression level are just as high here. Usually low library complexity or depth, not a SACT state."),
    tags$li(strong("Enriched, but driven by sample:"), " the cluster sits mostly in samples where all cells score high. A whole-sample shift (batch, chemistry, global state), not a cluster-specific state.")),
  h4("Keep in mind"),
  tags$ul(
    tags$li("SACT-high is defined within your dataset. Do not compare absolute scores between datasets or technologies."),
    tags$li("Several SACT genes are ribosomal or highly expressed, so the score is sensitive to depth and chemistry. That is why the specificity checks are built in."),
    tags$li("AUCell breaks tied gene ranks at random, so about 5-10% of borderline calls can change with the seed; group-level results are stable.")),
  p(em("Privacy: when you run this app on your own computer (SACTscore::run_app()), your data never leave it.",
       "On a hosted copy, the uploaded file is processed on that server and discarded at the end of the session.")))

ui <- fluidPage(
  titlePanel("SACT signature scoring"),
  sidebarLayout(
    sidebarPanel(width = 3,
      fileInput("file", "Data (.rds or .h5ad)", accept = c(".rds", ".h5ad")),
      uiOutput("controls"),
      hr(), tags$small("SACT signature v1.0 · ", tags$a("code", href = "https://github.com/AFBuratin/SACT-signature", target = "_blank"))),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("About", about),
        tabPanel("Clusters", br(), plotOutput("p_clusters", height = "560px"), DT::DTOutput("t_clusters")),
        tabPanel("Samples", br(), plotOutput("p_samples", height = "480px"), DT::DTOutput("t_samples")),
        tabPanel("Map", br(),
                 fluidRow(column(4, selectInput("colour_by", "Colour by", c("SACT-high" = "high", "SACT score" = "score",
                                                                            "Corrected score" = "corrected", "Cluster" = "cluster"))),
                          column(3, sliderInput("pt", "Point size", 0.1, 2, 0.4, 0.1))),
                 plotOutput("p_map", height = "620px")),
        tabPanel("Score by cluster", br(), plotOutput("p_violin", height = "560px")),
        tabPanel("Download", br(),
                 p("Per-cell table: score, SACT_high, background (mean of the random gene sets), score_corrected, reference, cluster, sample."),
                 downloadButton("d_cells", "Per-cell scores (.csv)"), br(), br(),
                 downloadButton("d_clusters", "Cluster table (.csv)"), br(), br(),
                 downloadButton("d_samples", "Sample table (.csv)"), br(), br(),
                 downloadButton("d_pdf", "All plots (.pdf)"))))))

server <- function(input, output, session) {
  dat <- reactive({
    req(input$file)
    withProgress(message = "Reading file", value = 0.3, {
      f <- input$file$datapath
      x <- if (grepl("\\.h5ad$", input$file$name, ignore.case = TRUE)) read_h5ad(f) else readRDS(f)
      d <- SACTscore:::.extract(x)
      list(x = x, meta = d$meta, n = ncol(d$mat), genes = rownames(d$mat))
    })
  })

  cat_cols <- reactive({
    m <- dat()$meta
    names(m)[vapply(m, function(v) (is.character(v) || is.factor(v) || is.logical(v) || (is.numeric(v) && length(unique(v)) <= 60)) &&
                      length(unique(v)) <= 300 && length(unique(v)) >= 1, TRUE)]
  })

  output$controls <- renderUI({
    d <- dat(); cc <- cat_cols()
    found <- sum(sact_genes() %in% d$genes)
    guess <- function(p) { k <- grep(p, cc, ignore.case = TRUE, value = TRUE); if (length(k)) k[1] else NULL }
    tagList(
      tags$p(sprintf("%s cells · %d of 36 SACT genes found", format(d$n, big.mark = ","), found),
             style = if (found < 25) "color:#b00;" else "color:#555;"),
      selectInput("ref_col", "Reference cells: column", c("(all cells)" = "", cc),
                  selected = guess("cell_?type|celltype|annotation") %||% ""),
      uiOutput("ref_vals"),
      selectInput("clu_col", "Clusters to test", c("(none)" = "", cc),
                  selected = guess("cluster|leiden|louvain|seurat_clusters|cell_?type") %||% ""),
      selectInput("smp_col", "Sample (optional)", c("(none)" = "", cc),
                  selected = guess("^sample|orig.ident|donor|patient") %||% ""),
      selectInput("smp_col2", "Combine sample with (optional, e.g. timepoint)", c("(none)" = "", cc)),
      sliderInput("q", "SACT-high = top % of reference cells", 5, 50, 25, 5, post = "%"),
      numericInput("nrand", "Random gene sets (specificity check)", 100, 20, 500, 20),
      numericInput("seed", "Seed", 42),
      actionButton("go", "Score", class = "btn-primary", width = "100%"))
  })

  output$ref_vals <- renderUI({
    req(input$ref_col)
    v <- sort(unique(as.character(dat()$meta[[input$ref_col]])))
    sel <- grep("cytotox|CD8", v, ignore.case = TRUE, value = TRUE)
    selectizeInput("ref_val", "Reference cells: values", v, selected = sel, multiple = TRUE)
  })

  res <- eventReactive(input$go, {
    d <- dat(); m <- d$meta
    ref <- NULL
    if (nzchar(input$ref_col)) {
      validate(need(length(input$ref_val) > 0, "Choose at least one value for the reference cells"))
      ref <- as.character(m[[input$ref_col]]) %in% input$ref_val
    }
    smp <- NULL
    if (nzchar(input$smp_col)) {
      smp <- as.character(m[[input$smp_col]])
      if (nzchar(input$smp_col2)) smp <- paste(smp, as.character(m[[input$smp_col2]]))
    }
    clu <- if (nzchar(input$clu_col)) as.character(m[[input$clu_col]]) else NULL
    withProgress(message = "Scoring (SACT + random gene sets)", value = 0.2, {
      tryCatch(sact_score(d$x, reference = ref, cluster = clu, sample = smp, quantile = 1 - input$q / 100,
                          n_random = input$nrand, seed = input$seed, verbose = FALSE),
               error = function(e) validate(need(FALSE, conditionMessage(e))))
    })
  })
  observeEvent(res(), updateTabsetPanel(session, "tabs", if (!is.null(res()$clusters)) "Clusters" else "Map"))

  tbl <- function(t) {
    if (is.null(t)) return(NULL)
    keep <- c("group", "n_cells", "pct_high", "random_pct_high", "enrichment", "median_score", "median_corrected",
              "q_enriched", "p_specific", "p_within_sample", "call")
    t <- t[, intersect(keep, names(t))]
    num <- names(t)[vapply(t, is.numeric, TRUE)]
    DT::formatSignif(DT::datatable(t, rownames = FALSE, options = list(pageLength = 25, dom = "tip")), setdiff(num, "n_cells"), 3)
  }
  need_tab <- function(t, what) validate(need(!is.null(t), paste("Choose a", what, "column and press Score")))
  output$p_clusters <- renderPlot({ need_tab(res()$clusters, "cluster"); sact_plot(res(), "clusters") })
  output$t_clusters <- DT::renderDT(tbl(res()$clusters))
  output$p_samples <- renderPlot({ need_tab(res()$samples, "sample"); sact_plot(res(), "samples") })
  output$t_samples <- DT::renderDT(tbl(res()$samples))
  output$p_map <- renderPlot({
    validate(need(!is.null(res()$cells$dim1), "No UMAP/tSNE embedding in the uploaded object"))
    if (input$colour_by == "cluster") need_tab(res()$clusters, "cluster")
    sact_plot(res(), "map", input$colour_by, input$pt)
  })
  output$p_violin <- renderPlot({ need_tab(res()$clusters, "cluster"); sact_plot(res(), "violin") })

  csv <- function(get, name) downloadHandler(function() paste0("SACT_", name, ".csv"),
                                             function(f) utils::write.csv(get(), f, row.names = FALSE))
  output$d_cells <- csv(function() res()$cells, "cells")
  output$d_clusters <- csv(function() res()$clusters, "clusters")
  output$d_samples <- csv(function() res()$samples, "samples")
  output$d_pdf <- downloadHandler("SACT_plots.pdf", function(f) {
    grDevices::pdf(f, 10, 8); on.exit(grDevices::dev.off())
    r <- res()
    if (!is.null(r$clusters)) { print(sact_plot(r, "clusters")); print(sact_plot(r, "violin")) }
    if (!is.null(r$samples)) print(sact_plot(r, "samples"))
    if (!is.null(r$cells$dim1)) { print(sact_plot(r, "map", "high")); print(sact_plot(r, "map", "score")) }
  })
}

`%||%` <- function(a, b) if (is.null(a)) b else a
shinyApp(ui, server)
