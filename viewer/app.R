# UMAP explorer: colour by one variable, write the names of another on the map.
# Reads the files a ShinyCell build already holds (sc1conf, sc1meta, sc1gene, sc1gexpr.h5).
# scripts/04_shinycell.R copies this file to <app>/explore/app.R; run it with
#   shiny::runApp("shiny/<cohort>/explore")
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(ggrepel); library(data.table); library(hdf5r)
})

dir   <- if (file.exists("../sc1conf.rds")) ".." else Sys.getenv("SACT_APP_DIR", ".")
conf  <- readRDS(file.path(dir, "sc1conf.rds"))
meta  <- as.data.table(readRDS(file.path(dir, "sc1meta.rds")))
genes <- readRDS(file.path(dir, "sc1gene.rds"))
defs  <- readRDS(file.path(dir, "sc1def.rds"))

dims  <- conf$ID[conf$dimred]
cats  <- conf$ID[!is.na(conf$fID)]               # categorical columns, with ShinyCell's level order
nums  <- setdiff(conf$ID[!conf$dimred & is.na(conf$fID)], "sampleID")
label <- setNames(conf$ID, conf$UI)
for (v in cats) {
  lv <- strsplit(conf$fID[conf$ID == v], "\\|")[[1]]
  meta[[v]] <- factor(as.character(meta[[v]]), levels = lv)
}
pal <- function(v) {
  cl <- strsplit(conf$fCL[conf$ID == v], "\\|")[[1]]
  setNames(colorRampPalette(cl)(nlevels(meta[[v]])), levels(meta[[v]]))
}
gene_values <- function(g) {
  h <- H5File$new(file.path(dir, "sc1gexpr.h5"), mode = "r"); on.exit(h$close_all())
  x <- h[["grp"]][["data"]]$read(args = list(genes[[g]], quote(expr = )))
  pmax(x, 0)
}

nice <- function(ids) setNames(ids, names(label)[match(ids, label)])
ui <- fluidPage(
  titlePanel("SACT explorer: colour by one variable, name by another"),
  sidebarLayout(
    sidebarPanel(width = 3,
      radioButtons("ctype", "Colour by", c("Metadata" = "meta", "Gene" = "gene"), inline = TRUE),
      conditionalPanel("input.ctype == 'meta'",
        selectInput("colour", NULL, c(nice(cats), nice(nums)), selected = defs$meta1)),
      conditionalPanel("input.ctype == 'gene'", selectizeInput("gene", NULL, choices = NULL)),
      selectInput("names", "Names on the map from", c("(none)" = "", nice(cats)), selected = defs$meta2),
      hr(),
      selectInput("hl_var", "Grey out cells by", c("(no filter)" = "", nice(cats))),
      uiOutput("hl_levels"),
      hr(),
      sliderInput("pt", "Point size", 0.1, 2, 0.4, 0.1),
      sliderInput("lab", "Name size", 2, 8, 4, 0.5),
      numericInput("minc", "Name only groups with at least this many coloured cells", 20, 1),
      checkboxInput("boxes", "Names in boxes", TRUE),
      checkboxInput("legend", "Show legend", TRUE),
      hr(),
      downloadButton("pdf", "PDF"), downloadButton("png", "PNG")
    ),
    mainPanel(width = 9, plotOutput("umap", height = "760px"))
  )
)

server <- function(input, output, session) {
  updateSelectizeInput(session, "gene", choices = sort(names(genes)), selected = defs$gene1, server = TRUE)

  output$hl_levels <- renderUI({
    req(input$hl_var)
    lv <- levels(meta[[input$hl_var]])
    checkboxGroupInput("hl_keep", "Keep in colour", lv, selected = lv)
  })

  plot_obj <- reactive({
    d <- data.table(x = meta[[dims[1]]], y = meta[[dims[2]]])
    if (input$ctype == "gene") {
      req(input$gene); d$val <- gene_values(input$gene); cname <- input$gene
    } else {
      d$val <- meta[[input$colour]]; cname <- names(label)[label == input$colour]
    }
    keep <- rep(TRUE, nrow(d))
    if (nzchar(input$hl_var) && !is.null(input$hl_keep))
      keep <- as.character(meta[[input$hl_var]]) %in% input$hl_keep
    if (input$ctype == "meta" && is.factor(d$val)) keep <- keep & !is.na(d$val)
    d$keep <- keep
    on <- d[keep == TRUE]
    if (!is.factor(on$val)) on <- on[order(val)]        # high values drawn on top

    g <- ggplot(mapping = aes(x, y)) +
      geom_point(data = d[keep == FALSE], colour = "grey88", size = input$pt, shape = 16) +
      geom_point(data = on, aes(colour = val), size = input$pt, shape = 16) +
      labs(x = dims[1], y = dims[2], colour = cname) +
      theme_classic(base_size = 14) + coord_equal() +
      theme(axis.text = element_blank(), axis.ticks = element_blank())
    g <- if (is.factor(on$val))
      g + scale_colour_manual(values = pal(input$colour), drop = TRUE) +
        guides(colour = guide_legend(override.aes = list(size = 4)))
    else g + scale_colour_gradientn(colours = c("grey85", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000"))

    if (nzchar(input$names)) {
      lb <- data.table(x = d$x, y = d$y, grp = meta[[input$names]], keep = d$keep)[keep == TRUE & !is.na(grp)]
      lb <- lb[, .(x = median(x), y = median(y), n = .N), by = grp][n >= input$minc]
      args <- list(data = lb, mapping = aes(x, y, label = grp), inherit.aes = FALSE, size = input$lab,
                   fontface = "bold", max.overlaps = Inf, min.segment.length = 0, seed = 1)
      g <- g + if (input$boxes) do.call(geom_label_repel, c(args, fill = "white", label.size = 0.2))
               else do.call(geom_text_repel, c(args, bg.colour = "white", bg.r = 0.15))
    }
    if (!input$legend) g <- g + theme(legend.position = "none")
    g
  })

  output$umap <- renderPlot(plot_obj(), res = 96)
  save_as <- function(ext) downloadHandler(
    filename = function() sprintf("umap_%s_%s.%s",
      if (input$ctype == "gene") input$gene else input$colour,
      if (nzchar(input$names)) input$names else "nolabels", ext),
    content = function(f) ggsave(f, plot_obj(), width = 10, height = 8, dpi = 300, bg = "white"))
  output$pdf <- save_as("pdf"); output$png <- save_as("png")
}

shinyApp(ui, server)
