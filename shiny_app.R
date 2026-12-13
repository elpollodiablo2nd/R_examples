.app_args <- commandArgs(trailingOnly = FALSE)
.app_file <- grep("^--file=", .app_args, value = TRUE)
if (length(.app_file) == 1) {
  setwd(dirname(normalizePath(sub("^--file=", "", .app_file), mustWork = FALSE)))
}
if (!file.exists("env.R")) {
  stop("Run from the project root, e.g. setwd(\"<repo root>\") then shiny::runApp(\"shiny_app.R\")")
}
source("env.R")
for (.f in c("R/physchem.R", "R/alignment.R", "R/peptide_db.R", "R/visualize.R")) {
  source(file.path(PEPTIDE_APP_DIR, .f))
}
rm(.app_args, .app_file, .f)

if (!requireNamespace("shiny", quietly = TRUE)) {
  stop("The Shiny app needs the 'shiny' package: install.packages(\"shiny\")")
}

ui <- shiny::fluidPage(
  shiny::titlePanel("Peptide Analysis"),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::selectInput("peptide", "Peptide", choices = character(0)),
      shiny::hr(),
      shiny::textInput("new_name", "New peptide name"),
      shiny::textInput("new_seq", "New peptide sequence (one-letter code)"),
      shiny::textInput("new_note", "Note (optional)"),
      shiny::actionButton("add_btn", "Add to database"),
      shiny::hr(),
      shiny::selectInput("pep_a", "Peptide A", choices = character(0)),
      shiny::selectInput("pep_b", "Peptide B", choices = character(0)),
      shiny::selectInput("method", "Alignment method", c("global (Needleman-Wunsch)" = "global", "local (Smith-Waterman)" = "local")),
      shiny::selectInput("scoring", "Scoring", c("simple (+2/-1)" = "simple", "BLOSUM62" = "blosum62")),
      shiny::numericInput("gap", "Gap penalty", value = -2),
      shiny::actionButton("align_btn", "Align")
    ),
    shiny::mainPanel(
      shiny::tabsetPanel(
        shiny::tabPanel("Properties", shiny::tableOutput("props")),
        shiny::tabPanel("Composition", shiny::plotOutput("comp_plot")),
        shiny::tabPanel("Hydropathy", shiny::plotOutput("hydro_plot")),
        shiny::tabPanel("Charge vs pH", shiny::plotOutput("charge_plot")),
        shiny::tabPanel("Alignment", shiny::verbatimTextOutput("aln_out")),
        shiny::tabPanel("Database", shiny::tableOutput("db_table"), shiny::plotOutput("db_plot"))
      )
    )
  )
)

server <- function(input, output, session) {
  db <- shiny::reactiveVal(db_init())

  shiny::observe({
    nm <- db()$name
    shiny::updateSelectInput(session, "peptide", choices = nm)
    shiny::updateSelectInput(session, "pep_a", choices = nm)
    shiny::updateSelectInput(session, "pep_b", choices = nm)
  })

  shiny::observeEvent(input$add_btn, {
    tryCatch({
      db_add(input$new_name, input$new_seq, input$new_note)
      db(db_init())
      shiny::showNotification(paste("Added", input$new_name), type = "message")
    }, error = function(e) shiny::showNotification(conditionMessage(e), type = "error"))
  })

  .seq_of <- function(x) tryCatch(db_get(x)$sequence, error = function(e) x)

  output$props <- shiny::renderTable({
    shiny::req(input$peptide)
    peptide_properties(.seq_of(input$peptide))
  })
  output$comp_plot <- shiny::renderPlot({
    shiny::req(input$peptide)
    plot_composition(.seq_of(input$peptide))
  })
  output$hydro_plot <- shiny::renderPlot({
    shiny::req(input$peptide)
    plot_hydropathy(.seq_of(input$peptide))
  })
  output$charge_plot <- shiny::renderPlot({
    shiny::req(input$peptide)
    plot_charge_curve(.seq_of(input$peptide))
  })
  output$db_table <- shiny::renderTable(db())
  output$db_plot <- shiny::renderPlot(plot_db_scatter())
  output$aln_out <- shiny::renderText({
    shiny::req(input$pep_a, input$pep_b)
    aln <- if (input$method == "local") {
      sw_align(.seq_of(input$pep_a), .seq_of(input$pep_b), scoring = input$scoring, gap = input$gap)
    } else {
      nw_align(.seq_of(input$pep_a), .seq_of(input$pep_b), scoring = input$scoring, gap = input$gap)
    }
    paste0(aln$aligned_a, "\n", aln$aligned_b,
           "\nscore: ", aln$score, "  identity: ", round(aln$identity_pct, 1), "%")
  })
}

shiny::shinyApp(ui, server)
