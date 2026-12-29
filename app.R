library(shiny)
library(trialforest)

labels <- c(RR = "Risk ratio", OR = "Odds ratio", RD = "Risk difference", MD = "Mean difference",
  SMD = "Standardised mean difference", ROM = "Ratio of means", IRR = "Incidence rate ratio",
  HR = "Hazard ratio", PLOGIT = "Proportion (logit)", PRAW = "Proportion (untransformed)",
  ZCOR = "Correlation", MRAW = "Mean")
plot_types <- c("Funnel plot" = "funnel", "Leave-one-out" = "leave_one_out", "Cumulative" = "cumulative",
  "Baujat (sources of heterogeneity)" = "baujat", "L'Abb\u00e9 (event counts only)" = "labbe",
  "Drapery (p-value curves)" = "drapery")
single <- c("PLOGIT", "PRAW", "ZCOR", "MRAW")
dl <- function(id) tagList(
  div(class = "dl", downloadButton(paste0(id, "_png"), "PNG"), downloadButton(paste0(id, "_pdf"), "PDF"),
      downloadButton(paste0(id, "_tiff"), "TIFF")))

ui <- fluidPage(
  title = "trialforest",
  tags$head(tags$style(HTML("
    body{color:#1b2733} h2{font-weight:600;margin:18px 0 2px} h4{margin-top:22px} .lead2{color:#55636f;margin-bottom:14px}
    .well{background:#f6f8fa;border-color:#dde3e8;box-shadow:none} .btn-primary{background:#1F5A9A;border-color:#1F5A9A}
    .shiny-image-output img{max-width:100%;height:auto} pre{white-space:pre-wrap} .tab-content{padding-top:14px}
    details{border-top:1px solid #dde3e8;padding:10px 0} summary{cursor:pointer;font-weight:600;margin-bottom:6px}
    .dl{margin:4px 0 12px} .dl .btn{margin-right:6px}
    .lv-error{color:#8B1A1A;font-weight:600}.lv-warning{color:#8a5a00;font-weight:600}.lv-note{color:#55636f}"))),
  h2("trialforest"),
  p(class = "lead2", "Meta-analysis and forest plots in one consistent style"),
  sidebarLayout(
    sidebarPanel(width = 3,
      fileInput("file", "Study data (.xlsx or .csv)", accept = c(".xlsx", ".xls", ".csv", ".tsv", ".txt")),
      downloadLink("template", "Download the example workbook"),
      br(), br(),
      selectInput("outcome", "Outcome", NULL),
      selectInput("measure", "Effect measure", NULL),
      tags$details(open = NA, tags$summary("Statistical model"),
        radioButtons("model", NULL, c("Random effects" = "random", "Common (fixed) effect" = "common", "Both" = "both")),
        conditionalPanel("output.binary", selectInput("pooling", "Pooling method",
          c("Inverse variance" = "Inverse", "Mantel-Haenszel" = "MH", "Peto (odds ratio only)" = "Peto"))),
        selectInput("tau", "Between-study variance", c("REML", "DerSimonian-Laird" = "DL", "Paule-Mandel" = "PM",
          "Maximum likelihood" = "ML", "Sidik-Jonkman" = "SJ", "Hedges-Olkin" = "HE", "Hunter-Schmidt" = "HS", "Empirical Bayes" = "EB")),
        radioButtons("ci", "Confidence intervals", c("Wald", "Hartung-Knapp" = "HK"), inline = TRUE),
        checkboxInput("pi", "Prediction interval", TRUE),
        checkboxInput("sub", "Use subgroups", TRUE),
        selectInput("corr", "Studies with zero events", c("Add 0.5 to those studies" = "only0",
          "Add 0.5 to all studies" = "all", "Treatment-arm correction" = "TACC", "No correction" = "none"))),
      tags$details(tags$summary("Plot appearance"),
        textInput("int", "Intervention", "DOAC"), textInput("ctl", "Control", "Control"),
        helpText("Keep arm names to 16 characters."),
        checkboxInput("good", "For this outcome, higher is better", FALSE),
        selectInput("sort", "Study order", c("Alphabetical" = "name", "As in file" = "data", "Effect size" = "effect",
          "Weight" = "weight", "Year" = "year")),
        selectInput("axis", "Axis", c("House style" = "house", "Fit to data" = "auto", "Set limits" = "custom")),
        conditionalPanel("input.axis == 'custom'", fluidRow(column(6, numericInput("lo", "From", 0.2)), column(6, numericInput("hi", "To", 5)))),
        checkboxInput("tau2", "Show tau\u00b2", FALSE)),
      tags$details(tags$summary("Download everything"),
        checkboxGroupInput("formats", NULL, c(PNG = "png", PDF = "pdf", TIFF = "tiff"), "png", inline = TRUE),
        downloadButton("all", "All outcomes (zip)", class = "btn-primary"))
    ),
    mainPanel(width = 9,
      uiOutput("source"),
      tabsetPanel(id = "tab",
        tabPanel("Forest plot", dl("forest"), imageOutput("plot", height = "auto"), uiOutput("absolute")),
        tabPanel("Compare models",
          p(class = "lead2", "The same data under other reasonable choices. Choose your main analysis in advance, not from this table."),
          tableOutput("compare")),
        tabPanel("Leave-one-out", tableOutput("loo")),
        tabPanel("Publication bias",
          selectInput("bias", "Test", c("Egger", "Begg", "Harbord (event counts)" = "Harbord", "Peters (event counts)" = "Peters")),
          textOutput("biasnote"), h4("Trim and fill"), tableOutput("trim")),
        tabPanel("Meta-regression", selectInput("cov", "Covariate", NULL), textOutput("regnote"), tableOutput("reg"),
          dl("bubble"), imageOutput("bubble", height = "auto")),
        tabPanel("More plots", selectInput("kind", "Plot", plot_types), dl("other"), imageOutput("other", height = "auto")),
        tabPanel("Data checks", uiOutput("checks")),
        tabPanel("Methods text", verbatimTextOutput("methods")),
        tabPanel("R code", verbatimTextOutput("code")),
        tabPanel("Data", tableOutput("data"))
      ),
      hr(),
      p(class = "lead2", "Cite as: Belal MM, Mohamed HM. trialforest: consistent, reproducible forest plots and meta-analyses. Version ",
        as.character(utils::packageVersion("trialforest")), ". 2026. Please also cite the R package meta.")
    )
  )
)

server <- function(input, output, session) {
  safely <- function(expr) tryCatch(expr, error = function(e) validate(need(FALSE, conditionMessage(e))))
  good <- reactiveVal(character())
  chosen <- reactiveVal(character())
  dat <- reactive(if (is.null(input$file)) read_trials(example_file()) else {
    # Shiny renames uploads, but keeps the extension
    safely(read_trials(input$file$datapath))
  })
  output$source <- renderUI(if (is.null(input$file))
    p(class = "lead2", "Showing invented example data. Upload your own file to replace it."))
  observeEvent(dat(), {
    good(character()); chosen(character())
    updateSelectInput(session, "outcome", choices = unique(dat()$outcome))
  })
  observeEvent(list(input$outcome, dat()), {
    req(input$outcome %in% dat()$outcome)
    updateCheckboxInput(session, "good", value = input$outcome %in% good())
    ms <- available_measures(dat(), input$outcome)
    old <- chosen()[input$outcome]
    updateSelectInput(session, "measure", choices = stats::setNames(ms, labels[ms]),
                      selected = if (isTRUE(old %in% ms)) unname(old) else ms[1])
  })
  observeEvent(input$measure, { x <- chosen(); x[input$outcome] <- input$measure; chosen(x) })
  observeEvent(input$good, good(if (input$good) union(good(), input$outcome) else setdiff(good(), input$outcome)), ignoreInit = TRUE)

  options_for <- function(measure) ma_options(measure, input$model,
    if (isTRUE(binary()) && (input$pooling != "Peto" || identical(measure, "OR"))) input$pooling else "Inverse",
    input$tau, input$ci, input$pi, input$corr)
  binary <- reactive({
    req(input$outcome %in% dat()$outcome)
    any(c("RD") %in% available_measures(dat(), input$outcome)) && !is.null(dat()$events_e)
  })
  output$binary <- reactive(binary())
  outputOptions(output, "binary", suspendWhenHidden = FALSE)
  style <- reactive(forest_style(input$int, input$ctl, sort = input$sort, show_tau2 = input$tau2,
    axis = if (input$axis == "custom") c(input$lo, input$hi) else input$axis))
  style1 <- reactive({ s <- safely(style()); s$higher_is_better <- input$outcome %in% good(); s })
  fit <- reactive({
    req(input$outcome %in% dat()$outcome)
    ms <- available_measures(dat(), input$outcome)
    if (length(ms)) req(input$measure %in% ms)
    if (isTRUE(binary()) && input$pooling == "Peto") validate(need(input$measure == "OR", "The Peto method needs the odds ratio: change the effect measure or the pooling method."))
    safely(fit_trials(dat(), input$outcome, options_for(if (length(ms)) input$measure), subgroups = input$sub))
  })

  show <- function(kind, covariate = function() NULL) renderImage({
    f <- tempfile(fileext = ".png")
    safely(save_plot(fit(), f, kind(), style1(), dpi = 150, covariate = covariate()))
    list(src = f, contentType = "image/png", alt = paste(kind(), "plot:", input$outcome))
  }, deleteFile = TRUE)
  saver <- function(id, kind, covariate = function() NULL) for (e in c("png", "pdf", "tiff")) local({
    ext <- e
    output[[paste0(id, "_", ext)]] <- downloadHandler(
      function() paste0(gsub("[^[:alnum:]]+", "_", input$outcome), "_", kind(), ".", ext),
      function(f) save_plot(fit(), f, kind(), style1(), covariate = covariate()))
  })
  output$plot <- show(function() "forest"); saver("forest", function() "forest")
  output$other <- show(function() input$kind); saver("other", function() input$kind)
  output$bubble <- show(function() { reg(); "bubble" }, function() input$cov); saver("bubble", function() "bubble", function() input$cov)

  output$absolute <- renderUI({
    a <- absolute_effect(fit()); req(a)
    dir <- function(x) paste(formatC(abs(x), format = "f", digits = 1), if (x < 0) "fewer" else "more")
    p(sprintf("Absolute effect: at the control-group risk of %.1f per 1000, %s per 1000 (95%% CI %s to %s).",
              a$control_per_1000, dir(a$difference), dir(a$lower), dir(a$upper)))
  })
  nice <- function(s) {
    n <- if (s$measure[1] == "RD") 3 else 2
    f <- function(x) formatC(x, format = "f", digits = n)
    out <- data.frame(Analysis = s$analysis, Measure = s$measure, Studies = s$studies,
      `Estimate [95% CI]` = sprintf("%s [%s; %s]", f(s$estimate), f(s$lower), f(s$upper)),
      p = ifelse(is.na(s$p), "", ifelse(s$p < 0.0001, "< 0.0001", sprintf("%.4f", s$p))),
      `Prediction interval` = ifelse(is.na(s$pi_lower), "", sprintf("[%s; %s]", f(s$pi_lower), f(s$pi_upper))),
      I2 = ifelse(is.na(s$i2), "", sprintf("%.1f%%", s$i2)), check.names = FALSE)
    names(out)[7] <- "I\u00b2"
    rd <- s$measure == "RD"
    if (any(rd)) out[rd & !is.na(s$pi_lower), 6] <- sprintf("[%.3f; %.3f]", s$pi_lower, s$pi_upper)[rd & !is.na(s$pi_lower)]
    if (any(rd)) out[rd, 4] <- sprintf("%.3f [%.3f; %.3f]", s$estimate, s$lower, s$upper)[rd]
    if (s$measure[1] %in% c("PLOGIT", "PRAW")) names(out)[4] <- "Estimate, % [95% CI]"
    out
  }
  output$compare <- renderTable(nice(safely(compare_models(fit()))))
  output$loo <- renderTable(nice(safely(leave_one_out(fit()))))
  bias <- reactive(safely(suppressWarnings(small_study_effects(fit(), input$bias))))
  output$biasnote <- renderText(bias()$note)
  output$trim <- renderTable({ req(bias()$trimfill); nice(bias()$trimfill) })
  observe({
    m <- fit()
    cv <- trialforest:::covariates(m)
    old <- isolate(input$cov)
    updateSelectInput(session, "cov", choices = if (length(cv)) cv else character(),
                      selected = if (isTRUE(old %in% cv)) old else if (length(cv)) cv[1] else character())
  })
  reg <- reactive({
    validate(need(length(trialforest:::covariates(fit())), "Add an extra column to your data, such as year or mean_age, to use meta-regression."))
    req(input$cov %in% trialforest:::covariates(fit()))
    safely(meta_regression(fit(), input$cov))
  })
  output$regnote <- renderText(reg()$note)
  output$reg <- renderTable({ t <- reg()$table; names(t) <- c("Term", "Coefficient", "Lower 95%", "Upper 95%", "p"); t }, digits = 4)
  output$checks <- renderUI({
    x <- safely(check_trials(dat()))
    if (!nrow(x)) return(p("No problems found."))
    tags$table(class = "table", tags$thead(tags$tr(lapply(c("Level", "Outcome", "Study", "Message"), tags$th))),
      tags$tbody(lapply(seq_len(nrow(x)), function(i) tags$tr(
        tags$td(class = paste0("lv-", x$level[i]), x$level[i]),
        tags$td(x$outcome[i]), tags$td(x$study[i]), tags$td(x$message[i])))))
  })
  output$methods <- renderText(methods_text(fit()))
  output$code <- renderText(safely(r_script(fit(), style1())))
  output$data <- renderTable({
    d <- dat()[dat()$outcome == input$outcome, ]
    d[vapply(d, function(v) any(!is.na(v) & v != ""), NA)]
  }, digits = 3)
  output$template <- downloadHandler("example_data.xlsx", function(f) file.copy(example_file(), f))
  output$all <- downloadHandler("meta_analysis.zip", function(f) {
    d <- dat(); if (!input$sub) d$pop <- NULL
    ch <- chosen(); ch <- ch[names(ch) %in% d$outcome]
    withProgress(message = "Preparing all outcomes", value = 0.5,
      export_zip(d, f, options = options_for(NULL), style = style(), measures = if (length(ch)) ch,
        higher_is_better = good(), formats = if (length(input$formats)) input$formats else "png"))
  })
}

shinyApp(ui, server)
