# MMRM, user-supplied pilot estimates ----

mmrm_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(fillable = FALSE,
    sidebar = sidebar(width = 340,
      accordion(multiple = TRUE, open = c("Analysis", "Effect size and variance"),
        accordion_panel("Analysis",
          radioButtons(ns("analysisType"), "Curve", inline = TRUE,
            choices = c("Sample size by power" = "ss", "Power by sample size" = "power")),
          sliderInput(ns("power"), "Power (%)", min = 1, max = 99, step = 1, value = c(50, 95)),
          sliderInput(ns("sampleSize"), "Total sample size (N)", min = 10, max = 2000,
            value = c(50, 500)),
          sliderInput(ns("lambda"), "Allocation ratio (lambda = Na/Nb)", min = 0.25, max = 4,
            step = 0.25, value = 1),
          test_inputs(ns)),
        accordion_panel("Effect size and variance",
          radioButtons(ns("estimate"), "Effect size scale",
            choices = c("Raw scale of the outcome" = "delta",
              "Percent of placebo change" = "percent")),
          numericInput(ns("delta"), "Treatment effect at last visit (delta)", value = 0.5, step = 0.01),
          numericInput(ns("beta"), "Placebo change at last visit", value = 0.5, step = 0.5),
          sliderInput(ns("pct.change"), "Effect size (% of placebo change)", min = 1, max = 100,
            value = 30),
          numericInput(ns("sigmaa"), "SD at last visit, group a (sigmaa)", value = 1, min = 0, step = 0.01),
          numericInput(ns("sigmab"), "SD at last visit, group b (sigmab)", value = 1, min = 0, step = 0.01)),
        accordion_panel("Visits, correlation and retention",
          sliderInput(ns("timePoints"), "Number of post-baseline visits", min = 1, max = 20, value = 4),
          radioButtons(ns("structure"), "Correlation structure",
            choices = c("Exchangeable" = "exchangeable", "General" = "general", "AR(1)" = "ar1")),
          numericInput(ns("rho"), "Correlation (rho; exchangeable or AR(1))", value = 0.25,
            min = 0, max = 0.99, step = 0.05),
          uiOutput(ns("raUI")), uiOutput(ns("rbUI")),
          uiOutput(ns("RaUI")), uiOutput(ns("RbUI")),
          helpText("Matrices are prefilled from rho and the number of visits;",
            "editing those inputs resets them."))
      )
    ),
    headline_boxes(ns),
    curve_card(ns),
    navset_card_underline(
      nav_panel("Design summary", textOutput(ns("describe")), br(), tableOutput(ns("summary"))),
      code_panel(ns))
  )
}

mmrm_server <- function(id) moduleServer(id, function(input, output, session) {
  ns <- session$ns
  observe({
    ss <- input$analysisType == "ss"
    shinyjs::toggleState("power", condition = ss)
    shinyjs::toggleState("sampleSize", condition = !ss)
  })
  observe({
    raw <- input$estimate == "delta"
    shinyjs::toggleState("delta", condition = raw)
    shinyjs::toggleState("beta", condition = !raw)
    shinyjs::toggleState("pct.change", condition = !raw)
  })
  observe(shinyjs::toggleState("rho", condition = input$structure != "general"))

  retention_ui <- function(id, label) {
    k <- req(input$timePoints)
    m <- matrix(1, nrow = k, ncol = 1, dimnames = list(paste0("t", seq_len(k)), NULL))
    tagList(tags$b(label), matrixInput(ns(id), value = m,
      rows = list(names = TRUE), cols = list(names = FALSE), class = "numeric"))
  }
  cor_ui <- function(id, label) {
    if (input$structure == "ar1") return(NULL)
    M <- cor_matrix_value(req(input$timePoints), input$rho, input$structure)
    tagList(tags$b(label), matrixInput(ns(id), value = M,
      rows = list(names = TRUE), cols = list(names = TRUE), class = "numeric"))
  }
  output$raUI <- renderUI(retention_ui("ra", "Retention by visit, group a (ra)"))
  output$rbUI <- renderUI(retention_ui("rb", "Retention by visit, group b (rb)"))
  output$RaUI <- renderUI(cor_ui("Ra", "Working correlation, group a (Ra)"))
  output$RbUI <- renderUI(cor_ui("Rb", "Working correlation, group b (Rb)"))

  delta <- reactive({
    if (input$estimate == "delta") input$delta else input$beta * input$pct.change / 100
  })

  spec <- reactive({
    k <- input$timePoints
    ra <- as.numeric(input$ra); rb <- as.numeric(input$rb)
    validate(
      need(length(ra) == k && length(rb) == k, "Updating retention inputs..."),
      need(check_retention(ra) && check_retention(rb),
        "Retention must be in (0, 1] and nonincreasing over visits."),
      need(isTRUE(delta() != 0), "The effect size must be nonzero."))
    args <- list(ra = ra, rb = rb, sigmaa = input$sigmaa, sigmab = input$sigmab,
      lambda = input$lambda, delta = delta(), sig.level = input$alpha,
      alternative = input$alternative)
    if (input$structure == "ar1") {
      list(fun = "power.mmrm.ar1", args = c(list(rho = input$rho), args))
    } else {
      Ra <- input$Ra; Rb <- input$Rb
      validate(
        need(isTRUE(all(dim(Ra) == k)) && isTRUE(all(dim(Rb) == k)), "Updating correlation inputs..."),
        need(check_cor_matrix(Ra) && check_cor_matrix(Rb),
          "Correlation matrices must be symmetric, positive definite, with ones on the diagonal."))
      list(fun = "power.mmrm", args = c(list(Ra = unname(Ra), Rb = unname(Rb)), args))
    }
  })

  f <- reactive(mmrm_fun(spec()$fun, spec()$args))

  curve <- reactive({
    if (input$analysisType == "ss") curve_ss(f(), power_grid(input$power))
    else curve_pw(f(), n_grid(input$sampleSize))
  })

  register_common_outputs(output, f, curve,
    reactive(call_text(spec()$fun, c(spec()$args, list(power = 0.8)))), "mmrm",
    alloc = reactive(input$lambda), groups = c("a", "b"))
  output$curveNote <- renderUI(NULL)

  output$describe <- renderText({
    struct <- c(exchangeable = "exchangeable", general = "general (unstructured)",
      ar1 = "AR(1)")[input$structure]
    paste0("Sample size/power for a mixed model of repeated measures with ", struct,
      " correlation. See Lu, Luo, & Chen (2008) for parameter definitions and other details.")
  })

  output$summary <- renderTable({
    pct <- input$estimate != "delta"
    summary_table(
      "Correlation structure" = input$structure,
      "Number of post-baseline visits" = input$timePoints,
      "Type of test" = input$alternative,
      "Type I error" = input$alpha,
      "SD at last visit (a, b)" = paste(input$sigmaa, input$sigmab, sep = ", "),
      "Placebo change" = if (pct) input$beta,
      "Effect size (% of placebo change)" = if (pct) paste0(input$pct.change, "%"),
      "Effect size (raw scale)" = delta(),
      "Allocation ratio" = input$lambda)
  })
})
