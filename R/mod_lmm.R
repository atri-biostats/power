# Linear mixed model of rate of change, user-supplied pilot estimates ----

lmm_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(fillable = FALSE,
    sidebar = sidebar(width = 340,
      accordion(multiple = TRUE, open = c("Analysis", "Effect size", "Variance components"),
        accordion_panel("Analysis",
          radioButtons(ns("analysisType"), "Curve", inline = TRUE,
            choices = c("Sample size by power" = "ss", "Power by sample size" = "power")),
          sliderInput(ns("power"), "Power (%)", min = 1, max = 99, step = 1, value = c(50, 95)),
          sliderInput(ns("sampleSize"), "Total sample size (N)", min = 10, max = 5000,
            value = c(100, 1000)),
          radioButtons(ns("method"), "Method",
            choices = setNames(names(methods), methods), selected = "diggle"),
          test_inputs(ns)),
        accordion_panel("Visits",
          numericInput(ns("startTime"), "Start time (years)", value = 0, min = 0),
          numericInput(ns("endTime"), "End time (years)", value = 1.5, min = 0),
          numericInput(ns("timeStep"), "Time step (years)", value = 0.5, min = 0)),
        accordion_panel("Effect size",
          radioButtons(ns("estimate"), "Effect size scale",
            choices = c("Raw scale of the outcome" = "delta",
              "Percent of placebo change" = "percent")),
          numericInput(ns("delta"), "Treatment effect on the slope (delta)", value = 1.5, step = 0.01),
          numericInput(ns("beta"), "Placebo slope (beta)", value = 0.5, step = 0.5),
          sliderInput(ns("pct.change"), "Effect size (% of placebo slope)", min = 1, max = 100,
            value = 30)),
        accordion_panel("Variance components",
          numericInput(ns("sig2.i"), "Random intercept variance (sig2.i)", value = 55, min = 0, step = 0.01),
          numericInput(ns("sig2.s"), "Random slope variance (sig2.s)", value = 22, min = 0, step = 0.01),
          numericInput(ns("cov.s.i"), "Intercept-slope covariance (cov.s.i)", value = 29, step = 0.01),
          numericInput(ns("sig2.e"), "Residual variance (sig2.e)", value = 10, min = 0, step = 0.01)),
        accordion_panel("Allocation and dropout (Edland)",
          sliderInput(ns("lambda"), "Allocation ratio (lambda = n1/n2)", min = 0.25, max = 4,
            step = 0.25, value = 1),
          dropout_inputs(ns))
      )
    ),
    headline_boxes(ns),
    curve_card(ns),
    navset_card_underline(
      nav_panel("Design summary", textOutput(ns("describe")), br(), tableOutput(ns("summary"))),
      code_panel(ns))
  )
}

lmm_server <- function(id) moduleServer(id, function(input, output, session) {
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
  observe({
    ed <- input$method == "edland"
    for (x in c("lambda", "retention", "shape")) shinyjs::toggleState(x, condition = ed)
  })

  times <- reactive({
    validate(
      need(isTRUE(input$timeStep > 0), "Time step must be positive."),
      need(isTRUE(input$endTime > input$startTime), "End time must be after start time."))
    seq(input$startTime, input$endTime, by = input$timeStep)
  })

  delta <- reactive({
    if (input$estimate == "delta") input$delta else input$beta * input$pct.change / 100
  })

  spec <- reactive({
    t <- times()
    validate(need(length(t) >= 2, "At least two observation times are needed."))
    R <- lmm_R(t, input$sig2.i, input$sig2.s, input$cov.s.i, input$sig2.e)
    validate(
      need(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > 0,
        "The variance components do not give a positive definite covariance matrix."),
      need(isTRUE(delta() != 0), "The effect size must be nonzero."))
    ed <- input$method == "edland"
    lmm_spec(input$method, delta = delta(), t = t, sig2.i = input$sig2.i,
      sig2.s = input$sig2.s, cov.s.i = input$cov.s.i, sig2.e = input$sig2.e,
      lambda = if (ed) input$lambda else 1,
      retention = if (ed) retention_at(t, input$retention / 100, input$shape),
      sig.level = input$alpha, alternative = input$alternative)
  })

  f <- reactive(lmm_fun(spec()))

  curve <- reactive({
    if (input$analysisType == "ss") curve_ss(f(), power_grid(input$power))
    else curve_pw(f(), n_grid(input$sampleSize))
  })

  register_common_outputs(output, f, curve, reactive(lmm_code(spec())), "lmm",
    alloc = reactive(if (input$method == "edland") input$lambda else 1))
  output$curveNote <- renderUI(NULL)
  output$describe <- renderText(describe_lmm(input$method))

  output$summary <- renderTable({
    pct <- input$estimate != "delta"
    ed <- input$method == "edland"
    summary_table(
      "Method" = methods[input$method],
      "Type of test" = input$alternative,
      "Type I error" = input$alpha,
      "Placebo slope" = if (pct) input$beta,
      "Effect size (% of placebo slope)" = if (pct) paste0(input$pct.change, "%"),
      "Effect size (raw scale)" = delta(),
      "Allocation ratio" = if (ed) input$lambda else 1,
      "Retention at end of study" = if (ed) paste0(input$retention, "% (", input$shape, ")"),
      "Observation times (years)" = paste(times(), collapse = ", "))
  })
})
