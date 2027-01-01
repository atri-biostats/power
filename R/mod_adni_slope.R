# ADNI pilot estimates: linear mixed model of rate of change ----

summaryby_choices <- c("Diagnosis" = "DX.bl", "Amyloid status" = "AMYSTAT.bl",
  "Gender" = "PTGENDER", "Ethnicity" = "PTETHCAT", "Race" = "PTRACCAT")

outcome_label <- function(x) names(adni_outcomes)[adni_outcomes == x]

adni_results_tabs <- function(ns, ...) {
  navset_card_underline(
    nav_panel("Design summary", uiOutput(ns("describe")), tableOutput(ns("summary"))),
    nav_panel("Baseline summary",
      radioButtons(ns("summaryby"), "Summarize by", choices = summaryby_choices, inline = TRUE),
      uiOutput(ns("baseline"))),
    nav_panel("Model fit", verbatimTextOutput(ns("modelFit"))),
    code_panel(ns))
}

adni_slope_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(fillable = FALSE,
    sidebar = sidebar(width = 360,
      accordion(multiple = TRUE, open = c("Sample", "Outcome and model"),
        accordion_panel("Sample", adni_criteria_ui(ns("crit"))),
        accordion_panel("Outcome and model",
          selectInput(ns("outcome"), "Outcome", choices = adni_outcomes, selected = "CDRSB"),
          checkboxGroupInput(ns("covariates"), "Covariates", choices = adni_covariates, inline = TRUE)),
        accordion_panel("Design",
          radioButtons(ns("method"), "Method", choices = setNames(names(methods), methods),
            selected = "diggle"),
          sliderInput(ns("pchange"), "Effect size (% of placebo slope)", min = 5, max = 100, value = 75),
          sliderInput(ns("power"), "Power (%)", min = 1, max = 99, step = 1, value = c(50, 95)),
          sliderInput(ns("timeStep"), "Time between visits (years)", min = 0.5, max = 2,
            step = 0.5, value = 0.5),
          test_inputs(ns)),
        accordion_panel("Allocation and dropout (Edland)",
          sliderInput(ns("lambda"), "Allocation ratio (lambda = n1/n2)", min = 0.25, max = 4,
            step = 0.25, value = 1),
          dropout_inputs(ns))
      )
    ),
    uiOutput(ns("sampleN")),
    headline_boxes(ns,
      value_box("Placebo slope per year", textOutput(ns("beta")), textOutput(ns("betaCI")))),
    curve_card(ns),
    layout_column_wrap(width = "320px",
      card(card_header("Mean by visit"), plotlyOutput(ns("meanPlot"))),
      card(card_header("Participants by visit"), plotlyOutput(ns("countPlot")))),
    adni_results_tabs(ns)
  )
}

adni_slope_server <- function(id) moduleServer(id, function(input, output, session) {
  sel <- adni_criteria_server("crit")
  observe({
    ed <- input$method == "edland"
    for (x in c("lambda", "retention", "shape")) shinyjs::toggleState(x, condition = ed)
  })

  pilot <- reactive({
    d <- adni_pilot(sel$data(), input$outcome)
    check_min_n(d)
    d
  })

  fit <- reactive({
    d <- pilot()
    validate(need(sum(table(droplevels(d$RID)) >= 3) >= adni_min_n,
      paste("Too few participants have three or more observations to estimate random slopes.",
        "Try a longer study duration (amyloid PET is acquired about every two years).")))
    rhs <- paste(c(input$covariates, "Years.bl + (Years.bl | RID)"), collapse = " + ")
    m <- tryCatch(lmer(as.formula(paste("Y ~", rhs)), data = d), error = function(e) NULL)
    validate(need(!is.null(m), "The mixed model could not be fitted to the selected ADNI sample."))
    m
  }) %>% bindCache("adni-slope", sel$crit(), input$outcome, input$covariates)

  # Pilot estimates used by the power calculation
  pars <- reactive({
    m <- fit()
    vc <- VarCorr(m)$RID
    list(beta = unname(fixef(m)["Years.bl"]),
      se = sqrt(as.numeric(vcov(m)["Years.bl", "Years.bl"])),
      sig2.i = vc[1, 1], sig2.s = vc[2, 2], cov.s.i = vc[1, 2], sig2.e = sigma(m)^2)
  })

  times <- reactive({
    t <- seq(0, sel$duration(), by = input$timeStep)
    validate(need(length(t) >= 2, "The time between visits must be shorter than the study."))
    t
  })

  spec_for <- function(beta) {
    p <- pars(); t <- times()
    ed <- input$method == "edland"
    lmm_spec(input$method, delta = beta * input$pchange / 100, t = t,
      sig2.i = p$sig2.i, sig2.s = p$sig2.s, cov.s.i = p$cov.s.i, sig2.e = p$sig2.e,
      lambda = if (ed) input$lambda else 1,
      retention = if (ed) retention_at(t, input$retention / 100, input$shape),
      sig.level = input$alpha, alternative = input$alternative)
  }

  spec <- reactive({
    validate(need(isTRUE(pars()$beta != 0), "The estimated placebo slope is zero."))
    spec_for(pars()$beta)
  })
  f <- reactive(lmm_fun(spec()))

  # Power functions at the ends of the 95% CI of the placebo slope. An end
  # that is zero or of the opposite sign gives no finite sample size.
  beta_ci <- reactive(pars()$beta + c(-1, 1) * qnorm(0.975) * pars()$se)
  f_ci <- reactive({
    b <- beta_ci()
    ok <- sign(b) == sign(pars()$beta)
    list(lo = if (ok[1]) lmm_fun(spec_for(b[1])), hi = if (ok[2]) lmm_fun(spec_for(b[2])))
  })

  curve <- reactive(curve_ss_ci(f(), f_ci()$lo, f_ci()$hi, power_grid(input$power)))

  register_common_outputs(output, f, curve, f_ci = f_ci, file_stub = "adni_slope",
    alloc = reactive(if (input$method == "edland") input$lambda else 1),
    code = reactive(paste0("# Pilot estimates from the selected ADNI sample (",
      length(unique(pilot()$RID)), " participants)\n", lmm_code(spec()))))

  output$curveNote <- renderUI({
    helpText("The band shows the sample size if the true placebo slope were at either end",
      "of its 95% confidence interval.",
      if (is.null(f_ci()$lo) || is.null(f_ci()$hi))
        "The interval includes zero, so the upper limit is unbounded.")
  })

  output$beta <- renderText(signif(pars()$beta, 3))
  output$betaCI <- renderText(paste0("95% CI ", signif(beta_ci()[1], 3), " to ",
    signif(beta_ci()[2], 3)))

  output$sampleN <- renderUI(sample_n_ui(pilot(), outcome_label(input$outcome), sel$duration()))
  output$meanPlot <- renderPlotly(mean_plot(pilot(), "Y", outcome_label(input$outcome)))
  output$countPlot <- renderPlotly(count_plot(pilot(), "Y"))
  output$baseline <- renderUI(baseline_html(baseline_table(pilot(), sel$criteria(), input$summaryby)))
  output$modelFit <- renderPrint(print_lmer_summary(fit()))

  output$describe <- renderUI(p(describe_lmm(input$method),
    "Pilot variance components and placebo slope are estimated from the selected ADNI sample."))

  output$summary <- renderTable({
    ed <- input$method == "edland"
    summary_table(
      "Outcome" = outcome_label(input$outcome),
      "Method" = methods[input$method],
      "Type of test" = input$alternative,
      "Type I error" = input$alpha,
      "Estimated placebo slope per year" = round(pars()$beta, 4),
      "Effect size (% of placebo slope)" = paste0(input$pchange, "%"),
      "Effect size (raw scale)" = round(pars()$beta * input$pchange / 100, 4),
      "Allocation ratio" = if (ed) input$lambda else 1,
      "Retention at end of study" = if (ed) paste0(input$retention, "% (", input$shape, ")"),
      "Observation times (years)" = paste(times(), collapse = ", "))
  })
})
