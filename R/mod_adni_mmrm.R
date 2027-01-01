# ADNI pilot estimates: MMRM ----

adni_mmrm_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(fillable = FALSE,
    sidebar = sidebar(width = 360,
      accordion(multiple = TRUE, open = c("Sample", "Outcome and model"),
        accordion_panel("Sample", adni_criteria_ui(ns("crit"))),
        accordion_panel("Outcome and model",
          selectInput(ns("outcome"), "Outcome", choices = adni_outcomes, selected = "CDRSB"),
          checkboxGroupInput(ns("covariates"), "Covariates", choices = adni_covariates, inline = TRUE),
          radioButtons(ns("structure"), "Variance-covariance structure",
            choices = setNames(names(varCov), varCov))),
        accordion_panel("Design",
          sliderInput(ns("pchange"), "Effect size (% of placebo change)", min = 5, max = 100, value = 75),
          sliderInput(ns("power"), "Power (%)", min = 1, max = 99, step = 1, value = c(50, 95)),
          sliderInput(ns("lambda"), "Allocation ratio (lambda = Na/Nb)", min = 0.25, max = 4,
            step = 0.25, value = 1),
          test_inputs(ns)),
        accordion_panel("Dropout",
          sliderInput(ns("retentionA"), "Retention at end of study, group a", min = 10,
            max = 100, value = 80, post = "%"),
          dropout_inputs(ns, "retentionB", "Retention at end of study, group b"))
      )
    ),
    uiOutput(ns("sampleN")),
    headline_boxes(ns,
      value_box("Placebo change at end of study", textOutput(ns("change")), textOutput(ns("changeCI")))),
    curve_card(ns),
    layout_column_wrap(width = "320px",
      card(card_header("Mean change from baseline by visit"), plotlyOutput(ns("meanPlot"))),
      card(card_header("Participants by visit"), plotlyOutput(ns("countPlot")))),
    adni_results_tabs(ns)
  )
}

adni_mmrm_server <- function(id) moduleServer(id, function(input, output, session) {
  sel <- adni_criteria_server("crit")

  # Change from baseline at 6-monthly post-baseline visits up to the study duration
  pilot <- reactive(adni_change_data(sel$data(), input$outcome))

  endpoint <- reactive(as.character(sel$duration()))

  # Pilot fit: depends only on the sample, outcome, model and covariance
  # structure. Design inputs (effect, power, allocation, retention) reuse it.
  fit <- reactive({
    d <- pilot()
    validate(need(endpoint() %in% levels(d$Yr),
      "The selected sample has no data at the end of the study duration."))
    multi <- nlevels(d$Yr) > 1
    if (multi) validate(need(sum(table(d$RID) >= 2) >= adni_min_n,
      paste("Too few participants have more than one follow-up visit to estimate the",
        "correlation between visits. Try a longer study duration (amyloid PET is",
        "acquired about every two years).")))
    if (multi && input$structure %in% lag_structures) validate(need(
      equally_spaced(as.numeric(levels(d$Yr))),
      paste(if (input$structure == "ar1") "AR(1)" else "Toeplitz",
        "assumes equally spaced visits, but some visits in the selected sample",
        "had fewer than", adni_min_n, "participants and were dropped.",
        "Choose the unstructured or compound symmetric structure.")))
    res <- fit_pilot_mmrm(d, "Y.ch", c(input$covariates, "Y.bl"), "Yr", "RID",
      input$structure)
    validate(need(is.null(res$error), res$error))
    validate(need(check_pilot_cov(res),
      "The estimated covariance matrix is not positive definite. Try another structure or a broader sample."))
    res
  }) %>% bindCache("adni-mmrm", adni_version, sel$crit(), input$outcome,
    input$covariates, input$structure)

  # Model-based mean change at the final visit, averaged over the baseline
  # values and covariates of the selected sample, with its standard error
  change <- reactive({
    d <- pilot()
    pilot_contrast(fit(), d[!duplicated(d$RID), ], endpoint())
  })

  sigmaa <- reactive(unname(fit()$sd[endpoint()]))

  # Correlation matrix across all post-baseline visits
  corr <- reactive(unname(fit()$corr))

  times <- reactive(as.numeric(levels(pilot()$Yr)))

  args_for <- function(chg) {
    t <- times()
    list(Ra = corr(),
      ra = retention_at(t, input$retentionA / 100, input$shape, t0 = 0, t_end = max(t)),
      sigmaa = sigmaa(),
      rb = retention_at(t, input$retentionB / 100, input$shape, t0 = 0, t_end = max(t)),
      delta = chg * input$pchange / 100, lambda = input$lambda,
      sig.level = input$alpha, alternative = input$alternative)
  }

  args <- reactive({
    validate(need(isTRUE(change()$est != 0), "The estimated placebo change is zero."))
    args_for(change()$est)
  })
  f <- reactive(mmrm_fun("power.mmrm", args()))

  change_ci <- reactive(change()$est + c(-1, 1) * qnorm(0.975) * change()$se)
  f_ci <- reactive({
    b <- change_ci()
    ok <- is.finite(b) & sign(b) == sign(change()$est)
    list(lo = if (ok[1]) mmrm_fun("power.mmrm", args_for(b[1])),
      hi = if (ok[2]) mmrm_fun("power.mmrm", args_for(b[2])))
  })

  curve <- reactive(curve_ss_ci(f(), f_ci()$lo, f_ci()$hi, power_grid(input$power)))

  register_common_outputs(output, f, curve, f_ci = f_ci, file_stub = "adni_mmrm",
    alloc = reactive(input$lambda), groups = c("a", "b"),
    code = reactive(paste0("# Pilot estimates from the selected ADNI sample (",
      fmt_n(length(unique(pilot()$RID))), " participants)\n",
      call_text("power.mmrm", c(args(), list(power = 0.8))))))

  output$curveNote <- renderUI(sensitivity_note(f_ci(), "placebo change",
    "Assumed retention applies at each visit time."))

  output$change <- renderText(signif(change()$est, 3))
  output$changeCI <- renderText(if (is.finite(change()$se))
    paste0("95% CI ", signif(change_ci()[1], 3), " to ", signif(change_ci()[2], 3)) else "")

  output$sampleN <- renderUI(sample_n_ui(pilot(), outcome_label(input$outcome), sel$duration()))
  output$meanPlot <- renderPlotly(mean_plot(pilot(), "Y.ch",
    paste(outcome_label(input$outcome), "change")))
  output$countPlot <- renderPlotly(count_plot(pilot(), "Y.ch"))
  output$baseline <- renderUI(baseline_html(baseline_table(pilot(), sel$criteria(), input$summaryby)))
  output$modelFit <- renderPrint(print_mmrm_summary(fit()))

  output$describe <- renderUI({
    struct <- c(exchangeable = "compound symmetric", general = "unstructured",
      ar1 = "AR(1)", toeplitz = "Toeplitz")[input$structure]
    p(paste0("Sample size/power for a mixed model of repeated measures with ", struct,
      " correlation and visit-specific variances, estimated from the selected ADNI sample.",
      " See Lu, Luo, & Chen (2008) for parameter definitions and other details."))
  })

  output$summary <- renderTable({
    summary_table(
      "Outcome" = outcome_label(input$outcome),
      "Variance-covariance structure" = varCov[input$structure],
      "Type of test" = input$alternative,
      "Type I error" = input$alpha,
      "Residual SD at last visit" = round(sigmaa(), 4),
      "Estimated placebo change at last visit" = round(change()$est, 4),
      "Effect size (% of placebo change)" = paste0(input$pchange, "%"),
      "Effect size (raw scale)" = round(change()$est * input$pchange / 100, 4),
      "Allocation ratio" = input$lambda,
      "Retention at end of study (a, b)" = paste0(input$retentionA, "%, ", input$retentionB,
        "% (", input$shape, ")"),
      "Observation times (years)" = paste(levels(pilot()$Yr), collapse = ", "))
  })
})
