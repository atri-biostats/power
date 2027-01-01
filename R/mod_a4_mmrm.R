# A4/LEARN pilot estimates: MMRM ----

a4_mmrm_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(fillable = FALSE,
    sidebar = sidebar(width = 360,
      accordion(multiple = TRUE, open = c("Population", "Pilot estimates"),
        accordion_panel("Population", a4_criteria_ui(ns("crit"))),
        accordion_panel("Pilot estimates",
          selectInput(ns("outcome"), "Outcome", choices = a4_outcomes,
            selected = if ("PACC" %in% a4_outcomes) "PACC"),
          accordion(open = FALSE, accordion_panel("Advanced model options",
            checkboxGroupInput(ns("covariates"), "Covariates", choices = a4_covariates,
              inline = TRUE),
            radioButtons(ns("structure"), "Variance-covariance structure",
              choices = setNames(names(varCov), varCov), selected = "toeplitz"),
            helpText("Heterogeneous Toeplitz is the default, as in the A4 primary analysis",
              "(fit there with nlme corARMA(p = visits - 1)).")))),
        accordion_panel("Trial assumptions",
          sliderInput(ns("pchange"), "Effect size (% slowing of untreated change)",
            min = 5, max = 100, value = 30),
          sliderInput(ns("power"), "Power (%)", min = 1, max = 99, step = 1, value = c(50, 95)),
          sliderInput(ns("lambda"), "Allocation ratio (lambda = Na/Nb)", min = 0.25, max = 4,
            step = 0.25, value = 1),
          test_inputs(ns),
          sliderInput(ns("retentionA"), "Assumed retention at end of study, group a",
            min = 10, max = 100, value = 80, post = "%"),
          dropout_inputs(ns, "retentionB", "Assumed retention at end of study, group b"))
      )
    ),
    a4_intro_ui(),
    uiOutput(ns("selection")),
    headline_boxes(ns,
      value_box("Untreated change at last visit", textOutput(ns("change")), textOutput(ns("changeCI")))),
    curve_card(ns),
    layout_column_wrap(width = "320px",
      card(card_header("Observed mean change from baseline by visit"), plotlyOutput(ns("meanPlot"))),
      card(card_header("Participants by visit (observed)"), plotlyOutput(ns("countPlot")))),
    a4_results_tabs(ns)
  )
}

a4_mmrm_server <- function(id) moduleServer(id, function(input, output, session) {
  sel <- a4_criteria_server("crit")

  pilot <- reactive(a4_change_data(a4_pilot(sel$data(), input$outcome)))
  adjust_sol <- reactive(isTRUE(sel$crit()$solanezumab) && any(pilot()$sol == 1))
  visit_years <- reactive(attr(pilot(), "visit_years"))
  endpoint <- reactive(tail(levels(pilot()$visit), 1))

  # Pilot fit: refits only for population, outcome or model changes
  fit <- reactive({
    d <- pilot()
    multi <- nlevels(d$visit) > 1
    if (multi) validate(need(sum(table(d$pid) >= 2) >= adni_min_n,
      "Too few participants have more than one follow-up visit to estimate correlations."))
    if (multi && input$structure %in% lag_structures) validate(need(equally_spaced(visit_years()),
      paste(if (input$structure == "ar1") "AR(1)" else "Toeplitz",
        "assumes equally spaced visits, but the supported visits in this sample",
        "are not. Choose the unstructured or compound symmetric structure.")))
    covs <- c(input$covariates, "Y.bl")
    # With solanezumab participants, visit-specific treatment terms keep the
    # reference trajectory untreated
    res <- fit_pilot_mmrm(d, "Y.ch", covs, "visit", "id", input$structure,
      extra_terms = if (adjust_sol()) "visit:sol", extra_vars = if (adjust_sol()) "sol")
    validate(need(is.null(res$error), res$error))
    validate(need(check_pilot_cov(res),
      "The estimated covariance matrix is not positive definite. Try another structure or a broader sample."))
    res
  }) %>% bindCache("a4-mmrm", a4_version, sel$crit(), input$outcome, input$covariates,
    input$structure)

  change <- reactive({
    d <- pilot()
    nd <- d[!duplicated(d$pid), ]
    nd$sol <- 0
    pilot_contrast(fit(), nd, endpoint())
  })
  sigmaa <- reactive(unname(fit()$sd[endpoint()]))
  corr <- reactive(unname(fit()$corr))
  times <- reactive(visit_years())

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
    validate(need(isTRUE(change()$est != 0), paste("The estimated untreated change is zero,",
      "so a percent slowing is not defined.")))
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

  register_common_outputs(output, f, curve, f_ci = f_ci, file_stub = "a4learn_mmrm",
    alloc = reactive(input$lambda), groups = c("a", "b"),
    code = reactive(paste0("# Pilot estimates from the selected A4/LEARN sample (",
      fmt_n(fit()$n_id), " participants); requires the authorized A4/LEARN data to ",
      "re-estimate\n", call_text("power.mmrm", c(args(), list(power = 0.8))))))

  output$curveNote <- renderUI(sensitivity_note(f_ci(), "untreated change",
    "Assumed retention applies at each visit time; it is not the observed visit availability."))
  output$change <- renderText(signif(change()$est, 3))
  output$changeCI <- renderText(if (is.finite(change()$se))
    paste0("95% CI ", signif(change_ci()[1], 3), " to ", signif(change_ci()[2], 3),
      " at year ", tail(visit_years(), 1)) else "")

  output$selection <- renderUI(a4_selection_ui(sel$crit(), a4_outcome_label(input$outcome),
    attr(pilot(), "counts"), model_n = fit()$n_id, last_visit = tail(visit_years(), 1)))
  output$meanPlot <- renderPlotly(mean_plot(pilot(), "Y.ch",
    paste(a4_outcome_label(input$outcome), "change")))
  output$countPlot <- renderPlotly(count_plot(pilot(), "Y.ch"))
  output$baseline <- renderUI(baseline_html(baseline_table(pilot(),
    c("AGE", "EDUC", "SEX", "APOE4", "CL.bl", a4_markers, "cohort", "arm"), input$summaryby, a4_criteria)))
  output$modelFit <- renderPrint(print_mmrm_summary(fit()))
  output$describe <- renderUI(p(paste0("Sample size/power for a mixed model of repeated ",
    "measures (longpower::power.mmrm) with ", tolower(varCov[input$structure]),
    " covariance, estimated from post-baseline change in the selected A4/LEARN sample with ",
    "mmrm, adjusting for the baseline score. See Lu, Luo, & Chen (2008).")))

  output$summary <- renderTable({
    summary_table(
      "Outcome" = a4_outcome_label(input$outcome),
      "Population" = names(a4_populations)[a4_populations == sel$crit()$population],
      "Solanezumab participants" = if (sel$crit()$solanezumab) "included (visit-by-treatment adjusted)" else "excluded",
      "Variance-covariance structure" = varCov[input$structure],
      "Type of test" = input$alternative,
      "Type I error" = input$alpha,
      "Residual SD at last visit" = round(sigmaa(), 4),
      "Untreated change at last visit" = round(change()$est, 4),
      "Effect size (% slowing)" = paste0(input$pchange, "%"),
      "Effect size (raw scale)" = round(change()$est * input$pchange / 100, 4),
      "Allocation ratio" = input$lambda,
      "Assumed retention at end of study (a, b)" = paste0(input$retentionA, "%, ",
        input$retentionB, "% (", input$shape, ")"),
      "Visit times (years)" = paste(visit_years(), collapse = ", "))
  })
})
