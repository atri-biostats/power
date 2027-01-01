# A4/LEARN pilot estimates: linear mixed model of rate of change ----

a4_summaryby <- c("Cohort" = "cohort", "Treatment" = "arm", "Sex" = "SEX")

a4_results_tabs <- function(ns) {
  navset_card_underline(
    nav_panel("Design summary", uiOutput(ns("describe")), tableOutput(ns("summary"))),
    nav_panel("Baseline summary",
      radioButtons(ns("summaryby"), "Summarize by", choices = a4_summaryby, inline = TRUE),
      uiOutput(ns("baseline"))),
    nav_panel("Model fit", verbatimTextOutput(ns("modelFit"))),
    nav_panel("Data rules", tags$ul(lapply(a4learnRules, tags$li)),
      helpText(a4learnSource, "| built", a4learnDate)),
    code_panel(ns))
}

a4_intro_ui <- function() div(class = "alert alert-secondary small", a4_intro)

a4_slope_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(fillable = FALSE,
    sidebar = sidebar(width = 360,
      accordion(multiple = TRUE, open = c("Population", "Pilot estimates"),
        accordion_panel("Population", a4_criteria_ui(ns("crit"))),
        accordion_panel("Pilot estimates",
          selectInput(ns("outcome"), "Outcome", choices = a4_outcomes,
            selected = if ("PACC" %in% a4_outcomes) "PACC"),
          checkboxGroupInput(ns("covariates"), "Covariates", choices = a4_covariates, inline = TRUE)),
        accordion_panel("Trial assumptions",
          radioButtons(ns("method"), "Method", choices = setNames(names(methods), methods),
            selected = "diggle"),
          sliderInput(ns("pchange"), "Effect size (% slowing of untreated decline)",
            min = 5, max = 100, value = 30),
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
    a4_intro_ui(),
    uiOutput(ns("selection")),
    headline_boxes(ns,
      value_box("Untreated slope per year", textOutput(ns("beta")), textOutput(ns("betaCI")))),
    curve_card(ns),
    layout_column_wrap(width = "320px",
      card(card_header("Observed mean by visit"), plotlyOutput(ns("meanPlot"))),
      card(card_header("Participants by visit"), plotlyOutput(ns("countPlot")))),
    a4_results_tabs(ns)
  )
}

a4_slope_server <- function(id) moduleServer(id, function(input, output, session) {
  sel <- a4_criteria_server("crit")
  observe({
    ed <- input$method == "edland"
    for (x in c("lambda", "retention", "shape")) shinyjs::toggleState(x, condition = ed)
  })

  pilot <- reactive({
    d <- a4_pilot(sel$data(), input$outcome)
    check_min_n(d)
    d
  })
  adjust_sol <- reactive(isTRUE(sel$crit()$solanezumab) && any(pilot()$sol == 1))

  # Pilot fit: refits only for population, outcome or model changes
  fit <- reactive({
    d <- pilot()
    validate(need(sum(table(droplevels(d$id)) >= 3) >= adni_min_n,
      "Too few participants have three or more observations to estimate random slopes."))
    rhs <- paste(c(input$covariates, "years", if (adjust_sol()) "years:sol",
      "(years | id)"), collapse = " + ")
    m <- tryCatch(lmer(as.formula(paste("Y ~", rhs)), data = d), error = function(e) NULL)
    validate(need(!is.null(m), "The mixed model could not be fitted to the selected sample."))
    m
  }) %>% bindCache("a4-slope", a4_version, sel$crit(), input$outcome, input$covariates)

  # Untreated reference slope (solanezumab-by-time term, if any, set to 0)
  pars <- reactive({
    m <- fit()
    vc <- VarCorr(m)$id
    list(beta = unname(fixef(m)["years"]),
      se = sqrt(as.numeric(vcov(m)["years", "years"])),
      sig2.i = vc[1, 1], sig2.s = vc[2, 2], cov.s.i = vc[1, 2], sig2.e = sigma(m)^2)
  })

  times <- reactive({
    t <- seq(0, sel$crit()$duration, by = input$timeStep)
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
    validate(need(isTRUE(pars()$beta != 0), paste("The estimated untreated slope is zero,",
      "so a percent slowing is not defined.")))
    spec_for(pars()$beta)
  })
  f <- reactive(lmm_fun(spec()))

  beta_ci <- reactive(pars()$beta + c(-1, 1) * qnorm(0.975) * pars()$se)
  f_ci <- reactive({
    b <- beta_ci()
    ok <- sign(b) == sign(pars()$beta)
    list(lo = if (ok[1]) lmm_fun(spec_for(b[1])), hi = if (ok[2]) lmm_fun(spec_for(b[2])))
  })
  curve <- reactive(curve_ss_ci(f(), f_ci()$lo, f_ci()$hi, power_grid(input$power)))

  register_common_outputs(output, f, curve, f_ci = f_ci, file_stub = "a4learn_slope",
    alloc = reactive(if (input$method == "edland") input$lambda else 1),
    code = reactive(paste0("# Pilot estimates from the selected A4/LEARN sample (",
      fmt_n(length(unique(pilot()$pid))), " participants); requires the authorized ",
      "A4/LEARN data to re-estimate\n", lmm_code(spec()))))

  output$curveNote <- renderUI(sensitivity_note(f_ci(), "untreated slope"))
  output$beta <- renderText(signif(pars()$beta, 3))
  output$betaCI <- renderText(paste0("95% CI ", signif(beta_ci()[1], 3), " to ",
    signif(beta_ci()[2], 3), if (a4_higher_is_worse[input$outcome] %in% FALSE)
      " (decline is negative)" else " (worsening is positive)"))

  output$selection <- renderUI(a4_selection_ui(sel$crit(), a4_outcome_label(input$outcome),
    attr(pilot(), "counts"), model_n = lme4::ngrps(fit())[[1]]))
  output$meanPlot <- renderPlotly(mean_plot(pilot(), "Y", a4_outcome_label(input$outcome)))
  output$countPlot <- renderPlotly(count_plot(pilot(), "Y"))
  output$baseline <- renderUI(baseline_html(baseline_table(pilot(),
    c("AGE", "EDUC", "SEX", "APOE4", "CL.bl", a4_markers, "cohort", "arm"), input$summaryby, a4_criteria)))
  output$modelFit <- renderPrint(print_lmer_summary(fit()))
  output$describe <- renderUI(p(describe_lmm(input$method),
    "Pilot variance components and the untreated slope are estimated from the selected",
    "A4/LEARN sample with a linear mixed model (lme4) on years since baseline."))

  output$summary <- renderTable({
    ed <- input$method == "edland"
    summary_table(
      "Outcome" = a4_outcome_label(input$outcome),
      "Population" = names(a4_populations)[a4_populations == sel$crit()$population],
      "Solanezumab participants" = if (sel$crit()$solanezumab) "included (slope adjusted)" else "excluded",
      "Method" = methods[input$method],
      "Type of test" = input$alternative,
      "Type I error" = input$alpha,
      "Untreated slope per year" = round(pars()$beta, 4),
      "Effect size (% slowing)" = paste0(input$pchange, "%"),
      "Effect size (raw scale, per year)" = round(pars()$beta * input$pchange / 100, 4),
      "Allocation ratio" = if (ed) input$lambda else 1,
      "Retention at end of study" = if (ed) paste0(input$retention, "% (", input$shape, ")"),
      "Observation times (years)" = paste(times(), collapse = ", "))
  })
})
