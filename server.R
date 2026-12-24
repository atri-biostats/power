# Libraries, data, and helper functions are in global.R

shinyServer(function(input, output, session) {
  shinyalert("Disclaimer!", "This free software service is provided with ABSOLUTELY NO WARRANTY.",
    type = "warning", closeOnClickOutside = TRUE, confirmButtonText = "I accept")

  # LMM (user-supplied pilot estimates) ----
  ## Enable/disable inputs ----
  observeEvent(input$analysisType, {
    ss <- input$analysisType == "Sample size"
    shinyjs::toggleState("power", condition = ss)
    shinyjs::toggleState("sampleSize", condition = !ss)
  })

  observeEvent(input$estimate, {
    raw <- input$estimate == "delta"
    shinyjs::toggleState("delta", condition = raw)
    shinyjs::toggleState("beta", condition = !raw)
    shinyjs::toggleState("pct.change", condition = !raw)
  })

  observeEvent(input$method, {
    shinyjs::toggleState("edlandAllocation", condition = input$method == "edland")
  })

  ## Design ----
  lmm_t <- reactive({
    validate(
      need(isTRUE(input$timeStep > 0), "Time step must be positive."),
      need(isTRUE(input$entTime > input$startTime), "End time must be after start time.")
    )
    seq(input$startTime, input$entTime, by = input$timeStep)
  })

  lmm_delta <- reactive({
    if (input$estimate == "delta") input$delta else input$beta * input$pct.change / 100
  })

  # Marginal covariance implied by random intercept and slope model
  lmm_R <- reactive({
    t <- lmm_t()
    R <- input$sig2.i + outer(t, t) * input$sig2.s + outer(t, t, "+") * input$cov.s.i +
      diag(input$sig2.e, length(t))
    validate(need(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > 0,
      "The variance components do not give a positive definite covariance matrix."))
    R
  })

  lmm_fun <- reactive({
    t <- lmm_t(); R <- lmm_R(); delta <- lmm_delta()
    validate(need(isTRUE(delta != 0), "The effect size must be nonzero."))
    method <- input$method
    lambda <- if (method == "edland") input$edlandAllocation else 1
    sig2.i <- input$sig2.i; sig2.s <- input$sig2.s
    cov.s.i <- input$cov.s.i; sig2.e <- input$sig2.e
    alpha <- input$alpha; alternative <- input$alternative
    function(N = NULL, power = NULL) {
      lmm_calc(method, delta = delta, t = t, R = R, sig2.i = sig2.i, sig2.s = sig2.s,
        cov.s.i = cov.s.i, sig2.e = sig2.e, lambda = lambda, sig.level = alpha,
        alternative = alternative, N = N, power = power)
    }
  })

  ## Output ----
  output$diggleSS <- renderPlotly({
    f <- lmm_fun()
    dat <- if (input$analysisType == "Sample size") {
      curve_ss(f, power_grid(input$power))
    } else {
      curve_pw(f, n_grid(input$sampleSize))
    }
    power_curve_plot(dat, paste("Power analysis using", methods[input$method]))
  })

  output$describeMethod <- renderText(describe_lmm(input$method))

  output$summarySelection <- renderTable({
    pct <- input$estimate != "delta"
    summary_table(
      "Method" = methods[input$method],
      "Type of test" = input$alternative,
      "Type I error" = input$alpha,
      "Placebo change" = if (pct) input$beta,
      "Effect size (% of placebo change)" = if (pct) paste0(input$pct.change, "%"),
      "Effect size (raw scale)" = lmm_delta(),
      "Allocation ratio" = if (input$method == "edland") input$edlandAllocation else 1,
      "Observation times" = paste(lmm_t(), collapse = ", ")
    )
  })

  # MMRM (user-supplied pilot estimates) ----
  ## Enable/disable inputs ----
  observeEvent(input$analysisTypeMMRM, {
    ss <- input$analysisTypeMMRM == "Sample size"
    shinyjs::toggleState("powerMMRM", condition = ss)
    shinyjs::toggleState("sampleSizeMMRM", condition = !ss)
  })

  observeEvent(input$estimateMMRM, {
    raw <- input$estimateMMRM == "delta"
    shinyjs::toggleState("deltaMMRM", condition = raw)
    shinyjs::toggleState("betaMMRM", condition = !raw)
    shinyjs::toggleState("pct.changeMMRM", condition = !raw)
  })

  observeEvent(input$matrixMMRM, {
    shinyjs::toggleState("rhoMMRM", condition = input$matrixMMRM != "general")
  })

  ## Correlation and retention inputs ----
  # Rebuilt whenever the number of visits, rho, or the structure changes
  retention_ui <- function(id, label) {
    k <- req(input$timePoints)
    m <- matrix(1, nrow = k, ncol = 1, dimnames = list(paste0("t", seq_len(k)), NULL))
    tagList(tags$b(label), matrixInput(inputId = id, value = m,
      rows = list(names = TRUE), cols = list(names = FALSE), class = "numeric"))
  }

  cor_ui <- function(id, label) {
    if (input$matrixMMRM == "ar1") return(NULL)
    M <- cor_matrix_value(req(input$timePoints), input$rhoMMRM, input$matrixMMRM)
    tagList(tags$b(label), matrixInput(inputId = id, value = M,
      rows = list(names = TRUE), cols = list(names = TRUE), class = "numeric"))
  }

  output$raMMRMui <- renderUI(retention_ui("ramatrixMMRM", "Retention in group a (ra)"))
  output$rbMMRMui <- renderUI(retention_ui("rbmatrixMMRM", "Retention in group b (rb)"))
  output$RaMMRMui <- renderUI(cor_ui("RamatrixMMRM", "Working correlation matrix (Ra)"))
  output$RbMMRMui <- renderUI(cor_ui("RbmatrixMMRM", "Working correlation matrix (Rb)"))

  mmrm_delta <- reactive({
    if (input$estimateMMRM == "delta") input$deltaMMRM else input$betaMMRM * input$pct.changeMMRM / 100
  })

  mmrm_fun <- reactive({
    k <- input$timePoints
    ra <- as.numeric(input$ramatrixMMRM)
    rb <- as.numeric(input$rbmatrixMMRM)
    validate(
      need(length(ra) == k && length(rb) == k, "Updating retention inputs..."),
      need(check_retention(ra) && check_retention(rb),
        "Retention must be in (0, 1] and nonincreasing over visits."),
      need(isTRUE(mmrm_delta() != 0), "The effect size must be nonzero.")
    )
    args <- list(ra = ra, rb = rb, sigmaa = input$sigmaaMMRM, sigmab = input$sigmabMMRM,
      lambda = input$lambdaMMRM, delta = mmrm_delta(), sig.level = input$alphaMMRM,
      alternative = input$alternativeMMRM)
    if (input$matrixMMRM == "ar1") {
      args$rho <- input$rhoMMRM
      calc <- power.mmrm.ar1
    } else {
      Ra <- input$RamatrixMMRM; Rb <- input$RbmatrixMMRM
      validate(
        need(isTRUE(all(dim(Ra) == k)) && isTRUE(all(dim(Rb) == k)), "Updating correlation inputs..."),
        need(check_cor_matrix(Ra) && check_cor_matrix(Rb),
          "Correlation matrices must be symmetric, positive definite, with ones on the diagonal.")
      )
      args$Ra <- unname(Ra); args$Rb <- unname(Rb)
      calc <- power.mmrm
    }
    function(N = NULL, power = NULL) {
      fit <- do.call(calc, c(args, list(N = N, power = power)))
      list(N = fit$N, power = fit$power)
    }
  })

  ## Output ----
  output$mmrmplot <- renderPlotly({
    f <- mmrm_fun()
    dat <- if (input$analysisTypeMMRM == "Sample size") {
      curve_ss(f, power_grid(input$powerMMRM))
    } else {
      curve_pw(f, n_grid(input$sampleSizeMMRM))
    }
    power_curve_plot(dat, "Power analysis for MMRM")
  })

  output$describeMethodMMRM <- renderText({
    struct <- c(exchangeable = "exchangeable", general = "general (unstructured)",
      ar1 = "AR(1)")[input$matrixMMRM]
    paste0("Sample size/power calculation for a mixed model of repeated measures with ",
      struct, " correlation structure. See Lu, Luo, & Chen (2008) for parameter ",
      "definitions and other details.")
  })

  output$summarySelectionMMRM <- renderTable({
    pct <- input$estimateMMRM != "delta"
    summary_table(
      "Correlation structure" = input$matrixMMRM,
      "Number of time points" = input$timePoints,
      "Type of test" = input$alternativeMMRM,
      "Type I error" = input$alphaMMRM,
      "SD at last visit (a, b)" = paste(input$sigmaaMMRM, input$sigmabMMRM, sep = ", "),
      "Placebo change" = if (pct) input$betaMMRM,
      "Effect size (% of placebo change)" = if (pct) paste0(input$pct.changeMMRM, "%"),
      "Effect size (raw scale)" = mmrm_delta(),
      "Allocation ratio" = input$lambdaMMRM
    )
  })

  # ADNI pilot generator: shared inclusion/exclusion inputs ----
  # The slope tab uses ids with no suffix, the MMRM tab uses suffix "MMRM".
  register_adni_inputs <- function(sfx) {
    id <- function(x) paste0(x, sfx)
    r <- adni_ranges
    slider <- function(out, col, label, step) {
      output[[id(out)]] <- renderUI(sliderInput(id(col), label,
        min = r[[col]][1], max = r[[col]][2], value = r[[col]], step = step))
    }
    slider("selectAge", "AGE", "Age", 1)
    slider("selectCL", "CL.bl", "Amyloid PET (Centiloid)", 1)
    slider("selectPtau217", "PTAU217.bl", "Plasma %p-tau217 (C2N)", 0.1)
    slider("selectAbeta", "ABETA42.bl", "CSF Aβ42 (pg/ml, Elecsys)", 1)
    slider("selectPtau", "PTAU.bl", "CSF pTau181 (pg/ml, Elecsys)", 0.1)
    slider("selectRatio", "PTAU_ABETA42.bl", "CSF pTau181/Aβ42 ratio", 0.001)
    slider("selectMMSE", "MMSE.bl", "MMSE", 1)
    slider("selectCDRSB", "CDRSB.bl", "CDR-SB", 0.5)
    slider("selectLogMem", "LDELTOTAL.bl", "Logical Memory (delayed)", 1)
    output[[id("selectDx")]] <- renderUI(checkboxGroupInput(id("dx"), "Baseline diagnosis",
      choices = adni_dx_levels, selected = adni_dx_levels, inline = TRUE))
    output[[id("selectAmy")]] <- renderUI(checkboxGroupInput(id("amy"), "Amyloid status",
      choices = adni_amy_levels, selected = adni_amy_levels, inline = TRUE))
    output[[id("selectDuration")]] <- renderUI(sliderInput(id("studyDuration"),
      "Study duration (years)", min = 1, max = 5, value = 1.5, step = 0.5))

    # Only selected criteria are active
    controls <- c(setNames(names(r), names(r)), APOE4 = "APOE4", DX.bl = "dx",
      AMYSTAT.bl = "amy")
    observe({
      sel <- input[[id("criteria")]]
      for (nm in names(controls)) {
        shinyjs::toggleState(id(controls[[nm]]), condition = nm %in% sel)
      }
    })

    reactive({
      req(input[[id("studyDuration")]], input[[id("AGE")]])
      sel <- input[[id("criteria")]]
      if ("APOE4" %in% sel) validate(need(length(input[[id("APOE4")]]) > 0,
        "Select at least one APOE4 status."))
      if ("DX.bl" %in% sel) validate(need(length(input[[id("dx")]]) > 0,
        "Select at least one baseline diagnosis."))
      if ("AMYSTAT.bl" %in% sel) validate(need(length(input[[id("amy")]]) > 0,
        "Select at least one amyloid status."))
      crit <- lapply(setNames(names(r), names(r)), function(nm) input[[id(nm)]])
      crit$criteria <- sel
      crit$dx <- input[[id("dx")]]
      crit$amy <- input[[id("amy")]]
      crit$apoe <- input[[id("APOE4")]]
      crit$duration <- input[[id("studyDuration")]]
      adni_filter(adni, crit)
    })
  }

  outcome_label <- function(x) names(adni_outcomes)[adni_outcomes == x]

  # Individual trajectories without participant IDs in the hover text
  spaghetti_plot <- function(dat, y, ylab) {
    p <- ggplot(dat, aes(x = Years.bl, y = .data[[y]], group = RID)) +
      geom_line(alpha = 0.25) + theme_bw() +
      xlab("Years from baseline") + ylab(ylab)
    ggplotly(p, tooltip = c("x", "y"))
  }

  profile_plot <- function(dat, y, ylab) {
    p <- ggplot(dat, aes(x = Years.bl, y = .data[[y]])) +
      geom_point(alpha = 0.25) + geom_smooth() + theme_bw() +
      xlab("Years from baseline") + ylab(ylab)
    ggplotly(p, tooltip = c("x", "y"))
  }

  # ADNI pilot generator: slope model ----
  subdata_all <- register_adni_inputs("")
  subdata <- reactive(adni_pilot(subdata_all(), input$longout))

  observeEvent(input$methodADNI, {
    shinyjs::toggleState("edlandAllocationADNI", condition = input$methodADNI == "edland")
  })

  output$baselineSummary <- renderTable(
    baseline_table(subdata(), input$criteria, input$summaryby),
    sanitize.text.function = function(x) x)

  output$indPlot <- renderPlotly(spaghetti_plot(subdata(), "Y", outcome_label(input$longout)))
  output$plotProfile <- renderPlotly(profile_plot(subdata(), "Y", outcome_label(input$longout)))

  modelFit <- reactive({
    validate(need(sum(table(droplevels(subdata()$RID)) >= 3) >= 10,
      paste("Too few participants have three or more observations to estimate random slopes.",
        "Try a longer study duration (amyloid PET is acquired about every two years).")))
    rhs <- paste(c(input$selectCovariates, "Years.bl + (Years.bl | RID)"), collapse = " + ")
    fit <- tryCatch(lmer(as.formula(paste("Y ~", rhs)), data = subdata()),
      error = function(e) NULL)
    validate(need(!is.null(fit), "The mixed model could not be fitted to the selected ADNI sample."))
    fit
  })

  slope <- reactive(unname(fixef(modelFit())["Years.bl"]))

  adni_t <- reactive(seq(0, input$studyDuration, by = input$timeStepADNI))

  output$modelFitSummary <- renderPrint(summary(modelFit()))

  output$digglePlot <- renderPlotly({
    m1 <- modelFit()
    t <- adni_t()
    method <- input$methodADNI
    f <- function(N = NULL, power = NULL) {
      args <- list(m1, parameter = "Years.bl", beta = slope(), pct.change = input$pchangeADNI / 100, t = t,
        sig.level = input$alphaADNI, alternative = input$alternativeADNI,
        power = power, method = method)
      if (method == "edland") args$lambda <- input$edlandAllocationADNI
      fit <- do.call(lmmpower, args)
      list(N = fit$N, power = fit$power)
    }
    dat <- curve_ss(f, power_grid(input$powerADNI))
    power_curve_plot(dat, paste("Power analysis using", methods[method]))
  })

  output$describeMethodADNI <- renderUI(p(describe_lmm(input$methodADNI),
    "Pilot variance components and placebo slope are estimated from the selected ADNI sample."))

  output$summarySelectionADNI <- renderTable({
    summary_table(
      "Outcome" = outcome_label(input$longout),
      "Method" = methods[input$methodADNI],
      "Type of test" = input$alternativeADNI,
      "Type I error" = input$alphaADNI,
      "Estimated rate of change in placebo group" = round(slope(), 4),
      "Effect size (% of placebo group change)" = paste0(input$pchangeADNI, "%"),
      "Effect size (raw scale)" = round(slope() * input$pchangeADNI / 100, 4),
      "Allocation ratio" = if (input$methodADNI == "edland") input$edlandAllocationADNI else 1,
      "Observation times (years)" = paste(adni_t(), collapse = ", ")
    )
  })

  # ADNI pilot generator: MMRM ----
  subdataMMRM_base <- register_adni_inputs("MMRM")

  # Change from baseline at 6-monthly post-baseline visits up to the study duration
  subdataMMRM <- reactive({
    adni <- adni_pilot(subdataMMRM_base(), input$longoutMMRM) %>%
      mutate(RID = as.character(RID))
    adni <- left_join(
      adni %>% filter(M == 0) %>% select(RID, Y),
      adni %>% filter(M > 0, M %% 6 == 0),
      suffix = c(".bl", ""), by = "RID"
    ) %>%
      mutate(Y.ch = Y - Y.bl) %>%
      filter(!is.na(Y.ch)) %>%
      # Visits with very few participants make the MMRM unestimable
      group_by(M) %>%
      filter(n_distinct(RID) >= 10) %>%
      ungroup()
    validate(need(nrow(adni) > 0, "No follow-up data for the selected sample and outcome."))
    adni %>%
      mutate(
        Yr = factor(M / 12, levels = sort(unique(M / 12))),
        t.index = as.integer(Yr),
        RID = factor(RID))
  })

  endpoint_level <- reactive(as.character(input$studyDurationMMRM))

  output$baselineSummaryMMRM <- renderTable(
    baseline_table(subdataMMRM(), input$criteriaMMRM, input$summarybyMMRM),
    sanitize.text.function = function(x) x)

  modelFitMMRM <- reactive({
    dat <- subdataMMRM()
    validate(need(endpoint_level() %in% levels(dat$Yr),
      "The selected sample has no data at the end of the study duration."))
    multi <- nlevels(dat$Yr) > 1
    if (multi) validate(need(sum(table(dat$RID) >= 2) >= 10,
      paste("Too few participants have more than one follow-up visit to estimate the",
        "correlation between visits. Try a longer study duration (amyloid PET is",
        "acquired about every two years).")))
    # With one post-baseline visit the MMRM reduces to ANCOVA
    cor_struct <- if (multi) switch(input$matrixADNIMMRM,
      exchangeable = corCompSymm(form = ~ t.index | RID),
      general = corSymm(form = ~ t.index | RID),
      ar1 = corAR1(form = ~ t.index | RID))
    rhs <- paste(c(input$selectCovariatesMMRM, "Y.bl", if (multi) "Yr"), collapse = " + ")
    fit <- tryCatch(gls(as.formula(paste("Y.ch ~", rhs)), data = dat, na.action = na.omit,
      correlation = cor_struct, weights = if (multi) varIdent(form = ~ 1 | Yr)),
      error = function(e) NULL)
    validate(need(!is.null(fit), "The MMRM could not be fitted to the selected ADNI sample."))
    fit
  })

  # Model-based mean change at the final visit, averaged over the baseline
  # values and covariates of the selected sample
  changeMMRM <- reactive({
    fit <- modelFitMMRM()
    dat <- subdataMMRM()
    nd <- dat[!duplicated(dat$RID), ]
    nd$Yr <- factor(endpoint_level(), levels = levels(dat$Yr))
    vars <- setdiff(all.vars(formula(fit)), "Y.ch")
    nd <- nd[stats::complete.cases(nd[, vars, drop = FALSE]), ]
    mean(predict(fit, newdata = nd))
  })

  # Residual SD at the final visit
  sigmaaMMRM <- reactive({
    fit <- modelFitMMRM()
    if (is.null(fit$modelStruct$varStruct)) return(fit$sigma)
    w <- coef(fit$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
    unname(fit$sigma * w[endpoint_level()])
  })

  # Full correlation matrix across all post-baseline visits
  corMMRM <- reactive({
    fit <- modelFitMMRM()
    K <- nlevels(subdataMMRM()$Yr)
    if (is.null(fit$modelStruct$corStruct)) return(diag(K))
    C <- full_cor(fit$modelStruct$corStruct, K)
    validate(need(min(eigen(C, symmetric = TRUE, only.values = TRUE)$values) > 1e-8,
      "The estimated correlation matrix is not positive definite. Try another structure or a broader sample."))
    C
  })

  output$modelFitSummaryMMRM <- renderPrint(summary(modelFitMMRM()))

  output$indPlotMMRM <- renderPlotly(spaghetti_plot(subdataMMRM(), "Y.ch",
    paste(outcome_label(input$longoutMMRM), "change from baseline")))
  output$plotProfileMMRM <- renderPlotly(profile_plot(subdataMMRM(), "Y.ch",
    paste(outcome_label(input$longoutMMRM), "change from baseline")))

  output$digglePlotMMRM <- renderPlotly({
    C <- corMMRM()
    K <- nrow(C)
    ra <- seq(1, input$percRetentionA / 100, length.out = K)
    rb <- seq(1, input$percRetentionB / 100, length.out = K)
    delta <- changeMMRM() * input$pchangeADNIMMRM / 100
    sigmaa <- sigmaaMMRM()
    f <- function(N = NULL, power = NULL) {
      fit <- power.mmrm(Ra = C, ra = ra, sigmaa = sigmaa, rb = rb, delta = delta,
        lambda = input$allocationADNIMMRM, sig.level = input$alphaADNIMMRM,
        alternative = input$alternativeADNIMMRM, power = power, N = N)
      list(N = fit$N, power = fit$power)
    }
    dat <- curve_ss(f, power_grid(input$powerADNIMMRM))
    power_curve_plot(dat, "Power analysis for MMRM")
  })

  output$describeMethodADNIMMRM <- renderUI({
    struct <- c(exchangeable = "compound symmetric", general = "unstructured",
      ar1 = "AR(1)")[input$matrixADNIMMRM]
    p(paste0("Sample size/power calculation for a mixed model of repeated measures with ",
      struct, " correlation and visit-specific variances, estimated from the selected ADNI ",
      "sample. See Lu, Luo, & Chen (2008) for parameter definitions and other details."))
  })

  output$summarySelectionADNIMMRM <- renderTable({
    summary_table(
      "Outcome" = outcome_label(input$longoutMMRM),
      "Var-cov structure" = varCov[input$matrixADNIMMRM],
      "Type of test" = input$alternativeADNIMMRM,
      "Type I error" = input$alphaADNIMMRM,
      "Residual standard deviation at last visit" = round(sigmaaMMRM(), 4),
      "Estimated placebo group change at last visit" = round(changeMMRM(), 4),
      "Effect size (raw scale)" = round(changeMMRM() * input$pchangeADNIMMRM / 100, 4),
      "Effect size (% of placebo change)" = paste0(input$pchangeADNIMMRM, "%"),
      "Allocation ratio" = input$allocationADNIMMRM,
      "Percent retention at last visit, group a" = paste0(input$percRetentionA, "%"),
      "Percent retention at last visit, group b" = paste0(input$percRetentionB, "%"),
      "Observation times (years)" = paste(levels(subdataMMRM()$Yr), collapse = ", ")
    )
  })

  # About ----
  output$aboutApp <- renderUI({
    tags$div(
      h3("Sample Size and Power Analysis Dashboard"),
      p("Sample size calculation or power analysis is an important requirement
        when designing a new trial or study. For many non-statisticians, the
        processes involved in performing these types of analyses can be daunting.
        A major hurdle to overcome is the availability of pilot parameters, which
        are required inputs for generating sample size and power outputs."),
      p("This dashboard generates sample size and power calculations for a
        longitudinal study design with two-group comparisons of a continuous
        outcome. It implements the methods of Liu and Liang (1997), Diggle et al
        (2002), Edland (2009), and Lu, Luo, and Chen (2008) using functions in the
        R", tags$code("longpower"), "package. The", tags$code("longpower"),
        "package handles cases where time is treated either as continuous or
        categorical. The former approach uses the linear mixed model with random
        intercept and slope, while the latter leads to the mixed model of repeated
        measures (MMRM) used in many clinical trials."),
      p("The dashboard is in two parts. The first part accepts user inputs to
        generate sample size when time is treated as either continuous or
        categorical. This part assumes that the user already has pilot parameter
        estimates, including effect size and variance. The second part uses the
        same methods, except that pilot parameters are estimated from Alzheimer's
        Disease Neuroimaging Initiative (ADNI) data, based on user-selected
        inclusion and exclusion criteria, primary outcome, study duration, and
        covariates included in the linear mixed model or MMRM. Descriptive
        summaries and plots of the selected sample are also generated."),
      h3("Data"),
      p("Data used in the ADNI-based generator were obtained from the Alzheimer's
        Disease Neuroimaging Initiative (ADNI)",
        tags$a(href = "https://adni.loni.usc.edu", "database"),
        paste0("through the ", adniSource, " R package (built ", adniDate, "). As such, the investigators within the ADNI
        contributed to the design and implementation of ADNI and/or provided data
        but did not participate in the development of this dashboard. A complete
        listing of ADNI investigators can be found at:"),
        tags$a(href = "http://adni.loni.usc.edu/wp-content/uploads/how_to_apply/ADNI_Acknowledgement_List.pdf",
          "Acknowledgement List"),
        ". The ADNI was launched in 2003 as a public-private partnership, led by
        Principal Investigator Michael W. Weiner, MD. The primary goal of ADNI has
        been to test whether serial magnetic resonance imaging (MRI), positron
        emission tomography (PET), other biological markers, and clinical and
        neuropsychological assessment can be combined to measure the progression
        of mild cognitive impairment (MCI) and early Alzheimer's disease (AD)."),
      h3("Packages"),
      tags$ul(
        tags$li("Sample size/power calculations: the",
          tags$a(href = "https://CRAN.R-project.org/package=longpower", "longpower"),
          "package (Iddi and Donohue, 2022,",
          tags$a(href = "https://journal.r-project.org/articles/RJ-2022-022/", "The R Journal"), ")"),
        tags$li("ADNI data: the", tags$a(href = "https://adni.loni.usc.edu", "ADNIMERGE2"), "package"),
        tags$li("Dashboard interface: the",
          tags$a(href = "https://rstudio.github.io/shinydashboard/", "shinydashboard"), "package"),
        tags$li("Visualization: the", tags$a(href = "https://plotly.com/r/", "plotly"), "and",
          tags$a(href = "https://ggplot2.tidyverse.org/", "ggplot2"), "packages"),
        tags$li("Data manipulation: the", tags$a(href = "https://dplyr.tidyverse.org/", "dplyr"), "package")
      ),
      h3("Authors"),
      p("This dashboard was developed by"),
      tags$ul(
        tags$li(tags$strong("Samuel Iddi,"), "PhD, Department of Statistics and Actuarial Science, University of Ghana"),
        tags$li(tags$strong("Michael C. Donohue,"), "PhD, Epstein Family Alzheimer's Therapeutic Research Institute (ATRI), Keck School of Medicine, University of Southern California")
      ),
      h3("Contacts"),
      p("If you have any questions, comments, or suggestions, please email Samuel
        (siddi@aphrc.org) or Michael (mdonohue@usc.edu)."),
      h3("Data version"),
      p(paste0(adniSource, ", built ", adniDate)),
      br()
    )
  })
})
