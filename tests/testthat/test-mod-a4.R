# A4/LEARN pages. With the synthetic fixture these run anywhere; with a real
# pilot file (POWER_A4LEARN_DATA) assertions stay TRUE/FALSE only.
skip_if_not(a4_available, "A4/LEARN pilot file not available")

a4_crit <- function(...) modifyList(c(setNames(a4_ranges, paste0("crit-", names(a4_ranges))),
  list(`crit-population` = "A4", `crit-solanezumab` = "exclude", `crit-extension` = FALSE,
    `crit-duration` = min(4, a4_max_years), `crit-criteria` = character(),
    `crit-SEX` = a4_sex_levels, `crit-APOE4` = c("Carrier", "Non-carrier"))), list(...))

base_crit <- function(...) modifyList(list(population = "A4", solanezumab = FALSE,
  extension = FALSE, duration = a4_max_years, criteria = character()), list(...))

test_that("population, treatment and phase rules select the intended records", {
  expect_true(all(a4learn$cdr_global_bl == 0))
  d <- a4_filter(a4learn, base_crit())
  expect_true(all(d$cohort == "A4") && all(d$arm == "Placebo") && all(d$phase == "original"))
  d <- a4_filter(a4learn, base_crit(population = "LEARN"))
  expect_true(all(d$cohort == "LEARN") && all(d$arm == "LEARN"))
  d <- a4_filter(a4learn, base_crit(population = "both"))
  expect_true(setequal(unique(as.character(d$cohort)), c("A4", "LEARN")))
  expect_false(any(d$arm == "Solanezumab"))
  # A4 extension cannot leak in through original placebo assignment
  d <- a4_filter(a4learn, base_crit(extension = TRUE))
  expect_true(all(d$phase == "original"))
  d <- a4_filter(a4learn, base_crit(population = "both", extension = TRUE))
  expect_true(all(d$phase == "original" | d$cohort == "LEARN"))
  d <- a4_filter(a4learn, base_crit(population = "LEARN", extension = TRUE))
  if (a4_has_extension) expect_true(any(d$phase == "extension"))
  expect_identical(a4_extension_scope("A4", FALSE), "none")
  expect_identical(a4_extension_scope("both", FALSE), "LEARN")
  expect_identical(a4_extension_scope("both", TRUE), "both")
  d <- a4_filter(a4learn, base_crit(extension = TRUE, solanezumab = TRUE))
  expect_true(any(d$arm == "Solanezumab"))
  if (a4_has_extension) expect_true(any(d$phase == "extension"))
  # Duration limits follow-up; baseline rows are kept
  d <- a4_filter(a4learn, base_crit(duration = 1))
  expect_true(all(d$is_bl | d$nominal_years <= 1.125))
  # Narrowed criterion excludes missing values
  d <- a4_filter(a4learn, base_crit(criteria = "APOE4", apoe = "Carrier"))
  expect_true(all(d$APOE4 %in% 1))
  expect_true(all(diff(attr(d, "counts")) <= 0))
})

test_that("biomarker criteria select across A4 and LEARN", {
  for (v in a4_markers) {
    expect_true(v %in% a4_criteria)
    r <- a4_ranges[[v]]
    cut <- stats::median(a4learn[[v]], na.rm = TRUE)
    crit <- base_crit(population = "both", criteria = v)
    crit[[v]] <- c(cut, r[2])
    d <- a4_filter(a4learn, crit)
    expect_true(all(!is.na(d[[v]]) & d[[v]] >= cut), info = v)
    # Full range keeps participants with a missing value
    crit[[v]] <- r
    expect_equal(length(unique(a4_filter(a4learn, crit)$id)),
      length(unique(a4_filter(a4learn, base_crit(population = "both"))$id)), info = v)
  }
  # Thresholds on two markers combine; a low Centiloid cut reaches LEARN
  crit <- base_crit(population = "both", criteria = c("CL.bl", a4_markers[2]))
  crit$CL.bl <- c(stats::quantile(a4learn$CL.bl[a4learn$cohort == "LEARN"], 0.5, na.rm = TRUE),
    a4_ranges$CL.bl[2])
  crit[[a4_markers[2]]] <- a4_ranges[[a4_markers[2]]]
  d <- a4_filter(a4learn, crit)
  expect_true(all(c("A4", "LEARN") %in% d$cohort))
})

test_that("A4/LEARN pages run with a pooled p-tau217 selection", {
  testServer(a4_mmrm_server, {
    v <- a4_markers[2]
    inp <- a4_crit(`crit-population` = "both", `crit-criteria` = v)
    inp[[paste0("crit-", v)]] <- unname(c(stats::quantile(a4learn[[v]], 0.3, na.rm = TRUE),
      a4_ranges[[v]][2]))
    do.call(session$setInputs, c(inp,
      list(outcome = "PACC", covariates = NULL, structure = "exchangeable", pchange = 30,
        power = c(50, 95), lambda = 1, alpha = 0.05, alternative = "two.sided",
        retentionA = 80, retentionB = 80, shape = "linear", summaryby = "cohort")))
    settle(session)
    expect_true(renders(output$n80))
    expect_true(all(!is.na(pilot()[[v]])))
  })
})

test_that("change data exclude baseline responses and sparse visits", {
  p <- a4_pilot(a4_filter(a4learn, base_crit()), "PACC")
  cd <- a4_change_data(p)
  expect_false(any(cd$is_bl))
  expect_true(all(table(droplevels(cd$visit)[!duplicated(paste(cd$pid, cd$visit))]) >= adni_min_n))
  expect_false(is.unsorted(attr(cd, "visit_years")))
  # Plots must build through plotly (a 1-d array time column used to break ribbons)
  expect_true(is.numeric(cd$vyears) && is.null(dim(cd$vyears)))
  for (y in c("Y.ch")) {
    expect_true(renders(plotly::plotly_build(mean_plot(cd, y, "PACC"))))
    expect_true(renders(plotly::plotly_build(count_plot(cd, y))))
  }
})

test_that("A4/LEARN slope page: methods, code, solanezumab sensitivity", {
  testServer(a4_slope_server, {
    do.call(session$setInputs, c(a4_crit(), list(outcome = "PACC", covariates = NULL,
      method = "diggle", pchange = 30, power = c(50, 95), timeStep = 0.5, alpha = 0.05,
      alternative = "two.sided", lambda = 1, retention = 80, shape = "linear",
      summaryby = "cohort")))
    settle(session)
    for (m in names(methods)) {
      session$setInputs(method = m)
      expect_true(renders(output$n80), info = m)
      res <- eval(parse(text = output$code))
      expect_true(isTRUE(all.equal(res$N, f()(power = 0.8)$N, tolerance = 1e-3)), info = m)
    }
    expect_true(pars()$beta < 0)  # PACC declines
    expect_false(adjust_sol())
    session$setInputs(`crit-solanezumab` = "include", covariates = "SEX")
    settle(session)
    expect_true(adjust_sol())
    expect_true("years:sol" %in% names(lme4::fixef(fit())))
    expect_true(grepl("treatment-influenced", paste(unlist(output$selection), collapse = " ")))
    session$setInputs(`crit-population` = "both")
    settle(session)
    expect_true(grepl("empirical mixture", paste(unlist(output$selection), collapse = " ")))
    expect_true(renders(output$baseline))
  })
})

test_that("A4/LEARN MMRM page: structures, code, refits only when needed", {
  n_fit <- 0
  orig <- fit_pilot_mmrm
  assign("fit_pilot_mmrm", function(...) { n_fit <<- n_fit + 1; orig(...) }, envir = globalenv())
  on.exit(assign("fit_pilot_mmrm", orig, envir = globalenv()))
  testServer(a4_mmrm_server, {
    do.call(session$setInputs, c(a4_crit(), list(outcome = "PACC", covariates = NULL,
      structure = "exchangeable", pchange = 30, power = c(50, 95), lambda = 1,
      alpha = 0.05, alternative = "two.sided", retentionA = 80, retentionB = 80,
      shape = "linear", summaryby = "cohort")))
    settle(session)
    for (s in names(varCov)) {
      session$setInputs(structure = s)
      expect_true(renders(output$n80), info = s)
      expect_true(fit()$converged, info = s)
      res <- eval(parse(text = output$code))
      expect_true(isTRUE(all.equal(res$N, f()(power = 0.8)$N, tolerance = 1e-3)), info = s)
    }
    expect_true(change()$est < 0 && is.finite(change()$se))
    # Design-only changes reuse the pilot fit
    before <- n_fit
    session$setInputs(pchange = 50, lambda = 2, retentionA = 70, alpha = 0.01,
      power = c(60, 90))
    expect_true(renders(output$n80))
    expect_identical(n_fit, before)
    # Model or population changes refit
    session$setInputs(covariates = "AGE")
    expect_true(renders(output$n80))
    expect_true(n_fit > before)
    # Lower retention needs more participants
    session$setInputs(retentionA = 90, retentionB = 90); n_hi <- n_for_power(f(), 0.8)
    session$setInputs(retentionA = 50, retentionB = 50); n_lo <- n_for_power(f(), 0.8)
    expect_true(n_lo > n_hi)
    # Solanezumab included: untreated reference with visit-by-treatment terms
    session$setInputs(`crit-solanezumab` = "include")
    settle(session)
    expect_true(any(grepl(":sol", names(coef(fit()$fit)))))
    expect_true(renders(output$n80))
    # Model summary has no residual or individual-level output
    expect_false(grepl("Residuals|Min|Max", paste(output$modelFit)))
  })
})
