# Assertions here are TRUE/FALSE only, so failures cannot print participant data.
skip_if_not(adni_available, "adni.rdata not available")

full_crit <- function() c(setNames(adni_ranges, paste0("crit-", names(adni_ranges))),
  list(`crit-criteria` = unname(adni_criteria), `crit-dx` = adni_dx_levels,
    `crit-cdr` = adni_cdr_levels, `crit-amy` = adni_amy_levels, `crit-APOE4` = c("Positive", "Negative"),
    `crit-duration` = 1.5, `crit-preset` = names(adni_presets)[1]))

small_count <- function(tb) any(grepl("^[0-9] \\(", unlist(tb[, -(1:2)])))

test_that("ADNI slope tab: methods, outcomes, CI band, code", {
  testServer(adni_slope_server, {
    do.call(session$setInputs, c(full_crit(), list(outcome = "CDRSB", covariates = NULL,
      method = "diggle", pchange = 50, power = c(50, 95), timeStep = 0.5, alpha = 0.05,
      alternative = "two.sided", lambda = 1, retention = 80, shape = "linear",
      summaryby = "DX.bl")))
    settle(session)
    for (m in names(methods)) {
      session$setInputs(method = m)
      expect_true(renders(output$curve), info = m)
      cv <- curve()
      expect_true(all(cv$N_sens_low <= cv$N + 1e-6 & cv$N <= cv$N_sens_high + 1e-6), info = m)
      res <- eval(parse(text = output$code))
      expect_true(isTRUE(all.equal(res$N, f()(power = 0.8)$N, tolerance = 1e-3)), info = m)
    }
    for (o in adni_outcomes) {
      session$setInputs(outcome = o, `crit-duration` = if (o == "CL") 4 else 1.5)
      settle(session)
      expect_true(renders(output$n80), info = o)
    }
    session$setInputs(outcome = "CL", `crit-duration` = 2)
    settle(session)
    expect_true(grepl("three or more", err_msg(fit())))
    session$setInputs(outcome = "CDRSB", `crit-duration` = 1.5, covariates = c("AGE", "PTGENDER"))
    settle(session)
    expect_true(renders(output$curve))
    expect_true(file.exists(output$download))
    expect_true(identical(names(utils::read.csv(output$download)), c("power", "N", "N_sens_low", "N_sens_high")))
  })
})

test_that("ADNI presets and filters restrict the sample", {
  testServer(adni_slope_server, {
    do.call(session$setInputs, c(full_crit(), list(outcome = "CDRSB", covariates = NULL,
      method = "diggle", pchange = 50, power = c(50, 95), timeStep = 0.5, alpha = 0.05,
      alternative = "two.sided", lambda = 1, retention = 80, shape = "linear",
      summaryby = "DX.bl")))
    settle(session)
    n_all <- length(unique(pilot()$RID))
    # Presets update inputs on the client; emulate the resulting values
    session$setInputs(`crit-dx` = "MCI", `crit-amy` = "Elevated")
    settle(session)
    d <- pilot()
    expect_true(all(d$DX.bl == "MCI" & d$AMYSTAT.bl == "Elevated"))
    expect_true(length(unique(d$RID)) < n_all)
    session$setInputs(`crit-dx` = adni_dx_levels, `crit-cdr` = "0")
    settle(session)
    expect_true(all(pilot()$CDGLOBAL.bl == "0"))
    session$setInputs(`crit-cdr` = adni_cdr_levels)
    session$setInputs(`crit-CL.bl` = c(20, adni_ranges$CL.bl[2]))
    settle(session)
    expect_true(all(!is.na(pilot()$CL.bl) & pilot()$CL.bl >= 20))
    session$setInputs(`crit-AGE` = rep(adni_ranges$AGE[2], 2))
    settle(session)
    expect_true(grepl("Fewer than|No follow-up", err_msg(pilot())))
  })
})

test_that("ADNI outputs show only aggregates", {
  testServer(adni_slope_server, {
    do.call(session$setInputs, c(full_crit(), list(outcome = "CDRSB", covariates = NULL,
      method = "diggle", pchange = 50, power = c(50, 95), timeStep = 0.5, alpha = 0.05,
      alternative = "two.sided", lambda = 1, retention = 80, shape = "linear",
      summaryby = "DX.bl")))
    settle(session)
    for (by in summaryby_choices) {
      tb <- baseline_table(pilot(), unname(adni_criteria), by)
      expect_false(small_count(tb), info = by)
      expect_false(any(grepl("^<", tb[1, -(1:2)])), info = by)
    }
    expect_false(any(grepl("ange|Min|Max", baseline_table(pilot(), unname(adni_criteria), "DX.bl")$Statistic)))
    expect_true(min(visit_summary(pilot(), "Y")$n) >= adni_min_n)
    expect_false(any(grepl("Scaled residuals|Max", output$modelFit)))
    expect_true(renders(output$meanPlot) && renders(output$baseline))
  })
})

test_that("ADNI MMRM tab: structures, dropout, CI band, code", {
  testServer(adni_mmrm_server, {
    do.call(session$setInputs, c(full_crit(), list(outcome = "CDRSB", covariates = NULL,
      structure = "exchangeable", pchange = 50, power = c(50, 95), lambda = 1, alpha = 0.05,
      alternative = "two.sided", retentionA = 80, retentionB = 80, shape = "linear",
      summaryby = "DX.bl")))
    settle(session)
    for (st in names(varCov)) {
      session$setInputs(structure = st)
      expect_true(renders(output$curve), info = st)
      expect_true(is.finite(change()$se), info = st)
      res <- eval(parse(text = output$code))
      expect_true(isTRUE(all.equal(res$N, f()(power = 0.8)$N, tolerance = 1e-3)), info = st)
    }
    session$setInputs(structure = "exchangeable", retentionA = 100, retentionB = 100)
    n_full <- n_for_power(f(), 0.8)
    session$setInputs(retentionA = 60, retentionB = 60, shape = "exponential")
    expect_true(n_for_power(f(), 0.8) > n_full)
    session$setInputs(covariates = c("AGE", "PTGENDER"))
    expect_true(renders(output$curve) && is.finite(change()$se))
    for (o in adni_outcomes) {
      session$setInputs(outcome = o, `crit-duration` = if (o == "CL") 5 else 1.5,
        covariates = NULL)
      settle(session)
      expect_true(renders(output$n80), info = o)
    }
    expect_false(any(grepl("Standardized residuals|Max", output$modelFit)))
  })
})
