lmm_inputs <- list(analysisType = "ss", power = c(50, 95), sampleSize = c(100, 1000),
  method = "diggle", alpha = 0.05, alternative = "two.sided", startTime = 0, endTime = 1.5,
  timeStep = 0.5, estimate = "delta", delta = 1.5, beta = 0.5, pct.change = 30,
  sig2.i = 55, sig2.s = 22, cov.s.i = 29, sig2.e = 10, lambda = 1, retention = 80,
  shape = "linear")

test_that("LMM tab computes curves, headline N, code and CSV", {
  testServer(lmm_server, {
    do.call(session$setInputs, lmm_inputs)
    for (m in names(methods)) {
      session$setInputs(method = m)
      expect_true(renders(output$curve), info = m)
      expect_true(is.finite(n_for_power(f(), 0.8)), info = m)
    }
    expect_true(grepl("edland.linear.power", output$code))
    session$setInputs(lambda = 2)
    expect_true(grepl("^Group 1: .*group 2: ", output$n80groups))
    expect_true(file.exists(output$download))
    session$setInputs(analysisType = "power")
    expect_true(nrow(curve()) > 0)
    expect_true(renders(output$summary))
  })
})

test_that("Edland dropout increases the sample size", {
  testServer(lmm_server, {
    do.call(session$setInputs, lmm_inputs)
    session$setInputs(method = "edland", retention = 100)
    n_full <- n_for_power(f(), 0.8)
    session$setInputs(retention = 60)
    expect_gt(n_for_power(f(), 0.8), n_full)
  })
})

test_that("MMRM tab handles each correlation structure", {
  testServer(mmrm_server, {
    k <- 4
    session$setInputs(analysisType = "ss", power = c(50, 95), sampleSize = c(50, 500),
      lambda = 1, alpha = 0.05, alternative = "two.sided", estimate = "delta",
      delta = 0.5, beta = 0.5, pct.change = 30, sigmaa = 1, sigmab = 1, timePoints = k,
      rho = 0.25, structure = "exchangeable", ra = matrix(seq(1, 0.8, length.out = k)),
      rb = matrix(seq(1, 0.8, length.out = k)))
    for (st in c("exchangeable", "general", "ar1")) {
      M <- cor_matrix_value(k, 0.25, st)
      session$setInputs(structure = st, Ra = M, Rb = M)
      expect_true(renders(output$curve), info = st)
      expect_true(is.finite(n_for_power(f(), 0.9)), info = st)
      res <- eval(parse(text = output$code))
      expect_equal(res$N, f()(power = 0.8)$N, tolerance = 1e-3, info = st)
    }
  })
})
