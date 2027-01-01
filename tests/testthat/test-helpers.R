test_that("retention curves start at 1 and end at the target", {
  t <- seq(0, 2, 0.5)
  for (s in c("linear", "exponential")) {
    r <- retention_at(t, 0.7, s)
    expect_equal(r[1], 1)
    expect_equal(r[length(r)], 0.7)
    expect_true(all(diff(r) <= 0))
  }
  p <- retention.to.pattern(retention_at(t, 0.7, "linear"))
  expect_equal(sum(p), 1)
})

test_that("displayed code reproduces the computed sample size", {
  t <- seq(0, 1.5, 0.5)
  for (m in names(methods)) {
    spec <- lmm_spec(m, delta = 1.5, t = t, sig2.i = 55, sig2.s = 22, cov.s.i = 29,
      sig2.e = 10, lambda = 1.5, retention = if (m == "edland") retention_at(t, 0.8),
      sig.level = 0.05, alternative = "two.sided")
    N <- lmm_fun(spec)(power = 0.8)$N
    res <- eval(parse(text = lmm_code(spec)))
    expect_equal(res$N, N, tolerance = 1e-3, info = m)
  }
})

test_that("lmm_spec matches lmmpower on a fitted model", {
  set.seed(1)
  d <- expand.grid(id = 1:200, t = seq(0, 2, 0.5))
  b <- MASS::mvrnorm(200, c(0, 0), matrix(c(4, 0.5, 0.5, 1), 2))
  d$y <- 1 + b[d$id, 1] + (0.8 + b[d$id, 2]) * d$t + rnorm(nrow(d))
  fit <- lmer(y ~ t + (t | id), data = d)
  vc <- VarCorr(fit)$id
  for (m in c("diggle", "edland")) {
    spec <- lmm_spec(m, delta = 0.5 * fixef(fit)[["t"]], t = seq(0, 2, 0.5),
      sig2.i = vc[1, 1], sig2.s = vc[2, 2], cov.s.i = vc[1, 2], sig2.e = sigma(fit)^2,
      sig.level = 0.05, alternative = "two.sided")
    ours <- lmm_fun(spec)(power = 0.8)$N
    theirs <- lmmpower(fit, parameter = "t", pct.change = 0.5, t = seq(0, 2, 0.5),
      power = 0.8, method = m)$N
    expect_equal(ours, theirs, tolerance = 1e-4, info = m)
  }
})

test_that("confidence band brackets the estimate", {
  f <- function(d) lmm_fun(lmm_spec("diggle", delta = d, t = seq(0, 1.5, 0.5), sig2.i = 55,
    sig2.s = 22, cov.s.i = 29, sig2.e = 10, sig.level = 0.05, alternative = "two.sided"))
  cv <- curve_ss_ci(f(1.5), f(1), f(2), 50:95)
  expect_true(all(cv$N_sens_low <= cv$N & cv$N <= cv$N_sens_high))
  expect_true(all(is.na(curve_ss_ci(f(1.5), f(1), NULL, 50:95)$N_sens_high)))
})

test_that("group sizes follow the allocation ratio and cover the total", {
  expect_equal(group_sizes(100, 1), c(50, 50))
  expect_equal(group_sizes(141.28, 2), c(95, 48))
  expect_true(all(is.na(group_sizes(NA, 1))))
})
