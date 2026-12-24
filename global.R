library(shiny)
library(shinydashboard)
library(shinyjs)
library(shinyalert)
library(shinyMatrix)
library(shinyWidgets)
library(plotly)
library(ggplot2)
library(dplyr)
library(longpower)
library(lme4)
library(nlme)
library(arsenal)

# ADNI data ----
# Built offline (see data-raw/ once ADNIMERGE2 support is added). The path can
# be overridden with the POWER_ADNI_DATA environment variable.
# Provides `adnimerge` (long format) and `adniDate`.
load(Sys.getenv("POWER_ADNI_DATA", "ADNIMERGE.rdata"))

# Labels ----
methods <- c(
  liuliang = "Liu and Liang (1997)",
  diggle = "Diggle et al (2002)",
  edland = "Edland (2009)"
)

varCov <- c(
  exchangeable = "Compound symmetric, heterogeneous",
  general = "Unstructured, heterogeneous",
  ar1 = "AR1, heterogeneous"
)

# Grids ----
# Power grid (in %) for sample size curves
power_grid <- function(rng) seq(rng[1], rng[2], by = 1)

# Total sample size grid for power curves; about 100 points is plenty for a
# smooth curve and avoids thousands of longpower calls.
n_grid <- function(rng, len = 100) {
  unique(round(seq(max(rng[1], 4), max(rng[2], 5), length.out = len)))
}

# Power curves ----
# `f` is a function(N = NULL, power = NULL) returning a list with `N` (total
# sample size) and `power`. Points where longpower fails are dropped rather
# than failing the whole curve.
safe_point <- function(expr) tryCatch(expr, error = function(e) NA_real_)

curve_ss <- function(f, power_pct) {
  N <- vapply(power_pct, function(p) safe_point(f(power = p / 100)$N), numeric(1))
  dat <- data.frame(N = N, power = power_pct)
  dat[is.finite(dat$N), ]
}

curve_pw <- function(f, Ns) {
  pw <- vapply(Ns, function(n) safe_point(f(N = n)$power), numeric(1))
  dat <- data.frame(N = Ns, power = 100 * pw)
  dat[is.finite(dat$power), ]
}

power_curve_plot <- function(dat, title) {
  validate(need(nrow(dat) > 0,
    "longpower could not compute any point on this curve. Check the inputs."))
  plot_ly(data = dat, x = ~N, y = ~power, type = "scatter", mode = "lines") %>%
    layout(title = title,
      xaxis = list(title = "Total sample size (N)"),
      yaxis = list(title = "Power (%)"))
}

# Two-column summary table; NULL entries are dropped
summary_table <- function(...) {
  x <- Filter(Negate(is.null), list(...))
  data.frame(Summary = names(x),
    Value = vapply(x, function(v) as.character(unname(v))[1], character(1)),
    row.names = NULL)
}

# Linear mixed model (slope) calculations ----
# Returns list(N = total sample size, power = power) for one design point.
lmm_calc <- function(method, delta, t, R, sig2.i, sig2.s, cov.s.i, sig2.e,
  lambda = 1, sig.level, alternative, N = NULL, power = NULL) {
  if (method == "diggle") {
    # Equal allocation; n is per group
    fit <- diggle.linear.power(n = if (!is.null(N)) N / 2, delta = delta, t = t,
      R = R, sig.level = sig.level, power = power, alternative = alternative)
  } else if (method == "liuliang") {
    nt <- length(t)
    u <- list(u1 = t, u2 = rep(0, nt))
    v <- list(v1 = cbind(1, 1, t), v2 = cbind(1, 0, t))
    fit <- liu.liang.linear.power(N = N, delta = delta, u = u, v = v, R = R,
      sig.level = sig.level, power = power, alternative = alternative)
  } else if (method == "edland") {
    # n is group 1; lambda = n1/n2
    fit <- edland.linear.power(n = if (!is.null(N)) N * lambda / (1 + lambda),
      delta = delta, t = t, lambda = lambda, sig2.int = sig2.i, sig2.s = sig2.s,
      sig.b0b1 = cov.s.i, sig2.e = sig2.e, sig.level = sig.level, power = power,
      alternative = alternative)
  }
  list(N = fit$N, power = fit$power)
}

describe_lmm <- function(method) {
  switch(method,
    diggle = "Sample size/power for the difference in mean slopes between two
      equally allocated groups, using the covariance matrix implied by the random
      intercept and slope model. See Diggle et al (2002) for details.",
    liuliang = "Sample size/power for a linear mixed model using the
      generalized estimating equation approach of Liu and Liang (1997). See the
      longpower package vignette for details.",
    edland = "Sample size/power for the difference in mean slopes from a linear
      mixed model with random intercepts and slopes, allowing unequal allocation
      (lambda = n1/n2). With complete follow-up only the slope and residual
      variances affect the result. See Edland (2009) for details.")
}

# ADNI helpers ----
# Slider limits computed once from the data
rng_of <- function(x, digits = 0) {
  x <- suppressWarnings(as.numeric(x))
  c(floor(min(x, na.rm = TRUE) * 10^digits) / 10^digits,
    ceiling(max(x, na.rm = TRUE) * 10^digits) / 10^digits)
}

adni_ranges <- list(
  AGE = rng_of(adnimerge$AGE),
  ABETA.bl = rng_of(adnimerge$ABETA.bl),
  TAU.bl = rng_of(adnimerge$TAU.bl),
  RATIO = rng_of(adnimerge$TAU.bl / adnimerge$ABETA.bl, 2),
  AV45.bl = rng_of(adnimerge$AV45.bl, 2),
  LDELTOTAL.bl = rng_of(adnimerge$LDELTOTAL.bl),
  MMSE.bl = rng_of(adnimerge$MMSE.bl),
  CDRSB.bl = rng_of(adnimerge$CDRSB.bl, 1)
)

adni_dx_levels <- levels(adnimerge$DX.bl)

# Keep x within rng. If the slider still covers the full data range the
# criterion is inactive and participants with missing values are kept;
# otherwise they are excluded (a restriction requires a known value).
in_range <- function(x, rng, full) {
  if (is.null(rng) || (rng[1] <= full[1] && rng[2] >= full[2])) {
    return(rep(TRUE, length(x)))
  }
  !is.na(x) & x >= rng[1] & x <= rng[2]
}

# Apply inclusion/exclusion criteria. `crit` is a list with elements
# criteria, age, abeta, tau, ratio, av45, logmem, mmse, cdrsb, dx, apoe,
# duration (years).
adni_filter <- function(data, crit) {
  sel <- crit$criteria
  data <- data %>%
    filter(M <= crit$duration * 12,
      is.na(Years.bl) | Years.bl <= crit$duration + 0.25)
  keep <- rep(TRUE, nrow(data))
  ratio <- data$TAU.bl / data$ABETA.bl
  checks <- list(
    AGE = list(data$AGE, crit$age),
    ABETA.bl = list(data$ABETA.bl, crit$abeta),
    TAU.bl = list(data$TAU.bl, crit$tau),
    "TAU/ABETA" = list(ratio, crit$ratio, adni_ranges$RATIO),
    AV45.bl = list(data$AV45.bl, crit$av45),
    LDELTOTAL.bl = list(data$LDELTOTAL.bl, crit$logmem),
    MMSE.bl = list(data$MMSE.bl, crit$mmse),
    CDRSB.bl = list(data$CDRSB.bl, crit$cdrsb)
  )
  for (nm in intersect(names(checks), sel)) {
    ck <- checks[[nm]]
    full <- if (length(ck) == 3) ck[[3]] else adni_ranges[[nm]]
    keep <- keep & in_range(ck[[1]], ck[[2]], full)
  }
  if ("DX.bl" %in% sel && !setequal(crit$dx, adni_dx_levels)) {
    keep <- keep & data$DX.bl %in% crit$dx
  }
  if ("APOE4" %in% sel && length(crit$apoe) == 1) {
    keep <- keep & if (crit$apoe == "Positive") data$APOE4 %in% 1:2 else data$APOE4 %in% 0
  }
  data[keep, ] %>% mutate(RID = factor(RID))
}

# Baseline summary table via arsenal::tableby
baseline_table <- function(dat, criteria, by) {
  a <- setdiff(criteria, "")
  validate(need(length(a) > 0, "Select at least one inclusion/exclusion criterion to summarize."))
  dat <- dat[!duplicated(dat$RID), ]
  if ("TAU/ABETA" %in% a) {
    dat$TAU_ABETA <- dat$TAU.bl / dat$ABETA.bl
    a[a == "TAU/ABETA"] <- "TAU_ABETA"
  }
  if ("APOE4" %in% a) {
    dat$APOE4 <- factor(ifelse(dat$APOE4 %in% 1:2, "Positive",
      ifelse(dat$APOE4 %in% 0, "Negative", NA)))
  }
  tbl <- arsenal::tableby(as.formula(paste(by, "~", paste(a, collapse = "+"))),
    data = dat,
    numeric.stats = c("N", "Nmiss", "range", "meansd", "medianq1q3"),
    cat.stats = c("N", "Nmiss", "countpct"),
    digits = 1)
  as.data.frame(summary(tbl, text = "html"))
}

# Correlation matrix input for the MMRM tab
cor_matrix_value <- function(k, rho, structure) {
  nm <- paste0("t", seq_len(k))
  M <- if (structure == "exchangeable") matrix(rho, k, k) else matrix(0, k, k)
  diag(M) <- 1
  dimnames(M) <- list(nm, nm)
  M
}

check_cor_matrix <- function(M) {
  is.matrix(M) && all(is.finite(M)) && isSymmetric(unname(M)) &&
    all(diag(M) == 1) && min(eigen(M, symmetric = TRUE, only.values = TRUE)$values) > 0
}

# Full K x K correlation matrix from a fitted gls correlation structure.
# (corMatrix(..., covariate = 1:K) does not return the fitted matrix for corSymm.)
full_cor <- function(cs, K) {
  p <- coef(cs, unconstrained = FALSE)
  if (inherits(cs, "corSymm")) {
    M <- diag(K)
    M[lower.tri(M)] <- p
    M[upper.tri(M)] <- t(M)[upper.tri(M)]
  } else if (inherits(cs, "corAR1") || (inherits(cs, "corARMA") && length(p) == 1)) {
    M <- p^abs(outer(seq_len(K), seq_len(K), "-"))
  } else if (inherits(cs, "corCompSymm")) {
    M <- matrix(p, K, K)
    diag(M) <- 1
  } else {
    stop("Unsupported correlation structure")
  }
  M
}

check_retention <- function(r) {
  all(is.finite(r)) && all(r > 0 & r <= 1) && all(diff(r) <= 0)
}
