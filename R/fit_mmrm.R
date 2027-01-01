# Shared mmrm fitting layer for repeated-measures pilot estimates ----
#
# Used by every study section (ADNI, A4/LEARN). The power calculation itself
# stays in longpower; this file only fits the pilot model and extracts the
# quantities power.mmrm() needs: the residual (outcome) covariance by visit
# and a model-based mean change at the final visit with its standard error.
#
# Covariance mapping from the previous nlme::gls() specification:
#   corCompSymm + varIdent(~ 1 | visit)  ->  csh(visit | id)
#   corSymm     + varIdent(~ 1 | visit)  ->  us(visit | id)
#   corAR1      + varIdent(~ 1 | visit)  ->  ar1h(visit | id)
#   corARMA(p = K - 1) + varIdent        ->  toeph(visit | id)
# gls() has no Toeplitz class; an AR(K - 1) correlation over K visits is a
# general stationary correlation by lag, i.e. Toeplitz, which is how the A4
# primary analysis approximated it. toeph() fits it directly.
# All fits use REML, as gls() did by default.

mmrm_cov_term <- c(exchangeable = "csh", general = "us", ar1 = "ar1h", toeplitz = "toeph")

# Structures whose correlation depends on the lag between visit indices, so
# they assume equally spaced visits.
lag_structures <- c("ar1", "toeplitz")

# Fit a pilot MMRM.
#   data       one row per participant x post-baseline visit
#   response   response column (change from baseline)
#   covariates fixed-effect columns besides visit (e.g. baseline value, age)
#   visit, id  factor columns for the visit and participant
#   structure  one of names(mmrm_cov_term)
#   extra_terms additional fixed terms with visit, e.g. "visit:sol", whose
#              columns are listed in extra_vars
# Returns a list: fit, fixed (formula without the covariance term), visits,
# Sigma (residual covariance, visits x visits), sd, corr, n_id, n_obs,
# converged, seconds. Errors are returned as list(error = message), never as a
# silent fallback to another model.
fit_pilot_mmrm <- function(data, response, covariates, visit, id, structure,
    extra_terms = character(), extra_vars = character()) {
  structure <- match.arg(structure, names(mmrm_cov_term))
  data[[visit]] <- droplevels(factor(data[[visit]]))
  data[[id]] <- droplevels(factor(data[[id]]))
  multi <- nlevels(data[[visit]]) > 1
  rhs <- c(covariates, if (multi) c(visit, extra_terms) else extra_vars)
  if (!length(rhs)) rhs <- "1"
  fixed <- stats::as.formula(paste(response, "~", paste(rhs, collapse = " + ")))
  # With one post-baseline visit every structure reduces to a single variance
  # (an ANCOVA); us() is used because it is defined for one visit.
  cov_term <- paste0(if (multi) mmrm_cov_term[[structure]] else "us",
    "(", visit, " | ", id, ")")
  full <- stats::as.formula(paste(deparse(fixed, width.cutoff = 500L), "+", cov_term))
  vars <- unique(c(response, covariates, extra_vars, visit, id))
  data <- data[stats::complete.cases(data[, vars, drop = FALSE]), vars, drop = FALSE]
  for (v in setdiff(covariates, response)) {
    if (is.factor(data[[v]]) || is.character(data[[v]])) {
      data[[v]] <- droplevels(factor(data[[v]]))
      if (nlevels(data[[v]]) < 2) return(list(error = paste0("The covariate ", v,
        " has only one level in the selected sample. Remove it from the model.")))
    } else if (length(unique(data[[v]])) < 2) {
      return(list(error = paste0("The covariate ", v,
        " is constant in the selected sample. Remove it from the model.")))
    }
  }
  if (length(unique(data[[response]])) < 2) {
    return(list(error = "The outcome change is constant in the selected sample."))
  }
  t0 <- proc.time()[["elapsed"]]
  # Same model; if the default starting values fail, retry from empirical
  # starting values before reporting a failure.
  fit_with <- function(start) tryCatch(suppressWarnings(mmrm::mmrm(full, data = data,
    reml = TRUE, control = mmrm::mmrm_control(method = "Satterthwaite", start = start))),
    error = function(e) e)
  fit <- fit_with(mmrm::std_start)
  if (inherits(fit, "error")) fit <- fit_with(mmrm::emp_start)
  secs <- proc.time()[["elapsed"]] - t0
  if (inherits(fit, "error")) return(list(error = paste(
    "The repeated-measures model could not be fitted to the selected sample",
    "(optimization failed). Try another covariance structure, fewer covariates,",
    "or a broader sample.")))
  visits <- levels(data[[visit]])
  xlev <- lapply(data[vapply(data, is.factor, logical(1))], levels)
  Sigma <- as.matrix(mmrm::VarCorr(fit))
  dimnames(Sigma) <- list(visits, visits)
  list(fit = fit, fixed = fixed, visit = visit, visits = visits, xlev = xlev,
    Sigma = Sigma, sd = sqrt(diag(Sigma)), corr = stats::cov2cor(Sigma),
    n_id = nlevels(data[[id]]), n_obs = nrow(data),
    converged = isTRUE(mmrm::component(fit, "convergence") == 0),
    structure = structure, seconds = secs)
}

# Mean model-based change at visit level `at`, averaged over the covariates
# of `newdata` (one row per participant), with its standard error from the
# coefficient covariance. Uses the asymptotic coefficient covariance, as the
# previous gls() code did; the displayed interval is a normal (Wald) interval.
pilot_contrast <- function(res, newdata, at) {
  nd <- newdata
  nd[[res$visit]] <- factor(at, levels = res$visits)
  vars <- setdiff(all.vars(res$fixed)[-1], res$visit)
  nd <- nd[stats::complete.cases(nd[, vars, drop = FALSE]), , drop = FALSE]
  fit <- res$fit
  b <- stats::coef(fit)
  xlev <- res$xlev
  X <- tryCatch(stats::model.matrix(stats::delete.response(stats::terms(res$fixed)),
    stats::model.frame(stats::delete.response(stats::terms(res$fixed)), nd,
      xlev = xlev[intersect(names(xlev), vars)])), error = function(e) NULL)
  if (is.null(X) || !all(names(b) %in% colnames(X))) {
    return(list(est = NA_real_, se = NA_real_))
  }
  xbar <- colMeans(X[, names(b), drop = FALSE])
  V <- stats::vcov(fit)[names(b), names(b)]
  list(est = sum(xbar * b), se = sqrt(drop(t(xbar) %*% V %*% xbar)))
}

# Check a fitted residual covariance before handing it to longpower
check_pilot_cov <- function(res) {
  ev <- eigen(res$Sigma, symmetric = TRUE, only.values = TRUE)$values
  all(is.finite(res$Sigma)) && min(ev) > 1e-8 * max(ev)
}

# AR(1) treats consecutive visit levels as one lag apart. If visits were
# dropped (e.g. too few participants) the remaining visits are unequally
# spaced and a two-interval gap would silently become one lag.
# Intervals within 10% of the median interval count as equal (visit times
# are medians of actual times, so they are never exactly equal).
equally_spaced <- function(times, tol = 0.1) {
  if (length(times) < 3) return(TRUE)
  d <- diff(times)
  all(abs(d - stats::median(d)) <= tol * stats::median(d))
}

# Aggregate model summary (no residuals or individual values)
print_mmrm_summary <- function(res) {
  cat("Fixed effects (REML; Satterthwaite degrees of freedom)\n")
  print(round(summary(res$fit)$coefficients, 4))
  cat("\nResidual SD by visit\n")
  print(round(res$sd, 4))
  cat("\nCorrelation between visits\n")
  print(round(res$corr, 3))
  cat("\nParticipants:", res$n_id, " Observations:", res$n_obs,
    " Converged:", if (res$converged) "yes" else "no", "\n")
  cat("Fitted with mmrm", as.character(utils::packageVersion("mmrm")), "\n")
}
