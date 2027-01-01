# Agreement and timing: previous nlme::gls() pilot fit versus the mmrm fit
# now used by the ADNI MMRM page.
#
# Run from the repository root with an authorized adni.rdata present:
#   Rscript validation/compare_gls_mmrm.R
#
# Writes aggregate model-level results only (differences in fitted
# parameters, required N, timings) to output/gls_mmrm_comparison.csv and a
# short summary to output/gls_mmrm_summary.txt. No participant-level values.
# Requires nlme (validation-only dependency).

suppressPackageStartupMessages({
  shiny::loadSupport(".", renv = globalenv())
  library(nlme)
})
stopifnot(adni_available)
dir.create("output", showWarnings = FALSE)

# Previous production code (retired from the app) ----
full_cor <- function(cs, K) {
  p <- coef(cs, unconstrained = FALSE)
  if (inherits(cs, "corSymm")) {
    M <- diag(K); M[lower.tri(M)] <- p; M[upper.tri(M)] <- t(M)[upper.tri(M)]
  } else if (inherits(cs, "corAR1") || (inherits(cs, "corARMA") && length(p) == 1)) {
    M <- p^abs(outer(seq_len(K), seq_len(K), "-"))
  } else if (inherits(cs, "corARMA")) {
    # AR(p) with p = K - 1: stationary correlation by lag (Toeplitz)
    M <- stats::toeplitz(stats::ARMAacf(ar = p, lag.max = K - 1))
  } else if (inherits(cs, "corCompSymm")) {
    M <- matrix(p, K, K); diag(M) <- 1
  }
  M
}
fit_gls <- function(d, covariates, structure) {
  multi <- nlevels(d$Yr) > 1
  cs <- if (multi) switch(structure,
    exchangeable = corCompSymm(form = ~ t.index | RID),
    general = corSymm(form = ~ t.index | RID),
    ar1 = corAR1(form = ~ t.index | RID),
    # gls has no Toeplitz class; AR(K - 1) is the A4 primary-analysis stand-in
    toeplitz = if (nlevels(d$Yr) > 2) corARMA(form = ~ t.index | RID, p = nlevels(d$Yr) - 1) else
      corAR1(form = ~ t.index | RID))
  rhs <- paste(c(covariates, "Y.bl", if (multi) "Yr"), collapse = " + ")
  m <- gls(as.formula(paste("Y.ch ~", rhs)), data = d, na.action = na.omit,
    correlation = cs, weights = if (multi) varIdent(form = ~ 1 | Yr))
  K <- nlevels(d$Yr)
  w <- if (is.null(m$modelStruct$varStruct)) setNames(1, levels(d$Yr)) else
    coef(m$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)[levels(d$Yr)]
  C <- if (is.null(m$modelStruct$corStruct)) diag(K) else full_cor(m$modelStruct$corStruct, K)
  list(m = m, sd = m$sigma * w, corr = C)
}
gls_change <- function(m, d, at) {
  nd <- d[!duplicated(d$RID), ]
  nd$Yr <- factor(at, levels = levels(d$Yr))
  vars <- setdiff(all.vars(formula(m)), "Y.ch")
  nd <- nd[complete.cases(nd[, vars, drop = FALSE]), ]
  X <- model.matrix(delete.response(terms(formula(m))), nd)
  xbar <- colMeans(X)
  c(est = sum(xbar * coef(m)), se = sqrt(drop(t(xbar) %*% vcov(m) %*% xbar)))
}
n80 <- function(sd, corr, est, t) {
  r <- retention_at(t, 0.8, "linear", t0 = 0, t_end = max(t))
  tryCatch(ceiling(power.mmrm(N = NULL, Ra = corr, ra = r, sigmaa = sd, rb = r,
    delta = 0.25 * est, lambda = 1, power = 0.8)$N), error = function(e) NA_real_)
}

# Scenarios ----
crit_for <- function(preset, duration) {
  p <- adni_presets[[preset]]
  crit <- list(criteria = c("DX.bl", "AMYSTAT.bl", "AGE", "MMSE.bl"), duration = duration,
    dx = p$dx %||% adni_dx_levels, amy = p$amy %||% adni_amy_levels, apoe = c("Positive", "Negative"))
  for (nm in names(adni_ranges)) crit[[nm]] <- p[[nm]] %||% adni_ranges[[nm]]
  crit
}
grid <- expand.grid(preset = names(adni_presets), outcome = c("CDRSB", "ADAS13", "MMSE", "mPACCtrailsB"),
  duration = c(2, 4), structure = names(mmrm_cov_term), covariates = c("", "AGE"),
  stringsAsFactors = FALSE)

rows <- lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  covs <- if (nzchar(g$covariates)) g$covariates else character()
  out <- data.frame(scenario = i, preset = g$preset, outcome = g$outcome,
    duration = g$duration, structure = g$structure, covariates = g$covariates)
  d <- tryCatch(adni_change_data(adni_filter(adni, crit_for(g$preset, g$duration)), g$outcome),
    error = function(e) NULL)
  if (is.null(d) || !(as.character(g$duration) %in% levels(d$Yr))) {
    out$status <- "no data at endpoint"; return(out)
  }
  at <- as.character(g$duration)
  t <- as.numeric(levels(d$Yr))
  out$n_visits <- nlevels(d$Yr)
  out$n_band <- cut(length(unique(d$RID)), c(0, 99, 499, Inf), c("<100", "100-499", "500+"))
  tg <- system.time(G <- tryCatch(fit_gls(d, covs, g$structure), error = function(e) NULL))[["elapsed"]]
  tm_cold <- system.time(M <- fit_pilot_mmrm(d, "Y.ch", c(covs, "Y.bl"), "Yr", "RID", g$structure))[["elapsed"]]
  tm_warm <- system.time(fit_pilot_mmrm(d, "Y.ch", c(covs, "Y.bl"), "Yr", "RID", g$structure))[["elapsed"]]
  out$sec_gls <- tg; out$sec_mmrm_cold <- tm_cold; out$sec_mmrm_warm <- tm_warm
  out$gls_ok <- !is.null(G)
  out$mmrm_ok <- is.null(M$error) && isTRUE(M$converged)
  if (!out$gls_ok || !out$mmrm_ok) { out$status <- "fit failure"; return(out) }
  b_g <- coef(G$m); b_m <- coef(M$fit)[names(b_g)]
  cg <- gls_change(G$m, d, at); cm <- pilot_contrast(M, d[!duplicated(d$RID), ], at)
  ng <- n80(G$sd[at], G$corr, cg[["est"]], t); nm <- n80(M$sd[at], unname(M$corr), cm$est, t)
  out$max_rel_coef <- max(abs(b_m - b_g)) / max(abs(b_g))
  out$max_rel_sd <- max(abs(M$sd - G$sd) / G$sd)
  out$max_abs_corr <- max(abs(unname(M$corr) - G$corr))
  out$rel_change <- abs(cm$est - cg[["est"]]) / abs(cg[["est"]])
  out$rel_se <- abs(cm$se - cg[["se"]]) / cg[["se"]]
  out$N80_gls <- ng; out$N80_mmrm <- nm
  out$rel_N80 <- abs(nm - ng) / ng
  out$status <- "compared"
  out
})
res <- bind_rows(rows)
write.csv(res, "output/gls_mmrm_comparison.csv", row.names = FALSE)

cmp <- res[res$status == "compared", ]
q <- function(x) sprintf("median %.2g, max %.2g", median(x, na.rm = TRUE), max(x, na.rm = TRUE))
sink("output/gls_mmrm_summary.txt")
cat("GLS versus mmrm pilot fits,", format(Sys.time()), "\n")
cat("nlme", as.character(packageVersion("nlme")), "| mmrm", as.character(packageVersion("mmrm")),
  "| longpower", as.character(packageVersion("longpower")), "|", R.version.string, "\n")
cat("Scenarios:", nrow(res), "| compared:", nrow(cmp), "\n")
print(table(res$status))
cat("\nFit failures by structure:\n"); print(table(res$structure[res$status == "fit failure"]))
for (s in names(mmrm_cov_term)) {
  x <- cmp[cmp$structure == s, ]
  cat("\n", s, " (n = ", nrow(x), ")\n", sep = "")
  cat("  relative coefficient difference:", q(x$max_rel_coef), "\n")
  cat("  relative residual SD difference:", q(x$max_rel_sd), "\n")
  cat("  absolute correlation difference:", q(x$max_abs_corr), "\n")
  cat("  relative change difference:     ", q(x$rel_change), "\n")
  cat("  relative SE difference:         ", q(x$rel_se), "\n")
  cat("  relative N80 difference:        ", q(x$rel_N80), "\n")
  cat("  N80 identical:", sum(x$N80_gls == x$N80_mmrm, na.rm = TRUE), "of", nrow(x), "\n")
  cat("  seconds gls:", q(x$sec_gls), "| mmrm cold:", q(x$sec_mmrm_cold),
    "| mmrm warm:", q(x$sec_mmrm_warm), "\n")
}
sink()
invisible(TRUE)
