library(shiny)
library(bslib)
library(shinyjs)
library(shinyMatrix)
library(plotly)
library(ggplot2)
library(dplyr)
library(longpower)
library(lme4)

# Pilot data ----
# Each study's pilot file is prepared offline (data-raw/) and loaded into an
# isolated environment, then checked. A missing or malformed file disables
# only that study's pages; the manual calculators always work.
load_pilot <- function(path, objects, required_cols, label) {
  if (!file.exists(path)) return(list(ok = FALSE, reason = "missing"))
  env <- new.env(parent = emptyenv())
  res <- tryCatch({
    load(path, envir = env)
    miss <- setdiff(objects, ls(env))
    if (length(miss)) stop("missing objects: ", paste(miss, collapse = ", "))
    d <- env[[objects[1]]]
    if (!is.data.frame(d) || !nrow(d)) stop("the data object is not a non-empty data frame")
    cols <- setdiff(required_cols, names(d))
    if (length(cols)) stop("missing columns: ", paste(cols, collapse = ", "))
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(res)) {
    message(label, " pilot file ", path, " could not be used (", res, "). ",
      "Its pages are disabled; see README.md to rebuild it.")
    return(list(ok = FALSE, reason = "malformed"))
  }
  c(list(ok = TRUE), as.list(env))
}

# ADNI: built from ADNIMERGE2 by data-raw/build_adni.R. Override the path
# with POWER_ADNI_DATA. Provides `adni` (one row per participant x outcome x
# visit), `adniDate` and `adniSource`.
local({
  x <- load_pilot(Sys.getenv("POWER_ADNI_DATA", "adni.rdata"),
    c("adni", "adniDate", "adniSource"),
    c("RID", "PARAM", "M", "Years.bl", "AVAL", "DX.bl", "AMYSTAT.bl", "CDGLOBAL.bl"), "ADNI")
  adni_available <<- x$ok
  adni <<- if (x$ok) x$adni
  adniDate <<- if (x$ok) x$adniDate else NA
  adniSource <<- if (x$ok) x$adniSource else "ADNI data not loaded"
})
adni_version <- paste(adniSource, adniDate)

# A4/LEARN: built from A4LEARN by data-raw/build_a4learn.R. Override the path
# with POWER_A4LEARN_DATA. Provides `a4learn` (one row per participant x
# outcome x visit) and provenance objects; see the build script.
local({
  x <- load_pilot(Sys.getenv("POWER_A4LEARN_DATA", "a4learn.rdata"),
    c("a4learn", "a4learnSource", "a4learnDate", "a4learnSchema", "a4learnRules", "a4learnMarkers"),
    c("id", "cohort", "arm", "phase", "outcome", "visit", "years", "nominal_years",
      "value", "value_bl", "change", "is_bl", "cdr_global_bl", "AGE", "APOE4", "EDUC",
      "SEX", "CL.bl", "PTAU217.bl", "PTAU217R.bl", "AB4240R.bl", "GFAPR.bl", "NFLR.bl"), "A4/LEARN")
  if (x$ok && !identical(as.character(x$a4learnSchema), "3")) {
    message("A4/LEARN pilot file has schema ", x$a4learnSchema, "; this app expects 3. ",
      "Its pages are disabled; rebuild with data-raw/build_a4learn.R.")
    x <- list(ok = FALSE)
  }
  a4_available <<- x$ok
  a4learn <<- if (x$ok) x$a4learn
  a4learnSource <<- if (x$ok) x$a4learnSource else "A4/LEARN data not loaded"
  a4learnDate <<- if (x$ok) x$a4learnDate else NA
  a4learnRules <<- if (x$ok) x$a4learnRules else character()
  a4learnMarkers <<- if (x$ok) x$a4learnMarkers else list()
})
a4_version <- paste(a4learnSource, a4learnDate)

# Milliseconds to wait after the last criteria change before refitting
adni_debounce_ms <- getOption("power.debounce", 500)

# Labels ----
methods <- c(
  liuliang = "Liu and Liang (1997)",
  diggle = "Diggle et al (2002)",
  edland = "Edland (2009)"
)

varCov <- c(
  exchangeable = "Compound symmetric, heterogeneous",
  general = "Unstructured, heterogeneous",
  ar1 = "AR1, heterogeneous",
  toeplitz = "Toeplitz, heterogeneous"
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
  force(f)  # surface validation messages instead of catching them per point
  N <- vapply(power_pct, function(p) safe_point(f(power = p / 100)$N), numeric(1))
  dat <- data.frame(N = N, power = power_pct)
  dat[is.finite(dat$N), ]
}

curve_pw <- function(f, Ns) {
  force(f)
  pw <- vapply(Ns, function(n) safe_point(f(N = n)$power), numeric(1))
  dat <- data.frame(N = Ns, power = 100 * pw)
  dat[is.finite(dat$power), ]
}

# Sample size curve with a sensitivity range from uncertainty in the pilot
# decline only. `f_lo` and `f_hi` use the ends of the 95% CI of the reference
# slope or change, holding covariance, retention and all other assumptions
# fixed; it is not a confidence interval for the required N. Either may be
# NULL when that end of the interval is zero or of the opposite sign, and the
# range is then reported as not estimable.
curve_ss_ci <- function(f, f_lo, f_hi, power_pct) {
  force(f); force(f_lo); force(f_hi)
  est <- function(g) if (is.null(g)) rep(NA_real_, length(power_pct)) else
    vapply(power_pct, function(p) safe_point(g(power = p / 100)$N), numeric(1))
  N <- est(f); a <- est(f_lo); b <- est(f_hi)
  dat <- data.frame(power = power_pct, N = N,
    N_sens_low = suppressWarnings(pmin(a, b)), N_sens_high = suppressWarnings(pmax(a, b)))
  if (is.null(f_lo) || is.null(f_hi)) dat$N_sens_high <- NA
  dat[is.finite(dat$N), ]
}

power_curve_plot <- function(dat, title = NULL) {
  validate(need(nrow(dat) > 0,
    "longpower could not compute any point on this curve. Check the inputs."))
  p <- plot_ly()
  if (all(c("N_sens_low", "N_sens_high") %in% names(dat))) {
    band <- dat[is.finite(dat$N_sens_low) & is.finite(dat$N_sens_high), ]
    if (nrow(band) > 1) {
      p <- p %>% add_trace(x = c(band$N_sens_low, rev(band$N_sens_high)),
        y = c(band$power, rev(band$power)), type = "scatter", mode = "lines",
        fill = "toself", fillcolor = "rgba(153,0,0,0.15)",
        line = list(color = "transparent"), hoverinfo = "skip",
        name = "Sensitivity range from uncertainty in pilot decline")
    }
  }
  p %>%
    add_trace(data = dat, x = ~N, y = ~power, type = "scatter", mode = "lines",
      line = list(color = "#990000"), name = "Estimate",
      hovertemplate = "N = %{x:.0f}<br>Power = %{y:.0f}%<extra></extra>") %>%
    layout(title = title, showlegend = FALSE,
      xaxis = list(title = "Total sample size, both groups (N)", rangemode = "tozero"),
      yaxis = list(title = "Power (%)"))
}

# Total N for a given power (proportion), rounded up
n_for_power <- function(f, power) {
  force(f)
  N <- safe_point(f(power = power)$N)
  if (is.finite(N)) ceiling(N) else NA_real_
}

# Group sizes for a total N and allocation ratio lambda = n1/n2, each rounded up
group_sizes <- function(N, lambda = 1) {
  if (!is.finite(N)) return(c(NA_real_, NA_real_))
  ceiling(c(N * lambda / (1 + lambda), N / (1 + lambda)) - 1e-8)
}

fmt_N <- function(N) ifelse(is.finite(N), format(N, big.mark = ","), "not available")

n_range_text <- function(f_lo, f_hi, power) {
  force(f_lo); force(f_hi)
  if (is.null(f_lo) || is.null(f_hi)) return("Sensitivity range: not estimable (pilot interval includes zero)")
  r <- sort(c(n_for_power(f_lo, power), n_for_power(f_hi, power)))
  if (length(r) < 2) return("Sensitivity range: not available")
  paste0("Sensitivity range: ", fmt_N(r[1]), " to ", fmt_N(r[2]))
}

# Two-column summary table; NULL entries are dropped
summary_table <- function(...) {
  x <- Filter(Negate(is.null), list(...))
  data.frame(Summary = names(x),
    Value = vapply(x, function(v) as.character(unname(v))[1], character(1)),
    row.names = NULL)
}

# Dropout ----
# Retention at times t, from 1 at t0 to `last` at t_end. "linear" declines
# linearly in time; "exponential" has a constant dropout hazard.
retention_at <- function(t, last, shape = c("linear", "exponential"),
  t0 = t[1], t_end = t[length(t)]) {
  shape <- match.arg(shape)
  if (t_end <= t0) return(rep(1, length(t)))
  s <- (t - t0) / (t_end - t0)
  if (shape == "linear") 1 - (1 - last) * s else last^s
}

# R code text ----
fmt_arg <- function(x) {
  num <- function(v) paste(signif(v, 6), collapse = ", ")
  if (inherits(x, "rcode")) {
    unclass(x)
  } else if (is.list(x)) {
    paste0("list(", paste(names(x), "=", vapply(x, fmt_arg, ""), collapse = ", "), ")")
  } else if (is.matrix(x)) {
    sprintf("matrix(c(%s), nrow = %d)", num(x), nrow(x))
  } else if (is.character(x)) {
    paste0('"', x, '"')
  } else if (length(x) > 1) {
    paste0("c(", num(x), ")")
  } else {
    num(x)
  }
}

call_text <- function(fun, args) {
  args <- Filter(Negate(is.null), args)
  paste0("library(longpower)\n", fun, "(\n",
    paste0("  ", names(args), " = ", vapply(args, fmt_arg, ""), collapse = ",\n"), "\n)")
}

# Linear mixed model (slope) calculations ----
# Marginal covariance implied by the random intercept and slope model
lmm_R <- function(t, sig2.i, sig2.s, cov.s.i, sig2.e) {
  sig2.i + outer(t, t) * sig2.s + outer(t, t, "+") * cov.s.i + diag(sig2.e, length(t))
}

# The longpower function and arguments for one design, apart from the
# sample size and power. `retention` gives retention at each time (Edland
# only); it is converted to the last-visit pattern p.
lmm_spec <- function(method, delta, t, sig2.i, sig2.s, cov.s.i, sig2.e,
  lambda = 1, retention = NULL, sig.level, alternative) {
  p <- if (!is.null(retention)) retention.to.pattern(retention)
  common <- list(delta = delta, sig.level = sig.level, alternative = alternative)
  R <- lmm_R(t, sig2.i, sig2.s, cov.s.i, sig2.e)
  switch(method,
    diggle = list(fun = "diggle.linear.power",
      # Equal allocation; n is per group
      args = c(list(t = t, R = R), common), n_arg = "n", n_from_N = function(N) N / 2),
    liuliang = list(fun = "liu.liang.linear.power",
      args = c(list(u = list(u1 = t, u2 = rep(0, length(t))),
        v = list(v1 = cbind(1, 1, t), v2 = cbind(1, 0, t)), R = R), common),
      n_arg = "N", n_from_N = identity),
    edland = list(fun = "edland.linear.power",
      # n is group 1; lambda = n1/n2
      args = c(list(t = t, lambda = lambda, sig2.int = sig2.i, sig2.s = sig2.s,
        sig.b0b1 = cov.s.i, sig2.e = sig2.e, p = p), common),
      n_arg = "n", n_from_N = function(N) N * lambda / (1 + lambda),
      code_args = list(p = if (!is.null(retention))
        structure(paste0("retention.to.pattern(", fmt_arg(retention), ")"), class = "rcode"))))
}

# Returns a function(N = NULL, power = NULL) giving list(N = total, power)
lmm_fun <- function(spec) {
  force(spec)
  fun <- get(spec$fun, envir = asNamespace("longpower"))
  function(N = NULL, power = NULL) {
    a <- spec$args
    a[[spec$n_arg]] <- if (!is.null(N)) spec$n_from_N(N)
    a$power <- power
    fit <- do.call(fun, a)
    list(N = fit$N, power = fit$power)
  }
}

lmm_code <- function(spec, power = 0.8) {
  a <- spec$args
  for (nm in names(spec$code_args)) a[[nm]] <- spec$code_args[[nm]]
  call_text(spec$fun, c(a, list(power = power)))
}

mmrm_fun <- function(fun, args) {
  force(args)  # read now so a calling reactive depends on the design inputs
  f <- get(fun, envir = asNamespace("longpower"))
  function(N = NULL, power = NULL) {
    fit <- do.call(f, c(args, list(N = N, power = power)))
    list(N = fit$N, power = fit$power)
  }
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
      (lambda = n1/n2) and dropout. With complete follow-up only the slope and
      residual variances affect the result. See Edland (2009) for details.")
}

# ADNI helpers ----
adni_outcomes <- c(
  "CDR-SB" = "CDRSB",
  "ADAS-Cog 11" = "ADAS11",
  "ADAS-Cog 13" = "ADAS13",
  "MMSE" = "MMSE",
  "mPACC (Trails B)" = "mPACCtrailsB",
  "Amyloid PET (Centiloid)" = "CL"
)

# Inclusion/exclusion criteria: labels and baseline column names
adni_criteria <- c(
  "Age" = "AGE",
  "APOE4" = "APOE4",
  "Diagnosis" = "DX.bl",
  "CDR Global" = "CDGLOBAL.bl",
  "Amyloid status" = "AMYSTAT.bl",
  "Amyloid PET (Centiloid)" = "CL.bl",
  "Plasma %p-tau217" = "PTAU217.bl",
  "CSF Aβ42" = "ABETA42.bl",
  "CSF pTau181" = "PTAU.bl",
  "CSF pTau181/Aβ42" = "PTAU_ABETA42.bl",
  "Logical Memory" = "LDELTOTAL.bl",
  "MMSE" = "MMSE.bl",
  "CDR-SB" = "CDRSB.bl"
)

adni_covariates <- c("Age" = "AGE", "Gender" = "PTGENDER", "Education" = "PTEDUCAT",
  "Ethnicity" = "PTETHCAT", "Race" = "PTRACCAT")

# Slider limits computed once from the baseline data
rng_of <- function(x, digits = 0) {
  x <- suppressWarnings(as.numeric(x))
  c(floor(min(x, na.rm = TRUE) * 10^digits) / 10^digits,
    ceiling(max(x, na.rm = TRUE) * 10^digits) / 10^digits)
}

if (adni_available) local({
  b <- adni[!duplicated(adni$RID), ]
  adni_ranges <<- list(
    AGE = rng_of(b$AGE),
    CL.bl = rng_of(b$CL.bl),
    PTAU217.bl = rng_of(b$PTAU217.bl, 1),
    ABETA42.bl = rng_of(b$ABETA42.bl),
    PTAU.bl = rng_of(b$PTAU.bl, 1),
    PTAU_ABETA42.bl = rng_of(b$PTAU_ABETA42.bl, 3),
    LDELTOTAL.bl = rng_of(b$LDELTOTAL.bl),
    MMSE.bl = rng_of(b$MMSE.bl),
    CDRSB.bl = rng_of(b$CDRSB.bl, 1)
  )
})

adni_dx_levels <- if (adni_available) levels(adni$DX.bl)
adni_amy_levels <- if (adni_available) levels(adni$AMYSTAT.bl)
adni_cdr_levels <- if (adni_available) levels(adni$CDGLOBAL.bl)

# Population presets: rough approximations of recent trial criteria, using
# the measures available here. Criteria not listed are reset to the full range.
adni_presets <- list(
  "All participants" = list(),
  "Preclinical AD (A4-like): CN, CDR Global 0, elevated amyloid, age 65-85, MMSE 25-30" =
    list(dx = "CN", cdr = "0", amy = "Elevated", AGE = c(65, 85), MMSE.bl = c(25, 30)),
  "Early AD (Clarity AD-like): MCI or dementia, CDR Global 0.5 or more, elevated amyloid, age 50-90, MMSE 22-30" =
    list(dx = c("MCI", "DEM"), cdr = c("0.5", "1 or more"), amy = "Elevated", AGE = c(50, 90),
      MMSE.bl = c(22, 30)),
  "MCI with elevated amyloid" = list(dx = "MCI", amy = "Elevated")
)

# Keep x within rng. If the slider still covers the full data range the
# criterion is inactive and participants with missing values are kept;
# otherwise they are excluded (a restriction requires a known value).
in_range <- function(x, rng, full) {
  if (is.null(rng) || (rng[1] <= full[1] && rng[2] >= full[2])) {
    return(rep(TRUE, length(x)))
  }
  !is.na(x) & x >= rng[1] & x <= rng[2]
}

# Apply inclusion/exclusion criteria. `crit` has elements criteria (selected
# column names), duration (years), dx, cdr, amy, apoe, and one slider range per
# numeric criterion, named by column.
adni_filter <- function(data, crit) {
  sel <- crit$criteria
  data <- data %>%
    filter(M <= crit$duration * 12, Years.bl <= crit$duration + 0.25)
  keep <- rep(TRUE, nrow(data))
  for (nm in intersect(names(adni_ranges), sel)) {
    keep <- keep & in_range(data[[nm]], crit[[nm]], adni_ranges[[nm]])
  }
  if ("DX.bl" %in% sel && !setequal(crit$dx, adni_dx_levels)) {
    keep <- keep & data$DX.bl %in% crit$dx
  }
  if ("CDGLOBAL.bl" %in% sel && !setequal(crit$cdr, adni_cdr_levels)) {
    keep <- keep & data$CDGLOBAL.bl %in% crit$cdr
  }
  if ("AMYSTAT.bl" %in% sel && !setequal(crit$amy, adni_amy_levels)) {
    keep <- keep & data$AMYSTAT.bl %in% crit$amy
  }
  if ("APOE4" %in% sel && length(crit$apoe) == 1) {
    keep <- keep & if (crit$apoe == "Positive") data$APOE4 %in% 1:2 else data$APOE4 %in% 0
  }
  data[keep, ]
}

# Pilot data for one outcome; Y is the outcome value. Only participants with
# a baseline and at least one follow-up value contribute to the estimates.
adni_pilot <- function(data, outcome) {
  data <- data[data$PARAM == outcome, ]
  has_bl <- unique(data$RID[data$M == 0])
  has_fu <- unique(data$RID[data$M > 0])
  data <- data[data$RID %in% intersect(has_bl, has_fu), ]
  validate(need(nrow(data) > 0, "No follow-up data for the selected sample and outcome."))
  data$Y <- data$AVAL
  data$RID <- factor(data$RID)
  # Study-neutral columns used by the shared summaries: participant key and
  # nominal visit time in years
  data$pid <- as.character(data$RID)
  data$vyears <- data$M / 12
  droplevels(data)
}

# Change from baseline at 6-monthly post-baseline visits for the ADNI MMRM.
# Visits with fewer than adni_min_n participants are dropped (they make the
# MMRM unestimable and could not be displayed).
adni_change_data <- function(data, outcome) {
  d <- adni_pilot(data, outcome) %>% mutate(RID = as.character(RID))
  d <- left_join(
    d %>% filter(M == 0) %>% select(RID, Y),
    d %>% filter(M > 0, M %% 6 == 0),
    suffix = c(".bl", ""), by = "RID") %>%
    mutate(Y.ch = Y - Y.bl) %>%
    filter(!is.na(Y.ch)) %>%
    group_by(M) %>%
    filter(n_distinct(RID) >= adni_min_n) %>%
    ungroup()
  validate(need(nrow(d) > 0, "No follow-up data for the selected sample and outcome."))
  check_min_n(d)
  d %>% mutate(
    Yr = factor(M / 12, levels = sort(unique(M / 12))),
    t.index = as.integer(Yr),
    RID = factor(RID))
}

# Disclosure control ----
# The app shows only aggregates. Counts below adni_min_n are suppressed, and
# statistics are reported only for groups of at least adni_min_n participants.
adni_min_n <- 10
fmt_n <- function(n) ifelse(n < adni_min_n, paste0("<", adni_min_n), as.character(n))
fmt_num <- function(x) formatC(x, digits = 1, format = "f", big.mark = ",")

# Participant count for a pilot data set, with a guard for small samples
check_min_n <- function(dat) {
  n <- length(unique(dat$pid))
  validate(need(n >= adni_min_n, paste("Fewer than", adni_min_n,
    "participants meet the selected criteria. Broaden the criteria or lengthen the study.")))
  n
}

# Mean and 95% CI by nominal visit; visits with few participants are dropped
visit_summary <- function(dat, y) {
  dat %>%
    filter(!is.na(.data[[y]])) %>%
    group_by(Years = vyears) %>%
    summarise(n = n_distinct(pid), mean = mean(.data[[y]]),
      se = sd(.data[[y]]) / sqrt(n()), .groups = "drop") %>%
    filter(n >= adni_min_n) %>%
    mutate(lower = mean - 1.96 * se, upper = mean + 1.96 * se)
}

small_visit_note <- function(dat, y) {
  shown <- nrow(visit_summary(dat, y))
  total <- length(unique(dat$vyears[!is.na(dat[[y]])]))
  if (total > shown) paste0("Visits with fewer than ", adni_min_n,
    " participants are not shown.") else ""
}

# Observed mean and 95% CI by visit. The number of participants with data at
# each visit is printed in the bottom margin, below the axis title, like a
# risk table. Visits with fewer than adni_min_n participants are dropped by
# visit_summary(). Offsets are in pixels so the row stays put at any height.
mean_plot <- function(dat, y, ylab) {
  vs <- visit_summary(dat, y)
  validate(need(nrow(vs) > 0, "No visit has enough participants to display."))
  p <- ggplot(vs, aes(x = Years, y = mean,
      text = paste0("Year ", Years, "<br>Mean ", round(mean, 2),
        " (95% CI ", round(lower, 2), " to ", round(upper, 2), ")<br>n = ", n))) +
    geom_ribbon(aes(ymin = lower, ymax = upper, group = 1), alpha = 0.2) +
    geom_line(aes(group = 1)) + geom_point() + theme_bw() +
    xlab("Years from baseline") + ylab(paste(ylab, "(mean, 95% CI)"))
  at_bottom <- function(...) list(yref = "paper", y = 0, yanchor = "top",
    showarrow = FALSE, font = list(size = 11, color = "#4d4d4d"), ...)
  counts <- lapply(seq_len(nrow(vs)), function(i) at_bottom(xref = "x", x = vs$Years[i],
    text = format(vs$n[i], big.mark = ","), yshift = -62,
    hovertext = paste0("Year ", vs$Years[i], ": ", vs$n[i], " participants with data")))
  row_label <- at_bottom(xref = "paper", x = 0, xanchor = "right", text = "<i>n</i>",
    yshift = -62, xshift = -8)
  note <- trimws(paste("n: participants with data at each visit.", small_visit_note(dat, y)))
  g <- ggplotly(p, tooltip = "text")
  layout(g, margin = list(b = 115), annotations = c(g$x$layout$annotations, counts,
    list(row_label, at_bottom(xref = "paper", x = 0, xanchor = "left", text = note, yshift = -86))))
}

# Baseline summary of the selected sample, one row per participant.
# Groups smaller than adni_min_n are pooled into "Other"; if the pool is still
# too small it is hidden, and the Overall column is dropped so the hidden
# group cannot be recovered by subtraction.
baseline_table <- function(dat, criteria, by, labels = adni_criteria) {
  a <- setdiff(criteria, c("", by))
  validate(need(length(a) > 0, "Select at least one inclusion/exclusion criterion to summarize."))
  dat <- dat[!duplicated(dat$pid), ]
  if ("APOE4" %in% a) {
    dat$APOE4 <- factor(ifelse(dat$APOE4 %in% 1:2, "Positive",
      ifelse(dat$APOE4 %in% 0, "Negative", NA)))
  }
  g <- as.character(dat[[by]])
  g[is.na(g)] <- "Missing"
  big <- names(which(table(g) >= adni_min_n))
  g[!g %in% big] <- "Other"
  groups <- intersect(c(levels(factor(dat[[by]])), "Missing", "Other"), unique(g))
  hidden <- "Other" %in% groups && sum(g == "Other") < adni_min_n
  if (hidden) groups <- setdiff(groups, "Other")
  cols <- c(if (!hidden) list(Overall = rep(TRUE, nrow(dat))),
    setNames(lapply(groups, function(k) g == k), groups))

  labs <- setNames(names(labels), labels)
  rows <- list(data.frame(Variable = "Participants", Statistic = "N",
    as.list(vapply(cols, function(i) fmt_n(sum(i)), "")), check.names = FALSE))
  for (v in a) {
    x <- dat[[v]]
    if (is.numeric(x)) {
      stat <- function(i) {
        xi <- x[i]; ok <- xi[!is.na(xi)]
        if (length(ok) < adni_min_n) return(c(fmt_n(length(ok)), fmt_n(sum(is.na(xi))), "", ""))
        q <- quantile(ok, c(0.5, 0.25, 0.75), names = FALSE)
        c(fmt_n(length(ok)), fmt_n(sum(is.na(xi))),
          paste0(fmt_num(mean(ok)), " (", fmt_num(sd(ok)), ")"),
          paste0(fmt_num(q[1]), " (", fmt_num(q[2]), ", ", fmt_num(q[3]), ")"))
      }
      m <- vapply(cols, stat, character(4))
      rows[[v]] <- data.frame(Variable = c(labs[[v]], "", "", ""),
        Statistic = c("N", "Missing", "Mean (SD)", "Median (Q1, Q3)"),
        matrix(m, nrow = 4, dimnames = list(NULL, names(cols))), check.names = FALSE)
    } else {
      x <- factor(x)
      lv <- c(levels(x), "Missing")
      stat <- function(i) {
        cnt <- c(table(x[i]), sum(is.na(x[i])))
        ifelse(cnt < adni_min_n, fmt_n(cnt),
          paste0(cnt, " (", round(100 * cnt / sum(i)), "%)"))
      }
      m <- vapply(cols, stat, character(length(lv)))
      rows[[v]] <- data.frame(Variable = c(labs[[v]], rep("", length(lv) - 1)),
        Statistic = lv, matrix(m, nrow = length(lv), dimnames = list(NULL, names(cols))),
        check.names = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "note") <- paste0("Counts below ", adni_min_n, " are shown as <", adni_min_n,
    "; statistics need at least ", adni_min_n, " participants.",
    if (any(g == "Other")) if (hidden) paste0(" Groups with fewer than ", adni_min_n,
      " participants are not shown, nor is the overall column.")
    else paste0(" Groups with fewer than ", adni_min_n, " participants are pooled as Other."))
  out
}

# Model summaries without residual extremes or other individual values
print_lmer_summary <- function(fit) {
  cat("Fixed effects\n")
  print(round(summary(fit)$coefficients, 4))
  cat("\nRandom effects\n")
  vc <- as.data.frame(lme4::VarCorr(fit))
  vc$vcov <- round(vc$vcov, 4); vc$sdcor <- round(vc$sdcor, 4)
  names(vc) <- c("Group", "Term 1", "Term 2", "Variance/covariance", "SD/correlation")
  vc[is.na(vc)] <- ""
  print(vc, row.names = FALSE)
  cat("\nParticipants:", lme4::ngrps(fit)[[1]], " Observations:", nobs(fit), "\n")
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

check_retention <- function(r) {
  all(is.finite(r)) && all(r > 0 & r <= 1) && all(diff(r) <= 0)
}

# Baseline table as HTML with its disclosure note
baseline_html <- function(tbl) {
  html <- print(xtable::xtable(tbl), type = "html", include.rownames = FALSE,
    print.results = FALSE, html.table.attributes = 'class="table table-condensed"')
  tagList(HTML(html), helpText(attr(tbl, "note")))
}

sample_n_ui <- function(dat, outcome, duration) {
  p(strong("Selected sample: "), fmt_n(length(unique(dat$pid))),
    " participants with baseline and follow-up ", outcome, " data within ",
    duration, " years.")
}
