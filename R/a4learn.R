# A4/LEARN helpers: labels, population filter and pilot data ----
#
# The section is for preclinical trials enrolling participants with baseline
# global CDR = 0. That rule is applied when the pilot file is built
# (data-raw/build_a4learn.R) and checked again here; it is not a user option.

a4_intro <- paste(
  "Pilot estimates for trials enrolling cognitively unimpaired participants with",
  "CDR Global = 0 at baseline. A4 enrolled participants with elevated amyloid;",
  "LEARN provides a comparison cohort without elevated amyloid at enrollment.",
  "Later clinical progression remains part of follow-up.")

a4_outcome_labels <- c(PACC = "PACC (A4)", CDRSB = "CDR-SB", MMSE = "MMSE",
  CFI = "Cognitive Function Index")
# Direction of worsening, for the labels
a4_higher_is_worse <- c(PACC = FALSE, CDRSB = TRUE, MMSE = FALSE, CFI = TRUE)

a4_populations <- c("A4 (elevated amyloid)" = "A4",
  "LEARN (not elevated amyloid)" = "LEARN",
  "A4 + LEARN (pooled)" = "both")

a4_covariates <- c("Age" = "AGE", "Education" = "EDUC", "Sex" = "SEX",
  "APOE4 carrier" = "APOE4", "Amyloid PET (Centiloid)" = "CL.bl")

# Plasma biomarker baseline columns; labels, units and digits come from the pilot file
a4_markers <- c("PTAU217.bl", "PTAU217R.bl", "AB4240R.bl", "GFAPR.bl", "NFLR.bl")
a4_marker_digits <- function(col) a4learnMarkers[[col]]$digits %||% 2
a4_marker_label <- function(col, unit = TRUE) {
  m <- a4learnMarkers[[col]]
  if (is.null(m)) return(col)
  if (unit && nzchar(m$unit %||% "")) paste0(m$label, ", ", m$unit) else m$label
}

a4_criteria <- c("Age" = "AGE", "Education" = "EDUC", "Sex" = "SEX",
  "APOE4" = "APOE4", "Amyloid PET (Centiloid)" = "CL.bl",
  setNames(a4_markers, vapply(a4_markers, a4_marker_label, "", unit = FALSE)),
  "Cohort" = "cohort", "Treatment" = "arm")

if (a4_available) local({
  stopifnot(all(a4learn$cdr_global_bl == 0))
  b <- a4learn[!duplicated(a4learn$id), ]
  a4_ranges <<- c(list(AGE = rng_of(b$AGE), EDUC = rng_of(b$EDUC), CL.bl = rng_of(b$CL.bl)),
    lapply(setNames(a4_markers, a4_markers), function(v) rng_of(b[[v]], a4_marker_digits(v))))
  a4_outcomes <<- {
    o <- levels(droplevels(factor(a4learn$outcome)))
    setNames(o, ifelse(o %in% names(a4_outcome_labels), a4_outcome_labels[o], o))
  }
  a4_sex_levels <<- levels(factor(b$SEX))
  a4_has_extension <<- any(a4learn$phase == "extension", na.rm = TRUE)
  # Longest duration with at least adni_min_n participants at a visit
  fu <- a4learn[!a4learn$is_bl, ]
  cnt <- tapply(fu$id, fu$nominal_years, function(z) length(unique(z)))
  a4_max_years <<- max(1, floor(2 * max(as.numeric(names(cnt))[cnt >= adni_min_n])) / 2)
})

# Which cohorts can contribute follow-up after A4 week 240 for a selection.
a4_extension_scope <- function(population, solanezumab) {
  a4 <- population != "LEARN" && isTRUE(solanezumab)
  learn <- population != "A4"
  if (a4 && learn) "both" else if (a4) "A4" else if (learn) "LEARN" else "none"
}

a4_outcome_label <- function(x) names(a4_outcomes)[a4_outcomes == x]

# Filter the A4/LEARN long data. `crit`: population, solanezumab (logical),
# extension (logical), duration (years), and criteria ranges/levels.
# Returns the rows kept plus an attribute with aggregate eligibility counts.
a4_filter <- function(data, crit) {
  n_id <- function(d) length(unique(d$id))
  counts <- c("Eligible (baseline CDR-G = 0, enrolled)" = n_id(data))
  keep <- if (crit$population == "both") rep(TRUE, nrow(data)) else data$cohort == crit$population
  if (!isTRUE(crit$solanezumab)) keep <- keep & data$arm != "Solanezumab"
  data <- data[keep, ]
  counts["Selected cohort and treatment"] <- n_id(data)
  # Later follow-up (A4 visits after 66, or the LEARN equivalent). LEARN
  # participants stay untreated, so their later visits need only the
  # extension choice. A4 open-label visits also need solanezumab participants
  # included, because original placebo participants could receive drug there.
  ext_ok <- isTRUE(crit$extension) &
    (data$cohort == "LEARN" | isTRUE(crit$solanezumab))
  data <- data[data$phase == "original" | ext_ok, ]
  data <- data[data$is_bl | data$nominal_years <= crit$duration + 0.125, ]
  k <- rep(TRUE, nrow(data))
  for (nm in intersect(names(a4_ranges), crit$criteria)) {
    k <- k & in_range(data[[nm]], crit[[nm]], a4_ranges[[nm]])
  }
  if ("SEX" %in% crit$criteria && !setequal(crit$sex, a4_sex_levels)) k <- k & data$SEX %in% crit$sex
  if ("APOE4" %in% crit$criteria && length(crit$apoe) == 1) {
    k <- k & data$APOE4 %in% (if (crit$apoe == "Carrier") 1 else 0)
  }
  data <- data[k, ]
  counts["Meeting other criteria"] <- n_id(data)
  attr(data, "counts") <- counts
  data
}

# Pilot data for one outcome: participants with a baseline and at least one
# post-baseline value. Y is the raw score; sol flags original solanezumab
# assignment (used to adjust the reference trajectory when included).
a4_pilot <- function(data, outcome) {
  counts <- attr(data, "counts")
  d <- data[data$outcome == outcome, ]
  has_fu <- unique(d$id[!d$is_bl])
  d <- d[d$id %in% intersect(unique(d$id[d$is_bl]), has_fu), ]
  validate(need(nrow(d) > 0, "No follow-up data for the selected sample and outcome."))
  d$pid <- d$id
  d$vyears <- d$nominal_years
  d$Y <- d$value
  d$Y.bl <- d$value_bl
  d$Y.ch <- d$change
  d$sol <- as.numeric(d$arm == "Solanezumab")
  d$id <- factor(d$id)
  attr(d, "counts") <- c(counts, "With baseline and follow-up outcome" = length(unique(d$pid)))
  d
}

# Post-baseline change data for the MMRM: visits up to the duration with at
# least adni_min_n participants. The visit factor is ordered by nominal time.
a4_change_data <- function(d) {
  counts <- attr(d, "counts")
  d <- d[!d$is_bl, ]
  n_v <- tapply(d$pid, d$visit, function(z) length(unique(z)))
  d <- d[d$visit %in% names(n_v)[n_v >= adni_min_n], ]
  validate(need(nrow(d) > 0, "No follow-up visit has enough participants."))
  check_min_n(d)
  # With pooled cohorts a visit code can have slightly different nominal
  # times; use the median over the selected sample
  vt <- tapply(d$years, d$visit, stats::median)
  lv <- names(sort(vt))
  d$visit <- factor(d$visit, levels = lv)
  d$vyears <- round(as.numeric(vt[as.character(d$visit)]), 2)
  attr(d, "visit_years") <- round(as.numeric(vt[lv]), 2)
  attr(d, "counts") <- counts
  d
}

# Selection summary banner; all counts pass through fmt_n
a4_selection_ui <- function(crit, outcome, counts, model_n = NULL, last_visit = NULL) {
  pop <- names(a4_populations)[a4_populations == crit$population]
  untreated <- switch(crit$population, A4 = "A4 placebo", LEARN = "LEARN",
    both = "A4 placebo and LEARN")
  tx <- if (isTRUE(crit$solanezumab) && crit$population != "LEARN")
    paste(untreated, "and solanezumab participants") else
    paste0("untreated pilot participants (", untreated, ")")
  phase <- if (!isTRUE(crit$extension)) "original study phase (to A4 week 240)" else
    switch(a4_extension_scope(crit$population, crit$solanezumab),
      both = "original phase plus later follow-up (A4 open-label extension and LEARN)",
      LEARN = "original phase plus later LEARN follow-up (A4 open-label visits excluded)",
      A4 = "original phase plus A4 open-label extension",
      none = "original study phase (to A4 week 240)")
  cnt <- paste(paste0(names(counts), ": ", fmt_n(counts)), collapse = "; ")
  div(class = "alert alert-light border small",
    p(strong("Selection: "), paste0(pop, "; ", tx, "; ", phase,
      "; baseline CDR Global = 0; ", outcome, "; up to ", crit$duration, " years.")),
    p(strong("Participants: "), paste0(cnt,
      if (!is.null(model_n)) paste0("; in the model: ", fmt_n(model_n)),
      if (!is.null(last_visit)) paste0(". Last supported visit: year ", last_visit), ".")),
    if (isTRUE(crit$solanezumab) && crit$population != "LEARN") p(class = "text-danger mb-0",
      "Solanezumab participants are included: pilot variances are potentially",
      "treatment-influenced. The reference decline is adjusted to untreated participants.",
      "This is a planning sensitivity assumption, not evidence that treated and untreated",
      "natural history are equivalent."),
    if (crit$population == "both") p(class = "mb-0",
      "Pooled A4 + LEARN estimates reflect the empirical mixture of the two cohorts in",
      "this sample, not a standardized population. A future trial's mixture may differ."))
}
