# Build the A4/LEARN pilot file used by the app's preclinical pages.
#
# Source: the locally installed, authorized A4LEARN package (SUBJINFO, ADQS,
# cdr). Data preparation follows the A4 primary-results vignette
# (https://atri-biostats.github.io/A4LEARN/articles/A4-Primary-Results.html),
# adapted so LEARN is not dropped by A4-only flags.
#
# Run from the repository root:
#   Rscript data-raw/build_a4learn.R --codebook      # step 1: aggregate codebook only
#   Rscript data-raw/build_a4learn.R [output file]   # step 2: build (default a4learn.rdata)
#
# Step 1 (optional) writes output/a4learn_codebook.txt: the coded values of
# EPOCH, SUBSTUDY, TX, AVISIT and QSTESTCD with counts (cells under 10
# suppressed). Step 2 stops with a message if it meets a visit group or visit
# code that is not mapped, rather than guessing.
#
# The output holds participant-level data and is gitignored. Do not commit it.
# Nothing about individual participants is printed. Aggregate exclusion
# counts go to output/a4learn_build_report.txt.
#
# Output objects (schema 1):
#   a4learn         long data, one row per participant x outcome x visit:
#                   id, cohort (A4/LEARN), arm (Placebo/Solanezumab/LEARN),
#                   phase (original/extension, from visits_datadic),
#                   outcome, visit (AVISIT code),
#                   weeks (ADURW), years (weeks * 7 / 365.25), nominal_years
#                   (median years of that cohort/outcome/visit), value (raw
#                   score), value_bl (outcome-specific baseline), change,
#                   is_bl, cdr_global_bl, and baseline characteristics:
#                   AGE, APOE4 (observed carrier status, NA if unknown),
#                   EDUC, SEX, CL.bl (amyloid PET Centiloid), SUVR.bl,
#                   PTAU217.bl and PTAU217R.bl (plasma p-tau217, two assays),
#                   AB4240R.bl, GFAPR.bl, NFLR.bl (Roche plasma Abeta42/40, GFAP, NfL).
#   a4learnSource   A4LEARN package version
#   a4learnDate     build date
#   a4learnDownload data download date recorded in the package, if any
#   a4learnSchema   schema version ("3")
#   a4learnRules    derivation rules (character vector)
#   a4learnCounts   aggregate eligibility accounting (data frame of counts)
#   a4learnMarkers  label, unit and display digits for each plasma biomarker column

suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
codebook_only <- "--codebook" %in% args
args <- setdiff(args, "--codebook")
out <- if (length(args)) args[1] else "a4learn.rdata"
min_cell <- 10
dir.create("output", showWarnings = FALSE)

g <- function(x) getExportedValue("A4LEARN", x)
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
chr <- function(x) trimws(as.character(x))

# Configuration ----
# Phase comes from the package's visit dictionary (visits_datadic), keyed on
# SUBSTUDY and the analysis visit code AVISIT. Its VISITGROUP splits every
# scheduled visit into the A4 blinded period (A4 visit <= 66, or the LEARN
# visit equivalent to it) and the open-label period (> 66, or the LEARN
# equivalent). Screening and unscheduled groups are dropped, except that a
# baseline-flagged row is always kept (CFI's baseline is a screening visit).
visitgroup_phase <- c(
  "Blinded Treatment / LEARN equivalent A4 visit <= 66" = "original",
  "Open-label Treatment / LEARN equivalent A4 visit > 66" = "extension",
  "Screening" = NA,
  "Unscheduled" = NA
)
# App outcome -> ADQS QSTESTCD values. Every listed code that is present is
# used, because the studies can code the same measure differently (CDR-SB is
# CDRSB in A4 and CDSOB in LEARN). Outcomes with no code present are skipped
# with a note in the report.
outcome_codes <- list(PACC = "PACC", CDRSB = c("CDRSB", "CDSOB"), MMSE = c("MMSCORE", "MMSE"),
  CFI = "CFITOTAL")

subj <- g("SUBJINFO")
adqs <- g("ADQS")
cdr <- g("cdr")
vis_env <- new.env()
utils::data("visits_datadic", package = "A4LEARN", envir = vis_env)
visits <- vis_env$visits_datadic
unknown_group <- setdiff(unique(chr(visits$VISITGROUP)), names(visitgroup_phase))
check(!length(unknown_group), paste0("visits_datadic: VISITGROUP values not in visitgroup_phase: ",
  paste(unknown_group, collapse = "; ")))
visit_phase <- data.frame(cohort = chr(visits$SUBSTUDY), visit_num = num(visits$VISCODE),
  phase = unname(visitgroup_phase[chr(visits$VISITGROUP)]))

# Step 1: aggregate codebook ----
if (codebook_only) {
  tab <- function(d, v) {
    x <- as.data.frame(table(SUBSTUDY = chr(d$SUBSTUDY), value = chr(d[[v]]), useNA = "ifany"))
    x <- x[x$Freq > 0, ]
    x$Freq <- ifelse(x$Freq < min_cell, paste0("<", min_cell), as.character(x$Freq))
    x
  }
  sink("output/a4learn_codebook.txt")
  cat("A4LEARN", as.character(packageVersion("A4LEARN")), "codebook (counts of records;",
    "cells under", min_cell, "suppressed)\n")
  for (v in c("SUBSTUDY", "TX", "LEARNFL", "MITTFL")) {
    if (v %in% names(subj)) { cat("\nSUBJINFO", v, "\n"); print(tab(subj, v), row.names = FALSE) }
  }
  for (v in c("EPOCH", "QSTESTCD", "QSBLFL", "ANL01FL", "ANL02FL")) {
    if (v %in% names(adqs)) { cat("\nADQS", v, "\n"); print(tab(adqs, v), row.names = FALSE) }
  }
  sel <- adqs[chr(adqs$QSTESTCD) %in% unlist(outcome_codes), ]
  cat("\nADQS AVISIT of baseline-flagged rows, by QSTESTCD\n")
  b <- sel[chr(sel$QSBLFL) %in% "Y", ]
  print(tab(transform(b, SUBSTUDY = paste(SUBSTUDY, QSTESTCD)), "AVISIT"), row.names = FALSE)
  cat("\nADQS EPOCH by AVISIT for selected outcomes\n")
  print(tab(transform(sel, SUBSTUDY = paste(SUBSTUDY, EPOCH)), "AVISIT"), row.names = FALSE)
  for (v in c("EPOCH", "AVISIT", "CDGLOBAL")) {
    if (v %in% names(cdr)) { cat("\ncdr", v, "\n"); print(tab(cdr, v), row.names = FALSE) }
  }
  sink()
  message("Wrote output/a4learn_codebook.txt")
  quit(save = "no")
}

# Step 2: build ----
# Participants: enrolled A4 (modified ITT, as in the primary analysis) and
# enrolled LEARN. Screen failures are excluded. MITTFL is an A4 flag and is
# not applied to LEARN.
key <- c("BID")
check(!anyDuplicated(subj$BID), "SUBJINFO: BID is not unique; a compound key is needed.")
counts <- list()
count <- function(step, d) counts[[length(counts) + 1]] <<- data.frame(step = step,
  A4 = sum(d$cohort == "A4"), LEARN = sum(d$cohort == "LEARN"))

ppl <- subj %>%
  transmute(id = chr(BID), cohort = chr(SUBSTUDY), tx = chr(TX), mitt = num(MITTFL),
    AGE = num(AGEYR), EDUC = num(EDCCNTU), SEX = factor(chr(SEX)),
    # Observed carrier status; the analysis flag AAPOEGNPRSNFLG imputes
    # missing genotype as non-carrier and is not used for eligibility.
    APOE4 = num(APOEGNPRSNFLG),
    CL.bl = num(AMYLCENT), SUVR.bl = num(SUVRCER)) %>%
  filter(cohort %in% c("A4", "LEARN"))
count("Enrolled (SUBSTUDY A4 or LEARN)", ppl)
ppl <- ppl %>% filter(cohort == "LEARN" | mitt %in% 1)
count("A4 modified ITT; all LEARN", ppl)
check(all(ppl$tx[ppl$cohort == "A4"] %in% c("Placebo", "Solanezumab")),
  "SUBJINFO: A4 treatment values other than Placebo/Solanezumab; update the build script.")
ppl <- ppl %>% mutate(arm = ifelse(cohort == "LEARN", "LEARN", tx))

# Baseline global CDR: the latest assessment on or before time zero
# (A4 randomization, LEARN baseline registry exam), from cdr$CDGLOBAL.
# Participants with no such assessment are excluded.
cdr_bl <- cdr %>%
  transmute(id = chr(BID), day = num(CDADTC_DAYS_T0), cdr_global = num(CDGLOBAL)) %>%
  filter(id %in% ppl$id, !is.na(day), !is.na(cdr_global), day <= 0) %>%
  group_by(id) %>%
  slice_max(day, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(id, cdr_global_bl = cdr_global)
ppl <- ppl %>% left_join(cdr_bl, by = "id")
count("With a baseline global CDR", ppl %>% filter(!is.na(cdr_global_bl)))
ppl <- ppl %>% filter(cdr_global_bl %in% 0)
count("Baseline global CDR = 0", ppl)

# Plasma biomarker baselines ----
# Each is the latest numeric result on or before time zero (the same rule as
# baseline CDR). Results that are not numeric (e.g. below a limit of
# quantification) are missing. Missing values stay missing; the app excludes
# them only when the user narrows that criterion.
#   PTAU217.bl  biomarker_pTau217 (the test code containing "217"; Lilly MSD)
#   PTAU217R.bl biomarker_Plasma_Roche_Results, LBTESTCD "TPP217" (Roche Elecsys)
#   AB4240R.bl  Roche AMYLB42 / AMYLB40 from the same sample (same ID, day, sample)
#   GFAPR.bl    Roche LBTESTCD "GFAP"
#   NFLR.bl     Roche LBTESTCD "NF-L"
one_unit <- function(u, what) {
  u <- unique(chr(u[!is.na(u) & nzchar(chr(u))]))
  check(length(u) <= 1, paste0(what, ": more than one result unit; add a conversion."))
  if (length(u)) u else ""
}
marker_bl <- function(d, day, value, col) {
  out <- data.frame(id = chr(d$BID), day = num(d[[day]]), value = num(d[[value]])) %>%
    filter(id %in% ppl$id, !is.na(day), !is.na(value), day <= 0) %>%
    group_by(id) %>% slice_max(day, n = 1, with_ties = FALSE) %>% ungroup() %>%
    select(id, value)
  names(out)[2] <- col
  out
}
pt <- g("biomarker_pTau217")
pt_codes <- unique(chr(pt$TESTCD)[grepl("217", chr(pt$TESTCD)) | grepl("217", chr(pt$TEST))])
check(length(pt_codes) == 1, paste0("biomarker_pTau217: expected one p-tau217 test code, found ",
  length(pt_codes), "; set it explicitly in the build script."))
pt <- pt[chr(pt$TESTCD) %in% pt_codes, ]
pt_unit <- one_unit(pt$ORRESU, "biomarker_pTau217")
ro_all <- g("biomarker_Plasma_Roche_Results")
roche <- function(code) {
  d <- ro_all[chr(ro_all$LBTESTCD) %in% code, ]
  check(nrow(d) > 0, paste0("biomarker_Plasma_Roche_Results: no ", code, " rows."))
  attr(d, "unit") <- one_unit(d$LABORESU, paste("biomarker_Plasma_Roche_Results", code))
  d
}
ro <- roche("TPP217"); gf <- roche("GFAP"); nf <- roche("NF-L")
# Abeta42/40: both results numeric and from the same sample
ab_one <- function(code) {
  d <- roche(code)
  data.frame(BID = chr(d$BID), LABD_DAYS_T0 = num(d$LABD_DAYS_T0),
    SAMPLE_ID = chr(d$SAMPLE_ID), v = num(d$LABRESN)) %>%
    filter(!is.na(v), !is.na(LABD_DAYS_T0)) %>%
    distinct(BID, LABD_DAYS_T0, SAMPLE_ID, .keep_all = TRUE) %>%
    structure(unit = attr(d, "unit"))
}
# Factor to pg/mL for a mass concentration unit, so the two results can differ in unit
to_pg_ml <- function(u, what) {
  f <- c("pg/ml" = 1, "ng/ml" = 1e3, "fg/ml" = 1e-3, "ng/l" = 1, "ug/l" = 1e3)[gsub(" ", "", tolower(u))]
  check(!is.na(f), paste0(what, ": result unit is not a known mass concentration; add a conversion."))
  unname(f)
}
a42 <- ab_one("AMYLB42"); a40 <- ab_one("AMYLB40")
ab <- inner_join(a42, a40, by = c("BID", "LABD_DAYS_T0", "SAMPLE_ID"), suffix = c("42", "40")) %>%
  filter(v40 > 0) %>%
  mutate(ratio = (v42 * to_pg_ml(attr(a42, "unit"), "Roche AMYLB42")) /
    (v40 * to_pg_ml(attr(a40, "unit"), "Roche AMYLB40")))
ppl <- ppl %>%
  left_join(marker_bl(pt, "COLLECTION_DATE_DAYS_T0", "ORRES", "PTAU217.bl"), by = "id") %>%
  left_join(marker_bl(ro, "LABD_DAYS_T0", "LABRESN", "PTAU217R.bl"), by = "id") %>%
  left_join(marker_bl(ab, "LABD_DAYS_T0", "ratio", "AB4240R.bl"), by = "id") %>%
  left_join(marker_bl(gf, "LABD_DAYS_T0", "LABRESN", "GFAPR.bl"), by = "id") %>%
  left_join(marker_bl(nf, "LABD_DAYS_T0", "LABRESN", "NFLR.bl"), by = "id")
# digits: rounding of slider limits and the slider step (10^-digits)
a4learnMarkers <- list(
  PTAU217.bl = list(label = "Plasma p-tau217 (Lilly MSD)", unit = pt_unit, digits = 2),
  PTAU217R.bl = list(label = "Plasma p-tau217 (Roche Elecsys)", unit = attr(ro, "unit"), digits = 2),
  AB4240R.bl = list(label = "Plasma A\u03b242/A\u03b240 (Roche Elecsys)", unit = "", digits = 4),
  GFAPR.bl = list(label = "Plasma GFAP (Roche Elecsys)", unit = attr(gf, "unit"), digits = 0),
  NFLR.bl = list(label = "Plasma NfL (Roche Elecsys)", unit = attr(nf, "unit"), digits = 1))
marker_cols <- names(a4learnMarkers)
marker_counts <- ppl %>% group_by(cohort) %>%
  summarise(across(all_of(c("CL.bl", marker_cols)), ~ sum(!is.na(.x))), participants = n(),
    .groups = "drop") %>% as.data.frame()

# Outcomes ----
codes_seen <- unique(chr(adqs$QSTESTCD))
present <- lapply(outcome_codes, function(cand) cand[cand %in% codes_seen])
present <- present[lengths(present) > 0]
code_outcome <- setNames(rep(names(present), lengths(present)), unlist(present))
skipped <- setdiff(names(outcome_codes), names(present))
check(length(present) > 0, "ADQS: none of the configured outcome codes were found.")
qs <- adqs %>%
  transmute(id = chr(BID), code = chr(QSTESTCD), visit = chr(AVISIT), visit_num = num(AVISIT),
    weeks = num(ADURW), value = num(QSSTRESN), is_bl = chr(QSBLFL) %in% "Y",
    anl = chr(ANL01FL) %in% "Y") %>%
  filter(code %in% names(code_outcome), id %in% ppl$id, nzchar(visit), !is.na(visit)) %>%
  left_join(select(ppl, id, cohort), by = "id") %>%
  left_join(visit_phase, by = c("cohort", "visit_num"))
# Codes absent from the dictionary (e.g. LEARN analysis visits between its
# scheduled ones) follow the dictionary's own rule by A4 visit number:
# 6-66 original, 67-699 later follow-up, anything else dropped.
by_rule <- is.na(qs$phase) & !(paste(qs$cohort, qs$visit_num) %in%
  paste(visit_phase$cohort, visit_phase$visit_num))
rule_codes <- sort(unique(paste(qs$cohort[by_rule], qs$visit[by_rule])))
qs$phase[by_rule] <- ifelse(qs$visit_num[by_rule] >= 6 & qs$visit_num[by_rule] <= 66, "original",
  ifelse(qs$visit_num[by_rule] >= 67 & qs$visit_num[by_rule] < 700, "extension", NA))
qs <- qs %>%
  mutate(outcome = unname(code_outcome[code]),
    phase = ifelse(is_bl, "original", phase)) %>%
  filter(!is.na(value), !is.na(weeks)) %>%
  select(-visit_num)

# Outcome-specific baseline: the row flagged QSBLFL == "Y" where the outcome
# has flags (PACC, MMSE). ADQS sets no flag for some outcomes (CDR-SB, CFI);
# for those the baseline is the latest result on or before time zero
# (ADURW <= 0), the rule used for baseline CDR Global. For CFI this is the
# screening visit (001), as in the primary analysis.
flagged <- unique(qs$outcome[qs$is_bl])
bl_rule <- setdiff(names(present), flagged)
qs <- qs %>%
  group_by(id, outcome) %>%
  mutate(is_bl = if (outcome[1] %in% flagged) is_bl else {
    k <- which(weeks <= 0)
    seq_along(weeks) %in% (if (length(k)) k[which.max(weeks[k])] else integer())
  }) %>%
  ungroup() %>%
  mutate(phase = ifelse(is_bl, "original", phase)) %>%
  filter(!is.na(phase))  # screening and unscheduled rows go unless they are baseline
bl <- qs %>% filter(is_bl)
check(!anyDuplicated(bl[, c("id", "outcome")]), "ADQS: more than one baseline row per participant and outcome.")
qs <- qs %>%
  inner_join(select(bl, id, outcome, value_bl = value, weeks_bl = weeks), by = c("id", "outcome")) %>%
  filter(is_bl | weeks > weeks_bl)

# Duplicate participant x outcome x visit rows: prefer the analysis-flagged
# record, then the earliest. Fail if a tie remains.
qs <- qs %>%
  group_by(id, outcome, visit) %>%
  arrange(desc(is_bl), desc(anl), weeks, .by_group = TRUE) %>%
  mutate(rank = row_number(), tie = n() > 1 & sum(anl) != 1 & !any(is_bl)) %>%
  ungroup()
n_dup <- sum(qs$rank > 1)
qs <- qs %>% filter(rank == 1) %>% select(-rank, -tie)
check(!anyDuplicated(qs[, c("id", "outcome", "visit")]), "Unresolved duplicate participant-outcome-visit rows.")

# Time: ADURW is the study week. Years use weeks * 7 / 365.25, measured from
# the outcome's baseline row. Nominal visit time is the median for the
# cohort, outcome and visit code; visit codes are never parsed as times.
a4learn <- qs %>%
  mutate(weeks = weeks - weeks_bl, years = weeks * 7 / 365.25, change = value - value_bl) %>%
  group_by(cohort, outcome, visit) %>%
  mutate(nominal_years = ifelse(is_bl, 0, round(stats::median(years), 2))) %>%
  ungroup() %>%
  inner_join(select(ppl, -tx, -mitt), by = c("id", "cohort")) %>%
  transmute(id, cohort = factor(cohort, c("A4", "LEARN")),
    arm = factor(arm, c("Placebo", "Solanezumab", "LEARN")),
    phase = factor(phase, c("original", "extension")),
    outcome = factor(outcome, names(present)), visit, weeks, years, nominal_years,
    value, value_bl, change, is_bl, cdr_global_bl, AGE, APOE4, EDUC, SEX, CL.bl, SUVR.bl,
    across(all_of(marker_cols))) %>%
  arrange(id, outcome, years) %>%
  as.data.frame()

check(nrow(a4learn) > 0, "The assembled data set is empty.")
lost <- setdiff(names(present), unique(as.character(a4learn$outcome[!a4learn$is_bl])))
check(!length(lost), paste0("Outcomes with no follow-up rows after assembly: ",
  paste(lost, collapse = ", "), ". Check their baseline and visit rules."))
check(all(a4learn$cdr_global_bl == 0), "Internal: baseline CDR-G rule not enforced.")
check(all(a4learn$years[!a4learn$is_bl] > 0), "Internal: post-baseline rows with non-positive time.")
check(all(a4learn$arm[a4learn$cohort == "LEARN"] == "LEARN"), "Internal: LEARN arm mislabelled.")

a4learnCounts <- bind_rows(counts)
a4learnSource <- paste("A4LEARN", as.character(packageVersion("A4LEARN")))
a4learnDate <- format(Sys.Date())
a4learnDownload <- tryCatch(as.character(g("data_download_date")), error = function(e) NA_character_)
a4learnSchema <- "3"
a4learnRules <- c(
  "Participants: enrolled A4 modified ITT (MITTFL = 1) and all enrolled LEARN; screen failures excluded.",
  "Eligibility: baseline global CDR (cdr$CDGLOBAL, latest on or before time zero) equal to 0. Later progression is kept.",
  paste0("Outcomes: ADQS QSSTRESN (raw score), QSTESTCD ", paste(names(present),
    vapply(present, paste, "", collapse = " or "), sep = " = ", collapse = ", "),
    "; baseline is the outcome's QSBLFL = Y row where ADQS flags one (",
    paste(flagged, collapse = ", "), "), otherwise the latest result with ADURW <= 0 (",
    if (length(bl_rule)) paste(bl_rule, collapse = ", ") else "none", ")."),
  "Phase: visits_datadic VISITGROUP by SUBSTUDY and AVISIT. Original = A4 visit <= 66 or its LEARN equivalent; extension = later visits. Screening and unscheduled visits dropped except baseline rows. AVISIT codes not in the dictionary: 6-66 original, 67-699 extension, others dropped.",
  "Time: ADURW weeks from the outcome's baseline, years = weeks * 7 / 365.25; nominal time is the median per cohort, outcome and visit.",
  "Duplicates: one record per participant, outcome and visit (analysis flag, then earliest).",
  "APOE4: observed carrier status (APOEGNPRSNFLG); missing genotype stays missing.",
  paste0("Plasma biomarkers: latest numeric result on or before time zero. p-tau217 from ",
    "biomarker_pTau217 (Lilly MSD) and Roche Elecsys TPP217; Roche Elecsys GFAP and NF-L; ",
    "Abeta42/40 = Roche AMYLB42 / AMYLB40 from the same sample, both converted to pg/mL. Non-numeric results are missing.",
    " Units: ", paste(vapply(a4learnMarkers, function(m) paste0(m$label, " ",
      if (nzchar(m$unit)) m$unit else "(ratio or none recorded)"), ""), collapse = "; "), "."))

sup <- function(x) ifelse(x < min_cell, paste0("<", min_cell), as.character(x))
sink("output/a4learn_build_report.txt")
cat(a4learnSource, "| built", a4learnDate, "| download", a4learnDownload, "| schema", a4learnSchema, "\n\n")
cat("Eligibility accounting (participants; cells under", min_cell, "suppressed)\n")
print(transform(a4learnCounts, A4 = sup(A4), LEARN = sup(LEARN)), row.names = FALSE)
cat("\nOutcomes skipped (code not in ADQS):", if (length(skipped)) paste(skipped, collapse = ", ") else "none", "\n")
cat("Duplicate visit records resolved:", sup(n_dup), "\n")
cat("AVISIT codes not in visits_datadic, phase by visit number:",
  if (length(rule_codes)) paste(rule_codes, collapse = ", ") else "none", "\n")
cat("\nParticipants with a baseline biomarker value, by cohort\n")
mc <- marker_counts; for (v in setdiff(names(mc), "cohort")) mc[[v]] <- sup(mc[[v]])
print(mc, row.names = FALSE)
cat("\nParticipants with follow-up by outcome, cohort and phase\n")
fu <- a4learn %>% filter(!is_bl) %>% group_by(outcome, cohort, phase) %>%
  summarise(participants = n_distinct(id), last_year_10plus = {
    v <- tapply(id, nominal_years, function(z) length(unique(z)))
    y <- as.numeric(names(v))[v >= min_cell]; if (length(y)) max(y) else NA }, .groups = "drop")
print(transform(fu, participants = sup(participants)), row.names = FALSE)
cat("\nRules\n"); cat(paste("-", a4learnRules), sep = "\n")
sink()

save(a4learn, a4learnSource, a4learnDate, a4learnDownload, a4learnSchema, a4learnRules,
  a4learnCounts, a4learnMarkers, file = out)
message("Wrote ", out, " and output/a4learn_build_report.txt")
invisible(NULL)
