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
#                   PTAU217.bl and PTAU217R.bl (plasma p-tau217, two assays).
#   a4learnSource   A4LEARN package version
#   a4learnDate     build date
#   a4learnDownload data download date recorded in the package, if any
#   a4learnSchema   schema version ("2")
#   a4learnRules    derivation rules (character vector)
#   a4learnCounts   aggregate eligibility accounting (data frame of counts)
#   a4learnMarkers  label and unit for each p-tau217 column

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
# App outcome -> candidate ADQS QSTESTCD values, first present wins. Outcomes
# with no code present are skipped with a note in the report.
outcome_codes <- list(PACC = "PACC", CDRSB = "CDRSB", MMSE = c("MMSCORE", "MMSE"),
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

# Plasma p-tau217 baselines ----
# Two assays, each the latest numeric result on or before time zero (the same
# rule as baseline CDR). Results that are not numeric (e.g. below a limit of
# quantification) are missing. Missing values stay missing; the app excludes
# them only when the user narrows that criterion.
#   PTAU217.bl  biomarker_pTau217 (the test code containing "217")
#   PTAU217R.bl biomarker_Plasma_Roche_Results, LBTESTCD "TPP217" (Roche Elecsys)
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
pt_lab <- unique(chr(pt$NAM[!is.na(pt$NAM) & nzchar(chr(pt$NAM))]))
pt_unit <- one_unit(pt$ORRESU, "biomarker_pTau217")
ro <- g("biomarker_Plasma_Roche_Results")
ro <- ro[chr(ro$LBTESTCD) %in% "TPP217", ]
check(nrow(ro) > 0, "biomarker_Plasma_Roche_Results: no TPP217 rows.")
ro_unit <- one_unit(ro$LABORESU, "biomarker_Plasma_Roche_Results TPP217")
ppl <- ppl %>%
  left_join(marker_bl(pt, "COLLECTION_DATE_DAYS_T0", "ORRES", "PTAU217.bl"), by = "id") %>%
  left_join(marker_bl(ro, "LABD_DAYS_T0", "LABRESN", "PTAU217R.bl"), by = "id")
a4learnMarkers <- list(
  PTAU217.bl = list(label = paste0("Plasma p-tau217 (",
    if (length(pt_lab) == 1) pt_lab else "A4LEARN pTau217 file", ")"), unit = pt_unit),
  PTAU217R.bl = list(label = "Plasma p-tau217 (Roche Elecsys)", unit = ro_unit))
marker_counts <- ppl %>% group_by(cohort) %>%
  summarise(across(c(CL.bl, PTAU217.bl, PTAU217R.bl), ~ sum(!is.na(.x))), participants = n(),
    .groups = "drop") %>% as.data.frame()

# Outcomes ----
codes_seen <- unique(chr(adqs$QSTESTCD))
present <- unlist(lapply(outcome_codes, function(cand) cand[cand %in% codes_seen][1]))
present <- present[!is.na(present)]
skipped <- setdiff(names(outcome_codes), names(present))
check(length(present) > 0, "ADQS: none of the configured outcome codes were found.")
qs <- adqs %>%
  transmute(id = chr(BID), code = chr(QSTESTCD), visit = chr(AVISIT), visit_num = num(AVISIT),
    weeks = num(ADURW), value = num(QSSTRESN), is_bl = chr(QSBLFL) %in% "Y",
    anl = chr(ANL01FL) %in% "Y") %>%
  filter(code %in% present, id %in% ppl$id, nzchar(visit), !is.na(visit)) %>%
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
  mutate(outcome = names(present)[match(code, present)],
    phase = ifelse(is_bl, "original", phase)) %>%
  filter(!is.na(phase), !is.na(value), !is.na(weeks)) %>%
  select(-visit_num)

# Outcome-specific baseline: the row flagged QSBLFL == "Y" (PACC and CFI use
# different baseline visits in the primary analysis).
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
    PTAU217.bl, PTAU217R.bl) %>%
  arrange(id, outcome, years) %>%
  as.data.frame()

check(nrow(a4learn) > 0, "The assembled data set is empty.")
check(all(a4learn$cdr_global_bl == 0), "Internal: baseline CDR-G rule not enforced.")
check(all(a4learn$years[!a4learn$is_bl] > 0), "Internal: post-baseline rows with non-positive time.")
check(all(a4learn$arm[a4learn$cohort == "LEARN"] == "LEARN"), "Internal: LEARN arm mislabelled.")

a4learnCounts <- bind_rows(counts)
a4learnSource <- paste("A4LEARN", as.character(packageVersion("A4LEARN")))
a4learnDate <- format(Sys.Date())
a4learnDownload <- tryCatch(as.character(g("data_download_date")), error = function(e) NA_character_)
a4learnSchema <- "2"
a4learnRules <- c(
  "Participants: enrolled A4 modified ITT (MITTFL = 1) and all enrolled LEARN; screen failures excluded.",
  "Eligibility: baseline global CDR (cdr$CDGLOBAL, latest on or before time zero) equal to 0. Later progression is kept.",
  paste0("Outcomes: ADQS QSSTRESN (raw score), QSTESTCD ", paste(names(present), present, sep = " = ", collapse = ", "),
    "; baseline is the outcome's QSBLFL = Y row (PACC AVISIT 006, CFI 001 in the primary analysis)."),
  "Phase: visits_datadic VISITGROUP by SUBSTUDY and AVISIT. Original = A4 visit <= 66 or its LEARN equivalent; extension = later visits. Screening and unscheduled visits dropped except baseline rows. AVISIT codes not in the dictionary: 6-66 original, 67-699 extension, others dropped.",
  "Time: ADURW weeks from the outcome's baseline, years = weeks * 7 / 365.25; nominal time is the median per cohort, outcome and visit.",
  "Duplicates: one record per participant, outcome and visit (analysis flag, then earliest).",
  "APOE4: observed carrier status (APOEGNPRSNFLG); missing genotype stays missing.",
  paste0("Plasma p-tau217: latest numeric result on or before time zero, from biomarker_pTau217 (",
    if (nzchar(pt_unit)) pt_unit else "unit not recorded", ") and Roche Elecsys TPP217",
    if (nzchar(ro_unit)) paste0(" (", ro_unit, ")"), "; non-numeric results are missing."))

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
print(transform(marker_counts, CL.bl = sup(CL.bl), PTAU217.bl = sup(PTAU217.bl),
  PTAU217R.bl = sup(PTAU217R.bl), participants = sup(participants)), row.names = FALSE)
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
