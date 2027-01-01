# Build the ADNI analysis file used by the app's pilot-estimate tabs.
#
# Source: ADNIMERGE2 (CDISC-style ADSL/ADQS plus Elecsys CSF, UC Berkeley
# amyloid PET, and C2N plasma tables).
#
# Run from the repository root:
#   Rscript data-raw/build_adni.R [output file]   (default: adni.rdata)
#
# The output holds participant-level data and is gitignored. Do not commit it.
# The script prints nothing about participants. Checks fail with a message
# that names the problem without echoing data values.
#
# Output objects:
#   adni       long data, one row per participant x outcome x nominal visit
#              RID, PARAM, M (nominal month, multiple of 6), Years.bl, AVAL,
#              followed by baseline characteristics repeated on each row.
#   adniDate   build date
#   adniSource ADNIMERGE2 version

suppressPackageStartupMessages({
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "adni.rdata"

g <- function(x) getExportedValue("ADNIMERGE2", x)
rid <- function(x) ADNIMERGE2::convert_usubjid_to_rid(as.character(x))
# Numeric values; strips censoring marks such as "<200" or ">1700"
num <- function(x) suppressWarnings(as.numeric(gsub("[<>]", "", as.character(x))))
dte <- function(x) as.Date(x)
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)

# Biomarker measurements within this many days of enrollment count as baseline
baseline_window <- 180

# Subject level (ADSL) ----
adsl <- g("ADSL") %>%
  transmute(
    RID = rid(USUBJID),
    ORIGPROT = as.character(ORIGPROT),
    ENRLDT = dte(ENRLDT),
    AGE = num(AGE),
    PTGENDER = factor(as.character(SEX)),
    PTEDUCAT = num(EDUC),
    PTETHCAT = factor(as.character(ETHNIC)),
    PTRACCAT = factor(as.character(RACE)),
    DX.bl = factor(as.character(DX), levels = c("CN", "MCI", "DEM")),
    AMYSTAT.bl = factor(as.character(AMYSTAT), levels = c("Non Elevated", "Elevated")),
    APOE4 = stringr::str_count(as.character(APOE), "4"),
    MMSE.bl = num(MMSCORE),
    CDRSB.bl = num(CDRSB),
    # Global CDR at baseline; 1, 2 and 3 are grouped so no small level shows alone
    CDGLOBAL.bl = factor(cut(num(CDGLOBAL), c(-Inf, 0.25, 0.75, Inf),
      labels = c("0", "0.5", "1 or more")), levels = c("0", "0.5", "1 or more")),
    LDELTOTAL.bl = num(LDELTOTL)
  )
check(!anyNA(adsl$RID), "ADSL: some USUBJID values did not convert to RID.")
check(!anyDuplicated(adsl$RID), "ADSL: RID is not unique.")

# Measurement closest to enrollment, within the baseline window
closest_to_enrollment <- function(d, vars) {
  d %>%
    inner_join(select(adsl, RID, ENRLDT), by = "RID") %>%
    mutate(gap = abs(as.numeric(date - ENRLDT))) %>%
    filter(!is.na(gap), gap <= baseline_window) %>%
    group_by(RID) %>%
    slice_min(gap, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(RID, all_of(vars))
}

# CSF, Roche Elecsys ----
csf_bl <- g("UPENNBIOMK_ROCHE_ELECSYS") %>%
  transmute(RID = num(RID), date = dte(EXAMDATE),
    ABETA42.bl = num(ABETA42), PTAU.bl = num(PTAU)) %>%
  filter(!is.na(ABETA42.bl) | !is.na(PTAU.bl)) %>%
  closest_to_enrollment(c("ABETA42.bl", "PTAU.bl")) %>%
  mutate(PTAU_ABETA42.bl = PTAU.bl / ABETA42.bl)
check(nrow(csf_bl) > 0, "Elecsys: no baseline CSF records matched ADSL.")

# Amyloid PET, Centiloids (all tracers) ----
amy <- g("UCBERKELEY_AMY_6MM") %>%
  transmute(RID = num(RID), date = dte(SCANDATE), CL = num(CENTILOIDS)) %>%
  filter(!is.na(RID), !is.na(date), !is.na(CL)) %>%
  distinct(RID, date, .keep_all = TRUE)
amy_bl <- amy %>%
  closest_to_enrollment(c("date", "CL")) %>%
  rename(date.bl = date, CL.bl = CL)
check(nrow(amy_bl) > 0, "Amyloid PET: no baseline scans matched ADSL.")

# Plasma %p-tau217, C2N PrecivityAD2 ----
plasma_bl <- g("C2N_PRECIVITYAD2_PLASMA") %>%
  transmute(RID = num(RID), date = dte(EXAMDATE), PTAU217.bl = num(pT217_npT217_C2N)) %>%
  filter(!is.na(PTAU217.bl)) %>%
  closest_to_enrollment("PTAU217.bl")

# Longitudinal clinical outcomes (ADQS) ----
params <- c(ADASTT11 = "ADAS11", ADASTT13 = "ADAS13", MMSCORE = "MMSE",
  CDRSB = "CDRSB", MPACCTRAILSB = "mPACCtrailsB")
qs <- g("ADQS") %>%
  filter(PARAMCD %in% names(params)) %>%
  transmute(RID = rid(USUBJID), PARAM = unname(params[as.character(PARAMCD)]),
    date = dte(ADT), AVAL = num(AVAL), bl = ABLFL %in% "Y") %>%
  filter(!is.na(RID), !is.na(date), !is.na(AVAL))
qs_bl <- qs %>%
  filter(bl) %>%
  group_by(RID, PARAM) %>%
  slice_min(date, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(RID, PARAM, date.bl = date)
check(setequal(unique(qs_bl$PARAM), params), "ADQS: baseline records missing for some outcomes.")

long <- bind_rows(
  qs %>% inner_join(qs_bl, by = c("RID", "PARAM")) %>%
    select(RID, PARAM, date, date.bl, AVAL),
  amy %>% inner_join(select(amy_bl, RID, date.bl), by = "RID") %>%
    transmute(RID, PARAM = "CL", date, date.bl, AVAL = CL)
) %>%
  mutate(Years.bl = as.numeric(date - date.bl) / 365.25) %>%
  filter(Years.bl >= 0) %>%
  # Nominal visit: nearest 6 months. Only the baseline record sits at M = 0;
  # one record (the closest to nominal) is kept per visit.
  mutate(M = 6 * round(2 * Years.bl), is_bl = date == date.bl) %>%
  filter(M > 0 | is_bl) %>%
  group_by(RID, PARAM, M) %>%
  slice_min(abs(Years.bl - M / 12), n = 1, with_ties = FALSE) %>%
  ungroup()

# Assemble ----
adni <- long %>%
  select(RID, PARAM, M, Years.bl, AVAL) %>%
  inner_join(select(adsl, -ENRLDT), by = "RID") %>%
  left_join(csf_bl, by = "RID") %>%
  left_join(select(amy_bl, RID, CL.bl), by = "RID") %>%
  left_join(plasma_bl, by = "RID") %>%
  mutate(PARAM = factor(PARAM, levels = c(unname(params), "CL"))) %>%
  arrange(RID, PARAM, M) %>%
  as.data.frame()

check(nrow(adni) > 0, "The assembled data set is empty.")
check(all(table(adni$PARAM[adni$M == 0]) > 0), "Some outcomes have no baseline rows.")
check(!anyDuplicated(adni[, c("RID", "PARAM", "M")]), "Duplicate participant-outcome-visit rows.")

adniDate <- format(Sys.Date())
adniSource <- paste("ADNIMERGE2", as.character(packageVersion("ADNIMERGE2")))
save(adni, adniDate, adniSource, file = out)
invisible(NULL)
