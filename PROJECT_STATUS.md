# Power app: project status

Last updated: 2027-01-01 (Claude session implementing the A4/LEARN and mmrm handoff of 2027-01-01; second pass after Michael's answers)

## Scope and goal

Add an A4/LEARN preclinical pilot-data section parallel to ADNI, move marginal repeated-measures pilot fits from `nlme::gls()` to `mmrm`, and improve labels, documentation, reproducibility and tests. Production deployment is left to Michael after review.

## Working state

- Repository: `atri-biostats/power`, branch `feature/a4learn-mmrm` (from `master` at `8dc869a`). Not pushed.
- Commit `959fbf4`: tracks `R/`, `tests/` and `.github/`. These were in the local checkout and the deployed bundle but had never been committed, so a fresh clone of `master` could not launch.
- Commit `639f113`: mmrm adapter, ADNI migration, A4/LEARN builder and pages, tests, docs.
- Commit `ba77fc9`: phase from the visit dictionary, LEARN later follow-up without solanezumab, heterogeneous Toeplitz option, real-data build and tests.
- Commit `0a00d99`: plasma p-tau217 filters across A4 and LEARN and an A4 plot fix.
- Commit `041cef8`: Roche plasma Aβ42/Aβ40, GFAP and NfL filters; the `biomarker_pTau217` assay labelled Lilly MSD (pilot file schema 3).
- Commits `679cdfc` and `7f5f04f`: on all four study pages, participant counts by visit print in the bottom margin of the observed-mean plot, below the axis title (risk-table style), replacing the separate bar chart (`count_plot()` removed).
- Follow-up commit: A4/LEARN CDR-SB and CFI restored (they had been silently dropped); ADNI baseline CDR Global filter (ADNI pilot file rebuilt).
- Deployment record: `rsconnect/shinyapps.io/atrihub/power.dcf` has account `atrihub`, app ID 2791729, URL https://atrihub.shinyapps.io/power/. It is gitignored and left unchanged. Hosted build outcome not inspected.

## Changed and new files

- `R/fit_mmrm.R` (new): shared mmrm fitting layer. It provides `fit_pilot_mmrm()` (csh/us/ar1h/toeph, REML, Satterthwaite; retries from empirical starting values, the same model, before reporting failure), `pilot_contrast()`, `check_pilot_cov()`, `equally_spaced()` and `print_mmrm_summary()`. Residual covariance comes from `mmrm::VarCorr()`, not `vcov()`.
- `R/mod_adni_mmrm.R`: now uses the adapter. AR(1) and Toeplitz fits are refused when the supported visits are unequally spaced.
- `global.R`:
  - `load_pilot()` loads each study's file in an isolated environment and validates it (objects, columns, schema).
  - `adni_available` and `a4_available` are independent flags.
  - `adni_change_data()` was moved out of the module.
  - Study-neutral `pid` and `vyears` columns are used by the shared summaries.
  - The sensitivity-range labels were rewritten.
  - The `nlme` attach, `print_gls_summary()` and `full_cor()` were removed.
- `R/a4learn.R`, `R/mod_a4_criteria.R`, `R/mod_a4_slope.R`, `R/mod_a4_mmrm.R` (new): the A4/LEARN section.
- `data-raw/build_a4learn.R` (new): offline builder. Phase comes from `A4LEARN::visits_datadic`; an optional `--codebook` step writes aggregate coded values.
- `validation/compare_gls_mmrm.R` (new): GLS and mmrm agreement and timing. Output goes to `output/`.
- Tests: `helper-a4fixture.R` (synthetic A4/LEARN file), `test-mod-a4.R`, `test-availability.R`; the existing tests were updated for the new labels.
- `DESCRIPTION` (2.1.0; `mmrm` in Imports, `nlme` in Suggests), `renv.lock` (added mmrm 0.3.19, TMB, checkmate, backports; nothing else changed; longpower stays GitHub `mcdonohue/longpower@ad7db87`), `README.md`, `R/about.R`, `ui.R`, `server.R`, `.gitignore`.

## Decisions and assumptions

- **Fitting packages.** `lmer` stays for the rate-of-change pages, because the Liu-Liang, Diggle and Edland methods need random intercept and slope variance components. The ADNI slope page used `lmer`, not `gls`, so only the ADNI MMRM page was migrated.
- **Pilot contrast.** The MMRM pilot contrast is the mean model prediction of change at the last supported visit, averaged over the sample's covariates. Its interval is a Wald interval from the asymptotic coefficient covariance, the same convention as the old GLS code. Satterthwaite degrees of freedom appear only in the model-summary table.
- **Sensitivity range.** The pilot band is relabelled "Sensitivity range from uncertainty in pilot decline". When the pilot interval crosses zero it shows "not estimable", with no ribbon. CSV columns were renamed to `N_sens_low` and `N_sens_high`.
- **A4/LEARN eligibility and treatment.**
  - Baseline global CDR is taken from `cdr$CDGLOBAL`, the latest assessment on or before time zero (`CDADTC_DAYS_T0 <= 0`; A4 randomization, LEARN baseline exam), and must equal 0. Michael confirmed this rule. It applies at build time and is checked again at load.
  - A4 is restricted to modified ITT (`MITTFL = 1`). All enrolled LEARN participants are included, and SF is excluded.
  - APOE4 uses observed `APOEGNPRSNFLG`. The imputed analysis flag is not used.
  - By default, solanezumab participants are excluded and only the original phase is used.
  - Including solanezumab adds `years:sol` (slope) or `visit:sol` (MMRM) terms, so the reference trajectory stays untreated. Outputs then carry a treatment-influenced warning.
  - Phase: `visits_datadic` VISITGROUP by SUBSTUDY and AVISIT. A4 visits up to 66 (week 240) and their LEARN equivalents are "original"; later visits are "extension". Screening and unscheduled visits are dropped except baseline rows (CFI's baseline is screening visit 001). AVISIT codes missing from the dictionary (A4 118, 120, 707; LEARN 019 to 097 in steps of 6) follow the same rule by number: 6 to 66 original, 67 to 699 extension, others dropped.
  - Follow-up after week 240: LEARN participants stay untreated, so their later visits need only the extension choice. A4 open-label visits also require including solanezumab participants, because original placebo participants could receive drug there.
- **A4/LEARN outcomes and time.**
  - Outcomes are raw `ADQS$QSSTRESN`: PACC, CDR-SB (QSTESTCD `CDRSB` in A4, `CDSOB` in LEARN), MMSE and CFI (`CFITOTAL`). Michael confirmed PACC baseline 006 and CFI baseline 001 match the study rules.
  - ADQS sets `QSBLFL = "Y"` only for PACC and MMSE. CDR-SB and CFI use the latest result with `ADURW <= 0`, the baseline CDR Global rule; every CFI baseline lands on visit 001. Until 2027-01-01 these two outcomes were silently dropped because they had no flagged baseline, and LEARN CDR-SB was missed because only the first matching code was used. The builder now stops if any configured outcome has no follow-up rows.
  - Change is computed from that baseline. The MMRM uses post-baseline rows only, adjusting for baseline (no deterministic zero response).
  - Time is ADURW weeks from the outcome's baseline × 7 / 365.25. Nominal visit time is the median for each cohort, outcome and visit code.
  - Pooled A4 + LEARN is an empirical-mixture fit with no cohort adjustment, and it is labelled that way. Michael decided (2027-01-01) that biomarker-defined populations are handled by filtering only: no marker-by-time interaction terms and no reweighting to a screened population.
- **ADNI CDR Global filter.** `CDGLOBAL.bl` comes from ADNIMERGE2 `ADSL$CDGLOBAL`, grouped as 0, 0.5 and 1 or more so small higher levels never show alone. Each level has at least 10 participants. The A4-like preset adds CDR Global 0. The Clarity AD-like preset adds 0.5 or more, slightly broader than Clarity's 0.5 to 1 because of the grouping. The loader refuses an `adni.rdata` without the column, so the deployed file must be rebuilt.
- **A4/LEARN biomarker filters.** Baseline filters that apply to A4, LEARN or both: amyloid PET (Centiloid); plasma p-tau217 from `biomarker_pTau217` (`PTAU217.bl`, U/mL, Lilly MSD per Michael) and Roche Elecsys `TPP217` (`PTAU217R.bl`); Roche Elecsys Aβ42/Aβ40 (`AB4240R.bl`), GFAP (`GFAPR.bl`) and NfL (`NFLR.bl`, LBTESTCD `NF-L`). Each value is the latest numeric result on or before time zero; non-numeric results are missing. The ratio uses AMYLB42 and AMYLB40 from the same participant, day and sample. The two tests report different units, so both are converted to pg/mL first (the builder stops on an unrecognized unit). `a4learnMarkers` stores each label, unit and display digits, which set the slider range rounding and step. The separate `biomarker_AB_Test` file (another Aβ assay) is not used. As with other criteria, missing values are excluded only once a criterion is narrowed.
- **Toeplitz.** gls has no Toeplitz class, so the A4 primary analysis used `corARMA(p = visits - 1)` as a stand-in (Michael). An AR(K - 1) correlation over K visits is a general stationary correlation by lag, so mmrm `toeph` fits the same structure directly. It is an option on both MMRM pages. Both MMRM pages default to unstructured (Michael, 2027-01-01): A4/LEARN changed from Toeplitz, which is refused when the selected visits are unequally spaced, and ADNI from compound symmetric, for consistency. The spline pilot model is still not implemented.

## Checks run

- `Rscript tests/testthat.R`: FAIL 0 | WARN 0 | SKIP 0 | PASS 177, both with the synthetic A4/LEARN fixture and with the real `a4learn.rdata` (`POWER_A4LEARN_DATA`), using real `adni.rdata`. Availability is covered with none, ADNI only, A4/LEARN only, both, and malformed files. Every covariance structure, including Toeplitz, is fit on both studies.
- `Rscript data-raw/build_a4learn.R` ran on A4LEARN (exit 0). All four outcome codes were found. All four outcomes have at least 10 participants with follow-up in each cohort. All five plasma markers have at least 10 baseline values in each cohort, and the median Aβ42/Aβ40 is on the expected scale (between 0.02 and 0.3). Aggregate accounting is in `output/a4learn_build_report.txt`, whose tables show as placeholders under the local print mask.
- GLS and mmrm agreement on real ADNI (`validation/compare_gls_mmrm.R`; 256 scenarios: 4 presets × 4 outcomes × 2 durations × 4 structures × ±age): see below.
- Browser with the synthetic fixture: all five plasma sliders render with the stored labels and steps, with no server errors. The server log showed the A4 mean-change plot failing in plotly, because the visit-time column was a one-dimensional array; this was also present in the earlier pass. Fixed, with a test that builds the plots through plotly. The real-data pages were not viewed, because they show data-derived output.

## Validation results (ADNI, GLS versus mmrm)

Run on 2027-01-01 with nlme 3.1-173, mmrm 0.3.19, longpower 1.1.0 and R 4.5.2 on this Mac. Of 256 scenarios, 225 were compared on identical data rows, fixed effects and REML. Full results are in `output/gls_mmrm_comparison.csv` (gitignored; aggregate only). The GLS reference for Toeplitz is `corARMA(p = K - 1)`, or `corAR1` with two visits.

| Structure | Compared | Max relative coefficient diff | Max relative residual SD diff | Max absolute correlation diff | Max relative N80 diff | N80 identical | Median seconds (gls / mmrm) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| csh (compound symmetric) | 64/64 | 2.2e-4 | 5.1e-4 | 7.9e-5 | 5.6e-4 | 57 | 0.14 / 0.026 |
| ar1h | 64/64 | 2.3e-4 | 7.0e-4 | 7.2e-5 | 5.9e-5 | 60 | 0.24 / 0.028 |
| toeph vs corARMA(K-1) | 64/64 | 3.1e-4 | 1.1e-3 | 3.1e-4 | 6.2e-4 | 56 | 0.51 / 0.029 |
| us (unstructured) | 33/64 | 2.8e-2 | 2.7e-3 | 1.7e-2 | 7.6e-3 | 17 | 0.47 / 0.095 |

- Maximum times: Toeplitz 9.1 s gls versus 0.25 s mmrm; unstructured 51 s gls versus 13 s mmrm.
- There were 31 unstructured failures (long durations with 7 to 8 visits): 20 failed in both packages, 6 only in gls, and 5 only in mmrm. For the mmrm-only failures the app shows an actionable message where gls previously returned a fit.
- The Toeplitz result confirms that mmrm `toeph` reproduces the A4 primary analysis's corARMA stand-in.

## Open issues and next steps

1. **Review** the branch, then push and open a PR when ready (nothing pushed).
2. **Build report tables** show placeholders under the local print mask. Run the builder in a session without the mask, or allow `write.table` for the report, to see the aggregate accounting.
3. **Deferred features.** Optional spline pilot model; CR2 inference; cohort-specific trajectories for pooled fits; downloads with the full input and metadata bundle.
4. **Deployment.** Run `rsconnect::appDependencies()` with the README file list, confirm mmrm compiles on shinyapps.io, and confirm that deploying `a4learn.rdata` is permitted.
