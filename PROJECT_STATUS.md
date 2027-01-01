# Power app: project status

Last updated: 2027-01-01 (Claude session implementing the A4/LEARN and mmrm handoff of 2027-01-01)

## Scope and goal

Add an A4/LEARN preclinical pilot-data section parallel to ADNI, move marginal repeated-measures pilot fits from `nlme::gls()` to `mmrm`, and improve labels, documentation, reproducibility and tests. Production deployment is left to Michael after review.

## Working state

- Repository: `atri-biostats/power`, branch `feature/a4learn-mmrm` (from `master` at `8dc869a`). Not pushed.
- Commit `959fbf4`: tracks `R/`, `tests/` and `.github/`. These were in the local checkout and the deployed bundle but had never been committed, so a fresh clone of `master` could not launch.
- Follow-up commit: mmrm adapter, ADNI migration, A4/LEARN builder and pages, tests, docs (see `git log`).
- Deployment record: `rsconnect/shinyapps.io/atrihub/power.dcf` has account `atrihub`, app ID 2791729, URL https://atrihub.shinyapps.io/power/. It is gitignored and left unchanged. Hosted build outcome not inspected.

## Changed and new files

- `R/fit_mmrm.R` (new): shared mmrm fitting layer. It provides `fit_pilot_mmrm()` (csh/us/ar1h, REML, Satterthwaite; retries from empirical starting values, the same model, before reporting failure), `pilot_contrast()`, `check_pilot_cov()`, `equally_spaced()` and `print_mmrm_summary()`. Residual covariance comes from `mmrm::VarCorr()`, not `vcov()`.
- `R/mod_adni_mmrm.R`: now uses the adapter. An AR(1) fit is refused when the supported visits are unequally spaced.
- `global.R`:
  - `load_pilot()` loads each study's file in an isolated environment and validates it (objects, columns, schema).
  - `adni_available` and `a4_available` are independent flags.
  - `adni_change_data()` was moved out of the module.
  - Study-neutral `pid` and `vyears` columns are used by the shared summaries.
  - The sensitivity-range labels were rewritten.
  - The `nlme` attach, `print_gls_summary()` and `full_cor()` were removed.
- `R/a4learn.R`, `R/mod_a4_criteria.R`, `R/mod_a4_slope.R`, `R/mod_a4_mmrm.R` (new): the A4/LEARN section.
- `data-raw/build_a4learn.R` (new): offline builder with a `--codebook` step.
- `validation/compare_gls_mmrm.R` (new): GLS and mmrm agreement and timing. Output goes to `output/`.
- Tests: `helper-a4fixture.R` (synthetic A4/LEARN file), `test-mod-a4.R`, `test-availability.R`; the existing tests were updated for the new labels.
- `DESCRIPTION` (2.1.0; `mmrm` in Imports, `nlme` in Suggests), `renv.lock` (added mmrm 0.3.19, TMB, checkmate, backports; nothing else changed; longpower stays GitHub `mcdonohue/longpower@ad7db87`), `README.md`, `R/about.R`, `ui.R`, `server.R`, `.gitignore`.

## Decisions and assumptions

- **Fitting packages.** `lmer` stays for the rate-of-change pages, because the Liu-Liang, Diggle and Edland methods need random intercept and slope variance components. The ADNI slope page used `lmer`, not `gls`, so only the ADNI MMRM page was migrated.
- **Pilot contrast.** The MMRM pilot contrast is the mean model prediction of change at the last supported visit, averaged over the sample's covariates. Its interval is a Wald interval from the asymptotic coefficient covariance, the same convention as the old GLS code. Satterthwaite degrees of freedom appear only in the model-summary table.
- **Sensitivity range.** The pilot band is relabelled "Sensitivity range from uncertainty in pilot decline". When the pilot interval crosses zero it shows "not estimable", with no ribbon. CSV columns were renamed to `N_sens_low` and `N_sens_high`.
- **A4/LEARN eligibility and treatment.**
  - Baseline global CDR is taken from `cdr$CDGLOBAL`, the latest assessment on or before time zero (`CDADTC_DAYS_T0 <= 0`), and must equal 0. This applies at build time and is checked again at load.
  - A4 is restricted to modified ITT (`MITTFL = 1`). All enrolled LEARN participants are included, and SF is excluded.
  - APOE4 uses observed `APOEGNPRSNFLG`. The imputed analysis flag is not used.
  - By default, solanezumab participants are excluded and only the original phase is used.
  - Including solanezumab adds `years:sol` (slope) or `visit:sol` (MMRM) terms, so the reference trajectory stays untreated. Outputs then carry a treatment-influenced warning.
  - Extension follow-up can be selected only when solanezumab participants are included and the data contain extension rows.
- **A4/LEARN outcomes and time.**
  - Outcomes are raw `ADQS$QSSTRESN`, with an outcome-specific baseline taken from the `QSBLFL = "Y"` row.
  - Change is computed from that baseline. The MMRM uses post-baseline rows only, adjusting for baseline (no deterministic zero response).
  - Time is ADURW weeks from the outcome's baseline × 7 / 365.25. Nominal visit time is the median for each cohort, outcome and visit code.
  - Pooled A4 + LEARN is an empirical-mixture fit with no cohort adjustment, and it is labelled that way.
- **Spline and Toeplitz models.** The primary-results spline model and Toeplitz covariance are not implemented. The vignette prose says heterogeneous Toeplitz, but its code uses `corARMA(p = 10)`.

## Checks run

- `Rscript tests/testthat.R`: FAIL 0 | WARN 0 | SKIP 0 | PASS 143. This uses the synthetic A4/LEARN fixture and real `adni.rdata`, and covers availability with none, ADNI only, A4/LEARN only, both, and malformed files.
- GLS and mmrm agreement on real ADNI (`validation/compare_gls_mmrm.R`; 192 scenarios: 4 presets × 4 outcomes × 2 durations × 3 structures × ±age): see "Validation results" below.
- The browser showed both A4/LEARN pages rendering with the synthetic fixture (ADNI disabled), with no server errors.
- `build_a4learn.R --codebook` ran without error. Its tables came out as placeholders because the local R profile masks data-frame printing. The full build has not been run.

## Validation results (ADNI, GLS versus mmrm)

Run on 2027-01-01 with nlme 3.1-173, mmrm 0.3.19, longpower 1.1.0 and R 4.5.2 on this Mac. There were 192 scenarios; 161 were compared on identical data rows, fixed effects and REML. Full results are in `output/gls_mmrm_comparison.csv` (gitignored; aggregate only).

| Structure | Compared | Max relative coefficient diff | Max relative residual SD diff | Max absolute correlation diff | Max relative N80 diff | N80 identical | Median seconds (gls / mmrm) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| csh (compound symmetric) | 64/64 | 2.2e-4 | 5.1e-4 | 7.9e-5 | 5.6e-4 | 57 | 0.14 / 0.027 |
| ar1h | 64/64 | 2.3e-4 | 7.0e-4 | 7.2e-5 | 5.9e-5 | 60 | 0.22 / 0.026 |
| us (unstructured) | 33/64 | 2.8e-2 | 2.7e-3 | 1.7e-2 | 7.6e-3 | 17 | 0.48 / 0.093 |

- Maximum times were 51 s for gls and 13 s for mmrm, both for unstructured models with 7 to 8 visits.
- The "cold" timings are not true cold starts, because TMB loads once per process.
- There were 31 unstructured failures (long durations with 7 to 8 visits):
  - 20 failed in both packages.
  - 6 failed only in gls.
  - 5 failed only in mmrm. For these, the app now shows an actionable message where gls previously returned a fit.
- The largest unstructured differences are optimizer tolerance on weakly identified correlations. Required N differed by at most 0.8%.
- Change-estimate SEs agree to within 0.05%. The displayed interval convention is unchanged (Wald, asymptotic coefficient covariance).

## Open issues and next steps

1. **Builder configuration (Michael).**
   - Review `output/a4learn_codebook.txt`, then confirm `epoch_phase`, whether LEARN has a separate extension epoch, and the outcome codes (`MMSE` code unverified).
   - Then run `Rscript data-raw/build_a4learn.R` and review `output/a4learn_build_report.txt`.
   - Because of the print mask, the codebook and report tables need `write.table` or a session without the mask.
2. **Real-data checks.**
   - Rerun the tests with `POWER_A4LEARN_DATA=a4learn.rdata`.
   - Check the PACC baseline visit (006) against CFI (001) and the baseline CDR-G timing rule against study rules.
3. **Deferred features.**
   - An optional spline pilot model, with mmrm `toeph` compared to the vignette's covariance.
   - CR2 inference.
   - Cohort-specific trajectories for pooled fits.
   - Downloads with the full input and metadata bundle.
4. **Deployment.**
   - Run `rsconnect::appDependencies()` with the README file list.
   - Confirm that mmrm compiles on shinyapps.io.
   - Confirm that deploying `a4learn.rdata` is permitted.
