# Power and sample size for longitudinal studies

An interactive Shiny app for planning two-group studies with continuous longitudinal outcomes, with applications to Alzheimer's disease clinical trials. Calculations use the [longpower](https://CRAN.R-project.org/package=longpower) R package.

**[Launch the app](https://atrihub.shinyapps.io/power/)** · **[Methods paper](https://journal.r-project.org/articles/RJ-2022-022/)** · **[Report an issue](https://github.com/atri-biostats/power/issues)**

This is the development home for the app. The previous repository, [atrihub/power](https://github.com/atrihub/power), is retained for its history and existing discussions. The hosted app address remains unchanged.

## What the app does

The app supports two ways to specify pilot parameters:

- **Your pilot estimates:** enter assumptions directly for rate-of-change models or mixed models for repeated measures (MMRM).
- **ADNI pilot estimates:** estimate pilot parameters from a selected Alzheimer's Disease Neuroimaging Initiative (ADNI) population using eligibility criteria (including baseline diagnosis and CDR Global) or a population preset.
- **A4/LEARN: preclinical trial design:** estimate pilot parameters from A4 and LEARN participants with CDR Global = 0 at baseline (later progression is kept), choosing A4, LEARN or both, filtering on amyloid PET (Centiloid), plasma p-tau217 (Lilly MSD or Roche Elecsys), Roche plasma Aβ42/Aβ40, GFAP and NfL, and other baseline characteristics across both studies, whether to include solanezumab participants, and whether to include follow-up after week 240 (later LEARN visits, and the A4 open-label extension when solanezumab participants are included).

Pilot fitting and power calculation are separate. Rate-of-change pages fit a random intercept and slope model with lme4, because the Liu and Liang, Diggle and Edland methods need those variance components. Repeated-measures pages fit a marginal MMRM to post-baseline change with the [mmrm](https://openpharma.github.io/mmrm/latest-tag/) package (REML; heterogeneous compound symmetric `csh`, unstructured `us`, heterogeneous AR(1) `ar1h`, or heterogeneous Toeplitz `toeph`; Toeplitz is the A4/LEARN default, matching the A4 primary analysis, which approximated it in nlme with `corARMA(p = visits - 1)`), adjusting for the baseline score, and pass the residual covariance and model-based change at the last visit to `longpower::power.mmrm()`.

Rate-of-change calculations include methods associated with Liu and Liang, Diggle and colleagues, and Edland. Repeated-measures calculations accommodate visit-specific variability and correlation assumptions.

The interface provides power and sample size curves, sample sizes for 80% and 90% power, group allocation information, reproducible `longpower` calls, and CSV downloads. ADNI pages also provide summaries of the selected pilot sample and its longitudinal observations.

Calculations depend on the selected population, outcome, treatment effect, visit schedule, covariance assumptions, and retention assumptions. Sample size labels distinguish total enrollment from the sizes of the two groups. Examine sensitivity to these assumptions when choosing a design.

The sensitivity range on study-data power curves reflects uncertainty in estimated reference decline while holding other planning inputs fixed. It should not be interpreted as a comprehensive confidence interval for the required sample size.

## Run locally

Clone this repository and open `power.Rproj` in RStudio:

```bash
git clone https://github.com/atri-biostats/power.git
cd power
```

From an R session in the project directory:

```r
# Install renv first if it is not already available:
# install.packages("renv")

renv::restore()
shiny::runApp()
```

Without a prepared pilot file, the manual calculators remain available and that study's pages display an unavailable-data message. ADNI and A4/LEARN are independent: either, both or neither may be present. A malformed file disables only its own pages and logs an administrator message.

### Dependency note

The app needs `longpower` 1.1.0 or later, which is newer than the CRAN release. `renv.lock` records it from GitHub ([mcdonohue/longpower](https://github.com/mcdonohue/longpower), commit `ad7db87`), so `renv::restore()` installs the tested version. The app also needs `mmrm` (0.3.19 tested). `nlme` is used only by `validation/compare_gls_mmrm.R`.

## Tests and validation

```bash
Rscript tests/testthat.R
```

Public tests use simulated data only. A4/LEARN tests use a synthetic fixture (`tests/testthat/helper-a4fixture.R`) unless `POWER_A4LEARN_DATA` points to a real pilot file. ADNI tests are skipped without `adni.rdata`. Assertions on study data are TRUE/FALSE only, so failures cannot print participant values.

With an authorized `adni.rdata`, `Rscript validation/compare_gls_mmrm.R` compares the previous `nlme::gls()` pilot fits with the current mmrm fits across populations, outcomes, durations, covariance structures and covariates, and writes aggregate agreement and timing results to `output/` (gitignored).

## Prepare ADNI pilot data

ADNI data are optional and are not distributed with this repository. To enable the ADNI pages:

1. Obtain authorized [ADNI data access](https://adni.loni.usc.edu/data-samples/adni-data/).
2. Install the study's `ADNIMERGE2` R data package, following the [ADNIMERGE2 documentation](https://atri-biostats.github.io/ADNIMERGE2/).
3. From the project directory, build the app's analysis file:

   ```bash
   Rscript data-raw/build_adni.R
   ```

The builder creates `adni.rdata` in the project directory and records its build date and source package version. Files built before baseline CDR Global (`CDGLOBAL.bl`) was added are refused; rebuild them. Restart the app after building the file.

To use a file in another location, set its path before starting the app:

```r
Sys.setenv(POWER_ADNI_DATA = "/path/to/adni.rdata")
shiny::runApp()
```

## Prepare A4/LEARN pilot data

A4/LEARN data are optional and not distributed here. With authorized [A4/LEARN data access](https://www.a4studydata.org/) and the `A4LEARN` R package installed:

1. Build the pilot file:

   ```bash
   Rscript data-raw/build_a4learn.R
   ```

   Study phase comes from the package's visit dictionary (`visits_datadic`): A4 visits up to 66 (week 240), or their LEARN equivalents, are the original phase, and later visits are extension follow-up. The builder stops rather than guessing if it meets an unmapped visit group. Outcomes are PACC, CDR-SB (`CDRSB` in A4, `CDSOB` in LEARN), MMSE and CFI (`CFITOTAL`). ADQS flags a baseline row (`QSBLFL`) only for some outcomes; otherwise the baseline is the latest result on or before time zero, which for CFI is screening visit 001. The builder stops if a configured outcome ends up without follow-up. Baseline plasma biomarkers are the latest numeric result on or before time zero: p-tau217 from `biomarker_pTau217` (Lilly MSD) and the Roche Elecsys panel (`TPP217`), plus Roche Elecsys GFAP, NfL and Aβ42/Aβ40 (`AMYLB42` over `AMYLB40` from the same sample, both converted to pg/mL). Aggregate eligibility and biomarker coverage counts go to `output/a4learn_build_report.txt`. The file has schema 3; rebuild older files.

2. Optionally, `Rscript data-raw/build_a4learn.R --codebook` writes aggregate coded values and counts (cells under 10 suppressed) to `output/a4learn_codebook.txt`.

## Change log

- **2.1.0 (in development):** A4/LEARN preclinical pages; ADNI and A4/LEARN MMRM pilot fits moved from `nlme::gls()` to `mmrm`; independent, validated loading of each study's pilot file; pilot uncertainty relabelled as a sensitivity range; small counts suppressed in sample banners and code comments; heterogeneous Toeplitz covariance option; A4/LEARN plasma biomarker filters (p-tau217, Aβ42/Aβ40, GFAP, NfL; schema 3); app modules, tests and CI tracked in Git.
- **2.0.0:** ADNIMERGE2 data, longpower 1.1.0, bslib interface, ATRI branding.

## Documentation and references

- [longpower methods paper](https://journal.r-project.org/articles/RJ-2022-022/)
- [longpower package documentation](https://CRAN.R-project.org/package=longpower)
- [ADNI data access](https://adni.loni.usc.edu/data-samples/adni-data/)
- [ADNI getting started guide](https://adni.loni.usc.edu/quick-start-guide-asset/getting_started.html)
- [ADNIMERGE2 documentation](https://atri-biostats.github.io/ADNIMERGE2/)
- [A4LEARN documentation](https://atri-biostats.github.io/A4LEARN/)
- [A4 primary-results analysis example, including spline models](https://atri-biostats.github.io/A4LEARN/articles/A4-Primary-Results.html)
- [A4/LEARN data access](https://www.a4studydata.org/)
- [A4LEARN dataset reference](https://atri-biostats.github.io/A4LEARN/reference/index.html)
- [Alternative A4/LEARN data access via Synapse](https://www.synapse.org/a4_learn_datasharing/)
- [mmrm documentation](https://openpharma.github.io/mmrm/latest-tag/)
- [mmrm covariance structures](https://openpharma.github.io/mmrm/latest-tag/articles/covariance.html)
- [longpower source and issues](https://github.com/mcdonohue/longpower)

### Citation

For the methods and app, please cite:

Iddi S, Donohue MC (2022). Power and Sample Size for Longitudinal Models in R — The longpower Package and Shiny App. *The R Journal*, 14(1), 264–282. [doi:10.32614/RJ-2022-022](https://doi.org/10.32614/RJ-2022-022).

Analyses using study data should also follow the corresponding study's citation and acknowledgment requirements.

## Contributing

Please open [issues](https://github.com/atri-biostats/power/issues) and [pull requests](https://github.com/atri-biostats/power/pulls) in this repository. For a calculation question or bug report, include the method, aggregate input assumptions, expected behavior, and relevant package versions. Avoid including participant-level study data or credentials.
