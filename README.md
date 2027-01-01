# Power and sample size for longitudinal studies

An interactive Shiny app for planning two-group studies with continuous longitudinal outcomes, with applications to Alzheimer's disease clinical trials. Calculations use the [longpower](https://CRAN.R-project.org/package=longpower) R package.

**[Launch the app](https://atrihub.shinyapps.io/power/)** · **[Methods paper](https://journal.r-project.org/articles/RJ-2022-022/)** · **[Report an issue](https://github.com/atri-biostats/power/issues)**

This is the development home for the app. The previous repository, [atrihub/power](https://github.com/atrihub/power), is retained for its history and existing discussions. The hosted app address remains unchanged.

## What the app does

The app supports two ways to specify pilot parameters:

- **Your pilot estimates:** enter assumptions directly for rate-of-change models or mixed models for repeated measures (MMRM).
- **ADNI pilot estimates:** estimate pilot parameters from a selected Alzheimer's Disease Neuroimaging Initiative (ADNI) population using eligibility criteria or a population preset.

Rate-of-change calculations include methods associated with Liu and Liang, Diggle and colleagues, and Edland. Repeated-measures calculations accommodate visit-specific variability and correlation assumptions.

The interface provides power and sample size curves, sample sizes for 80% and 90% power, group allocation information, reproducible `longpower` calls, and CSV downloads. ADNI pages also provide summaries of the selected pilot sample and its longitudinal observations.

Calculations depend on the selected population, outcome, treatment effect, visit schedule, covariance assumptions, and retention assumptions. Sample size labels distinguish total enrollment from the sizes of the two groups. Examine sensitivity to these assumptions when choosing a design.

The ADNI sample-size sensitivity band reflects uncertainty in estimated reference decline while holding other planning inputs fixed. It should not be interpreted as a comprehensive confidence interval for the required sample size.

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

Without a prepared ADNI pilot file, the manual calculators remain available and the ADNI pages display an unavailable-data message.

### Dependency note

Use the `longpower` version required by `DESCRIPTION` (currently at least 1.1.0). The existing lockfile records a local installation of that package; restoring on another computer may require installing the corresponding version separately. The package source is maintained at [mcdonohue/longpower](https://github.com/mcdonohue/longpower). An older package version may not provide the interfaces used by this app.

## Prepare ADNI pilot data

ADNI data are optional and are not distributed with this repository. To enable the ADNI pages:

1. Obtain authorized [ADNI data access](https://adni.loni.usc.edu/data-samples/adni-data/).
2. Install the study's `ADNIMERGE2` R data package, following the [ADNIMERGE2 documentation](https://atri-biostats.github.io/ADNIMERGE2/).
3. From the project directory, build the app's analysis file:

   ```bash
   Rscript data-raw/build_adni.R
   ```

The builder creates `adni.rdata` in the project directory and records its build date and source package version. Restart the app after building the file.

To use a file in another location, set its path before starting the app:

```r
Sys.setenv(POWER_ADNI_DATA = "/path/to/adni.rdata")
shiny::runApp()
```

The prepared file contains participant-level data and is excluded from Git. Keep study data and credentials outside version control. Data access and use remain subject to the applicable study agreements; the software license does not grant access to study data.

## Planned development

The following updates are planned and should not be assumed available in the current app:

- **A4/LEARN pilot estimates** for preclinical trial design, enforcing CDR Global = 0 at baseline while retaining participants who subsequently progress.
- Explicit choices for A4, LEARN, or combined pilot populations, and whether to include solanezumab-treated participants. Follow-up options will distinguish the original study phase from extension data where supported.
- Migration of GLS-based marginal pilot fits to the **mmrm** package, with statistical regression checks and performance benchmarks. Random-coefficient methods will retain the variance-component estimation they require.
- Improvements to presentation, model explanations, reproducibility, and study documentation links.

## Documentation and references

- [longpower methods paper](https://journal.r-project.org/articles/RJ-2022-022/)
- [longpower package documentation](https://CRAN.R-project.org/package=longpower)
- [ADNI data access](https://adni.loni.usc.edu/data-samples/adni-data/)
- [ADNI getting started guide](https://adni.loni.usc.edu/quick-start-guide-asset/getting_started.html)
- [ADNIMERGE2 documentation](https://atri-biostats.github.io/ADNIMERGE2/)
- [A4LEARN documentation](https://atri-biostats.github.io/A4LEARN/)
- [A4 primary-results analysis example, including spline models](https://atri-biostats.github.io/A4LEARN/articles/A4-Primary-Results.html)
- [A4/LEARN data access](https://www.a4studydata.org/)
- [mmrm documentation](https://openpharma.github.io/mmrm/latest-tag/)

### Citation

For the methods and app, please cite:

Iddi S, Donohue MC (2022). Power and Sample Size for Longitudinal Models in R — The longpower Package and Shiny App. *The R Journal*, 14(1), 264–282. [doi:10.32614/RJ-2022-022](https://doi.org/10.32614/RJ-2022-022).

Analyses using study data should also follow the corresponding study's citation and acknowledgment requirements.

## Contributing

Please open [issues](https://github.com/atri-biostats/power/issues) and [pull requests](https://github.com/atri-biostats/power/pulls) in this repository. For a calculation question or bug report, include the method, aggregate input assumptions, expected behavior, and relevant package versions. Avoid including participant-level study data or credentials.
