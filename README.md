# Power and sample size for longitudinal studies

A Shiny app for sample size and power calculations for two-group comparisons of a
continuous longitudinal outcome, using the
[longpower](https://CRAN.R-project.org/package=longpower) package (Iddi and Donohue,
2022, [The R Journal](https://journal.r-project.org/articles/RJ-2022-022/)).

The app has two parts:

- **Your pilot estimates.** Linear mixed models of rate of change (Liu and Liang,
  Diggle et al, Edland) and mixed models of repeated measures (MMRM), with pilot
  parameters entered by the user.
- **ADNI pilot estimates.** The same methods with pilot parameters estimated from
  ADNI for a population chosen by inclusion/exclusion criteria or a preset. The
  power curve shows a band for the uncertainty in the estimated placebo change.

Every tab shows the sample size for 80% and 90% power, the longpower call that
reproduces it, and a CSV download of the curve.

## Running the app

```r
renv::restore()   # once, installs the package versions in renv.lock
shiny::runApp()
```

Without ADNI data the app runs with the ADNI tabs disabled.

## ADNI data

The ADNI tabs use `adni.rdata`, built from the
[ADNIMERGE2](https://adni.loni.usc.edu) package, which requires ADNI data access:

```sh
Rscript data-raw/build_adni.R
```

`adni.rdata` contains participant-level data and is excluded from git. Set the
`POWER_ADNI_DATA` environment variable to load it from another path. The app shows
only aggregates: visit means and counts, summaries with counts below 10
suppressed, and no estimation for samples of fewer than 10 participants
(`adni_min_n` in `global.R`).

## Code layout

- `global.R`: packages, data, and helpers for curves, dropout, code text, and
  disclosure control.
- `R/`: Shiny modules, one per tab (`mod_lmm.R`, `mod_mmrm.R`, `mod_adni_slope.R`,
  `mod_adni_mmrm.R`) plus the shared ADNI criteria module.
- `ui.R`, `server.R`: assemble the modules.
- `tests/`: `Rscript tests/testthat.R` runs the tests. ADNI tests are skipped
  when `adni.rdata` is absent.
