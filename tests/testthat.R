# Run from the app directory with: Rscript tests/testthat.R
# ADNI tests are skipped when adni.rdata is not available.
# A4/LEARN tests use a synthetic fixture unless POWER_A4LEARN_DATA is set.
Sys.setenv(NOT_CRAN = "true")
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
