# Run from the app directory with: Rscript tests/testthat.R
# ADNI tests are skipped when adni.rdata is not available.
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
