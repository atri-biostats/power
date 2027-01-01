# The app must start with any combination of pilot files: none, ADNI only,
# A4/LEARN only, both, or a malformed file. Each case runs in a fresh R
# process and reports only the availability flags and whether the UI built.

launch_flags <- function(adni, a4) {
  script <- tempfile(fileext = ".R")
  writeLines(c(
    sprintf("setwd(%s)", deparse(app_dir)),
    "suppressMessages(shiny::loadSupport('.', renv = globalenv()))",
    "ui <- source('ui.R')$value",
    "cat(adni_available, a4_available, inherits(ui, 'shiny.tag.list') || inherits(ui, 'shiny.tag'))"),
    script)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), script, stdout = TRUE,
    stderr = FALSE, env = c(paste0("POWER_ADNI_DATA=", adni), paste0("POWER_A4LEARN_DATA=", a4))))
  strsplit(tail(out, 1), " ")[[1]]
}

test_that("app starts with any combination of pilot files", {
  skip_on_cran()
  none <- file.path(tempdir(), "does-not-exist.rdata")
  bad <- file.path(tempdir(), "malformed.rdata")
  junk <- data.frame(x = 1:3); save(junk, file = bad)
  a4 <- Sys.getenv("POWER_A4LEARN_DATA")
  adni <- file.path(app_dir, "adni.rdata")
  expect_identical(launch_flags(none, none), c("FALSE", "FALSE", "TRUE"))
  expect_identical(launch_flags(none, a4), c("FALSE", "TRUE", "TRUE"))
  expect_identical(launch_flags(bad, bad), c("FALSE", "FALSE", "TRUE"))
  if (file.exists(adni)) {
    expect_identical(launch_flags(adni, none), c("TRUE", "FALSE", "TRUE"))
    expect_identical(launch_flags(adni, a4), c("TRUE", "TRUE", "TRUE"))
  }
})
