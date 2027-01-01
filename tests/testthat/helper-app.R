app_dir <- normalizePath(testthat::test_path("..", ".."))
local({
  owd <- setwd(app_dir)
  on.exit(setwd(owd))
  suppressMessages(shiny::loadSupport(app_dir, renv = globalenv()))
})

# Let debounced criteria settle in testServer
settle <- function(session) session$elapse(adni_debounce_ms + 50)

# Evaluate an output, returning TRUE if it renders without error
renders <- function(expr) tryCatch({ force(expr); TRUE }, error = function(e) FALSE)

# Message of a validation error, or "" if none (messages contain no data)
err_msg <- function(expr) tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
