# Shared UI pieces ----

test_inputs <- function(ns) {
  tagList(
    sliderInput(ns("alpha"), "Type I error (sig.level)", min = 0.001, max = 0.2,
      step = 0.001, value = 0.05),
    radioButtons(ns("alternative"), "Type of test",
      choices = c("Two-sided" = "two.sided", "One-sided" = "one.sided"), inline = TRUE)
  )
}

dropout_inputs <- function(ns, id = "retention", label = "Retention at end of study") {
  tagList(
    sliderInput(ns(id), label, min = 10, max = 100, value = 80, post = "%"),
    radioButtons(ns("shape"), "Dropout pattern",
      choices = c("Linear in time" = "linear", "Constant hazard" = "exponential"),
      inline = TRUE)
  )
}

headline_boxes <- function(ns, ...) {
  box <- function(pw) value_box(paste0("Total N for ", pw, "% power (both groups)"),
    textOutput(ns(paste0("n", pw))), textOutput(ns(paste0("n", pw, "groups"))),
    textOutput(ns(paste0("n", pw, "ci"))))
  layout_column_wrap(width = "220px", fill = FALSE, box(80), box(90), ...)
}

curve_card <- function(ns) {
  card(full_screen = TRUE,
    card_header(class = "d-flex justify-content-between align-items-center",
      "Power curve", downloadButton(ns("download"), "CSV", class = "btn-sm")),
    plotlyOutput(ns("curve")),
    card_footer(uiOutput(ns("curveNote")))
  )
}

code_panel <- function(ns) {
  nav_panel("R code",
    helpText("The longpower call behind the headline numbers (80% power).",
      "Change power, or replace it with n, to reproduce other points on the curve."),
    verbatimTextOutput(ns("code")))
}

# Register the headline, curve download and code outputs shared by all tabs.
# `f` is a reactive power function; `curve` a reactive data frame; `f_ci` an
# optional reactive list(lo, hi) of power functions at the pilot CI limits.
# `alloc` is a reactive allocation ratio (group 1 / group 2).
register_common_outputs <- function(output, f, curve, code, file_stub, f_ci = NULL,
  alloc = reactive(1), groups = c("1", "2")) {
  for (pw in c(80, 90)) local({
    pw <- pw
    split <- reactive(group_sizes(n_for_power(f(), pw / 100), alloc()))
    output[[paste0("n", pw)]] <- renderText(fmt_N(sum(split())))
    output[[paste0("n", pw, "groups")]] <- renderText(if (all(is.finite(split())))
      paste0("Group ", groups[1], ": ", fmt_N(split()[1]), ", group ", groups[2], ": ",
        fmt_N(split()[2])) else "")
  })
  output$n80ci <- renderText(if (!is.null(f_ci)) n_range_text(f_ci()$lo, f_ci()$hi, 0.8) else "")
  output$n90ci <- renderText(if (!is.null(f_ci)) n_range_text(f_ci()$lo, f_ci()$hi, 0.9) else "")
  output$curve <- renderPlotly(power_curve_plot(curve()))
  output$code <- renderText(code())
  output$download <- downloadHandler(
    filename = function() paste0("power_curve_", file_stub, ".csv"),
    content = function(file) utils::write.csv(curve(), file, row.names = FALSE))
}

# Footer note under power curves with a pilot sensitivity range
sensitivity_note <- function(f_ci, what, ...) {
  helpText(paste0("The shaded sensitivity range shows the total N if the true ", what,
    " were at either end of its 95% confidence interval. It reflects uncertainty in the",
    " pilot decline only, holding covariance, retention and other assumptions fixed, so",
    " it is not a confidence interval for the required N."), ...,
    if (is.null(f_ci$lo) || is.null(f_ci$hi))
      "The interval includes zero or the opposite direction, so the range is not estimable.")
}
