# ADNI inclusion/exclusion criteria, shared by both ADNI tabs ----

adni_criteria_ui <- function(id) {
  ns <- NS(id)
  r <- adni_ranges
  sl <- function(col, label, step) sliderInput(ns(col), label,
    min = r[[col]][1], max = r[[col]][2], value = r[[col]], step = step)
  tagList(
    selectInput(ns("preset"), "Population preset", choices = names(adni_presets)),
    sliderInput(ns("duration"), "Study duration (years)", min = 1, max = 5, value = 1.5, step = 0.5),
    selectizeInput(ns("criteria"), "Criteria in use", choices = adni_criteria,
      selected = unname(adni_criteria), multiple = TRUE,
      options = list(plugins = list("remove_button"))),
    accordion(multiple = TRUE, open = FALSE,
      accordion_panel("Demographics and APOE",
        sl("AGE", "Age", 1),
        checkboxGroupInput(ns("APOE4"), "APOE4 status", inline = TRUE,
          choices = c("Positive", "Negative"), selected = c("Positive", "Negative"))),
      accordion_panel("Clinical",
        checkboxGroupInput(ns("dx"), "Baseline diagnosis", choices = adni_dx_levels,
          selected = adni_dx_levels, inline = TRUE),
        checkboxGroupInput(ns("cdr"), "Baseline CDR Global", choices = adni_cdr_levels,
          selected = adni_cdr_levels, inline = TRUE),
        sl("MMSE.bl", "MMSE", 1),
        sl("CDRSB.bl", "CDR-SB", 0.5),
        sl("LDELTOTAL.bl", "Logical Memory (delayed)", 1)),
      accordion_panel("Amyloid and plasma",
        checkboxGroupInput(ns("amy"), "Amyloid status", choices = adni_amy_levels,
          selected = adni_amy_levels, inline = TRUE),
        sl("CL.bl", "Amyloid PET (Centiloid)", 1),
        sl("PTAU217.bl", "Plasma %p-tau217 (C2N)", 0.1)),
      accordion_panel("CSF (Elecsys)",
        sl("ABETA42.bl", "CSF Aβ42 (pg/ml)", 1),
        sl("PTAU.bl", "CSF pTau181 (pg/ml)", 0.1),
        sl("PTAU_ABETA42.bl", "CSF pTau181/Aβ42 ratio", 0.001))
    ),
    helpText("A criterion applies only when it is in use and its slider is narrowed.",
      "Participants missing a measure are excluded once its range is narrowed.",
      "Presets approximate trial criteria with the measures available here.")
  )
}

# Returns list(crit, data, criteria, duration) of reactives. `data` is the
# filtered long data; criteria changes are debounced before refitting.
adni_criteria_server <- function(id) moduleServer(id, function(input, output, session) {
  cols <- names(adni_ranges)
  controls <- c(setNames(cols, cols), APOE4 = "APOE4", DX.bl = "dx", CDGLOBAL.bl = "cdr",
    AMYSTAT.bl = "amy")
  observe({
    sel <- input$criteria
    for (nm in names(controls)) shinyjs::toggleState(controls[[nm]], condition = nm %in% sel)
  })

  observeEvent(input$preset, ignoreInit = TRUE, {
    ps <- adni_presets[[input$preset]]
    for (col in cols) {
      full <- adni_ranges[[col]]
      v <- ps[[col]] %||% full
      updateSliderInput(session, col, value = c(max(v[1], full[1]), min(v[2], full[2])))
    }
    updateCheckboxGroupInput(session, "dx", selected = ps$dx %||% adni_dx_levels)
    updateCheckboxGroupInput(session, "cdr", selected = ps$cdr %||% adni_cdr_levels)
    updateCheckboxGroupInput(session, "amy", selected = ps$amy %||% adni_amy_levels)
    updateCheckboxGroupInput(session, "APOE4", selected = c("Positive", "Negative"))
    used <- c(intersect(names(ps), cols), if (!is.null(ps$dx)) "DX.bl",
      if (!is.null(ps$cdr)) "CDGLOBAL.bl", if (!is.null(ps$amy)) "AMYSTAT.bl")
    updateSelectizeInput(session, "criteria", selected = union(input$criteria, used))
  })

  crit_now <- reactive({
    c(lapply(setNames(cols, cols), function(nm) input[[nm]]),
      list(criteria = input$criteria, dx = input$dx, cdr = input$cdr, amy = input$amy,
        apoe = input$APOE4, duration = input$duration))
  })
  crit <- debounce(crit_now, adni_debounce_ms)

  data <- reactive({
    cr <- crit()
    req(cr$duration)
    sel <- cr$criteria
    validate(
      need(!("APOE4" %in% sel) || length(cr$apoe) > 0, "Select at least one APOE4 status."),
      need(!("DX.bl" %in% sel) || length(cr$dx) > 0, "Select at least one baseline diagnosis."),
      need(!("CDGLOBAL.bl" %in% sel) || length(cr$cdr) > 0, "Select at least one CDR Global level."),
      need(!("AMYSTAT.bl" %in% sel) || length(cr$amy) > 0, "Select at least one amyloid status."))
    adni_filter(adni, cr)
  })

  list(crit = crit, data = data,
    criteria = reactive(crit()$criteria), duration = reactive(crit()$duration))
})
