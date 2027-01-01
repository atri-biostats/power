# A4/LEARN population, treatment and follow-up controls ----

a4_criteria_ui <- function(id) {
  ns <- NS(id)
  r <- a4_ranges
  sl <- function(col, label, step) sliderInput(ns(col), label,
    min = r[[col]][1], max = r[[col]][2], value = r[[col]], step = step)
  tagList(
    radioButtons(ns("population"), "Population", choices = a4_populations, selected = "A4"),
    radioButtons(ns("solanezumab"), "Solanezumab participants",
      choices = c("Exclude (untreated pilot participants)" = "exclude",
        "Include (sensitivity analysis)" = "include"), selected = "exclude"),
    checkboxInput(ns("extension"), "Include follow-up after week 240 (A4 open-label extension, later LEARN visits)", value = FALSE),
    uiOutput(ns("extensionNote")),
    sliderInput(ns("duration"), "Study duration (years)", min = 1, max = a4_max_years,
      value = min(4.5, a4_max_years), step = 0.5),
    helpText("Baseline CDR Global = 0 is required for every participant in this section."),
    selectizeInput(ns("criteria"), "Other criteria in use",
      choices = a4_criteria[a4_criteria %in% c("AGE", "EDUC", "SEX", "APOE4", "CL.bl", a4_markers)],
      selected = character(), multiple = TRUE, options = list(plugins = list("remove_button"))),
    accordion(multiple = TRUE, open = FALSE,
      accordion_panel("Demographics and APOE",
        sl("AGE", "Age", 1), sl("EDUC", "Education (years)", 1),
        checkboxGroupInput(ns("SEX"), "Sex", choices = a4_sex_levels,
          selected = a4_sex_levels, inline = TRUE),
        checkboxGroupInput(ns("APOE4"), "APOE4 (observed genotype)", inline = TRUE,
          choices = c("Carrier", "Non-carrier"), selected = c("Carrier", "Non-carrier"))),
      accordion_panel("Amyloid and plasma biomarkers",
        sl("CL.bl", "Amyloid PET (Centiloid, A4 screening scan)", 1),
        helpText("Centiloids come from the A4 florbetapir scan. ADNI cutpoints do not apply."),
        tagList(lapply(a4_markers, function(v)
          sl(v, a4_marker_label(v), 10^-a4_marker_digits(v)))),
        helpText("Plasma values are the latest result on or before baseline. The two p-tau217",
          "assays use different scales, and no plasma threshold transfers between assays",
          "or from ADNI."))),
    helpText("A criterion applies only when it is in use and narrowed. Participants missing",
      "a measure are excluded once its criterion is narrowed. Biomarker criteria apply",
      "across A4 and LEARN; choose the pooled population to select on them over the",
      "full range of both studies.")
  )
}

# Returns list(crit, data) of reactives; criteria changes are debounced.
a4_criteria_server <- function(id) moduleServer(id, function(input, output, session) {
  cols <- names(a4_ranges)
  controls <- c(setNames(cols, cols), SEX = "SEX", APOE4 = "APOE4")
  observe({
    for (nm in names(controls)) shinyjs::toggleState(controls[[nm]],
      condition = nm %in% input$criteria)
  })
  ext_scope <- reactive(a4_extension_scope(input$population, input$solanezumab == "include"))
  ext_ok <- reactive(a4_has_extension && ext_scope() != "none")
  observe(shinyjs::toggleState("extension", condition = ext_ok()))
  output$extensionNote <- renderUI(helpText(
    if (!a4_has_extension) "The installed data have no usable records after week 240." else
    switch(ext_scope(),
      none = paste("For A4, follow-up after week 240 requires including solanezumab participants:",
        "original placebo participants could receive active drug in the open-label extension."),
      LEARN = if (input$population == "both") paste("Only LEARN visits are added; A4 open-label",
        "visits require including solanezumab participants."),
      NULL)))

  crit_now <- reactive({
    c(lapply(setNames(cols, cols), function(nm) input[[nm]]),
      list(population = input$population, solanezumab = input$solanezumab == "include",
        extension = isTRUE(input$extension) && ext_ok(), duration = input$duration,
        criteria = input$criteria, sex = input$SEX, apoe = c(Carrier = "Carrier",
          "Non-carrier" = "Non-carrier")[input$APOE4]))
  })
  crit <- debounce(crit_now, adni_debounce_ms)

  data <- reactive({
    cr <- crit()
    req(cr$duration)
    validate(
      need(!("SEX" %in% cr$criteria) || length(cr$sex) > 0, "Select at least one sex."),
      need(!("APOE4" %in% cr$criteria) || length(cr$apoe) > 0, "Select at least one APOE4 group."))
    a4_filter(a4learn, cr)
  })
  list(crit = crit, data = data)
})
