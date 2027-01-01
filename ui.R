# Libraries and helpers are loaded in global.R; modules are in R/

adni_panel <- function(ui) {
  if (adni_available) ui else card(card_body(
    p("ADNI data are not available on this server. Build them with",
      code("Rscript data-raw/build_adni.R"), "and restart the app.")))
}

a4_panel <- function(ui) {
  if (a4_available) ui else card(card_body(
    p("A4/LEARN pilot data are not available on this server. The manual calculators",
      "and other pages still work. Administrators: see README.md to build them with",
      code("Rscript data-raw/build_a4learn.R"), "and restart the app.")))
}

page_navbar(
  title = brand_title(),
  window_title = "Power & Sample Size for Longitudinal Studies | ATRI",
  theme = brand_theme(),
  navbar_options = navbar_options(bg = brand$cardinal, theme = "dark"),
  fillable = FALSE,
  header = shinyjs::useShinyjs(),
  nav_menu("Your pilot estimates",
    nav_panel("Rate of change (LMM)", value = "lmm", lmm_ui("lmm")),
    nav_panel("Repeated measures (MMRM)", value = "mmrm", mmrm_ui("mmrm"))),
  nav_menu("ADNI pilot estimates",
    nav_panel("Rate of change (LMM)", value = "adni_slope",
      adni_panel(if (adni_available) adni_slope_ui("adni_slope"))),
    nav_panel("Repeated measures (MMRM)", value = "adni_mmrm",
      adni_panel(if (adni_available) adni_mmrm_ui("adni_mmrm")))),
  nav_menu("A4/LEARN: preclinical trial design",
    nav_panel("Rate of change (LMM)", value = "a4_slope",
      a4_panel(if (a4_available) a4_slope_ui("a4_slope"))),
    nav_panel("Repeated measures (MMRM)", value = "a4_mmrm",
      a4_panel(if (a4_available) a4_mmrm_ui("a4_mmrm")))),
  nav_panel("About", value = "about", about_ui()),
  footer = brand_footer()
)
