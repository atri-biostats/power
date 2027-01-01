# Branding: Epstein Family Alzheimer's Therapeutic Research Institute (ATRI),
# Keck School of Medicine of USC. Colors are USC Cardinal and Gold. Put the
# official logo at www/atri-logo.png (or .svg) to show it in the navbar.

brand <- list(
  name = "Epstein Family Alzheimer's Therapeutic Research Institute",
  short = "ATRI",
  parent = "Keck School of Medicine of USC",
  url = "https://www.atrihub.io",
  cardinal = "#990000",
  gold = "#FFCC00"
)

brand_theme <- function() {
  bs_theme(version = 5, primary = brand$cardinal, secondary = "#5c5c5c",
    "link-color" = brand$cardinal) |>
    bs_add_rules(sprintf("
      .bslib-value-box .value-box-title { font-weight: 600; }
      .bslib-value-box { border-top: 4px solid %s; }
      .accordion-button:not(.collapsed) { color: %s; }
      .navbar .brand-sub { font-size: 0.75rem; opacity: 0.85; line-height: 1; }
    ", brand$gold, brand$cardinal))
}

brand_logo <- function(height = 36) {
  f <- intersect(c("atri-logo.svg", "atri-logo.png"), list.files("www"))
  if (length(f)) tags$img(src = f[1], height = height, alt = brand$short, class = "me-2")
}

brand_title <- function() {
  tags$a(href = brand$url, target = "_blank", class = "navbar-brand d-flex align-items-center",
    style = "color: inherit; text-decoration: none;",
    brand_logo(),
    tags$div(
      tags$div("Power & Sample Size for Longitudinal Studies"),
      tags$div(class = "brand-sub", paste0(brand$name, ", ", brand$parent))))
}

brand_footer <- function() {
  tags$footer(class = "text-muted small text-center py-3 border-top mt-3",
    tags$a(href = brand$url, target = "_blank", paste0(brand$name, " (", brand$short, ")")),
    paste0(", ", brand$parent, "."), tags$br(),
    "This free software is provided with ABSOLUTELY NO WARRANTY.")
}
