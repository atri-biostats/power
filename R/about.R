# About page ----

about_ui <- function() {
  tags$div(
    h3("Sample Size and Power Analysis Dashboard"),
    p("Sample size calculation or power analysis is an important requirement
      when designing a new trial or study. For many non-statisticians, the
      processes involved in performing these types of analyses can be daunting.
      A major hurdle to overcome is the availability of pilot parameters, which
      are required inputs for generating sample size and power outputs."),
    p("This dashboard generates sample size and power calculations for a
      longitudinal study design with two-group comparisons of a continuous
      outcome. It implements the methods of Liu and Liang (1997), Diggle et al
      (2002), Edland (2009), and Lu, Luo, and Chen (2008) using functions in the
      R", tags$code("longpower"), "package. The", tags$code("longpower"),
      "package handles cases where time is treated either as continuous or
      categorical. The former approach uses the linear mixed model with random
      intercept and slope, while the latter leads to the mixed model of repeated
      measures (MMRM) used in many clinical trials."),
    p("The dashboard is in two parts. The first part accepts user inputs to
      generate sample size when time is treated as either continuous or
      categorical. This part assumes that the user already has pilot parameter
      estimates, including effect size and variance. The second part uses the
      same methods, except that pilot parameters are estimated from Alzheimer's
      Disease Neuroimaging Initiative (ADNI) data, based on user-selected
      inclusion and exclusion criteria, primary outcome, study duration, and
      covariates included in the linear mixed model or MMRM. Descriptive
      summaries and plots of the selected sample are also generated."),
    h3("Data"),
    p("Data used in the ADNI-based generator were obtained from the Alzheimer's
      Disease Neuroimaging Initiative (ADNI)",
      tags$a(href = "https://adni.loni.usc.edu", "database"),
      paste0("through the ", adniSource, " R package (built ", adniDate, "). As such, the investigators within the ADNI
      contributed to the design and implementation of ADNI and/or provided data
      but did not participate in the development of this dashboard. A complete
      listing of ADNI investigators can be found at:"),
      tags$a(href = "http://adni.loni.usc.edu/wp-content/uploads/how_to_apply/ADNI_Acknowledgement_List.pdf",
        "Acknowledgement List"),
      ". The ADNI was launched in 2003 as a public-private partnership, led by
      Principal Investigator Michael W. Weiner, MD. The primary goal of ADNI has
      been to test whether serial magnetic resonance imaging (MRI), positron
      emission tomography (PET), other biological markers, and clinical and
      neuropsychological assessment can be combined to measure the progression
      of mild cognitive impairment (MCI) and early Alzheimer's disease (AD)."),
    h3("Packages"),
    tags$ul(
      tags$li("Sample size/power calculations: the",
        tags$a(href = "https://CRAN.R-project.org/package=longpower", "longpower"),
        "package (Iddi and Donohue, 2022,",
        tags$a(href = "https://journal.r-project.org/articles/RJ-2022-022/", "The R Journal"), ")"),
      tags$li("ADNI data: the", tags$a(href = "https://adni.loni.usc.edu", "ADNIMERGE2"), "package"),
      tags$li("Dashboard interface: the",
        tags$a(href = "https://rstudio.github.io/bslib/", "bslib"), "package"),
      tags$li("Visualization: the", tags$a(href = "https://plotly.com/r/", "plotly"), "and",
        tags$a(href = "https://ggplot2.tidyverse.org/", "ggplot2"), "packages"),
      tags$li("Data manipulation: the", tags$a(href = "https://dplyr.tidyverse.org/", "dplyr"), "package")
    ),
    h3("Authors"),
    p("This dashboard was developed by"),
    tags$ul(
      tags$li(tags$strong("Samuel Iddi,"), "PhD, Department of Statistics and Actuarial Science, University of Ghana"),
      tags$li(tags$strong("Michael C. Donohue,"), "PhD, Epstein Family Alzheimer's Therapeutic Research Institute (ATRI), Keck School of Medicine, University of Southern California")
    ),
    h3("Contacts"),
    p("If you have any questions, comments, or suggestions, please email Samuel
      (siddi@aphrc.org) or Michael (mdonohue@usc.edu)."),
    h3("Disclaimer"),
    p("This free software service is provided with ABSOLUTELY NO WARRANTY."),
    h3("Data version"),
    p(paste0(adniSource, ", built ", adniDate)),
    br()
  )
}
