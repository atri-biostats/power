# Libraries and helpers are loaded in global.R; modules are in R/

function(input, output, session) {
  lmm_server("lmm")
  mmrm_server("mmrm")
  if (adni_available) {
    adni_slope_server("adni_slope")
    adni_mmrm_server("adni_mmrm")
  }
  if (a4_available) {
    a4_slope_server("a4_slope")
    a4_mmrm_server("a4_mmrm")
  }
}
