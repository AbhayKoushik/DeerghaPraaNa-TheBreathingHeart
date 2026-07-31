# ============================================================
# Package loading
# ============================================================

analysis_packages <- c(
  "cmdstanr", "brms", "bayestestR", "bayesplot", "broom.mixed",
  "diptest", "fitdistrplus", "ggdist", "ggplot2", "ggpubr", "glue",
  "goftest", "gt", "grid", "gridExtra", "lme4", "lmerTest", "logger",
  "magick", "moments", "nortest", "posterior", "patchwork", "purrr",
  "effectsize", "ggtext", "ragg", "rlang", "RColorBrewer", "readr", "reshape2", "sn", "stringr", "tibble",
  "tidyr", "dplyr", "forcats"
)

load_analysis_packages <- function(packages = analysis_packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing required R packages: ", paste(missing, collapse = ", "),
      ". Restore the project environment before running the analysis.",
      call. = FALSE
    )
  }
  suppressPackageStartupMessages(
    invisible(lapply(packages, library, character.only = TRUE))
  )
  options(brms.backend = "cmdstanr")
}
