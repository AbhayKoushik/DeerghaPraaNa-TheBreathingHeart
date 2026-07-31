# ============================================================
# Additional exploratory distribution and association analyses
# ============================================================

if (!exists(
  ".deergha_bootstrapped",
  envir = .GlobalEnv,
  inherits = FALSE
)) {
  source(file.path("analysis", "bootstrap.R"))
}

if (!exists("cor_table_one", mode = "function")) {
  source(file.path("R", "functions_exploratory.R"))
}

if (!env_flag("DEERGHA_RUN_VARIABLE_EXPLORATION", FALSE)) {
  message(
    "Additional variable exploration is disabled. Set ",
    "DEERGHA_RUN_VARIABLE_EXPLORATION=true to run it."
  )
} else {
  exploratory_dir <- file.path(output_paths$summaries, "exploratory_variables")
  dir.create(exploratory_dir, recursive = TRUE, showWarnings = FALSE)
  message("Exploratory variable-analysis functions loaded: ", exploratory_dir)
}
