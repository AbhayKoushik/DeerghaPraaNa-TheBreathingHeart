# ============================================================
# Reproduce the manuscript analysis
# ============================================================

source(file.path("analysis", "bootstrap.R"))
source(file.path("analysis", "bayesian_models.R"))

run_bayesian_pipeline()

source(file.path("analysis", "rope_fdr_sensitivity.R"))
run_rope_fdr_pipeline()

source(file.path("analysis", "manuscript_tables.R"))
source(file.path("analysis", "manuscript_figures.R"))

if (env_flag("DEERGHA_RUN_EXPLORATORY_LMEM", FALSE)) {
  source(file.path("analysis", "exploratory_lmem.R"))
}
if (env_flag("DEERGHA_RUN_VARIABLE_EXPLORATION", FALSE)) {
  source(file.path("analysis", "exploratory_variable_analysis.R"))
}

writeLines(capture.output(sessionInfo()), file.path(output_paths$session, "sessionInfo_full_pipeline.txt"))
