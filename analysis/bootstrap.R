# Shared bootstrap for all analysis scripts.

source(file.path("R", "packages.R"))
load_analysis_packages()
source(file.path("R", "config.R"))
source(file.path("R", "functions_bayesian.R"))
source(file.path("R", "data_loading.R"))
source(file.path("R", "functions_manuscript.R"))

analysis_data <- load_analysis_data()
list2env(analysis_data, envir = .GlobalEnv)

# Retained functions use these globals.
h3a_moderator_name <- "BaselineBR"
h3a_moderator_var <- "BR_phase_bcpm"
h3b_moderator_name <- "BaselineHR"
h3b_moderator_var <- "mean_hr"
h3_pre_phase <- "rs2"
h3_baseline_phases <- c("rs1", "rs2")

message("Loaded HRV subjects: ", length(valid_hrv_subjects))
message("Loaded DASS subjects: ", length(valid_dass_subjects))

assign(
  ".deergha_bootstrapped",
  TRUE,
  envir = .GlobalEnv
)
