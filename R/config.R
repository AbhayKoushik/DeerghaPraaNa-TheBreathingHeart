# ============================================================
# Project configuration
# ============================================================

find_project_root <- function(start = getwd()) {
  current <- normalizePath(start, winslash = "/", mustWork = FALSE)
  repeat {
    if (dir.exists(file.path(current, ".git")) ||
        file.exists(file.path(current, "DESCRIPTION")) ||
        file.exists(file.path(current, "pyproject.toml"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(
        "Could not locate the project root. Set DEERGHA_PROJECT_ROOT.",
        call. = FALSE
      )
    }
    current <- parent
  }
}

env_flag <- function(name, default = FALSE) {
  value <- Sys.getenv(name, unset = if (default) "true" else "false")
  tolower(trimws(value)) %in% c("1", "true", "yes", "y")
}

project_root <- Sys.getenv(
  "DEERGHA_PROJECT_ROOT",
  unset = find_project_root()
)

data_dir <- Sys.getenv(
  "DEERGHAPRAANA_DATA_DIR",
  unset = file.path(project_root, "data", "processed")
)

output_dir <- Sys.getenv(
  "DEERGHA_OUTPUT_DIR",
  unset = file.path(project_root, "outputs")
)

manuscript_dir <- file.path(project_root, "manuscript")

analysis_paths <- list(
  physiology = file.path(data_dir, "DeerghaPraaNa_phase_hrv_resp_summary.csv"),
  dass = Sys.getenv(
    "DEERGHAPRAANA_DASS_FILE",
    unset = file.path(data_dir, "DASS_score.csv")
  ),
  metadata_subject = file.path(data_dir, "metadata_subject_level_processed.csv"),
  metadata_day = file.path(data_dir, "metadata_day_long_processed.csv"),
  exclusions = file.path(data_dir, "exclusions.csv")
)

output_paths <- list(
  models = file.path(output_dir, "models"),
  summaries = file.path(output_dir, "summaries"),
  diagnostics = file.path(output_dir, "diagnostics"),
  figures = file.path(output_dir, "figures"),
  logs = file.path(output_dir, "logs"),
  session = file.path(output_dir, "session"),
  manuscript_figures = file.path(manuscript_dir, "figures"),
  manuscript_tables = file.path(manuscript_dir, "tables")
)

create_output_tree <- function(paths = output_paths) {
  invisible(lapply(unique(unlist(paths, use.names = FALSE)), function(path) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }))
}

create_output_tree()

# Compatibility alias used by retained functions. This is an output root,
# never an input-data directory in the public pipeline.
hrv_processed_dir <- output_dir

# Sampling
n_chains <- as.integer(Sys.getenv("DEERGHA_CHAINS", unset = "4"))
n_iter <- as.integer(Sys.getenv("DEERGHA_ITER", unset = "4000"))
n_warmup <- as.integer(Sys.getenv("DEERGHA_WARMUP", unset = "2000"))
n_cores <- as.integer(Sys.getenv("DEERGHA_CORES", unset = "8"))
seed_val <- as.integer(Sys.getenv("DEERGHA_SEED", unset = "1234"))

reference_condition <- "control"
deep_condition <- "deep"
pre_phase <- c("rs1", "rs2")
post_phase <- c("rs3", "rs4")
dass_pre_time <- "pre"
dass_post_time <- "post"

model_vars <- c(
  "mean_hr", "rmssd", "sdnn", "cvrmssd", "lf_power", "hf_power",
  "lf_hf_ratio", "SAI", "PAI", "SAI_PAI", "RSA_pv_phase_s",
  "HF_resp_power_phase", "PLV_resp_phase"
)

model_dass_vars <- c(
  "depression_score", "anxiety_score", "stress_score"
)

figure_labels <- c(
  mean_hr = "Mean Heart Rate",
  rmssd = "RMSSD",
  sdnn = "SDNN",
  cvrmssd = "CVRMSSD",
  lf_power = "Low-Frequency HRV Power",
  hf_power = "High-Frequency HRV Power",
  lf_hf_ratio = "LF/HF Ratio",
  SAI = "SAI",
  PAI = "PAI",
  SAI_PAI = "SAI/PAI Ratio",
  RSA_pv_phase_s = "Respiratory Sinus Arrhythmia Peak–Valley",
  HF_resp_power_phase = "Respiration-Coupled HF Power",
  PLV_resp_phase = "Respiration–Cardiac Phase Locking Value",
  depression_score = "DASS-21 Depression Score",
  anxiety_score = "DASS-21 Anxiety Score",
  stress_score = "DASS-21 Stress Score",
  Intercept = "Baseline (Intercept)",
  conditiondeep = "Deep vs Control",
  timepost = "Post vs Pre",
  `timepost:conditiondeep` = "Deep vs Control Change Difference",
  BR_delta = "Breathing-Rate Change",
  HRV_intervention = "Intervention-Phase HRV",
  HRV_dose = "Intervention HRV Change",
  `HRV_intervention:conditiondeep` = "Deep vs Control × Intervention HRV",
  `HRV_dose:conditiondeep` = "Deep vs Control × HRV Change",
  BaselineBR = "Baseline Breathing Rate",
  BaselineHR = "Baseline Heart Rate",
  `conditiondeep:BaselineBR` = "Deep vs Control × Baseline Breathing Rate",
  `conditiondeep:BaselineHR` = "Deep vs Control × Baseline Heart Rate",
  order_groupDB_first = "Deep-First Order",
  `conditiondeep:order_groupDB_first` = "Deep vs Control × Deep-First Order",
  dayDay2 = "Day 2 vs Day 1",
  `conditiondeep:dayDay2` = "Deep vs Control × Day 2",
  age_years = "Age",
  sex_groupmale = "Male vs Female",
  bmi_value = "BMI",
  `conditiondeep:age_years` = "Deep vs Control × Age",
  `conditiondeep:sex_groupmale` = "Deep vs Control × Sex",
  `conditiondeep:bmi_value` = "Deep vs Control × BMI"
)

variable_labels <- c(
  mean_hr = "Mean HR", rmssd = "RMSSD", sdnn = "SDNN",
  cvrmssd = "cvRMSSD", lf_power = "LF power", hf_power = "HF power",
  lf_hf_ratio = "LF/HF ratio", SAI = "SAI", PAI = "PAI",
  SAI_PAI = "SAI/PAI", RSA_pv_phase_s = "RSA PV",
  HF_resp_power_phase = "HF Resp Power", PLV_resp_phase = "Resp PLV"
)
hrv_metric_labels <- variable_labels

dass_variable_labels <- c(
  depression_score = "Depression",
  anxiety_score = "Anxiety",
  stress_score = "Stress"
)

condition_cols <- c(
  "Control breathing" = "#FF914C",
  "Deep coherent breathing" = "#16F3FD"
)
phase_cols <- c(
  "Pre" = "#4E79A7",
  "Intervention" = "#E15759",
  "Post" = "#59A14F",
  "Late recovery" = "#B07AA1"
)

prior_settings <- c("medium", "wide", "narrow", "base")
rope_upper_default <- 0.10
bayes_fdr_q <- 0.05

model_types_all <- c(
  "model1", "delta", "delta_deep_only", "delta_control_only",
  "model1i", "deltai", "deltai_deep_only", "deltai_control_only",
  "model1s", "deltas", "deltas_deep_only", "deltas_control_only",
  "deltal", "deltal_deep_only", "deltal_control_only",
  "delta_hrvbr", "delta_hrvbr_deep_only", "delta_hrvbr_control_only",
  "deltai_hrvbr", "deltai_hrvbr_deep_only", "deltai_hrvbr_control_only",
  "deltas_hrvbr_deep_only", "deltas_hrvbr_control_only",
  "model2", "delta_2", "delta_deep_only_dass", "delta_control_only_dass",
  "time2x2", "time2x2_2", "time2x4",
  "model3_h3a", "model4_h3b", "model3i_h3a", "model4i_h3b",
  "c1a", "c1b", "c2a_hrv", "c2b_hrv", "c2a_dass", "c2b_dass",
  "c3a_hrv", "c3b_hrv", "c3c_hrv",
  "c3a_dass", "c3b_dass", "c3c_dass"
)

model_meta <- tibble::tribble(
  ~model_type, ~dir_name, ~prefix_base, ~target_term,
  "model1", "model1_post_on_pre", "model1", "conditiondeep",
  "delta", "delta", "delta", "conditiondeep",
  "delta_deep_only", "delta_deep_only", "delta_deep_only", "Intercept",
  "delta_control_only", "delta_control_only", "delta_control_only", "Intercept",
  "model1i", "model1i_intervention_on_pre", "model1i", "conditiondeep",
  "deltai", "deltai_intervention", "deltai", "conditiondeep",
  "deltai_deep_only", "deltai_deep_only", "deltai_deep_only", "Intercept",
  "deltai_control_only", "deltai_control_only", "deltai_control_only", "Intercept",
  "model1s", "model1s_sustained_post_on_pre", "model1s", "conditiondeep",
  "deltas", "deltas_sustained", "deltas", "conditiondeep",
  "deltas_deep_only", "deltas_deep_only", "deltas_deep_only", "Intercept",
  "deltas_control_only", "deltas_control_only", "deltas_control_only", "Intercept",
  "deltal", "deltal", "deltal", "conditiondeep",
  "deltal_deep_only", "deltal_deep_only", "deltal_deep_only", "Intercept",
  "deltal_control_only", "deltal_control_only", "deltal_control_only", "Intercept",
  "delta_hrvbr", "delta_hrvbr", "delta_hrvbr", "conditiondeep",
  "delta_hrvbr_deep_only", "delta_hrvbr_deep_only", "delta_hrvbr_deep_only", "Intercept",
  "delta_hrvbr_control_only", "delta_hrvbr_control_only", "delta_hrvbr_control_only", "Intercept",
  "deltai_hrvbr", "deltai_hrvbr", "deltai_hrvbr", "conditiondeep",
  "deltai_hrvbr_deep_only", "deltai_hrvbr_deep_only", "deltai_hrvbr_deep_only", "Intercept",
  "deltai_hrvbr_control_only", "deltai_hrvbr_control_only", "deltai_hrvbr_control_only", "Intercept",
  "deltas_hrvbr_deep_only", "deltas_hrvbr_deep_only", "deltas_hrvbr_deep_only", "Intercept",
  "deltas_hrvbr_control_only", "deltas_hrvbr_control_only", "deltas_hrvbr_control_only", "Intercept",
  "model2", "model2_post_on_pre", "model2", "conditiondeep",
  "delta_2", "delta_2_dass", "delta_2", "conditiondeep",
  "delta_deep_only_dass", "delta_deep_only_dass", "delta_deep_only_dass", "Intercept",
  "delta_control_only_dass", "delta_control_only_dass", "delta_control_only_dass", "Intercept",
  "time2x2", "time2x2_hrv", "time2x2", "timepost:conditiondeep",
  "time2x2_2", "time2x2_2_dass", "time2x2_2", "timepost:conditiondeep",
  "time2x4", "time2x4_hrv", "time2x4", "conditiondeep:timers3",
  "model3_h3a", "model3_h3a", "model3_h3a", "conditiondeep:BaselineBR",
  "model4_h3b", "model4_h3b", "model4_h3b", "conditiondeep:BaselineHR",
  "model3i_h3a", "model3i_h3a", "model3i_h3a", "conditiondeep:BaselineBR",
  "model4i_h3b", "model4i_h3b", "model4i_h3b", "conditiondeep:BaselineHR",
  "c1a", "c1a_intervention_moderation", "c1a", "HRV_intervention:conditiondeep",
  "c1b", "c1b_dose_moderation", "c1b", "HRV_dose:conditiondeep",
  "c2a_hrv", "c2a_hrv_order", "c2a_hrv", "conditiondeep:order_groupDB_first",
  "c2a_dass", "c2a_dass_order", "c2a_dass", "conditiondeep:order_groupDB_first",
  "c2b_hrv", "c2b_day_hrv", "c2b_hrv", "conditiondeep:dayDay2",
  "c2b_dass", "c2b_day_dass", "c2b_dass", "conditiondeep:dayDay2",
  "c3a_hrv", "c3a_hrv_age", "c3a_hrv", "conditiondeep:age_years",
  "c3b_hrv", "c3b_hrv_sex", "c3b_hrv", "conditiondeep:sex_groupmale",
  "c3c_hrv", "c3c_hrv_bmi", "c3c_hrv", "conditiondeep:bmi_value",
  "c3a_dass", "c3a_dass_age", "c3a_dass", "conditiondeep:age_years",
  "c3b_dass", "c3b_dass_sex", "c3b_dass", "conditiondeep:sex_groupmale",
  "c3c_dass", "c3c_dass_bmi", "c3c_dass", "conditiondeep:bmi_value"
)

model_types <- model_types_all
overwrite_models <- env_flag("DEERGHA_OVERWRITE_MODELS", FALSE)
overwrite_rope <- env_flag("DEERGHA_OVERWRITE_ROPE", FALSE)

# Validated confirmatory-analysis sample sizes.
expected_sample_sizes <- c(
  hrv = 71L,
  dass = 76L,
  overlap = 69L
)
