# ============================================================
# Exploratory frequentist LMEM analyses
# ============================================================

if (!exists(
  ".deergha_bootstrapped",
  envir = .GlobalEnv,
  inherits = FALSE
)) {
  source(file.path("analysis", "bootstrap.R"))
}

if (!exists("run_model1_lmem", mode = "function")) {
  source(file.path("R", "functions_lmem.R"))
}

if (!env_flag("DEERGHA_RUN_EXPLORATORY_LMEM", FALSE)) {
  message(
    "Exploratory LMEM analyses are disabled. Set ",
    "DEERGHA_RUN_EXPLORATORY_LMEM=true to run them."
  )
} else {
  pre_phase <- "rs2"
  post_phase <- "rs3"

  log_transform_vars <- c(
    "rmssd", "sdnn", "cvrmssd", "lf_power", "hf_power", "lf_hf_ratio",
    "SAI", "PAI", "SAI_PAI", "RSA_pv_phase_s", "HF_resp_power_phase"
  )

  dat_rs_proc <- dat_rs
  for (variable in intersect(log_transform_vars, names(dat_rs_proc))) {
    dat_rs_proc[[variable]] <- safe_log(dat_rs_proc[[variable]])
  }
  for (variable in intersect(model_vars, names(dat_rs_proc))) {
    dat_rs_proc[[variable]] <- zscore_safe(dat_rs_proc[[variable]])
  }

  dat_dass_proc <- dat_dass
  for (variable in intersect(model_dass_vars, names(dat_dass_proc))) {
    dat_dass_proc[[variable]] <- zscore_safe(dat_dass_proc[[variable]])
  }

  dat_int_proc <- dat_long_raw |>
    dplyr::filter(phase %in% c("rs2", "test1", "test2")) |>
    dplyr::mutate(
      subject = factor(subject),
      condition = stats::relevel(factor(condition), ref = reference_condition),
      phase = factor(phase)
    )
  for (variable in intersect(log_transform_vars, names(dat_int_proc))) {
    dat_int_proc[[variable]] <- safe_log(dat_int_proc[[variable]])
  }
  for (variable in intersect(model_vars, names(dat_int_proc))) {
    dat_int_proc[[variable]] <- zscore_safe(dat_int_proc[[variable]])
  }

  root <- file.path(output_paths$models, "exploratory_lmem")
  dirs <- list(
    model1 = file.path(root, "post", "model1"),
    time2x2 = file.path(root, "post", "time2x2"),
    delta = file.path(root, "post", "delta"),
    model2 = file.path(root, "post", "model2_dass"),
    time2x2_dass = file.path(root, "post", "time2x2_dass"),
    delta_dass = file.path(root, "post", "delta_dass"),
    h3a = file.path(root, "moderation", "baseline_breathing_rate"),
    h3b = file.path(root, "moderation", "baseline_heart_rate"),
    c1a = file.path(root, "controls", "intervention_hrv"),
    c1b = file.path(root, "controls", "intervention_dose"),
    c2a_hrv = file.path(root, "controls", "order_hrv"),
    c2a_dass = file.path(root, "controls", "order_dass"),
    c3a_hrv = file.path(root, "controls", "age_hrv"),
    c3b_hrv = file.path(root, "controls", "sex_hrv"),
    c3c_hrv = file.path(root, "controls", "bmi_hrv"),
    c3a_dass = file.path(root, "controls", "age_dass"),
    c3b_dass = file.path(root, "controls", "sex_dass"),
    c3c_dass = file.path(root, "controls", "bmi_dass"),
    model1i = file.path(root, "intervention", "model1i"),
    time2x2i = file.path(root, "intervention", "time2x2i"),
    deltai = file.path(root, "intervention", "deltai"),
    h3ai = file.path(root, "intervention", "baseline_breathing_rate"),
    h3bi = file.path(root, "intervention", "baseline_heart_rate")
  )
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

  run_model1_lmem(dat_rs_proc, model_vars, dirs$model1)
  run_time2x2_lmem(dat_rs_proc, model_vars, dirs$time2x2)
  run_delta_lmem(dat_rs_proc, model_vars, dirs$delta)

  run_model2_lmem(dat_dass_proc, model_dass_vars, dirs$model2)
  run_dass_time2x2_lmem(dat_dass_proc, model_dass_vars, dirs$time2x2_dass)
  run_dass_delta_lmem(dat_dass_proc, model_dass_vars, dirs$delta_dass)

  run_model3_h3a_lmem(dat_long_raw, model_vars, dirs$h3a)
  run_model4_h3b_lmem(dat_long_raw, model_vars, dirs$h3b)
  run_control_c1a_lmem(dat_long_raw, model_vars, dirs$c1a)
  run_control_c1b_lmem(dat_long_raw, model_vars, dirs$c1b)

  run_control_c2a_order_lmem(dat_rs_proc, model_vars, dirs$c2a_hrv, meta_order_hrv)
  run_control_c2a_order_dass_lmem(dat_dass_proc, model_dass_vars, dirs$c2a_dass, meta_order_dass)
  run_control_c3a_age_lmem(dat_rs_proc, model_vars, dirs$c3a_hrv, meta_demo_hrv)
  run_control_c3b_sex_lmem(dat_rs_proc, model_vars, dirs$c3b_hrv, meta_demo_hrv)
  run_control_c3c_bmi_lmem(dat_rs_proc, model_vars, dirs$c3c_hrv, meta_demo_hrv)
  run_control_c3a_age_dass_lmem(dat_dass_proc, model_dass_vars, dirs$c3a_dass, meta_demo_dass)
  run_control_c3b_sex_dass_lmem(dat_dass_proc, model_dass_vars, dirs$c3b_dass, meta_demo_dass)
  run_control_c3c_bmi_dass_lmem(dat_dass_proc, model_dass_vars, dirs$c3c_dass, meta_demo_dass)

  run_model1i_lmem(dat_int_proc, model_vars, dirs$model1i)
  run_time2x2i_lmem(dat_int_proc, model_vars, dirs$time2x2i)
  run_deltai_lmem(dat_int_proc, model_vars, dirs$deltai)
  run_model3i_h3a_lmem(dat_long_raw, model_vars, dirs$h3ai)
  run_model4i_h3b_lmem(dat_long_raw, model_vars, dirs$h3bi)

  save_lmem_summary_tables(model_vars, dirs$model1, "model1")
  save_lmem_summary_tables(model_vars, dirs$time2x2, "time2x2")
  save_lmem_summary_tables(model_vars, dirs$delta, "delta")
  save_lmem_summary_tables(model_dass_vars, dirs$model2, "model2")
  save_lmem_summary_tables(model_dass_vars, dirs$time2x2_dass, "time2x2_dass")
  save_lmem_summary_tables(model_dass_vars, dirs$delta_dass, "delta_dass")
  save_lmem_summary_tables(model_vars, dirs$model1i, "model1i")
  save_lmem_summary_tables(model_vars, dirs$time2x2i, "time2x2i")
  save_lmem_summary_tables(model_vars, dirs$deltai, "deltai")

  writeLines(capture.output(sessionInfo()), file.path(output_paths$session, "sessionInfo_exploratory_lmem.txt"))
  message("Exploratory LMEM outputs written to: ", root)
}
