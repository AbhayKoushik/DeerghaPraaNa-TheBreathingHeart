# ============================================================
# Exploratory frequentist LMEM functions
#
# Structurally extracted from DeerghaPraaNa_BreathingHeart.R.
# Function bodies are retained unless explicitly documented in
# docs/refactor_audit.md. Generated code contains no local paths.
# ============================================================

# Source line 12857: get_fixef_terms
get_fixef_terms <- function(fit) {
  rownames(as.data.frame(fixef(fit, summary = TRUE)))
}

# Source line 12861: detect_interaction_term
detect_interaction_term <- function(fit) {
  terms <- get_fixef_terms(fit)
  candidates <- terms[str_detect(terms, "time") & str_detect(terms, "condition")]
  if (length(candidates) == 0) return(NA_character_)
  candidates[1]
}

# Source line 12868: detect_time_term
detect_time_term <- function(fit) {
  terms <- get_fixef_terms(fit)
  candidates <- terms[str_detect(terms, "^time")]
  candidates <- candidates[!str_detect(candidates, "condition")]
  if (length(candidates) == 0) return(NA_character_)
  candidates[1]
}

# Source line 12876: detect_condition_term
detect_condition_term <- function(fit) {
  terms <- get_fixef_terms(fit)
  candidates <- terms[str_detect(terms, "^condition")]
  if (length(candidates) == 0) return(NA_character_)
  candidates[1]
}

# Source line 12883: detect_moderation_interaction_term
detect_moderation_interaction_term <- function(fit, moderator_name) {
  terms <- get_fixef_terms(fit)
  candidates <- terms[str_detect(terms, "^condition") & str_detect(terms, moderator_name)]
  if (length(candidates) == 0) return(NA_character_)
  candidates[1]
}

# Source line 12940: plot_pre_distributions_hist_combined
plot_pre_distributions_hist_combined <- function(
    dat_before,
    dat_after,
    vars,
    pre_col,
    pre_value,
    out_file,
    main_title = "Pre distributions"
) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

  n_vars <- length(vars)

  n_cols <- 2
  n_rows <- n_vars

  png(
    filename = out_file,
    width = 1200,
    height = max(350 * n_rows, 900),
    res = 140,
    bg = "white"
  )

  par(
    mfrow = c(n_rows, n_cols),
    mar = c(4, 4, 3, 1),
    oma = c(0, 0, 3, 0)
  )

  for (v in vars) {
    x_before <- dat_before %>%
      dplyr::filter(.data[[pre_col]] == pre_value) %>%
      dplyr::pull(.data[[v]])

    x_after <- dat_after %>%
      dplyr::filter(.data[[pre_col]] == pre_value) %>%
      dplyr::pull(.data[[v]])

    x_before <- x_before[is.finite(x_before)]
    x_after  <- x_after[is.finite(x_after)]

    hist(
      x_before,
      main = paste0(v, "\nPRE before std"),
      xlab = v,
      col = "grey85",
      border = "white"
    )

    hist(
      x_after,
      main = paste0(v, "\nPRE after std"),
      xlab = paste0(v, " (z)"),
      col = "grey85",
      border = "white"
    )
  }

  mtext(main_title, outer = TRUE, cex = 1.4, font = 2)
  dev.off()
}

# Source line 13039: make_model1_data_lmem
make_model1_data_lmem <- function(dat_proc, var_name) {
  dat_proc %>%
    dplyr::select(subject, condition, phase, all_of(var_name)) %>%
    pivot_wider(
      names_from = phase,
      values_from = all_of(var_name)
    ) %>%
    dplyr::transmute(
      subject   = subject,
      condition = condition,
      y_pre     = .data[[pre_phase]],
      y_post    = .data[[post_phase]]
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    droplevels()
}

# Source line 13061: make_time2x2_data_lmem
make_time2x2_data_lmem <- function(dat_proc, var_name) {
  dat_proc %>%
    dplyr::filter(phase %in% c(pre_phase, post_phase)) %>%
    dplyr::transmute(
      subject   = subject,
      condition = condition,
      time      = factor(ifelse(phase == pre_phase, "pre", "post"),
                         levels = c("pre", "post")),
      y         = .data[[var_name]]
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(time),
      is.finite(y)
    ) %>%
    droplevels()
}

# Source line 13084: run_model1_lmem
run_model1_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM Model 1 (post-on-pre): ", v)
    model_df <- make_model1_data_lmem(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "model1"
    )
  }

  fits
}

# Source line 13106: run_time2x2_lmem
run_time2x2_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM time2x2: ", v)
    model_df <- make_time2x2_data_lmem(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y ~ time * condition + (1 + time | subject)"),
        as.formula("y ~ time * condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "time2x2"
    )
  }

  fits
}

# Source line 13129: run_delta_lmem
run_delta_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM delta: ", v)
    model_df <- make_delta_data(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("delta ~ condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "delta"
    )
  }

  fits
}

# Source line 13229: make_model2_data_lmem
make_model2_data_lmem <- function(dat_proc, var_name) {
  dat_use <- dat_proc %>%
    dplyr::filter(time %in% c("pre", "post")) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = as.factor(condition)
    )

  y_wide <- dat_use %>%
    dplyr::select(subject, condition, time, y_raw = dplyr::all_of(var_name)) %>%
    tidyr::pivot_wider(
      names_from = time,
      values_from = y_raw
    )

  out <- y_wide %>%
    dplyr::rename(
      y_pre = pre,
      y_post = post
    ) %>%
    dplyr::mutate(
      condition = stats::relevel(as.factor(condition), ref = reference_condition)
    ) %>%
    dplyr::filter(
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    droplevels()

  out
}

# Source line 13261: make_dass_time2x2_data
make_dass_time2x2_data <- function(dat_proc, var_name) {
  dat_proc %>%
    filter(time %in% c(dass_pre_time, dass_post_time)) %>%
    transmute(
      subject   = subject,
      condition = condition,
      time      = factor(time, levels = c(dass_pre_time, dass_post_time)),
      y         = .data[[var_name]]
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(time),
      is.finite(y)
    ) %>%
    droplevels()
}

# Source line 13279: make_dass_delta_data
make_dass_delta_data <- function(dat_proc, var_name) {
  dat_proc %>%
    select(subject, condition, time, all_of(var_name)) %>%
    pivot_wider(
      names_from = time,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = subject,
      condition = condition,
      delta     = .data[[dass_post_time]] - .data[[dass_pre_time]]
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(delta)
    ) %>%
    droplevels()
}

# Source line 13303: run_model2_lmem
run_model2_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM Model 2 (DASS post-on-pre): ", v)
    model_df <- make_model2_data_lmem(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "model2"
    )
  }

  fits
}

# Source line 13325: run_dass_time2x2_lmem
run_dass_time2x2_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM DASS time2x2: ", v)
    model_df <- make_dass_time2x2_data(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y ~ time * condition + (1 + time | subject)"),
        as.formula("y ~ time * condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "time2x2_dass"
    )
  }

  fits
}

# Source line 13348: run_dass_delta_lmem
run_dass_delta_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM DASS delta: ", v)
    model_df <- make_dass_delta_data(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("delta ~ condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "delta_dass"
    )
  }

  fits
}

# Source line 13455: mean_if_both_finite
mean_if_both_finite <- function(a, b) {
  out <- rep(NA_real_, length(a))
  ok <- is.finite(a) & is.finite(b)
  out[ok] <- (a[ok] + b[ok]) / 2
  out
}

# Source line 13462: build_h3_dataset
build_h3_dataset <- function(dat_long, var_name, moderator_var, moderator_name) {
  dat_use <- dat_long %>%
    dplyr::filter(phase %in% c("rs1", pre_phase, post_phase)) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = as.factor(condition)
    )

  y_wide <- dat_use %>%
    dplyr::select(subject, condition, phase, y_raw = dplyr::all_of(var_name)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = y_raw
    )

  y_pre_raw  <- y_wide[[pre_phase]]
  y_post_raw <- y_wide[[post_phase]]

  if (use_log_transform && var_name %in% log_transform_vars) {
    y_pre_raw  <- safe_log(y_pre_raw)
    y_post_raw <- safe_log(y_post_raw)
  }

  pooled_y <- c(y_pre_raw, y_post_raw)
  pooled_y_z <- zscore_safe(pooled_y)
  n <- nrow(y_wide)

  y_pre_z  <- pooled_y_z[1:n]
  y_post_z <- pooled_y_z[(n + 1):(2 * n)]

  y_df <- tibble::tibble(
    subject   = y_wide$subject,
    condition = stats::relevel(as.factor(y_wide$condition), ref = reference_condition),
    y_pre     = y_pre_z,
    y_post    = y_post_z
  )

  mod_wide <- dat_use %>%
    dplyr::select(subject, condition, phase, mod_raw = dplyr::all_of(moderator_var)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = mod_raw
    )

  if (!all(c("rs1", pre_phase) %in% names(mod_wide))) {
    stop("Moderator phases rs1 and/or ", pre_phase, " not found for ", moderator_var)
  }

  moderator_raw <- mean_if_both_finite(mod_wide[["rs1"]], mod_wide[[pre_phase]])
  moderator_z <- zscore_safe(moderator_raw)

  mod_df <- tibble::tibble(
    subject   = mod_wide$subject,
    condition = stats::relevel(as.factor(mod_wide$condition), ref = reference_condition),
    moderator = moderator_z
  )

  names(mod_df)[names(mod_df) == "moderator"] <- moderator_name

  out <- y_df %>%
    dplyr::inner_join(mod_df, by = c("subject", "condition")) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(.data[[moderator_name]])
    ) %>%
    droplevels()

  out
}

# Source line 13541: run_model3_h3a_lmem
run_model3_h3a_lmem <- function(dat_long, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM Model 3 / H3A: ", v)

    model_df <- build_h3_dataset(
      dat_long = dat_long,
      var_name = v,
      moderator_var = "BR_phase_bcpm",
      moderator_name = "BaselineBR"
    )

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * BaselineBR + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "model3_h3a"
    )
  }

  fits
}

# Source line 13569: run_model4_h3b_lmem
run_model4_h3b_lmem <- function(dat_long, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM Model 4 / H3B: ", v)

    model_df <- build_h3_dataset(
      dat_long = dat_long,
      var_name = v,
      moderator_var = "mean_hr",
      moderator_name = "BaselineHR"
    )

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * BaselineHR + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "model4_h3b"
    )
  }

  fits
}

# Source line 13658: mean_if_all_finite
mean_if_all_finite <- function(...) {
  vals <- list(...)
  mat <- do.call(cbind, vals)
  out <- rep(NA_real_, nrow(mat))
  ok <- apply(mat, 1, function(x) all(is.finite(x)))
  out[ok] <- rowMeans(mat[ok, , drop = FALSE])
  out
}

# Source line 13667: build_c1_dataset
build_c1_dataset <- function(dat_long, var_name, predictor_type = c("intervention", "dose")) {
  predictor_type <- match.arg(predictor_type)

  needed_phases <- c(pre_phase, post_phase, "test1", "test2")

  dat_use <- dat_long %>%
    dplyr::filter(phase %in% needed_phases) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = as.factor(condition)
    )

  wide_df <- dat_use %>%
    dplyr::select(subject, condition, phase, y_raw = dplyr::all_of(var_name)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = y_raw
    )

  if (!all(c(pre_phase, post_phase, "test1", "test2") %in% names(wide_df))) {
    stop("Required phases missing for c1 analysis of ", var_name,
         ". Need: ", paste(c(pre_phase, post_phase, "test1", "test2"), collapse = ", "))
  }

  pre_raw   <- wide_df[[pre_phase]]
  post_raw  <- wide_df[[post_phase]]
  test1_raw <- wide_df[["test1"]]
  test2_raw <- wide_df[["test2"]]

  if (use_log_transform && var_name %in% log_transform_vars) {
    pre_raw   <- safe_log(pre_raw)
    post_raw  <- safe_log(post_raw)
    test1_raw <- safe_log(test1_raw)
    test2_raw <- safe_log(test2_raw)
  }

  intervention_raw <- mean_if_all_finite(test1_raw, test2_raw)

  pooled_y <- c(pre_raw, post_raw, intervention_raw)
  pooled_y_z <- zscore_safe(pooled_y)
  n <- nrow(wide_df)

  y_pre_z        <- pooled_y_z[1:n]
  y_post_z       <- pooled_y_z[(n + 1):(2 * n)]
  intervention_z <- pooled_y_z[(2 * n + 1):(3 * n)]

  dose_raw <- intervention_raw - pre_raw
  dose_z <- zscore_safe(dose_raw)

  out <- tibble::tibble(
    subject = wide_df$subject,
    condition = stats::relevel(as.factor(wide_df$condition), ref = reference_condition),
    y_pre = y_pre_z,
    y_post = y_post_z,
    HRV_intervention = intervention_z,
    HRV_dose = dose_z
  ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(HRV_intervention),
      is.finite(HRV_dose)
    ) %>%
    droplevels()

  if (predictor_type == "intervention") {
    out %>%
      dplyr::select(subject, condition, y_pre, y_post, HRV_intervention)
  } else {
    out %>%
      dplyr::select(subject, condition, y_pre, y_post, HRV_dose)
  }
}

# Source line 13747: run_control_c1a_lmem
run_control_c1a_lmem <- function(dat_long, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM control c1a: ", v)

    model_df <- build_c1_dataset(
      dat_long = dat_long,
      var_name = v,
      predictor_type = "intervention"
    )

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + HRV_intervention * condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c1a"
    )
  }

  fits
}

# Source line 13774: run_control_c1b_lmem
run_control_c1b_lmem <- function(dat_long, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM control c1b: ", v)

    model_df <- build_c1_dataset(
      dat_long = dat_long,
      var_name = v,
      predictor_type = "dose"
    )

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + HRV_dose * condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c1b"
    )
  }

  fits
}

# Source line 14031: count_sex_included_subjects
count_sex_included_subjects <- function(included_subjects, meta_subject_all) {

  included_subjects <- as.character(included_subjects)

  meta_subject_all %>%
    mutate(
      subject = as.character(subject),
      Sex = tolower(as.character(Sex))
    ) %>%
    filter(subject %in% included_subjects) %>%
    count(Sex, name = "n") %>%
    arrange(Sex)
}

# Source line 14055: detect_main_effect_term
detect_main_effect_term <- function(fit, var_pattern) {
  terms <- get_fixef_terms(fit)
  candidates <- terms[str_detect(terms, var_pattern) & !str_detect(terms, ":")]
  if (length(candidates) == 0) return(NA_character_)
  candidates[1]
}

# Source line 14062: extract_sex_condition_draws
extract_sex_condition_draws <- function(fit, variable, moderator_name = "sex_group") {
  if (is.null(fit)) return(NULL)

  draws <- posterior::as_draws_df(fit)

  cond_term <- "b_conditiondeep"
  mod_term  <- paste0("b_", detect_main_effect_term(fit, moderator_name))
  int_term  <- paste0("b_", detect_moderation_interaction_term(fit, moderator_name))

  if (!(cond_term %in% names(draws))) return(NULL)
  if (!(int_term %in% names(draws))) return(NULL)

  bind_rows(
    tibble(
      variable = variable,
      effect = "Condition effect @ reference sex",
      draw = draws[[cond_term]]
    ),
    tibble(
      variable = variable,
      effect = "Condition effect @ other sex",
      draw = draws[[cond_term]] + draws[[int_term]]
    ),
    tibble(
      variable = variable,
      effect = "Interaction: condition × sex",
      draw = draws[[int_term]]
    )
  )
}

# Source line 14093: extract_order_condition_draws
extract_order_condition_draws <- function(fit, variable, moderator_name = "order_group") {
  if (is.null(fit)) return(NULL)

  draws <- posterior::as_draws_df(fit)

  cond_term <- "b_conditiondeep"
  ord_fixef_term <- detect_main_effect_term(fit, moderator_name)
  int_fixef_term <- detect_moderation_interaction_term(fit, moderator_name)

  if (is.na(ord_fixef_term) || is.na(int_fixef_term)) return(NULL)

  ord_term <- paste0("b_", ord_fixef_term)
  int_term <- paste0("b_", int_fixef_term)

  if (!(cond_term %in% names(draws)) || !(int_term %in% names(draws))) {
    return(NULL)
  }

  bind_rows(
    tibble(
      variable = variable,
      effect = "Condition effect @ CB-first",
      draw = draws[[cond_term]]
    ),
    tibble(
      variable = variable,
      effect = "Condition effect @ DB-first",
      draw = draws[[cond_term]] + draws[[int_term]]
    ),
    tibble(
      variable = variable,
      effect = "Interaction: condition × Order",
      draw = draws[[int_term]]
    )
  )
}

# Source line 14130: extract_factor_conditional_draws
extract_factor_conditional_draws <- function(fit, variable, moderator_name, level_ref, level_alt) {
  if (is.null(fit)) return(NULL)

  draws <- posterior::as_draws_df(fit)

  cond_term <- "b_conditiondeep"
  int_fixef_term <- detect_moderation_interaction_term(fit, moderator_name)

  if (is.na(int_fixef_term)) return(NULL)

  int_term <- paste0("b_", int_fixef_term)

  if (!(cond_term %in% names(draws)) || !(int_term %in% names(draws))) {
    return(NULL)
  }

  bind_rows(
    tibble(
      variable = variable,
      effect = paste0("Condition effect @ ", moderator_name, " = ", level_ref),
      draw = draws[[cond_term]]
    ),
    tibble(
      variable = variable,
      effect = paste0("Condition effect @ ", moderator_name, " = ", level_alt),
      draw = draws[[cond_term]] + draws[[int_term]]
    ),
    tibble(
      variable = variable,
      effect = paste0("Interaction: condition × ", moderator_name),
      draw = draws[[int_term]]
    )
  )
}

# Source line 14169: build_c2a_order_dataset_hrv_lmem
build_c2a_order_dataset_hrv_lmem <- function(dat_proc, var_name, meta_order) {
  dat_proc %>%
    select(subject, condition, phase, all_of(var_name)) %>%
    pivot_wider(
      names_from = phase,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject     = as.factor(subject),
      condition   = condition,
      y_pre       = .data[[pre_phase]],
      y_post      = .data[[post_phase]]
    ) %>%
    left_join(meta_order %>% select(subject, order_group), by = "subject") %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(order_group),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    mutate(
      condition   = droplevels(condition),
      order_group = droplevels(order_group)
    ) %>%
    droplevels()
}

# Source line 14202: build_c3a_age_dataset_hrv_lmem
build_c3a_age_dataset_hrv_lmem <- function(dat_proc, var_name, meta_demo) {
  dat_proc %>%
    select(subject, condition, phase, all_of(var_name)) %>%
    pivot_wider(
      names_from = phase,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = condition,
      y_pre     = .data[[pre_phase]],
      y_post    = .data[[post_phase]]
    ) %>%
    left_join(
      meta_demo %>% select(subject, age_years),
      by = "subject"
    ) %>%
    mutate(
      age_years = zscore_nonmissing(age_years)
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(age_years)
    ) %>%
    mutate(
      subject = as.factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 14241: build_c3b_sex_dataset_hrv_lmem
build_c3b_sex_dataset_hrv_lmem <- function(dat_proc, var_name, meta_demo) {
  dat_proc %>%
    select(subject, condition, phase, all_of(var_name)) %>%
    pivot_wider(
      names_from = phase,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = condition,
      y_pre     = .data[[pre_phase]],
      y_post    = .data[[post_phase]]
    ) %>%
    left_join(
      meta_demo %>% select(subject, sex_group),
      by = "subject"
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(sex_group),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    mutate(
      subject = as.factor(subject),
      condition = droplevels(condition),
      sex_group = droplevels(sex_group)
    ) %>%
    droplevels()
}

# Source line 14278: build_c3c_bmi_dataset_hrv_lmem
build_c3c_bmi_dataset_hrv_lmem <- function(dat_proc, var_name, meta_demo) {
  dat_proc %>%
    select(subject, condition, phase, all_of(var_name)) %>%
    pivot_wider(
      names_from = phase,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = condition,
      y_pre     = .data[[pre_phase]],
      y_post    = .data[[post_phase]]
    ) %>%
    left_join(
      meta_demo %>% select(subject, bmi_value),
      by = "subject"
    ) %>%
    mutate(
      bmi_value = zscore_nonmissing(bmi_value)
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(bmi_value)
    ) %>%
    mutate(
      subject = as.factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 14317: build_c2a_order_dataset_dass_lmem
build_c2a_order_dataset_dass_lmem <- function(dat_proc, var_name, meta_order) {
  dat_proc %>%
    select(subject, condition, time, all_of(var_name)) %>%
    pivot_wider(
      names_from = time,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = condition,
      y_pre     = .data[[dass_pre_time]],
      y_post    = .data[[dass_post_time]]
    ) %>%
    left_join(
      meta_order %>% select(subject, order_group),
      by = "subject"
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(order_group),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    mutate(
      subject = as.factor(subject),
      condition = droplevels(condition),
      order_group = droplevels(order_group)
    ) %>%
    droplevels()
}

# Source line 14350: build_c3a_age_dataset_dass_lmem
build_c3a_age_dataset_dass_lmem <- function(dat_proc, var_name, meta_demo) {
  dat_proc %>%
    select(subject, condition, time, all_of(var_name)) %>%
    pivot_wider(
      names_from = time,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = condition,
      y_pre     = .data[[dass_pre_time]],
      y_post    = .data[[dass_post_time]]
    ) %>%
    left_join(
      meta_demo %>% select(subject, age_years),
      by = "subject"
    ) %>%
    mutate(
      age_years = zscore_nonmissing(age_years)
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(age_years)
    ) %>%
    mutate(
      subject = as.factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 14384: build_c3b_sex_dataset_dass_lmem
build_c3b_sex_dataset_dass_lmem <- function(dat_proc, var_name, meta_demo) {
  dat_proc %>%
    select(subject, condition, time, all_of(var_name)) %>%
    pivot_wider(
      names_from = time,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = condition,
      y_pre     = .data[[dass_pre_time]],
      y_post    = .data[[dass_post_time]]
    ) %>%
    left_join(
      meta_demo %>% select(subject, sex_group),
      by = "subject"
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(sex_group),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    mutate(
      subject = as.factor(subject),
      condition = droplevels(condition),
      sex_group = droplevels(sex_group)
    ) %>%
    droplevels()
}

# Source line 14416: build_c3c_bmi_dataset_dass_lmem
build_c3c_bmi_dataset_dass_lmem <- function(dat_proc, var_name, meta_demo) {
  dat_proc %>%
    select(subject, condition, time, all_of(var_name)) %>%
    pivot_wider(
      names_from = time,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = condition,
      y_pre     = .data[[dass_pre_time]],
      y_post    = .data[[dass_post_time]]
    ) %>%
    left_join(
      meta_demo %>% select(subject, bmi_value),
      by = "subject"
    ) %>%
    mutate(
      bmi_value = zscore_nonmissing(bmi_value)
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(bmi_value)
    ) %>%
    mutate(
      subject = as.factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 14450: make_post_pre_with_metadata_data
make_post_pre_with_metadata_data <- function(dat_proc, var_name, meta_df, moderator_type = c("Order", "Age", "Sex", "BMI")) {
  moderator_type <- match.arg(moderator_type)

  base_df <- dat_proc %>%
    select(subject, condition, phase, all_of(var_name)) %>%
    pivot_wider(
      names_from = phase,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = as.factor(condition),
      y_pre     = .data[[pre_phase]],
      y_post    = .data[[post_phase]]
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post)
    )

  out <- base_df %>%
    left_join(meta_df, by = "subject")

  if (moderator_type == "Order") {
    out <- out %>%
      filter(!is.na(Order)) %>%
      mutate(
        Order = factor(Order, levels = c("CB_first", "DB_first"))
      )
  }

  if (moderator_type == "Age") {
    out <- out %>%
      filter(is.finite(Age)) %>%
      mutate(Age = zscore_safe(Age))
  }

  if (moderator_type == "Sex") {
    out <- out %>%
      filter(!is.na(Sex)) %>%
      mutate(Sex = factor(Sex, levels = c("female", "male")))
  }

  if (moderator_type == "BMI") {
    out <- out %>%
      filter(is.finite(BMI)) %>%
      mutate(BMI = zscore_safe(BMI))
  }

  out %>% droplevels()
}

# Source line 14504: make_post_pre_with_metadata_data_dass
make_post_pre_with_metadata_data_dass <- function(dat_proc, var_name, meta_df, moderator_type = c("Order", "Age", "Sex", "BMI")) {
  moderator_type <- match.arg(moderator_type)

  base_df <- dat_proc %>%
    select(subject, condition, time, all_of(var_name)) %>%
    pivot_wider(
      names_from = time,
      values_from = all_of(var_name)
    ) %>%
    transmute(
      subject   = as.character(subject),
      condition = as.factor(condition),
      y_pre     = .data[[dass_pre_time]],
      y_post    = .data[[dass_post_time]]
    ) %>%
    filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post)
    )

  out <- base_df %>%
    left_join(meta_df, by = "subject")

  if (moderator_type == "Order") {
    out <- out %>%
      filter(!is.na(Order)) %>%
      mutate(
        Order = factor(Order, levels = c("CB_first", "DB_first"))
      )
  }

  if (moderator_type == "Age") {
    out <- out %>%
      filter(is.finite(Age)) %>%
      mutate(Age = zscore_safe(Age))
  }

  if (moderator_type == "Sex") {
    out <- out %>%
      filter(!is.na(Sex)) %>%
      mutate(Sex = factor(Sex, levels = c("female", "male")))
  }

  if (moderator_type == "BMI") {
    out <- out %>%
      filter(is.finite(BMI)) %>%
      mutate(BMI = zscore_safe(BMI))
  }

  out %>% droplevels()
}

# Source line 14563: run_control_c2a_order_lmem
run_control_c2a_order_lmem <- function(dat_proc, vars, out_dir, meta_order) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM HRV control c2a | outcome = ", v, " | moderator = order_group")

    model_df <- build_c2a_order_dataset_hrv_lmem(dat_proc, v, meta_order)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * order_group + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c2a_order"
    )
  }

  fits
}

# Source line 14586: run_control_c3a_age_lmem
run_control_c3a_age_lmem <- function(dat_proc, vars, out_dir, meta_demo) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM HRV control c3a | outcome = ", v, " | moderator = age_years")

    model_df <- build_c3a_age_dataset_hrv_lmem(dat_proc, v, meta_demo)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * age_years + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c3a_age"
    )
  }

  fits
}

# Source line 14609: run_control_c3b_sex_lmem
run_control_c3b_sex_lmem <- function(dat_proc, vars, out_dir, meta_demo) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM HRV control c3b | outcome = ", v, " | moderator = sex_group")

    model_df <- build_c3b_sex_dataset_hrv_lmem(dat_proc, v, meta_demo)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * sex_group + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c3b_sex"
    )
  }

  fits
}

# Source line 14632: run_control_c3c_bmi_lmem
run_control_c3c_bmi_lmem <- function(dat_proc, vars, out_dir, meta_demo) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM HRV control c3c | outcome = ", v, " | moderator = bmi_value")

    model_df <- build_c3c_bmi_dataset_hrv_lmem(dat_proc, v, meta_demo)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * bmi_value + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c3c_bmi"
    )
  }

  fits
}

# Source line 14661: run_control_c2a_order_dass_lmem
run_control_c2a_order_dass_lmem <- function(dat_proc, vars, out_dir, meta_order) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM DASS control c2a | outcome = ", v, " | moderator = order_group")

    model_df <- build_c2a_order_dataset_dass_lmem(dat_proc, v, meta_order)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * order_group + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c2a_order_dass"
    )
  }

  fits
}

# Source line 14684: run_control_c3a_age_dass_lmem
run_control_c3a_age_dass_lmem <- function(dat_proc, vars, out_dir, meta_demo) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM DASS control c3a | outcome = ", v, " | moderator = age_years")

    model_df <- build_c3a_age_dataset_dass_lmem(dat_proc, v, meta_demo)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * age_years + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c3a_age_dass"
    )
  }

  fits
}

# Source line 14707: run_control_c3b_sex_dass_lmem
run_control_c3b_sex_dass_lmem <- function(dat_proc, vars, out_dir, meta_demo) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM DASS control c3b | outcome = ", v, " | moderator = sex_group")

    model_df <- build_c3b_sex_dataset_dass_lmem(dat_proc, v, meta_demo)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * sex_group + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c3b_sex_dass"
    )
  }

  fits
}

# Source line 14730: run_control_c3c_bmi_dass_lmem
run_control_c3c_bmi_dass_lmem <- function(dat_proc, vars, out_dir, meta_demo) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("LMEM DASS control c3c | outcome = ", v, " | moderator = bmi_value")

    model_df <- build_c3c_bmi_dataset_dass_lmem(dat_proc, v, meta_demo)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition * bmi_value + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "control_c3c_bmi_dass"
    )
  }

  fits
}

# Source line 14839: save_control_lmem_summary_tables
save_control_lmem_summary_tables <- function(vars, out_dir, prefix) {
  all_fixef_lmem <- collect_lmem_fixef(vars, out_dir, prefix)
  all_anova_lmem <- collect_lmem_anova(vars, out_dir, prefix)

  if (nrow(all_fixef_lmem) > 0) {
    safe_write_csv(
      all_fixef_lmem,
      file.path(out_dir, "lmem", paste0("all_fixef_", prefix, "_lmem_summary.csv"))
    )
  }

  if (nrow(all_anova_lmem) > 0) {
    safe_write_csv(
      all_anova_lmem,
      file.path(out_dir, "lmem", paste0("all_anova_", prefix, "_lmem_summary.csv"))
    )
  }
}

# Source line 14873: make_custom_posterior_panel_dass
make_custom_posterior_panel_dass <- function(
    posterior_df,
    out_dir,
    file_prefix,
    title_text,
    subtitle_text
) {
  if (is.null(posterior_df) || nrow(posterior_df) == 0) return(invisible(NULL))

  posterior_df <- posterior_df %>%
    dplyr::mutate(
      variable = factor(variable, levels = rev(model_dass_vars)),
      variable_label = dplyr::recode(as.character(variable), !!!dass_variable_labels)
    )

  label_order <- rev(unname(dass_variable_labels[model_dass_vars]))

  posterior_df <- posterior_df %>%
    dplyr::mutate(
      variable_label = factor(variable_label, levels = label_order)
    )

  p <- ggplot(
    posterior_df,
    aes(x = draw, y = variable_label)
  ) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.5) +
    ggdist::stat_halfeye(
      .width = c(0.66, 0.95),
      point_interval = median_qi,
      slab_alpha = 0.8,
      height = 0.65,
      normalize = "groups"
    ) +
    facet_wrap(~ effect, ncol = 1, scales = "free_y") +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = "Posterior effect size (SD units)",
      y = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold")
    )

  ggsave(
    filename = file.path(out_dir, paste0(file_prefix, ".png")),
    plot = p,
    width = 9,
    height = 8,
    dpi = 300,
    bg = "white"
  )

  invisible(p)
}

# Source line 14984: make_intervention_long_data
make_intervention_long_data <- function(dat_long, vars) {
  needed_phases <- c(pre_phase, "test1", "test2")

  required_cols <- c("subject", "condition", "phase", vars)
  missing_cols <- setdiff(required_cols, names(dat_long))
  if (length(missing_cols) > 0) {
    stop("Missing required columns for intervention models: ",
         paste(missing_cols, collapse = ", "))
  }

  dat_int <- dat_long %>%
    dplyr::filter(phase %in% needed_phases) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = as.factor(condition),
      phase = as.factor(phase)
    )

  if (!(reference_condition %in% levels(dat_int$condition))) {
    stop("reference_condition not found in intervention data. Available levels: ",
         paste(levels(dat_int$condition), collapse = ", "))
  }

  dat_int <- dat_int %>%
    dplyr::mutate(condition = relevel(condition, ref = reference_condition))

  dat_int
}

# Source line 15033: make_model1i_data
make_model1i_data <- function(dat_proc, var_name) {
  dat_wide <- dat_proc %>%
    dplyr::select(subject, condition, phase, dplyr::all_of(var_name)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = dplyr::all_of(var_name)
    ) %>%
    dplyr::mutate(
      test_avg = ifelse(
        is.finite(test1) & is.finite(test2),
        (test1 + test2) / 2,
        NA_real_
      )
    )

  dat_wide %>%
    dplyr::transmute(
      subject = subject,
      condition = condition,
      y_pre = .data[[pre_phase]],
      y_post = test_avg
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    droplevels()
}

# Source line 15064: make_time2x2i_data
make_time2x2i_data <- function(dat_proc, var_name) {
  dat_wide <- dat_proc %>%
    dplyr::select(subject, condition, phase, dplyr::all_of(var_name)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = dplyr::all_of(var_name)
    ) %>%
    dplyr::mutate(
      test_avg = ifelse(
        is.finite(test1) & is.finite(test2),
        (test1 + test2) / 2,
        NA_real_
      )
    )

  dplyr::bind_rows(
    dat_wide %>%
      dplyr::transmute(
        subject = subject,
        condition = condition,
        time = factor("pre", levels = c("pre", "intervention")),
        y = .data[[pre_phase]]
      ),
    dat_wide %>%
      dplyr::transmute(
        subject = subject,
        condition = condition,
        time = factor("intervention", levels = c("pre", "intervention")),
        y = test_avg
      )
  ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(time),
      is.finite(y)
    ) %>%
    droplevels()
}

# Source line 15104: make_deltai_data
make_deltai_data <- function(dat_proc, var_name) {
  dat_wide <- dat_proc %>%
    dplyr::select(subject, condition, phase, dplyr::all_of(var_name)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = dplyr::all_of(var_name)
    ) %>%
    dplyr::mutate(
      test_avg = ifelse(
        is.finite(test1) & is.finite(test2),
        (test1 + test2) / 2,
        NA_real_
      )
    )

  dat_wide %>%
    dplyr::transmute(
      subject = subject,
      condition = condition,
      delta = test_avg - .data[[pre_phase]]
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(delta)
    ) %>%
    droplevels()
}

# Source line 15140: build_h3i_dataset
build_h3i_dataset <- function(dat_long, var_name,
                              moderator_var,
                              moderator_name,
                              baseline_phases = c("rs1", "rs2"),
                              pre_phase = "rs2",
                              int_phases = c("test1", "test2")) {

  req_cols <- c("subject", "condition", "phase", var_name, moderator_var)
  missing_cols <- setdiff(req_cols, names(dat_long))
  if (length(missing_cols) > 0) {
    stop("Missing required columns in dat_long: ", paste(missing_cols, collapse = ", "))
  }

  dat_sub <- dat_long %>%
    dplyr::select(subject, condition, phase,
                  y = dplyr::all_of(var_name),
                  moderator_raw = dplyr::all_of(moderator_var)) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = as.factor(condition),
      phase = as.factor(phase)
    )

  # baseline moderator from rs1 + rs2
  moderator_df <- dat_sub %>%
    dplyr::filter(phase %in% baseline_phases) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::summarise(
      moderator_value = mean(moderator_raw, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::rename(!!moderator_name := moderator_value)

  # y_pre from rs2
  pre_df <- dat_sub %>%
    dplyr::filter(phase == pre_phase) %>%
    dplyr::select(subject, condition, y_pre = y)

  # y_post from average(test1, test2)
  post_df <- dat_sub %>%
    dplyr::filter(phase %in% int_phases) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::summarise(
      y_post = mean(y, na.rm = TRUE),
      .groups = "drop"
    )

  model_df <- pre_df %>%
    dplyr::inner_join(post_df, by = c("subject", "condition")) %>%
    dplyr::inner_join(moderator_df, by = c("subject", "condition"))

  # keep finite rows only
  model_df <- model_df %>%
    dplyr::filter(
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(.data[[moderator_name]])
    )

  # enforce condition reference level if present
  if ("control" %in% unique(as.character(model_df$condition))) {
    model_df <- model_df %>%
      dplyr::mutate(condition = stats::relevel(condition, ref = "control"))
  }

  model_df
}

# Source line 15214: run_model1i_lmem
run_model1i_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("HRV model1i LMEM | outcome = ", v)
    model_df <- make_model1i_data(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y_post ~ y_pre + condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "model1i"
    )
  }

  fits
}

# Source line 15236: run_time2x2i_lmem
run_time2x2i_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("HRV time2x2i LMEM | outcome = ", v)
    model_df <- make_time2x2i_data(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("y ~ time * condition + (1 + time | subject)"),
        as.formula("y ~ time * condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "time2x2i"
    )
  }

  fits
}

# Source line 15259: run_deltai_lmem
run_deltai_lmem <- function(dat_proc, vars, out_dir) {
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("HRV deltai LMEM | outcome = ", v)
    model_df <- make_deltai_data(dat_proc, v)

    fits[[v]] <- fit_lmem_model(
      data = model_df,
      formula_list = list(
        as.formula("delta ~ condition + (1 | subject)")
      ),
      var_name = v,
      out_dir = out_dir,
      save_prefix = "deltai"
    )
  }

  fits
}

# Source line 15281: run_model3i_h3a_lmem
run_model3i_h3a_lmem <- function(dat_long, vars, out_dir,
                                 pre_phase = "rs2",
                                 int_phase = "test_avg") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  lmem_dir <- file.path(out_dir, "lmem")
  dir.create(lmem_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("HRV model3i_h3a LMEM | outcome = ", v)

    model_df <- build_h3i_dataset(
      dat_long = dat_long,
      var_name = v,
      moderator_var = "BR_phase_bcpm",
      moderator_name = "BaselineBR",
      pre_phase = pre_phase,
      int_phases = c("test1", "test2")
    )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid rows.")
      fits[[v]] <- NULL
      next
    }

    fit <- tryCatch({
      lmerTest::lmer(
        y_post ~ y_pre + condition * BaselineBR + (1 | subject),
        data = model_df
      )
    }, error = function(e) {
      message("Model failed for ", v, ": ", e$message)
      NULL
    })

    fits[[v]] <- fit

    if (!is.null(fit)) {
      fixef_df <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE)
      fixef_df <- dplyr::mutate(fixef_df, variable = v, .before = 1)

      anova_df <- as.data.frame(anova(fit))
      anova_df$term <- rownames(anova_df)
      rownames(anova_df) <- NULL
      anova_df <- dplyr::mutate(anova_df, variable = v, .before = 1)

      safe_write_csv(
        fixef_df,
        file.path(lmem_dir, paste0("fixef_model3i_h3a_", v, "_lmem.csv"))
      )

      safe_write_csv(
        anova_df,
        file.path(lmem_dir, paste0("anova_model3i_h3a_", v, "_lmem.csv"))
      )
    }
  }

  fits
}

# Source line 15345: run_model4i_h3b_lmem
run_model4i_h3b_lmem <- function(dat_long, vars, out_dir,
                                 pre_phase = "rs2",
                                 int_phase = "test_avg") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  lmem_dir <- file.path(out_dir, "lmem")
  dir.create(lmem_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    message("HRV model4i_h3b LMEM | outcome = ", v)

 model_df <- build_h3i_dataset(
      dat_long = dat_long,
      var_name = v,
      moderator_var = "mean_hr",
      moderator_name = "BaselineHR",
      pre_phase = pre_phase,
      int_phases = c("test1", "test2")
    )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid rows.")
      fits[[v]] <- NULL
      next
    }

    fit <- tryCatch({
      lmerTest::lmer(
        y_post ~ y_pre + condition * BaselineHR + (1 | subject),
        data = model_df
      )
    }, error = function(e) {
      message("Model failed for ", v, ": ", e$message)
      NULL
    })

    fits[[v]] <- fit

    if (!is.null(fit)) {
      fixef_df <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE)
      fixef_df <- dplyr::mutate(fixef_df, variable = v, .before = 1)

      anova_df <- as.data.frame(anova(fit))
      anova_df$term <- rownames(anova_df)
      rownames(anova_df) <- NULL
      anova_df <- dplyr::mutate(anova_df, variable = v, .before = 1)

      safe_write_csv(
        fixef_df,
        file.path(lmem_dir, paste0("fixef_model4i_h3b_", v, "_lmem.csv"))
      )

      safe_write_csv(
        anova_df,
        file.path(lmem_dir, paste0("anova_model4i_h3b_", v, "_lmem.csv"))
      )
    }
  }

  fits
}

# Source line 15486: fmt_num
fmt_num <- function(x, digits = 2) {
  ifelse(is.na(x), "NA", formatC(x, format = "f", digits = digits))
}

# Source line 15490: fmt_p_lmem
fmt_p_lmem <- function(p) {
  case_when(
    is.na(p)      ~ "p = NA",
    p < .001      ~ "p < .001",
    TRUE          ~ paste0("p = ", formatC(p, format = "f", digits = 3))
  )
}

# Source line 15498: fmt_effect
fmt_effect <- function(est, lo, hi, p) {
  paste0(
    fmt_num(est), " [", fmt_num(lo), ", ", fmt_num(hi), "], ",
    fmt_p_lmem(p)
  )
}

# Source line 15527: pick_first_matching_term
pick_first_matching_term <- function(term_vec, patterns) {
  hits <- term_vec[str_detect(term_vec, str_c(patterns, collapse = "|"))]
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

# Source line 15536: save_concise_table
save_concise_table <- function(df, out_file) {
  readr::write_csv(df, out_file)
  invisible(df)
}

# Source line 15541: make_concise_lmem_table
make_concise_lmem_table <- function(
    fixef_csv,
    model_type = c(
      "model1", "time2x2", "delta",
      "model1i", "time2x2i", "deltai",
      "model3_h3a", "model4_h3b",
      "model3i_h3a", "model4i_h3b", "c1a_intervention",
      "c2a_order","c3a_age", "c3b_sex","c3c_bmi"
    ),
    variable_labels = hrv_metric_labels
) {
  model_type <- match.arg(model_type)

  df <- if (is.character(fixef_csv)) {
    readr::read_csv(fixef_csv, show_col_types = FALSE)
  } else {
    fixef_csv
  }

  # robust p column
  p_col <- intersect(c("p.value", "p_value", "p"), names(df))
  if (length(p_col) == 0) stop("No p-value column found.")
  p_col <- p_col[1]
  if (p_col != "p.value") names(df)[names(df) == p_col] <- "p.value"

  # robust CI columns
  if ("conf.low" %in% names(df) && !("Q2.5" %in% names(df))) {
    names(df)[names(df) == "conf.low"] <- "Q2.5"
  }
  if ("conf.high" %in% names(df) && !("Q97.5" %in% names(df))) {
    names(df)[names(df) == "conf.high"] <- "Q97.5"
  }

  df <- df %>%
    dplyr::mutate(
      Metric = dplyr::recode(variable, !!!variable_labels, .default = variable)
    )

  get_term_row <- function(data, term_name) {
    data %>%
      dplyr::filter(term == term_name) %>%
      dplyr::select(variable, Metric, estimate, Q2.5, Q97.5, p.value)
  }

  # --------------------------------------------------
  # simple condition-only models
  # --------------------------------------------------
  if (model_type %in% c("model1", "model1i", "delta", "deltai")) {

    out <- get_term_row(df, "conditiondeep") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }

  # --------------------------------------------------
  # time × condition models
  # --------------------------------------------------
  if (model_type %in% c("time2x2", "time2x2i")) {

    if (model_type == "time2x2") {
      time_term <- "timepost"
      interaction_term <- "timepost:conditiondeep"
    } else {
      time_term <- "timeintervention"
      interaction_term <- "timeintervention:conditiondeep"
    }

    condition_term <- "conditiondeep"

    time_df <- get_term_row(df, time_term) %>%
      dplyr::rename(
        time_estimate = estimate,
        time_conf.low = Q2.5,
        time_conf.high = Q97.5,
        time_p.value = p.value
      )

    condition_df <- get_term_row(df, condition_term) %>%
      dplyr::rename(
        condition_estimate = estimate,
        condition_conf.low = Q2.5,
        condition_conf.high = Q97.5,
        condition_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    interaction_df <- get_term_row(df, interaction_term) %>%
      dplyr::rename(
        interaction_estimate = estimate,
        interaction_conf.low = Q2.5,
        interaction_conf.high = Q97.5,
        interaction_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    out <- time_df %>%
      dplyr::left_join(condition_df, by = "variable") %>%
      dplyr::left_join(interaction_df, by = "variable") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }

  # --------------------------------------------------
  # moderation models
  # --------------------------------------------------
  if (model_type %in% c("model3_h3a", "model4_h3b", "model3i_h3a", "model4i_h3b")) {

    moderator_term <- dplyr::case_when(
      model_type %in% c("model3_h3a", "model3i_h3a") ~ "BaselineBR",
      model_type %in% c("model4_h3b", "model4i_h3b") ~ "BaselineHR"
    )

    interaction_term <- paste0("conditiondeep:", moderator_term)
    condition_term <- "conditiondeep"

    cond_df <- get_term_row(df, condition_term) %>%
      dplyr::rename(
        condition_estimate = estimate,
        condition_conf.low = Q2.5,
        condition_conf.high = Q97.5,
        condition_p.value = p.value
      )

    mod_df <- get_term_row(df, moderator_term) %>%
      dplyr::rename(
        moderator_estimate = estimate,
        moderator_conf.low = Q2.5,
        moderator_conf.high = Q97.5,
        moderator_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    int_df <- get_term_row(df, interaction_term) %>%
      dplyr::rename(
        interaction_estimate = estimate,
        interaction_conf.low = Q2.5,
        interaction_conf.high = Q97.5,
        interaction_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    out <- cond_df %>%
      dplyr::left_join(mod_df, by = "variable") %>%
      dplyr::left_join(int_df, by = "variable") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }
  # --------------------------------------------------
  # c1a control model:
  # condition + HRV_intervention + condition × HRV_intervention
  # --------------------------------------------------
  if (model_type == "c1a_intervention") {

    condition_df <- get_term_row(df, "conditiondeep") %>%
      dplyr::rename(
        condition_estimate = estimate,
        condition_conf.low = Q2.5,
        condition_conf.high = Q97.5,
        condition_p.value = p.value
      )

    hrv_df <- get_term_row(df, "HRV_intervention") %>%
      dplyr::rename(
        hrv_intervention_estimate = estimate,
        hrv_intervention_conf.low = Q2.5,
        hrv_intervention_conf.high = Q97.5,
        hrv_intervention_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    interaction_df <- get_term_row(df, "HRV_intervention:conditiondeep") %>%
      dplyr::rename(
        interaction_estimate = estimate,
        interaction_conf.low = Q2.5,
        interaction_conf.high = Q97.5,
        interaction_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    out <- condition_df %>%
      dplyr::left_join(hrv_df, by = "variable") %>%
      dplyr::left_join(interaction_df, by = "variable") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }

  # --------------------------------------------------
  # c2a order control model:
  # condition + order + condition × order
  # --------------------------------------------------
  if (model_type == "c2a_order") {

    all_terms <- unique(df$term)

    find_first_term <- function(exact_terms, regex_terms = NULL, label = "term") {
      exact_hit <- exact_terms[exact_terms %in% all_terms]

      if (length(exact_hit) > 0) {
        return(exact_hit[1])
      }

      if (!is.null(regex_terms)) {
        regex_hit <- all_terms[grepl(regex_terms, all_terms)]

        if (length(regex_hit) > 0) {
          if (length(regex_hit) > 1) {
            warning(
              "Multiple terms matched for ", label, ": ",
              paste(regex_hit, collapse = ", "),
              ". Using first: ", regex_hit[1]
            )
          }
          return(regex_hit[1])
        }
      }

      warning("No matching term found for: ", label)
      NA_character_
    }

    get_term_row_or_na <- function(term_name) {
      if (is.na(term_name)) {
        df %>%
          dplyr::distinct(variable, Metric) %>%
          dplyr::mutate(
            estimate = NA_real_,
            Q2.5 = NA_real_,
            Q97.5 = NA_real_,
            p.value = NA_real_
          )
      } else {
        get_term_row(df, term_name)
      }
    }

    condition_term <- "conditiondeep"

    order_term <- find_first_term(
      exact_terms = c(
        "order_groupDB_first"
      ),
      regex_terms = "order_groupDB_first",
      label = "order effect"
    )

    interaction_term <- find_first_term(
      exact_terms = c(
        "conditiondeep:order_groupDB_first"
      ),
      regex_terms = "conditiondeep:order_groupDB_first",
      label = "condition × order interaction"
    )

    condition_df <- get_term_row_or_na(condition_term) %>%
      dplyr::rename(
        condition_estimate = estimate,
        condition_conf.low = Q2.5,
        condition_conf.high = Q97.5,
        condition_p.value = p.value
      )

    order_df <- get_term_row_or_na(order_term) %>%
      dplyr::rename(
        order_estimate = estimate,
        order_conf.low = Q2.5,
        order_conf.high = Q97.5,
        order_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    interaction_df <- get_term_row_or_na(interaction_term) %>%
      dplyr::rename(
        interaction_estimate = estimate,
        interaction_conf.low = Q2.5,
        interaction_conf.high = Q97.5,
        interaction_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    out <- condition_df %>%
      dplyr::left_join(order_df, by = "variable") %>%
      dplyr::left_join(interaction_df, by = "variable") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }

  # --------------------------------------------------
  # c3a age control model:
  # condition + age + condition × age
  # --------------------------------------------------
  if (model_type == "c3a_age") {

    all_terms <- unique(df$term)

    find_first_term <- function(exact_terms, regex_terms = NULL, label = "term") {
      exact_hit <- exact_terms[exact_terms %in% all_terms]

      if (length(exact_hit) > 0) {
        return(exact_hit[1])
      }

      if (!is.null(regex_terms)) {
        regex_hit <- all_terms[grepl(regex_terms, all_terms)]

        if (length(regex_hit) > 0) {
          if (length(regex_hit) > 1) {
            warning(
              "Multiple terms matched for ", label, ": ",
              paste(regex_hit, collapse = ", "),
              ". Using first: ", regex_hit[1]
            )
          }
          return(regex_hit[1])
        }
      }

      warning("No matching term found for: ", label)
      NA_character_
    }

    get_term_row_or_na <- function(term_name) {
      if (is.na(term_name)) {
        df %>%
          dplyr::distinct(variable, Metric) %>%
          dplyr::mutate(
            estimate = NA_real_,
            Q2.5 = NA_real_,
            Q97.5 = NA_real_,
            p.value = NA_real_
          )
      } else {
        get_term_row(df, term_name)
      }
    }

    condition_term <- "conditiondeep"

    age_term <- find_first_term(
      exact_terms = c(
        "age_years"
      ),
      regex_terms = "age_years",
      label = "age effect"
    )

    interaction_term <- find_first_term(
      exact_terms = c(
        "conditiondeep:age_years"
      ),
      regex_terms = "conditiondeep:age_years",
      label = "condition × age interaction"
    )

    condition_df <- get_term_row_or_na(condition_term) %>%
      dplyr::rename(
        condition_estimate = estimate,
        condition_conf.low = Q2.5,
        condition_conf.high = Q97.5,
        condition_p.value = p.value
      )

    age_df <- get_term_row_or_na(age_term) %>%
      dplyr::rename(
        age_estimate = estimate,
        age_conf.low = Q2.5,
        age_conf.high = Q97.5,
        age_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    interaction_df <- get_term_row_or_na(interaction_term) %>%
      dplyr::rename(
        interaction_estimate = estimate,
        interaction_conf.low = Q2.5,
        interaction_conf.high = Q97.5,
        interaction_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    out <- condition_df %>%
      dplyr::left_join(age_df, by = "variable") %>%
      dplyr::left_join(interaction_df, by = "variable") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }

  # --------------------------------------------------
  # c3b sex control model:
  # condition + sex + condition × sex
  # --------------------------------------------------
  if (model_type == "c3b_sex") {

    all_terms <- unique(df$term)

    find_first_term <- function(exact_terms, regex_terms = NULL, label = "term") {
      exact_hit <- exact_terms[exact_terms %in% all_terms]

      if (length(exact_hit) > 0) {
        return(exact_hit[1])
      }

      if (!is.null(regex_terms)) {
        regex_hit <- all_terms[grepl(regex_terms, all_terms)]

        if (length(regex_hit) > 0) {
          if (length(regex_hit) > 1) {
            warning(
              "Multiple terms matched for ", label, ": ",
              paste(regex_hit, collapse = ", "),
              ". Using first: ", regex_hit[1]
            )
          }
          return(regex_hit[1])
        }
      }

      warning("No matching term found for: ", label)
      NA_character_
    }

    get_term_row_or_na <- function(term_name) {
      if (is.na(term_name)) {
        df %>%
          dplyr::distinct(variable, Metric) %>%
          dplyr::mutate(
            estimate = NA_real_,
            Q2.5 = NA_real_,
            Q97.5 = NA_real_,
            p.value = NA_real_
          )
      } else {
        get_term_row(df, term_name)
      }
    }

    condition_term <- "conditiondeep"

    sex_term <- "sex_groupmale"

    interaction_term <- "conditiondeep:sex_groupmale"

    condition_df <- get_term_row_or_na(condition_term) %>%
      dplyr::rename(
        condition_estimate = estimate,
        condition_conf.low = Q2.5,
        condition_conf.high = Q97.5,
        condition_p.value = p.value
      )

    sex_df <- get_term_row_or_na(sex_term) %>%
      dplyr::rename(
        sex_estimate = estimate,
        sex_conf.low = Q2.5,
        sex_conf.high = Q97.5,
        sex_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    interaction_df <- get_term_row_or_na(interaction_term) %>%
      dplyr::rename(
        interaction_estimate = estimate,
        interaction_conf.low = Q2.5,
        interaction_conf.high = Q97.5,
        interaction_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    out <- condition_df %>%
      dplyr::left_join(sex_df, by = "variable") %>%
      dplyr::left_join(interaction_df, by = "variable") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }

  # --------------------------------------------------
  # c3c BMI control model:
  # condition + BMI + condition × BMI
  # --------------------------------------------------
  if (model_type == "c3c_bmi") {

    all_terms <- unique(df$term)

    find_first_term <- function(exact_terms, regex_terms = NULL, label = "term") {
      exact_hit <- exact_terms[exact_terms %in% all_terms]

      if (length(exact_hit) > 0) {
        return(exact_hit[1])
      }

      if (!is.null(regex_terms)) {
        regex_hit <- all_terms[grepl(regex_terms, all_terms)]

        if (length(regex_hit) > 0) {
          if (length(regex_hit) > 1) {
            warning(
              "Multiple terms matched for ", label, ": ",
              paste(regex_hit, collapse = ", "),
              ". Using first: ", regex_hit[1]
            )
          }
          return(regex_hit[1])
        }
      }

      warning("No matching term found for: ", label)
      NA_character_
    }

    get_term_row_or_na <- function(term_name) {
      if (is.na(term_name)) {
        df %>%
          dplyr::distinct(variable, Metric) %>%
          dplyr::mutate(
            estimate = NA_real_,
            Q2.5 = NA_real_,
            Q97.5 = NA_real_,
            p.value = NA_real_
          )
      } else {
        get_term_row(df, term_name)
      }
    }

    condition_term <- "conditiondeep"

    bmi_term <- "bmi_value"

    interaction_term <- "conditiondeep:bmi_value"

    condition_df <- get_term_row_or_na(condition_term) %>%
      dplyr::rename(
        condition_estimate = estimate,
        condition_conf.low = Q2.5,
        condition_conf.high = Q97.5,
        condition_p.value = p.value
      )

    bmi_df <- get_term_row_or_na(bmi_term) %>%
      dplyr::rename(
        bmi_estimate = estimate,
        bmi_conf.low = Q2.5,
        bmi_conf.high = Q97.5,
        bmi_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    interaction_df <- get_term_row_or_na(interaction_term) %>%
      dplyr::rename(
        interaction_estimate = estimate,
        interaction_conf.low = Q2.5,
        interaction_conf.high = Q97.5,
        interaction_p.value = p.value
      ) %>%
      dplyr::select(-Metric)

    out <- condition_df %>%
      dplyr::left_join(bmi_df, by = "variable") %>%
      dplyr::left_join(interaction_df, by = "variable") %>%
      dplyr::arrange(match(variable, names(variable_labels)))

    return(out)
  }
  stop("Unsupported model_type: ", model_type)
}

# Source line 16113: make_slide_ready_lmem_table
make_slide_ready_lmem_table <- function(
    fixef_csv,
    model_type = c(
      "model1", "time2x2", "delta",
      "model1i", "time2x2i", "deltai",
      "model3_h3a", "model4_h3b",
      "model3i_h3a", "model4i_h3b", "c1a_intervention",
      "c2a_order","c3a_age","c3b_sex","c3c_bmi"
    ),
    variable_labels = hrv_metric_labels,
    add_fdr = FALSE,
    digits = 2
) {
  model_type <- match.arg(model_type)

  fmt_p_lmem <- function(p, digits = 3) {
    out <- rep(NA_character_, length(p))
    ok <- is.finite(p) & !is.na(p)
    out[ok & p < 0.001] <- "p < 0.001"
    out[ok & p >= 0.001] <- paste0("p = ", formatC(p[ok & p >= 0.001], format = "f", digits = digits))
    out
  }

  fmt_result <- function(est, low, high, p, digits = 2) {
    paste0(
      formatC(est,  format = "f", digits = digits),
      " [",
      formatC(low,  format = "f", digits = digits),
      ", ",
      formatC(high, format = "f", digits = digits),
      "], ",
      fmt_p_lmem(p)
    )
  }

  x <- make_concise_lmem_table(
    fixef_csv = fixef_csv,
    model_type = model_type,
    variable_labels = variable_labels
  )

  # -----------------------------
  # simple condition-only models
  # -----------------------------
  if (model_type %in% c("model1", "model1i", "delta", "deltai")) {

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(p_fdr = p.adjust(p.value, method = "fdr"))

      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(estimate, Q2.5, Q97.5, p.value, digits),
            `Condition effect (FDR)` = fmt_result(estimate, Q2.5, Q97.5, p_fdr, digits)
          )
      )
    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(estimate, Q2.5, Q97.5, p.value, digits)
          )
      )
    }
  }

  # -----------------------------
  # time × condition models
  # -----------------------------
  if (model_type %in% c("time2x2", "time2x2i")) {

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(
          time_p_fdr = p.adjust(time_p.value, method = "fdr"),
          condition_p_fdr = p.adjust(condition_p.value, method = "fdr"),
          interaction_p_fdr = p.adjust(interaction_p.value, method = "fdr")
        )

      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Time effect` = fmt_result(time_estimate, time_conf.low, time_conf.high, time_p.value, digits),
            `Time effect (FDR)` = fmt_result(time_estimate, time_conf.low, time_conf.high, time_p_fdr, digits),
            `Condition effect` = fmt_result(condition_estimate, condition_conf.low, condition_conf.high, condition_p.value, digits),
            `Condition effect (FDR)` = fmt_result(condition_estimate, condition_conf.low, condition_conf.high, condition_p_fdr, digits),
            `Time × Condition` = fmt_result(interaction_estimate, interaction_conf.low, interaction_conf.high, interaction_p.value, digits),
            `Time × Condition (FDR)` = fmt_result(interaction_estimate, interaction_conf.low, interaction_conf.high, interaction_p_fdr, digits)
          )
      )
    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Time effect` = fmt_result(time_estimate, time_conf.low, time_conf.high, time_p.value, digits),
            `Condition effect` = fmt_result(condition_estimate, condition_conf.low, condition_conf.high, condition_p.value, digits),
            `Time × Condition` = fmt_result(interaction_estimate, interaction_conf.low, interaction_conf.high, interaction_p.value, digits)
          )
      )
    }
  }

  # -----------------------------
  # moderation models
  # -----------------------------
  if (model_type %in% c("model3_h3a", "model4_h3b", "model3i_h3a", "model4i_h3b")) {

    moderator_label <- dplyr::case_when(
      model_type %in% c("model3_h3a", "model3i_h3a") ~ "Baseline BR effect",
      model_type %in% c("model4_h3b", "model4i_h3b") ~ "Baseline HR effect"
    )

    interaction_label <- dplyr::case_when(
      model_type %in% c("model3_h3a", "model3i_h3a") ~ "Condition × Baseline BR",
      model_type %in% c("model4_h3b", "model4i_h3b") ~ "Condition × Baseline HR"
    )

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(
          condition_p_fdr = p.adjust(condition_p.value, method = "fdr"),
          moderator_p_fdr = p.adjust(moderator_p.value, method = "fdr"),
          interaction_p_fdr = p.adjust(interaction_p.value, method = "fdr")
        )

      return(
        x %>%
          dplyr::transmute(
            Metric,
            Condition_effect = fmt_result(condition_estimate, condition_conf.low, condition_conf.high, condition_p.value, digits),
            Condition_effect_FDR = fmt_result(condition_estimate, condition_conf.low, condition_conf.high, condition_p_fdr, digits),
            Moderator_effect = fmt_result(moderator_estimate, moderator_conf.low, moderator_conf.high, moderator_p.value, digits),
            Moderator_effect_FDR = fmt_result(moderator_estimate, moderator_conf.low, moderator_conf.high, moderator_p_fdr, digits),
            Interaction_effect = fmt_result(interaction_estimate, interaction_conf.low, interaction_conf.high, interaction_p.value, digits),
            Interaction_effect_FDR = fmt_result(interaction_estimate, interaction_conf.low, interaction_conf.high, interaction_p_fdr, digits)
          ) %>%
          dplyr::rename(
            `Condition effect` = Condition_effect,
            `Condition effect (FDR)` = Condition_effect_FDR,
            !!moderator_label := Moderator_effect,
            !!paste0(moderator_label, " (FDR)") := Moderator_effect_FDR,
            !!interaction_label := Interaction_effect,
            !!paste0(interaction_label, " (FDR)") := Interaction_effect_FDR
          )
      )
    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            Condition_effect = fmt_result(condition_estimate, condition_conf.low, condition_conf.high, condition_p.value, digits),
            Moderator_effect = fmt_result(moderator_estimate, moderator_conf.low, moderator_conf.high, moderator_p.value, digits),
            Interaction_effect = fmt_result(interaction_estimate, interaction_conf.low, interaction_conf.high, interaction_p.value, digits)
          ) %>%
          dplyr::rename(
            `Condition effect` = Condition_effect,
            !!moderator_label := Moderator_effect,
            !!interaction_label := Interaction_effect
          )
      )
    }
  }

  # -----------------------------
  # c1a control model
  # -----------------------------
  if (model_type == "c1a_intervention") {

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(
          condition_p_fdr = p.adjust(condition_p.value, method = "fdr"),
          hrv_intervention_p_fdr = p.adjust(hrv_intervention_p.value, method = "fdr"),
          interaction_p_fdr = p.adjust(interaction_p.value, method = "fdr")
        )

      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Condition effect (FDR)` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p_fdr,
              digits
            ),
            `HRV intervention effect` = fmt_result(
              hrv_intervention_estimate,
              hrv_intervention_conf.low,
              hrv_intervention_conf.high,
              hrv_intervention_p.value,
              digits
            ),
            `HRV intervention effect (FDR)` = fmt_result(
              hrv_intervention_estimate,
              hrv_intervention_conf.low,
              hrv_intervention_conf.high,
              hrv_intervention_p_fdr,
              digits
            ),
            `Condition × HRV intervention` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            ),
            `Condition × HRV intervention (FDR)` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p_fdr,
              digits
            )
          )
      )

    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `HRV intervention effect` = fmt_result(
              hrv_intervention_estimate,
              hrv_intervention_conf.low,
              hrv_intervention_conf.high,
              hrv_intervention_p.value,
              digits
            ),
            `Condition × HRV intervention` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            )
          )
      )
    }
  }
  # -----------------------------
  # c2a order control model
  # -----------------------------
  if (model_type == "c2a_order") {

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(
          condition_p_fdr = p.adjust(condition_p.value, method = "fdr"),
          order_p_fdr = p.adjust(order_p.value, method = "fdr"),
          interaction_p_fdr = p.adjust(interaction_p.value, method = "fdr")
        )

      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Condition effect (FDR)` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p_fdr,
              digits
            ),
            `Order effect` = fmt_result(
              order_estimate,
              order_conf.low,
              order_conf.high,
              order_p.value,
              digits
            ),
            `Order effect (FDR)` = fmt_result(
              order_estimate,
              order_conf.low,
              order_conf.high,
              order_p_fdr,
              digits
            ),
            `Condition × Order` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            ),
            `Condition × Order (FDR)` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p_fdr,
              digits
            )
          )
      )

    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Order effect` = fmt_result(
              order_estimate,
              order_conf.low,
              order_conf.high,
              order_p.value,
              digits
            ),
            `Condition × Order` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            )
          )
      )
    }
  }

  # -----------------------------
  # c3a age control model
  # -----------------------------
  if (model_type == "c3a_age") {

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(
          condition_p_fdr = p.adjust(condition_p.value, method = "fdr"),
          age_p_fdr = p.adjust(age_p.value, method = "fdr"),
          interaction_p_fdr = p.adjust(interaction_p.value, method = "fdr")
        )

      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Condition effect (FDR)` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p_fdr,
              digits
            ),
            `Age effect` = fmt_result(
              age_estimate,
              age_conf.low,
              age_conf.high,
              age_p.value,
              digits
            ),
            `Age effect (FDR)` = fmt_result(
              age_estimate,
              age_conf.low,
              age_conf.high,
              age_p_fdr,
              digits
            ),
            `Condition × Age` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            ),
            `Condition × Age (FDR)` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p_fdr,
              digits
            )
          )
      )

    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Age effect` = fmt_result(
              age_estimate,
              age_conf.low,
              age_conf.high,
              age_p.value,
              digits
            ),
            `Condition × Age` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            )
          )
      )
    }
  }

  # -----------------------------
  # c3b sex control model
  # -----------------------------
  if (model_type == "c3b_sex") {

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(
          condition_p_fdr = p.adjust(condition_p.value, method = "fdr"),
          sex_p_fdr = p.adjust(sex_p.value, method = "fdr"),
          interaction_p_fdr = p.adjust(interaction_p.value, method = "fdr")
        )

      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Condition effect (FDR)` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p_fdr,
              digits
            ),
            `Sex effect` = fmt_result(
              sex_estimate,
              sex_conf.low,
              sex_conf.high,
              sex_p.value,
              digits
            ),
            `Sex effect (FDR)` = fmt_result(
              sex_estimate,
              sex_conf.low,
              sex_conf.high,
              sex_p_fdr,
              digits
            ),
            `Condition × Sex` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            ),
            `Condition × Sex (FDR)` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p_fdr,
              digits
            )
          )
      )

    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Sex effect` = fmt_result(
              sex_estimate,
              sex_conf.low,
              sex_conf.high,
              sex_p.value,
              digits
            ),
            `Condition × Sex` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            )
          )
      )
    }
  }

  # -----------------------------
  # c3c BMI control model
  # -----------------------------
  if (model_type == "c3c_bmi") {

    if (add_fdr) {
      x <- x %>%
        dplyr::mutate(
          condition_p_fdr = p.adjust(condition_p.value, method = "fdr"),
          bmi_p_fdr = p.adjust(bmi_p.value, method = "fdr"),
          interaction_p_fdr = p.adjust(interaction_p.value, method = "fdr")
        )

      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `Condition effect (FDR)` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p_fdr,
              digits
            ),
            `BMI effect` = fmt_result(
              bmi_estimate,
              bmi_conf.low,
              bmi_conf.high,
              bmi_p.value,
              digits
            ),
            `BMI effect (FDR)` = fmt_result(
              bmi_estimate,
              bmi_conf.low,
              bmi_conf.high,
              bmi_p_fdr,
              digits
            ),
            `Condition × BMI` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            ),
            `Condition × BMI (FDR)` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p_fdr,
              digits
            )
          )
      )

    } else {
      return(
        x %>%
          dplyr::transmute(
            Metric,
            `Condition effect` = fmt_result(
              condition_estimate,
              condition_conf.low,
              condition_conf.high,
              condition_p.value,
              digits
            ),
            `BMI effect` = fmt_result(
              bmi_estimate,
              bmi_conf.low,
              bmi_conf.high,
              bmi_p.value,
              digits
            ),
            `Condition × BMI` = fmt_result(
              interaction_estimate,
              interaction_conf.low,
              interaction_conf.high,
              interaction_p.value,
              digits
            )
          )
      )
    }
  }

  stop("Unsupported model_type: ", model_type)
}

# Source line 17032: make_dass_prepost_data
make_dass_prepost_data <- function(
    dat_dass,
    subj_var,
    subject_col = "subject",
    condition_col = "condition",
    time_col = "time",
    pre_label = "pre",
    post_label = "post"
) {
  out <- dat_dass %>%
    dplyr::select(
      dplyr::all_of(c(subject_col, condition_col, time_col, subj_var))
    ) %>%
    dplyr::rename(
      subject = dplyr::all_of(subject_col),
      condition = dplyr::all_of(condition_col),
      time = dplyr::all_of(time_col),
      subj_raw = dplyr::all_of(subj_var)
    ) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = as.factor(condition)
    ) %>%
    tidyr::pivot_wider(
      names_from = time,
      values_from = subj_raw
    )

  if (!(pre_label %in% names(out))) {
    stop("DASS pre label '", pre_label, "' not found in dat_dass.")
  }
  if (!(post_label %in% names(out))) {
    stop("DASS post label '", post_label, "' not found in dat_dass.")
  }

  out %>%
    dplyr::transmute(
      subject,
      condition,
      subj_pre_raw  = .data[[pre_label]],
      subj_post_raw = .data[[post_label]]
    )
}

# Source line 17076: make_phys_delta_data
make_phys_delta_data <- function(
    dat_long,
    phys_var,
    subject_col = "subject",
    condition_col = "condition",
    phase_col = "phase",
    pre_phase = "rs2",
    post_phase = "rs3",
    use_log_transform = FALSE,
    log_transform_vars = NULL
) {
  dat_use <- dat_long %>%
    dplyr::filter(.data[[phase_col]] %in% c(pre_phase, post_phase)) %>%
    dplyr::select(
      dplyr::all_of(c(subject_col, condition_col, phase_col, phys_var))
    ) %>%
    dplyr::rename(
      subject = dplyr::all_of(subject_col),
      condition = dplyr::all_of(condition_col),
      phase = dplyr::all_of(phase_col),
      phys_raw = dplyr::all_of(phys_var)
    ) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = as.factor(condition)
    ) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = phys_raw
    )

  if (!(pre_phase %in% names(dat_use))) {
    stop("Physiology pre phase '", pre_phase, "' not found in dat_long.")
  }
  if (!(post_phase %in% names(dat_use))) {
    stop("Physiology post phase '", post_phase, "' not found in dat_long.")
  }

  phys_pre  <- dat_use[[pre_phase]]
  phys_post <- dat_use[[post_phase]]

  if (use_log_transform && !is.null(log_transform_vars) && phys_var %in% log_transform_vars) {
    phys_pre  <- safe_log(phys_pre)
    phys_post <- safe_log(phys_post)
  }

  dat_use %>%
    dplyr::transmute(
      subject,
      condition,
      phys_delta_raw = phys_post - phys_pre
    )
}

# Source line 17130: make_testavg_dat
make_testavg_dat <- function(dat_int_proc, phys_vars) {

  # keep all non-physiology columns from rs2 rows
  rs2_df <- dat_int_proc %>%
    dplyr::filter(phase == "rs2")

  # average test1 + test2 physiology within subject x condition
  test_avg_phys <- dat_int_proc %>%
    dplyr::filter(phase %in% c("test1", "test2")) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(phys_vars),
        ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)
      ),
      .groups = "drop"
    )

  # attach the other columns from one representative row per subject x condition
  template_df <- dat_int_proc %>%
    dplyr::filter(phase == "test1") %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()

  # remove original phys vars from template, then join averaged phys vars
  test_avg_df <- template_df %>%
    dplyr::select(-dplyr::all_of(phys_vars)) %>%
    dplyr::left_join(test_avg_phys, by = c("subject", "condition")) %>%
    dplyr::mutate(phase = "test_avg")

  # bind rs2 + test_avg
  out <- dplyr::bind_rows(rs2_df, test_avg_df)

  # keep phase clean
  out <- out %>%
    dplyr::mutate(
      phase = factor(as.character(phase), levels = c("rs2", "test_avg"))
    )

  out
}

# Source line 17185: build_assoc_dataset
build_assoc_dataset <- function(
    dat_dass,
    dat_long,
    subj_var,
    phys_var,
    meta_order = NULL,
    subj_pre_label = "pre",
    subj_post_label = "post",
    phys_pre_phase = "rs2",
    phys_post_phases = c("test1", "test2"),
    reference_condition = "control"
) {

  dat_dass <- dat_dass %>%
    dplyr::mutate(
      subject = as.character(subject),
      condition = trimws(tolower(as.character(condition))),
      time = trimws(tolower(as.character(time)))
    )

  dat_long <- dat_long %>%
    dplyr::mutate(
      subject = as.character(subject),
      condition = trimws(tolower(as.character(condition))),
      phase = trimws(tolower(as.character(phase)))
    )

  if (!is.null(meta_order)) {
    meta_order <- meta_order %>%
      dplyr::mutate(subject = as.character(subject))
  }

  subj_pre_label <- trimws(tolower(subj_pre_label))
  subj_post_label <- trimws(tolower(subj_post_label))
  phys_pre_phase <- trimws(tolower(phys_pre_phase))
  phys_post_phases <- trimws(tolower(phys_post_phases))
  reference_condition <- trimws(tolower(reference_condition))

  dass_wide <- dat_dass %>%
    dplyr::filter(time %in% c(subj_pre_label, subj_post_label)) %>%
    dplyr::select(subject, condition, time, subj_raw = dplyr::all_of(subj_var)) %>%
    tidyr::pivot_wider(
      names_from = time,
      values_from = subj_raw
    ) %>%
    dplyr::rename(
      subj_pre_raw = !!subj_pre_label,
      subj_post_raw = !!subj_post_label
    )

  phys_pre <- dat_long %>%
    dplyr::filter(phase == phys_pre_phase) %>%
    dplyr::select(subject, condition, phys_pre_raw = dplyr::all_of(phys_var))

  phys_post <- dat_long %>%
    dplyr::filter(phase %in% phys_post_phases) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::summarise(
      phys_post_raw = mean(.data[[phys_var]], na.rm = TRUE),
      .groups = "drop"
    )

  dat_assoc <- dass_wide %>%
    dplyr::inner_join(phys_pre,  by = c("subject", "condition")) %>%
    dplyr::inner_join(phys_post, by = c("subject", "condition"))

  if (!is.null(meta_order)) {
    dat_assoc <- dat_assoc %>%
      dplyr::left_join(meta_order, by = "subject")
  }

  if (nrow(dat_assoc) == 0) {
    stop("Association dataset is empty after merging subjective and physiology data.")
  }

  if (!(reference_condition %in% unique(dat_assoc$condition))) {
    stop(
      "reference_condition = '", reference_condition,
      "' not found. Available condition levels are: ",
      paste(unique(dat_assoc$condition), collapse = ", ")
    )
  }

  dat_assoc <- dat_assoc %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = stats::relevel(as.factor(condition), ref = reference_condition),
      subj_pre = subj_pre_raw,
      subj_post = subj_post_raw,
      phys_delta = phys_post_raw - phys_pre_raw
    ) %>%
    dplyr::group_by(subject) %>%
    dplyr::mutate(
      phys_b = mean(phys_delta, na.rm = TRUE),
      phys_w = phys_delta - phys_b
    ) %>%
    dplyr::ungroup() %>%
    dplyr::filter(
      is.finite(subj_pre),
      is.finite(subj_post),
      is.finite(phys_delta),
      is.finite(phys_b),
      is.finite(phys_w)
    ) %>%
    droplevels()

  dat_assoc
}

# Source line 17294: build_assoc_dataset_testavg
build_assoc_dataset_testavg <- function(
    dat_dass,
    dat_testavg_proc,
    subj_var,
    phys_var,
    meta_order = NULL,
    subj_pre_label = "pre",
    subj_post_label = "post",
    phys_pre_phase = "rs2",
    phys_post_phase = "test_avg",
    reference_condition = "control"
) {

  normalize_subject_id <- function(x) {
    as.character(as.integer(as.character(x)))
  }

  # -------------------------
  # standardize key columns
  # -------------------------
  dat_dass <- dat_dass %>%
    dplyr::mutate(
      subject = normalize_subject_id(subject),
      condition = tolower(trimws(as.character(condition))),
      time = as.character(time)
    )

  dat_testavg_proc <- dat_testavg_proc %>%
    dplyr::mutate(
      subject = normalize_subject_id(subject),
      condition = tolower(trimws(as.character(condition))),
      phase = as.character(phase)
    )

  if (!is.null(meta_order)) {
    meta_order <- meta_order %>%
      dplyr::mutate(
        subject = normalize_subject_id(subject)
      )
  }

  # -------------------------
  # check reference condition
  # -------------------------
  cond_levels_all <- sort(unique(c(dat_dass$condition, dat_testavg_proc$condition)))
  if (!(reference_condition %in% cond_levels_all)) {
    stop(
      "reference_condition = '", reference_condition,
      "' not found. Available condition levels are: ",
      paste(cond_levels_all, collapse = ", ")
    )
  }

  # -------------------------
  # subjective side
  # -------------------------
  dass_wide <- dat_dass %>%
    dplyr::filter(time %in% c(subj_pre_label, subj_post_label)) %>%
    dplyr::select(subject, condition, time, subj_raw = dplyr::all_of(subj_var)) %>%
    tidyr::pivot_wider(
      names_from = time,
      values_from = subj_raw
    ) %>%
    dplyr::rename(
      subj_pre_raw  = !!subj_pre_label,
      subj_post_raw = !!subj_post_label
    )

  # -------------------------
  # physiology side
  # -------------------------
  phys_pre <- dat_testavg_proc %>%
    dplyr::filter(phase == phys_pre_phase) %>%
    dplyr::select(subject, condition, phys_pre_raw = dplyr::all_of(phys_var))

  phys_post <- dat_testavg_proc %>%
    dplyr::filter(phase == phys_post_phase) %>%
    dplyr::select(subject, condition, phys_post_raw = dplyr::all_of(phys_var))

  # -------------------------
  # merge
  # -------------------------
  dat_assoc <- dass_wide %>%
    dplyr::inner_join(phys_pre,  by = c("subject", "condition")) %>%
    dplyr::inner_join(phys_post, by = c("subject", "condition"))

  if (nrow(dat_assoc) == 0) {
    message("No overlap after join. Showing mismatched keys:")
    print(
      dass_wide %>%
        dplyr::distinct(subject, condition) %>%
        dplyr::arrange(subject, condition),
      n = 20
    )
    print(
      phys_pre %>%
        dplyr::distinct(subject, condition) %>%
        dplyr::arrange(subject, condition),
      n = 20
    )
    stop("Association dataset is empty after merging subjective and test_avg physiology data.")
  }

  if (!is.null(meta_order)) {
    dat_assoc <- dat_assoc %>%
      dplyr::left_join(meta_order, by = "subject")
  }

  # -------------------------
  # clean / transform
  # -------------------------
  dat_assoc <- dat_assoc %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = factor(condition),
      condition = stats::relevel(condition, ref = reference_condition),
      subj_pre = subj_pre_raw,
      subj_post = subj_post_raw,
      phys_delta = phys_post_raw - phys_pre_raw
    ) %>%
    dplyr::group_by(subject) %>%
    dplyr::mutate(
      phys_b = mean(phys_delta, na.rm = TRUE),
      phys_w = phys_delta - phys_b
    ) %>%
    dplyr::ungroup()

  keep_vars <- c("subj_pre", "subj_post", "phys_delta", "phys_b", "phys_w")
  if (!is.null(meta_order) && "order_group" %in% names(dat_assoc)) {
    keep_vars <- c(keep_vars, "order_group")
  }

  dat_assoc <- dat_assoc %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition)
    )

  for (vv in c("subj_pre", "subj_post", "phys_delta", "phys_b", "phys_w")) {
    dat_assoc <- dat_assoc %>%
      dplyr::filter(is.finite(.data[[vv]]))
  }

  if (!is.null(meta_order) && "order_group" %in% names(dat_assoc)) {
    dat_assoc <- dat_assoc %>%
      dplyr::filter(!is.na(order_group))
  }

  dat_assoc <- droplevels(dat_assoc)

  if (nrow(dat_assoc) == 0) {
    stop("Association dataset became empty after filtering finite values.")
  }

  dat_assoc
}

# Source line 17451: run_assoc_lmem
run_assoc_lmem <- function(
    dat_dass,
    dat_long,
    subj_vars,
    phys_vars,
    out_dir,
    subj_pre_label,
    subj_post_label,
    phys_pre_phase,
    phys_post_phases,
    meta_order = NULL
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "lmem"), recursive = TRUE, showWarnings = FALSE)

  fits <- list()

  for (sv in subj_vars) {
    for (pv in phys_vars) {
      key <- paste0(sv, "__", pv)
      message("Association LMEM | subjective = ", sv, " | physiology = ", pv)

      model_df <- build_assoc_dataset(
        dat_dass = dat_dass,
        dat_long = dat_long,
        subj_var = sv,
        phys_var = pv,
        meta_order = meta_order,
        subj_pre_label = subj_pre_label,
        subj_post_label = subj_post_label,
        phys_pre_phase = phys_pre_phase,
        phys_post_phases = phys_post_phases
      )

      if (nrow(model_df) < 5) {
        message("Skipping ", key, ": too few valid rows.")
        fits[[key]] <- NULL
        next
      }

      form <- if (!is.null(meta_order) && "order_group" %in% names(model_df)) {
        stats::as.formula(subj_post ~ subj_pre + condition + phys_w * condition + phys_b + order_group + (1 | subject))
      } else {
        stats::as.formula(subj_post ~ subj_pre + condition + phys_w * condition + phys_b + (1 | subject))
      }

      fit <- tryCatch({
        lmerTest::lmer(form, data = model_df, REML = FALSE)
      }, error = function(e) {
        message("Model failed for ", key, ": ", e$message)
        NULL
      })

      fits[[key]] <- fit

      if (!is.null(fit)) {
        fixef_df <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE)
        readr::write_csv(
          fixef_df,
          file.path(out_dir, "lmem", paste0("fixef_assoc_lmem_", key, ".csv"))
        )
      }
    }
  }

  fits
}

# Source line 17519: collect_assoc_lmem_fixef
collect_assoc_lmem_fixef <- function(subj_vars, phys_vars, out_dir) {
  purrr::map_dfr(subj_vars, function(sv) {
    purrr::map_dfr(phys_vars, function(pv) {
      key <- paste(sv, pv, sep = "__")
      f <- file.path(out_dir, "lmem", paste0("fixef_assoc_lmem_", key, ".csv"))

      if (file.exists(f)) {
        readr::read_csv(f, show_col_types = FALSE) %>%
          dplyr::mutate(
            subjective = sv,
            physiology = pv,
            .before = 1
          )
      } else {
        NULL
      }
    })
  })
}

# Source line 17539: run_assoc_lmem_testavg
run_assoc_lmem_testavg <- function(
    dat_dass,
    dat_testavg_proc,
    subj_vars,
    phys_vars,
    out_dir,
    subj_pre_label = "pre",
    subj_post_label = "post",
    phys_pre_phase = "rs2",
    phys_post_phase = "test_avg",
    meta_order = NULL
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "lmem"), recursive = TRUE, showWarnings = FALSE)

  fits <- list()

  for (sv in subj_vars) {
    for (pv in phys_vars) {
      key <- paste0(sv, "__", pv)
      message("Association LMEM test_avg | subjective = ", sv, " | physiology = ", pv)

      model_df <- build_assoc_dataset_testavg(
        dat_dass = dat_dass,
        dat_testavg_proc = dat_testavg_proc,
        subj_var = sv,
        phys_var = pv,
        meta_order = meta_order,
        subj_pre_label = subj_pre_label,
        subj_post_label = subj_post_label,
        phys_pre_phase = phys_pre_phase,
        phys_post_phase = phys_post_phase
      )

      if (nrow(model_df) < 5) {
        message("Skipping ", key, ": too few valid rows.")
        fits[[key]] <- NULL
        next
      }

      form <- if (!is.null(meta_order) && "order_group" %in% names(model_df)) {
        stats::as.formula(
          subj_post ~ subj_pre + condition + phys_w * condition + phys_b + order_group + (1 | subject)
        )
      } else {
        stats::as.formula(
          subj_post ~ subj_pre + condition + phys_w * condition + phys_b + (1 | subject)
        )
      }

      fit <- tryCatch({
        lmerTest::lmer(form, data = model_df, REML = FALSE)
      }, error = function(e) {
        message("Model failed for ", key, ": ", e$message)
        NULL
      })

      fits[[key]] <- fit

      if (!is.null(fit)) {
        fixef_df <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE)
        readr::write_csv(
          fixef_df,
          file.path(out_dir,"lmem", paste0("fixef_assoc_lmem_", key, ".csv"))
        )
      }
    }
  }

  fits
}

# Source line 17611: collect_assoc_lmem_anova
collect_assoc_lmem_anova <- function(subj_vars, phys_vars, out_dir) {
  purrr::map_dfr(subj_vars, function(sv) {
    purrr::map_dfr(phys_vars, function(pv) {
      key <- paste(sv, pv, sep = "__")
      f <- file.path(out_dir, "lmem", paste0("anova_assoc_lmem_", key, ".csv"))

      if (file.exists(f)) {
        readr::read_csv(f, show_col_types = FALSE) %>%
          dplyr::mutate(
            subjective = sv,
            physiology = pv,
            .before = 1
          )
      } else {
        NULL
      }
    })
  })
}

# Source line 17631: save_assoc_lmem_summary_tables
save_assoc_lmem_summary_tables <- function(subj_vars, phys_vars, out_dir) {
  lmem_dir <- file.path(out_dir, "lmem")
  dir.create(lmem_dir, recursive = TRUE, showWarnings = FALSE)

  all_fixef <- collect_assoc_lmem_fixef(subj_vars, phys_vars, out_dir)
  all_anova <- collect_assoc_lmem_anova(subj_vars, phys_vars, out_dir)

  if (!is.null(all_fixef) && nrow(all_fixef) > 0) {
    safe_write_csv(
      all_fixef,
      file.path(lmem_dir, "all_fixef_assoc_lmem_summary.csv")
    )
    message("Saved: ", file.path(lmem_dir, "all_fixef_assoc_lmem_summary.csv"))
  } else {
    message("No assoc fixed-effect files found to combine.")
  }

  if (!is.null(all_anova) && nrow(all_anova) > 0) {
    safe_write_csv(
      all_anova,
      file.path(lmem_dir, "all_anova_assoc_lmem_summary.csv")
    )
    message("Saved: ", file.path(lmem_dir, "all_anova_assoc_lmem_summary.csv"))
  } else {
    message("No assoc ANOVA files found to combine.")
  }
}

# Source line 17713: make_slide_ready_assoc_lmem_table
make_slide_ready_assoc_lmem_table <- function(
    fixef_csv,
    subjective_labels = c(
      depression_score = "Depression",
      anxiety_score    = "Anxiety",
      stress_score     = "Stress"
    ),
    physiology_labels,
    include_condition_main = FALSE,
    include_order = FALSE,
    add_fdr = FALSE,
    digits = 2,
    save_path = ""
) {

  # -----------------------------
  # helper: format p values
  # -----------------------------
  fmt_p_lmem <- function(p, digits = 3) {
    out <- rep(NA_character_, length(p))
    ok <- !is.na(p) & is.finite(p)
    out[ok & p < 0.001]  <- "p < 0.001"
    out[ok & p >= 0.001] <- paste0("p = ", formatC(p[ok & p >= 0.001], format = "f", digits = digits))
    out
  }

  # -----------------------------
  # helper: format estimate [CI], p
  # -----------------------------
  fmt_result <- function(est, low, high, p, digits = 2) {
    paste0(
      formatC(est,  format = "f", digits = digits),
      " [",
      formatC(low,  format = "f", digits = digits),
      ", ",
      formatC(high, format = "f", digits = digits),
      "], ",
      fmt_p_lmem(p)
    )
  }

  # -----------------------------
  # read input
  # -----------------------------
  x <- if (is.character(fixef_csv)) {
    readr::read_csv(fixef_csv, show_col_types = FALSE)
  } else {
    fixef_csv
  }

  # -----------------------------
  # standardize column names
  # -----------------------------
  nm <- names(x)

  if ("p.value"    %in% nm) names(x)[names(x) == "p.value"]    <- "p_value"
  if ("std.error"  %in% nm) names(x)[names(x) == "std.error"]  <- "std_error"
  if ("conf.low"   %in% nm) names(x)[names(x) == "conf.low"]   <- "conf_low"
  if ("conf.high"  %in% nm) names(x)[names(x) == "conf.high"]  <- "conf_high"

  needed <- c("subjective", "physiology", "term", "estimate", "conf_low", "conf_high", "p_value")
  miss <- setdiff(needed, names(x))
  if (length(miss) > 0) {
    stop("Missing required columns: ", paste(miss, collapse = ", "))
  }

  # -----------------------------
  # label mapping
  # -----------------------------
  x <- x %>%
    dplyr::mutate(
      Subjective = dplyr::recode(subjective, !!!subjective_labels, .default = subjective),
      Physiology = dplyr::recode(physiology, !!!physiology_labels, .default = physiology)
    )

  # -----------------------------
  # FDR by model term family
  # -----------------------------
  if (add_fdr) {
    x <- x %>%
      dplyr::group_by(term) %>%
      dplyr::mutate(p_fdr = p.adjust(p_value, method = "fdr")) %>%
      dplyr::ungroup()
  } else {
    x <- x %>%
      dplyr::mutate(p_fdr = NA_real_)
  }

  # -----------------------------
  # detect terms robustly
  # -----------------------------
  within_term <- intersect(c("phys_w"), unique(x$term))
  between_term <- intersect(c("phys_b"), unique(x$term))
  condition_term <- intersect(c("conditiondeep"), unique(x$term))
  order_term <- intersect(c("order_groupDB_first"), unique(x$term))
  interaction_term <- intersect(c("conditiondeep:phys_w", "phys_w:conditiondeep"), unique(x$term))

  within_term <- if (length(within_term) > 0) within_term[1] else NA_character_
  between_term <- if (length(between_term) > 0) between_term[1] else NA_character_
  condition_term <- if (length(condition_term) > 0) condition_term[1] else NA_character_
  order_term <- if (length(order_term) > 0) order_term[1] else NA_character_
  interaction_term <- if (length(interaction_term) > 0) interaction_term[1] else NA_character_

  # -----------------------------
  # template grid
  # -----------------------------
  template <- x %>%
    dplyr::distinct(Subjective, Physiology)

  # -----------------------------
  # extract pieces
  # -----------------------------
  within_df <- if (!is.na(within_term)) {
    x %>%
      dplyr::filter(term == within_term) %>%
      dplyr::transmute(
        Subjective,
        Physiology,
        `Within-person physiology` = fmt_result(estimate, conf_low, conf_high, p_value, digits),
        `Within-person physiology (FDR)` = if (add_fdr) fmt_result(estimate, conf_low, conf_high, p_fdr, digits) else NA_character_
      )
  } else {
    template %>%
      dplyr::mutate(
        `Within-person physiology` = NA_character_,
        `Within-person physiology (FDR)` = NA_character_
      )
  }

  between_df <- if (!is.na(between_term)) {
    x %>%
      dplyr::filter(term == between_term) %>%
      dplyr::transmute(
        Subjective,
        Physiology,
        `Between-person physiology` = fmt_result(estimate, conf_low, conf_high, p_value, digits),
        `Between-person physiology (FDR)` = if (add_fdr) fmt_result(estimate, conf_low, conf_high, p_fdr, digits) else NA_character_
      )
  } else {
    template %>%
      dplyr::mutate(
        `Between-person physiology` = NA_character_,
        `Between-person physiology (FDR)` = NA_character_
      )
  }

  interaction_df <- if (!is.na(interaction_term)) {
    x %>%
      dplyr::filter(term == interaction_term) %>%
      dplyr::transmute(
        Subjective,
        Physiology,
        `Physiology × Condition` = fmt_result(estimate, conf_low, conf_high, p_value, digits),
        `Physiology × Condition (FDR)` = if (add_fdr) fmt_result(estimate, conf_low, conf_high, p_fdr, digits) else NA_character_
      )
  } else {
    template %>%
      dplyr::mutate(
        `Physiology × Condition` = NA_character_,
        `Physiology × Condition (FDR)` = NA_character_
      )
  }

  condition_df <- if (!is.na(condition_term) && include_condition_main) {
    x %>%
      dplyr::filter(term == condition_term) %>%
      dplyr::transmute(
        Subjective,
        Physiology,
        `Condition main effect` = fmt_result(estimate, conf_low, conf_high, p_value, digits),
        `Condition main effect (FDR)` = if (add_fdr) fmt_result(estimate, conf_low, conf_high, p_fdr, digits) else NA_character_
      )
  } else {
    NULL
  }

  order_df <- if (!is.na(order_term) && include_order) {
    x %>%
      dplyr::filter(term == order_term) %>%
      dplyr::transmute(
        Subjective,
        Physiology,
        `Order effect` = fmt_result(estimate, conf_low, conf_high, p_value, digits),
        `Order effect (FDR)` = if (add_fdr) fmt_result(estimate, conf_low, conf_high, p_fdr, digits) else NA_character_
      )
  } else {
    NULL
  }

  # -----------------------------
  # combine
  # -----------------------------
  out <- template %>%
    dplyr::left_join(within_df, by = c("Subjective", "Physiology")) %>%
    dplyr::left_join(interaction_df, by = c("Subjective", "Physiology")) %>%
    dplyr::left_join(between_df, by = c("Subjective", "Physiology"))

  if (!is.null(condition_df)) {
    out <- out %>%
      dplyr::left_join(condition_df, by = c("Subjective", "Physiology"))
  }

  if (!is.null(order_df)) {
    out <- out %>%
      dplyr::left_join(order_df, by = c("Subjective", "Physiology"))
  }

  subj_order <- unname(subjective_labels)
  phys_order <- unname(physiology_labels)

  out <- out %>%
    dplyr::arrange(
      factor(Subjective, levels = subj_order),
      factor(Physiology, levels = phys_order)
    )

  # -----------------------------
  # final columns
  # -----------------------------
  base_cols <- c(
    "Subjective",
    "Physiology",
    "Within-person physiology",
    "Within-person physiology (FDR)",
    "Physiology × Condition",
    "Physiology × Condition (FDR)",
    "Between-person physiology",
    "Between-person physiology (FDR)"
  )

  if (include_condition_main) {
    base_cols <- c(
      base_cols,
      "Condition main effect",
      "Condition main effect (FDR)"
    )
  }

  if (include_order) {
    base_cols <- c(
      base_cols,
      "Order effect",
      "Order effect (FDR)"
    )
  }

  if (!add_fdr) {
    base_cols <- base_cols[!grepl("\\(FDR\\)", base_cols)]
  }

  out %>%
    dplyr::select(dplyr::all_of(base_cols))

  out <- out %>%
    dplyr::select(where(~ !all(is.na(.x))))

  readr::write_csv(out, save_path, na = "")

  out
}
