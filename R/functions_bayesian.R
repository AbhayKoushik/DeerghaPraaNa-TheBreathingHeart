# ============================================================
# Bayesian model, ROPE, FDR, and shared functions
#
# Structurally extracted from DeerghaPraaNa_BreathingHeart.R.
# Function bodies are retained unless explicitly documented in
# docs/refactor_audit.md. Generated code contains no local paths.
# ============================================================

# Source line 164: get_fig_label
get_fig_label <- function(x) {
  x <- as.character(x)
  out <- unname(figure_labels[x])
  ifelse(is.na(out), x, out)
}

# Source line 174: get_delta_reference_sd
get_delta_reference_sd <- function(df, var_name, model_type) {

  if (model_type %in% c(
    "deltal",
    "deltal_deep_only",
    "deltal_control_only"
  )) {
    ref_phase <- "rs3"
  } else {
    ref_phase <- "rs2"
  }

  if ("phase" %in% names(df)) {
    ref_values <- df %>%
      dplyr::filter(as.character(phase) == ref_phase) %>%
      dplyr::pull(dplyr::all_of(var_name))
  } else if ("time" %in% names(df)) {
    ref_values <- df %>%
      dplyr::filter(as.character(time) == "pre") %>%
      dplyr::pull(dplyr::all_of(var_name))
  } else {
    ref_values <- df[[var_name]]
  }

  ref_sd <- stats::sd(as.numeric(ref_values), na.rm = TRUE)

  if (!is.finite(ref_sd) || ref_sd <= 0) {
    return(NA_real_)
  }

  ref_sd
}

# Source line 207: scale_delta_by_reference_sd
scale_delta_by_reference_sd <- function(model_df, source_df, var_name, model_type) {

  ref_sd <- get_delta_reference_sd(
    df = source_df,
    var_name = var_name,
    model_type = model_type
  )

  if (!is.finite(ref_sd) || ref_sd <= 0) {
    return(
      model_df %>%
        dplyr::filter(is.finite(delta)) %>%
        droplevels()
    )
  }

  model_df %>%
    dplyr::mutate(
      delta = delta / ref_sd
    ) %>%
    dplyr::filter(is.finite(delta)) %>%
    droplevels()
}

# Source line 231: is_delta_outcome_model
is_delta_outcome_model <- function(model_type) {
  model_type %in% c(
    "delta",
    "deltai",
    "deltas",
    "deltal",
    "delta_2",

    "delta_deep_only",
    "delta_control_only",
    "deltai_deep_only",
    "deltai_control_only",
    "deltas_deep_only",
    "deltas_control_only",
    "deltal_deep_only",
    "deltal_control_only",

    "delta_deep_only_dass",
    "delta_control_only_dass",

    "delta_hrvbr_deep_only",
    "delta_hrvbr_control_only",
    "deltai_hrvbr_deep_only",
    "deltai_hrvbr_control_only",
    "deltas_hrvbr_deep_only",
    "deltas_hrvbr_control_only",
    "deltai_hrvbr",
    "delta_hrvbr"
  )
}

# Source line 262: safe_write_csv
safe_write_csv <- function(df, path) {
  if (!is.null(df) && nrow(df) > 0) {
    readr::write_csv(df, path)
  }
}

# Source line 268: safe_log
safe_log <- function(x) {
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x) & !is.na(x) & x > 0
  out[ok] <- log(x[ok])
  out
}

# Source line 275: zscore_safe
zscore_safe <- function(x) {
  if (all(is.na(x))) return(x)
  mu <- mean(x, na.rm = TRUE)
  sdv <- sd(x, na.rm = TRUE)
  if (is.na(sdv) || sdv == 0) return(rep(NA_real_, length(x)))
  (x - mu) / sdv
}

# Source line 283: format_bf_label
format_bf_label <- function(x) {
  dplyr::case_when(
    is.na(x) ~ "BF10 = NA",
    x < 0.01 ~ "BF10 < 0.01",
    x > 100  ~ "BF10 > 100",
    TRUE ~ paste0("BF10 = ", formatC(x, format = "f", digits = 2))
  )
}

# Source line 292: safe_capture_output
safe_capture_output <- function(x, file) {
  zz <- capture.output(x)
  writeLines(zz, con = file)
}

# Source line 304: coerce_to_supported_family
coerce_to_supported_family <- function(fam) {
  # keep only the families your current pipeline supports
  if (is.na(fam) || is.null(fam)) return("student")
  if (fam == "gaussian") return("gaussian")
  if (fam == "student") return("student")

  # anything else gets coerced to the closest supported robust option
  # e.g. skew_normal, exgaussian, gp, beta, etc -> student
  "student"
}

# Source line 315: safe_log_for_skewed
safe_log_for_skewed <- function(x) {
  x <- as.numeric(x)

  if (all(x[is.finite(x)] > 0)) {
    return(list(values = log(x), transform = "log"))
  }

  if (all(x[is.finite(x)] >= 0)) {
    return(list(values = log1p(x), transform = "log1p"))
  }

  shift <- abs(min(x, na.rm = TRUE)) + 1e-6
  return(list(
    values = log(x + shift),
    transform = paste0("log_shift_", round(shift, 6))
  ))
}

# Source line 333: standardize_safe
standardize_safe <- function(x) {
  x <- as.numeric(x)
  mu <- mean(x, na.rm = TRUE)
  sdv <- stats::sd(x, na.rm = TRUE)

  if (!is.finite(sdv) || sdv == 0) {
    return(rep(NA_real_, length(x)))
  }

  (x - mu) / sdv
}

# Source line 345: infer_family_from_vector
infer_family_from_vector <- function(x, default_family = "student") {

  x_raw_num <- as.numeric(x)
  x_fin <- x_raw_num[is.finite(x_raw_num)]

  if (length(x_fin) < 5) {
    return(tibble::tibble(
      skew_raw = NA_real_,
      transform_used = "insufficient_data",
      suggested_family = NA_character_,
      family_used = default_family
    ))
  }

  skew_raw <- moments::skewness(x_fin)

  if (abs(skew_raw) < 0.5) {
    x_proc <- standardize_safe(x_raw_num)
    transform_used <- "zscale_raw"
    suggested_family <- "gaussian"
    family_used <- "gaussian"
  } else {
    log_res <- safe_log_for_skewed(x_raw_num)
    x_proc <- standardize_safe(log_res$values)
    transform_used <- paste0(log_res$transform, "_then_zscale")

    suggested_family <- tryCatch(
      suggest_brms_family(
        variable = x_proc[is.finite(x_proc)],
        output_results = FALSE,
        default_family = default_family,
        verbose = FALSE
      ),
      error = function(e) default_family
    )

    family_used <- coerce_to_supported_family(suggested_family)
  }

  tibble::tibble(
    skew_raw = skew_raw,
    transform_used = transform_used,
    suggested_family = suggested_family,
    family_used = family_used
  )
}

# Source line 393: find_prepost_col
find_prepost_col <- function(df) {

  candidates <- names(df)[purrr::map_lgl(df, function(x) {
    vals <- unique(tolower(as.character(x)))
    all(c("rs2", "rs3") %in% vals) || all(c("pre", "post") %in% vals)
  })]

  if (length(candidates) == 0) {
    stop("Could not find pre/post column containing either rs2/rs3 or pre/post.")
  }

  candidates[[1]]
}

# Source line 408: standardize_prepost_label
standardize_prepost_label <- function(x) {
  x <- tolower(as.character(x))

  dplyr::case_when(
    x == "rs2"  ~ "pre",
    x == "rs3"  ~ "post",
    x == "pre"  ~ "pre",
    x == "post" ~ "post",
    TRUE        ~ NA_character_
  )
}

# Source line 584: cor_table_one
cor_table_one <- function(data, x, y, label, comparison, method = "pearson") {
  x_sym <- rlang::sym(x)
  y_sym <- rlang::sym(y)

  d <- data %>%
    select(x = !!x_sym, y = !!y_sym) %>%
    drop_na()

  if (nrow(d) < 4) {
    return(tibble(
      measure = label,
      comparison = comparison,
      n = nrow(d),
      r = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p = NA_real_
    ))
  }

  test <- cor.test(d$x, d$y, method = method)

  tibble(
    measure = label,
    comparison = comparison,
    n = nrow(d),
    r = unname(test$estimate),
    ci_low = ifelse(method == "pearson", test$conf.int[1], NA_real_),
    ci_high = ifelse(method == "pearson", test$conf.int[2], NA_real_),
    p = test$p.value
  )
}

# Source line 624: make_dass_floor_summary
make_dass_floor_summary <- function(dat_dass, dass_vars) {

  required_cols <- c("subject", "condition", "time", dass_vars)
  missing_cols <- setdiff(required_cols, names(dat_dass))

  if (length(missing_cols) > 0) {
    stop(
      "Missing columns in dat_dass: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  map_dfr(dass_vars, function(v) {

    dat_wide <- dat_dass %>%
      mutate(
        subject = as.character(subject),
        condition = as.character(condition),
        time = stringr::str_to_lower(stringr::str_trim(as.character(time))),
        value = suppressWarnings(as.numeric(.data[[v]]))
      ) %>%
      filter(time %in% c("pre", "post")) %>%
      select(subject, condition, time, value) %>%
      group_by(subject, condition, time) %>%
      summarise(
        value = mean(value, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(value = if_else(is.nan(value), NA_real_, value)) %>%
      pivot_wider(
        names_from = time,
        values_from = value
      )

    overall <- dat_wide %>%
      filter(is.finite(pre), is.finite(post)) %>%
      summarise(
        subscore = case_when(
          v == "depression_score" ~ "Depression",
          v == "anxiety_score" ~ "Anxiety",
          v == "stress_score" ~ "Stress",
          TRUE ~ v
        ),
        variable = v,
        condition = "all_conditions",
        n_paired = n(),

        n_pre_zero = sum(pre == 0, na.rm = TRUE),
        pct_pre_zero = 100 * n_pre_zero / n_paired,

        n_post_zero = sum(post == 0, na.rm = TRUE),
        pct_post_zero = 100 * n_post_zero / n_paired,

        n_zero_both = sum(pre == 0 & post == 0, na.rm = TRUE),
        pct_zero_both = 100 * n_zero_both / n_paired,

        n_unchanged = sum(pre == post, na.rm = TRUE),
        pct_unchanged = 100 * n_unchanged / n_paired,

        n_changed = sum(pre != post, na.rm = TRUE),
        pct_changed = 100 * n_changed / n_paired,

        mean_change_post_minus_pre = mean(post - pre, na.rm = TRUE),
        sd_change_post_minus_pre = sd(post - pre, na.rm = TRUE),
        .groups = "drop"
      )

    by_condition <- dat_wide %>%
      filter(is.finite(pre), is.finite(post)) %>%
      group_by(condition) %>%
      summarise(
        subscore = case_when(
          v == "depression_score" ~ "Depression",
          v == "anxiety_score" ~ "Anxiety",
          v == "stress_score" ~ "Stress",
          TRUE ~ v
        ),
        variable = v,
        n_paired = n(),

        n_pre_zero = sum(pre == 0, na.rm = TRUE),
        pct_pre_zero = 100 * n_pre_zero / n_paired,

        n_post_zero = sum(post == 0, na.rm = TRUE),
        pct_post_zero = 100 * n_post_zero / n_paired,

        n_zero_both = sum(pre == 0 & post == 0, na.rm = TRUE),
        pct_zero_both = 100 * n_zero_both / n_paired,

        n_unchanged = sum(pre == post, na.rm = TRUE),
        pct_unchanged = 100 * n_unchanged / n_paired,

        n_changed = sum(pre != post, na.rm = TRUE),
        pct_changed = 100 * n_changed / n_paired,

        mean_change_post_minus_pre = mean(post - pre, na.rm = TRUE),
        sd_change_post_minus_pre = sd(post - pre, na.rm = TRUE),
        .groups = "drop"
      )

    bind_rows(overall, by_condition)

  }) %>%
    mutate(
      across(starts_with("pct"), ~ round(.x, 1)),
      across(
        c(mean_change_post_minus_pre, sd_change_post_minus_pre),
        ~ round(.x, 3)
      )
    ) %>%
    select(
      subscore,
      variable,
      condition,
      everything()
    ) %>%
    arrange(variable, condition)
}

# Source line 769: make_model1_data
make_model1_data <- function(df, var_name) {

  prepost_col <- find_prepost_col(df)

  wide_df <- df %>%
    dplyr::mutate(
      prepost_tmp = standardize_prepost_label(.data[[prepost_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(
      subject,
      condition,
      dplyr::any_of("order"),
      prepost_tmp,
      dplyr::all_of(var_name)
    ) %>%
    dplyr::mutate(
      value = as.numeric(.data[[var_name]])
    ) %>%
    dplyr::group_by(
      subject,
      condition,
      dplyr::across(dplyr::any_of("order")),
      prepost_tmp
    ) %>%
    dplyr::summarise(
      value = mean(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      value = dplyr::if_else(is.nan(value), NA_real_, value)
    ) %>%
    tidyr::pivot_wider(
      names_from = prepost_tmp,
      values_from = value
    )

  out <- wide_df %>%
    dplyr::transmute(
      subject = subject,
      condition = factor(condition),
      order = if ("order" %in% names(wide_df)) order else NA,
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post)
    )

  if (all(is.na(out$order))) {
    out <- out %>% dplyr::select(-order)
  } else {
    out <- out %>% dplyr::mutate(order = as.numeric(order))
  }

  out
}

# Source line 829: make_time2x2_data
make_time2x2_data <- function(df, var_name) {

  prepost_col <- find_prepost_col(df)

  df %>%
    dplyr::mutate(
      time = standardize_prepost_label(.data[[prepost_col]])
    ) %>%
    dplyr::filter(time %in% c("pre", "post")) %>%
    dplyr::transmute(
      subject = subject,
      condition = factor(condition),
      time = factor(time, levels = c("pre", "post")),
      y = as.numeric(.data[[var_name]])
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(time),
      is.finite(y)
    )
}

# Source line 853: find_phase_col_from_values
find_phase_col_from_values <- function(df) {
  phase_candidates <- names(df)[purrr::map_lgl(df, function(x) {
    vals <- unique(as.character(x))
    all(c("rs2", "test1", "test2") %in% vals)
  })]

  if (length(phase_candidates) == 0) {
    stop("Could not find phase column containing values rs2, test1, and test2.")
  }

  phase_candidates[[1]]
}

# Source line 866: make_intervention_test_avg_raw
make_intervention_test_avg_raw <- function(raw_df, var_names) {

  phase_col <- find_phase_col_from_values(raw_df)
  var_names <- intersect(var_names, names(raw_df))

  if (length(var_names) == 0) {
    stop("None of model_vars are present in raw_df.")
  }

  required_cols <- c("subject", "condition", phase_col)
  missing_required <- setdiff(required_cols, names(raw_df))

  if (length(missing_required) > 0) {
    stop(
      "Missing required columns for intervention averaging: ",
      paste(missing_required, collapse = ", ")
    )
  }

  raw_df <- raw_df %>%
    dplyr::mutate(
      "{phase_col}" := as.character(.data[[phase_col]])
    )

  pre_df <- raw_df %>%
    dplyr::filter(.data[[phase_col]] == "rs2")

  test_avg_df <- raw_df %>%
    dplyr::filter(.data[[phase_col]] %in% c("test1", "test2")) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(var_names),
        ~ {
          m <- mean(as.numeric(.x), na.rm = TRUE)
          if (is.nan(m)) NA_real_ else m
        }
      ),
      .groups = "drop"
    )

  template_df <- raw_df %>%
    dplyr::filter(.data[[phase_col]] %in% c("test1", "test2")) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup() %>%
    dplyr::select(-dplyr::all_of(var_names))

  post_df <- template_df %>%
    dplyr::left_join(test_avg_df, by = c("subject", "condition")) %>%
    dplyr::mutate(
      "{phase_col}" := "rs3"
    )

  post_df <- post_df[, names(raw_df), drop = FALSE]

  dplyr::bind_rows(pre_df, post_df)
}

# Source line 925: make_sustained_rs4_raw
make_sustained_rs4_raw <- function(raw_df, var_names) {

  phase_col <- find_phase_col_from_values_rs2_rs4(raw_df)
  var_names <- intersect(var_names, names(raw_df))

  if (length(var_names) == 0) {
    stop("None of model_vars are present in raw_df.")
  }

  required_cols <- c("subject", "condition", phase_col)
  missing_required <- setdiff(required_cols, names(raw_df))

  if (length(missing_required) > 0) {
    stop(
      "Missing required columns for sustained rs4 modelling: ",
      paste(missing_required, collapse = ", ")
    )
  }

  raw_df <- raw_df %>%
    dplyr::mutate(
      "{phase_col}" := as.character(.data[[phase_col]])
    )

  pre_df <- raw_df %>%
    dplyr::filter(.data[[phase_col]] == "rs2")

  post_df <- raw_df %>%
    dplyr::filter(.data[[phase_col]] == "rs4") %>%
    dplyr::mutate(
      "{phase_col}" := "rs3"
    )

  dplyr::bind_rows(pre_df, post_df)
}

# Source line 962: find_phase_col_from_values_rs2_rs4
find_phase_col_from_values_rs2_rs4 <- function(df) {
  phase_candidates <- names(df)[purrr::map_lgl(df, function(x) {
    vals <- unique(as.character(x))
    all(c("rs2", "rs4") %in% vals)
  })]

  if (length(phase_candidates) == 0) {
    stop("Could not find phase column containing values rs2 and rs4.")
  }

  phase_candidates[[1]]
}

# Source line 975: make_c1_data
make_c1_data <- function(df, var_name, predictor = c("intervention", "dose")) {
  predictor <- match.arg(predictor)
  phase_col <- find_phase_col_from_values(df)

  wide_df <- df %>%
    dplyr::filter(.data[[phase_col]] %in% c("rs2", "rs3", "test1", "test2")) %>%
    dplyr::select(subject, condition, dplyr::all_of(phase_col), dplyr::all_of(var_name)) %>%
    dplyr::mutate(
      value = as.numeric(.data[[var_name]])
    ) %>%
    dplyr::group_by(subject, condition, .data[[phase_col]]) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(value = dplyr::if_else(is.nan(value), NA_real_, value)) %>%
    tidyr::pivot_wider(
      names_from = dplyr::all_of(phase_col),
      values_from = value
    )

  out <- wide_df %>%
    dplyr::mutate(
      y_pre = rs2,
      y_post = rs3,
      HRV_intervention = rowMeans(
        dplyr::pick(dplyr::any_of(c("test1", "test2"))),
        na.rm = TRUE
      ),
      HRV_intervention = dplyr::if_else(is.nan(HRV_intervention), NA_real_, HRV_intervention),
      HRV_dose = HRV_intervention - y_pre
    ) %>%
    dplyr::transmute(
      subject = subject,
      condition = factor(condition),
      y_pre = as.numeric(y_pre),
      y_post = as.numeric(y_post),
      HRV_intervention = as.numeric(HRV_intervention),
      HRV_dose = as.numeric(HRV_dose)
    )

  if (predictor == "intervention") {
    out <- out %>%
      dplyr::filter(
        is.finite(y_pre),
        is.finite(y_post),
        is.finite(HRV_intervention),
        !is.na(condition)
      )
  }

  if (predictor == "dose") {
    out <- out %>%
      dplyr::filter(
        is.finite(y_pre),
        is.finite(y_post),
        is.finite(HRV_dose),
        !is.na(condition)
      )
  }

  out
}

# Source line 1045: mean_finite
mean_finite <- function(...) {
  mat <- cbind(...)
  mat <- apply(mat, 2, function(x) suppressWarnings(as.numeric(x)))

  apply(mat, 1, function(row) {
    row <- row[is.finite(row)]
    if (length(row) == 0) return(NA_real_)
    mean(row)
  })
}

# Source line 1056: build_h3_dataset_auto
build_h3_dataset_auto <- function(
    dat_outcome,
    dat_moderator,
    var_name,
    moderator_var,
    moderator_name,
    h3_pre_phase = "rs2",
    h3_post_phase = "rs3",
    h3_baseline_phases = c("rs1", "rs2")
) {

  outcome_use <- dat_outcome %>%
    dplyr::filter(phase %in% c(h3_pre_phase, h3_post_phase)) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = stats::relevel(as.factor(condition), ref = reference_condition)
    )

  y_wide <- outcome_use %>%
    dplyr::select(subject, condition, phase, y_raw = dplyr::all_of(var_name)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = y_raw
    )

  if (!all(c(h3_pre_phase, h3_post_phase) %in% names(y_wide))) {
    stop(
      "Outcome phases ",
      h3_pre_phase,
      " and/or ",
      h3_post_phase,
      " not found for ",
      var_name
    )
  }

  moderator_use <- dat_moderator %>%
    dplyr::filter(phase %in% h3_baseline_phases) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = stats::relevel(as.factor(condition), ref = reference_condition)
    )

  mod_wide <- moderator_use %>%
    dplyr::select(subject, condition, phase, mod_raw = dplyr::all_of(moderator_var)) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = mod_raw
    )

  if (!all(h3_baseline_phases %in% names(mod_wide))) {
    stop(
      "Moderator phases ",
      paste(h3_baseline_phases, collapse = " and "),
      " not found for ",
      moderator_var
    )
  }

  moderator_raw <- mean_finite(
    mod_wide[[h3_baseline_phases[1]]],
    mod_wide[[h3_baseline_phases[2]]]
  )

  moderator_z <- zscore_safe(moderator_raw)

  mod_df <- tibble::tibble(
    subject = mod_wide$subject,
    condition = mod_wide$condition,
    moderator = moderator_z
  )

  names(mod_df)[names(mod_df) == "moderator"] <- moderator_name

  out <- tibble::tibble(
    subject = y_wide$subject,
    condition = y_wide$condition,
    y_pre = y_wide[[h3_pre_phase]],
    y_post = y_wide[[h3_post_phase]]
  ) %>%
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

# Source line 1187: parse_date_flex
parse_date_flex <- function(x) {
  x <- stringr::str_trim(as.character(x))

  dplyr::case_when(
    stringr::str_detect(x, "^\\d{1,2}\\.\\d{1,2}\\.\\d{4}$") ~
      as.Date(x, format = "%d.%m.%Y"),

    stringr::str_detect(x, "^\\d{1,2}\\.\\d{1,2}\\.\\d{2}$") ~
      as.Date(x, format = "%d.%m.%y"),

    TRUE ~ as.Date(NA)
  )
}

# Source line 1201: zscore_nonmissing
zscore_nonmissing <- function(x) {
  x <- as.numeric(x)
  mu <- mean(x, na.rm = TRUE)
  sdv <- sd(x, na.rm = TRUE)
  if (is.na(sdv) || sdv == 0) return(rep(NA_real_, length(x)))
  (x - mu) / sdv
}

# Source line 1215: clean_group
clean_group <- function(x) {
  x <- str_trim(str_to_lower(as.character(x)))
  case_when(
    x %in% c("control", "cb") ~ "control",
    x %in% c("deep", "db") ~ "deep",
    TRUE ~ NA_character_
  )
}

# Source line 1224: clean_subject_id
clean_subject_id <- function(x) {
  value <- trimws(as.character(x))

  missing_value <- (
    is.na(value) |
      value == "" |
      tolower(value) %in% c(
        "na",
        "nan",
        "none",
        "null"
      )
  )

  value[missing_value] <- NA_character_

  numeric_like <- (
    !is.na(value) &
      grepl(
        "^[0-9]+(?:\\.0+)?$",
        value
      )
  )

  value[numeric_like] <- as.character(
    as.integer(
      as.numeric(
        value[numeric_like]
      )
    )
  )

  value
}


# Source line 1228: clean_gender
clean_gender <- function(x) {
  x <- tolower(stringr::str_trim(as.character(x)))
  dplyr::case_when(
    x %in% c("male", "m") ~ "male",
    x %in% c("female", "f") ~ "female",
    TRUE ~ NA_character_
  )
}

# Source line 1380: build_c2a_order_dataset_hrv
build_c2a_order_dataset_hrv <- function(dat_proc, var_name, meta_order) {

  phase_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[phase_col]])
    ) %>%
    filter(prepost_tmp %in% c("pre", "post")) %>%
    select(subject, condition, prepost_tmp, all_of(var_name)) %>%
    mutate(value = as.numeric(.data[[var_name]])) %>%
    group_by(subject, condition, prepost_tmp) %>%
    summarise(
      value = mean(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(value = if_else(is.nan(value), NA_real_, value)) %>%
    pivot_wider(
      names_from = prepost_tmp,
      values_from = value
    ) %>%
    transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    left_join(
      meta_order %>%
        mutate(subject = clean_subject_id(subject)) %>%
        select(subject, order_group),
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
      subject = factor(subject),
      condition = droplevels(condition),
      order_group = droplevels(order_group)
    ) %>%
    droplevels()
}

# Source line 1429: build_c2a_order_dataset_dass
build_c2a_order_dataset_dass <- function(dat_proc, var_name, meta_order) {

  time_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[time_col]])
    ) %>%
    filter(prepost_tmp %in% c("pre", "post")) %>%
    select(subject, condition, prepost_tmp, all_of(var_name)) %>%
    mutate(value = as.numeric(.data[[var_name]])) %>%
    group_by(subject, condition, prepost_tmp) %>%
    summarise(
      value = mean(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(value = if_else(is.nan(value), NA_real_, value)) %>%
    pivot_wider(
      names_from = prepost_tmp,
      values_from = value
    ) %>%
    transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    left_join(
      meta_order %>%
        mutate(subject = clean_subject_id(subject)) %>%
        select(subject, order_group),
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
      subject = factor(subject),
      condition = droplevels(condition),
      order_group = droplevels(order_group)
    ) %>%
    droplevels()
}

# Source line 1486: get_pre_phase_one
get_pre_phase_one <- function() {
  if (length(pre_phase) > 1) return("rs2")
  pre_phase
}

# Source line 1491: get_post_phase_one
get_post_phase_one <- function() {
  if (length(post_phase) > 1) return("rs3")
  post_phase
}

# Source line 1500: build_c2b_day_dataset_hrv
build_c2b_day_dataset_hrv <- function(dat_proc, var_name, meta_day_long) {

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      phase = as.character(phase),
      value = suppressWarnings(as.numeric(.data[[var_name]]))
    ) %>%
    dplyr::filter(phase %in% c("rs2", "rs3")) %>%
    dplyr::group_by(subject, condition, phase) %>%
    dplyr::summarise(
      value = mean(value[is.finite(value)], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      value = dplyr::if_else(is.nan(value), NA_real_, value)
    ) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = value
    ) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition, levels = c("control", "deep")),
      y_pre = .data[["rs2"]],
      y_post = .data[["rs3"]]
    ) %>%
    dplyr::left_join(
      meta_day_long %>%
        dplyr::transmute(
          subject = clean_subject_id(subject),
          condition = factor(condition, levels = c("control", "deep")),
          day = factor(day, levels = c("Day1", "Day2"))
        ),
      by = c("subject", "condition")
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(day),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = stats::relevel(factor(condition, levels = c("control", "deep")), ref = reference_condition),
      day = factor(day, levels = c("Day1", "Day2"))
    ) %>%
    droplevels()
}

# Source line 1556: build_c2b_day_dataset_dass
build_c2b_day_dataset_dass <- function(dat_proc, var_name, meta_day_long) {

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      time = as.character(time),
      value = suppressWarnings(as.numeric(.data[[var_name]]))
    ) %>%
    dplyr::filter(time %in% c(dass_pre_time, dass_post_time)) %>%
    dplyr::group_by(subject, condition, time) %>%
    dplyr::summarise(
      value = mean(value[is.finite(value)], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      value = dplyr::if_else(is.nan(value), NA_real_, value)
    ) %>%
    tidyr::pivot_wider(
      names_from = time,
      values_from = value
    ) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition, levels = c("control", "deep")),
      y_pre = .data[[dass_pre_time]],
      y_post = .data[[dass_post_time]]
    ) %>%
    dplyr::left_join(
      meta_day_long %>%
        dplyr::transmute(
          subject = clean_subject_id(subject),
          condition = factor(condition, levels = c("control", "deep")),
          day = factor(day, levels = c("Day1", "Day2"))
        ),
      by = c("subject", "condition")
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(day),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = stats::relevel(factor(condition, levels = c("control", "deep")), ref = reference_condition),
      day = factor(day, levels = c("Day1", "Day2"))
    ) %>%
    droplevels()
}

# Source line 1612: build_c3a_age_dataset_hrv
build_c3a_age_dataset_hrv <- function(dat_proc, var_name, meta_demo) {

  phase_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[phase_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(subject, condition, prepost_tmp, dplyr::all_of(var_name)) %>%
    dplyr::mutate(value = as.numeric(.data[[var_name]])) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(value = dplyr::if_else(is.nan(value), NA_real_, value)) %>%
    tidyr::pivot_wider(names_from = prepost_tmp, values_from = value) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::left_join(
      meta_demo %>%
        dplyr::mutate(subject = clean_subject_id(subject)) %>%
        dplyr::select(subject, age_years),
      by = "subject"
    ) %>%
    dplyr::mutate(age_years = zscore_nonmissing(age_years)) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(age_years)
    ) %>%
    dplyr::mutate(
      subject = factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 1655: build_c3b_sex_dataset_hrv
build_c3b_sex_dataset_hrv <- function(dat_proc, var_name, meta_demo) {

  phase_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[phase_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(subject, condition, prepost_tmp, dplyr::all_of(var_name)) %>%
    dplyr::mutate(value = as.numeric(.data[[var_name]])) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(value = dplyr::if_else(is.nan(value), NA_real_, value)) %>%
    tidyr::pivot_wider(names_from = prepost_tmp, values_from = value) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::left_join(
      meta_demo %>%
        dplyr::mutate(subject = clean_subject_id(subject)) %>%
        dplyr::select(subject, sex_group),
      by = "subject"
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(sex_group),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    dplyr::mutate(
      subject = factor(subject),
      condition = droplevels(condition),
      sex_group = factor(sex_group, levels = c("female", "male")) %>% droplevels()
    ) %>%
    droplevels()
}

# Source line 1698: build_c3c_bmi_dataset_hrv
build_c3c_bmi_dataset_hrv <- function(dat_proc, var_name, meta_demo) {

  phase_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[phase_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(subject, condition, prepost_tmp, dplyr::all_of(var_name)) %>%
    dplyr::mutate(value = as.numeric(.data[[var_name]])) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(value = dplyr::if_else(is.nan(value), NA_real_, value)) %>%
    tidyr::pivot_wider(names_from = prepost_tmp, values_from = value) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::left_join(
      meta_demo %>%
        dplyr::mutate(subject = clean_subject_id(subject)) %>%
        dplyr::select(subject, bmi_value),
      by = "subject"
    ) %>%
    dplyr::mutate(bmi_value = zscore_nonmissing(bmi_value)) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(bmi_value)
    ) %>%
    dplyr::mutate(
      subject = factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 1741: build_c3a_age_dataset_dass
build_c3a_age_dataset_dass <- function(dat_proc, var_name, meta_demo) {

  time_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[time_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(subject, condition, prepost_tmp, dplyr::all_of(var_name)) %>%
    dplyr::mutate(value = as.numeric(.data[[var_name]])) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(value = dplyr::if_else(is.nan(value), NA_real_, value)) %>%
    tidyr::pivot_wider(names_from = prepost_tmp, values_from = value) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::left_join(
      meta_demo %>%
        dplyr::mutate(subject = clean_subject_id(subject)) %>%
        dplyr::select(subject, age_years),
      by = "subject"
    ) %>%
    dplyr::mutate(age_years = zscore_nonmissing(age_years)) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(age_years)
    ) %>%
    dplyr::mutate(
      subject = factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 1784: build_c3b_sex_dataset_dass
build_c3b_sex_dataset_dass <- function(dat_proc, var_name, meta_demo) {

  time_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[time_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(subject, condition, prepost_tmp, dplyr::all_of(var_name)) %>%
    dplyr::mutate(value = as.numeric(.data[[var_name]])) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(value = dplyr::if_else(is.nan(value), NA_real_, value)) %>%
    tidyr::pivot_wider(names_from = prepost_tmp, values_from = value) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::left_join(
      meta_demo %>%
        dplyr::mutate(subject = clean_subject_id(subject)) %>%
        dplyr::select(subject, sex_group),
      by = "subject"
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      !is.na(sex_group),
      is.finite(y_pre),
      is.finite(y_post)
    ) %>%
    dplyr::mutate(
      subject = factor(subject),
      condition = droplevels(condition),
      sex_group = factor(sex_group, levels = c("female", "male")) %>% droplevels()
    ) %>%
    droplevels()
}

# Source line 1827: build_c3c_bmi_dataset_dass
build_c3c_bmi_dataset_dass <- function(dat_proc, var_name, meta_demo) {

  time_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[time_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(subject, condition, prepost_tmp, dplyr::all_of(var_name)) %>%
    dplyr::mutate(value = as.numeric(.data[[var_name]])) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(value = dplyr::if_else(is.nan(value), NA_real_, value)) %>%
    tidyr::pivot_wider(names_from = prepost_tmp, values_from = value) %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::left_join(
      meta_demo %>%
        dplyr::mutate(subject = clean_subject_id(subject)) %>%
        dplyr::select(subject, bmi_value),
      by = "subject"
    ) %>%
    dplyr::mutate(bmi_value = zscore_nonmissing(bmi_value)) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(bmi_value)
    ) %>%
    dplyr::mutate(
      subject = factor(subject),
      condition = droplevels(condition)
    ) %>%
    droplevels()
}

# Source line 1870: make_delta_data
make_delta_data <- function(df, var_name) {

  prepost_col <- find_prepost_col(df)

  wide_df <- df %>%
    dplyr::mutate(
      prepost_tmp = standardize_prepost_label(.data[[prepost_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(
      subject,
      condition,
      prepost_tmp,
      dplyr::all_of(var_name)
    ) %>%
    dplyr::mutate(
      value = suppressWarnings(as.numeric(.data[[var_name]]))
    ) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(
      value = mean(value[is.finite(value)], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      value = dplyr::if_else(is.nan(value), NA_real_, value)
    ) %>%
    tidyr::pivot_wider(
      names_from = prepost_tmp,
      values_from = value
    )

  wide_df %>%
    dplyr::transmute(
      subject = clean_subject_id(subject),
      condition = stats::relevel(
        factor(as.character(condition), levels = c("control", "deep")),
        ref = reference_condition
      ),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post),
      delta = y_post - y_pre
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post),
      is.finite(delta)
    ) %>%
    dplyr::mutate(subject = as.factor(subject)) %>%
    droplevels()
}

# Source line 1923: make_deltal_data
make_deltal_data <- function(dat_proc, var_name) {

  dat_proc %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      phase = as.character(phase),
      value = suppressWarnings(as.numeric(.data[[var_name]]))
    ) %>%
    dplyr::filter(phase %in% c("rs3", "rs4")) %>%
    dplyr::group_by(subject, condition, phase) %>%
    dplyr::summarise(
      value = mean(value[is.finite(value)], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      value = dplyr::if_else(is.nan(value), NA_real_, value)
    ) %>%
    tidyr::pivot_wider(
      names_from = phase,
      values_from = value
    ) %>%
    dplyr::transmute(
      subject = as.factor(subject),
      condition = stats::relevel(
        factor(condition, levels = c("control", "deep")),
        ref = reference_condition
      ),
      delta = as.numeric(.data[["rs4"]]) - as.numeric(.data[["rs3"]])
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(delta)
    ) %>%
    droplevels()
}

# Source line 1963: prepare_one_variable_raw_spec
prepare_one_variable_raw_spec <- function(raw_df, var_name, default_family = "student") {

  list(
    data = raw_df,
    info = tibble::tibble(
      variable = var_name,
      skew_raw = NA_real_,
      transform_used = "raw_until_outcome_specific_transform",
      suggested_family = NA_character_,
      family_used = default_family,
      transform_applied_to = NA_character_
    )
  )
}

# Source line 1978: build_variable_family_specs_raw
build_variable_family_specs_raw <- function(dat_rs, dat_dass, model_imp_vars, model_dass_vars, out_dir = NULL) {

  specs <- list()
  info_rows <- list()

  for (v in model_imp_vars) {
    if (!v %in% names(dat_rs)) next

    res <- prepare_one_variable_raw_spec(dat_rs, v, default_family = "student")
    specs[[v]] <- res
    info_rows[[v]] <- dplyr::mutate(res$info, source = "HRV")
  }

  for (v in model_dass_vars) {
    if (!v %in% names(dat_dass)) next

    res <- prepare_one_variable_raw_spec(dat_dass, v, default_family = "student")
    specs[[v]] <- res
    info_rows[[v]] <- dplyr::mutate(res$info, source = "DASS")
  }

  ref_tbl <- dplyr::bind_rows(info_rows) %>%
    dplyr::arrange(source, variable)

  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(
      ref_tbl,
      file.path(out_dir, "variable_family_reference_raw.csv"),
      na = ""
    )
  }

  list(specs = specs, table = ref_tbl)
}

# Source line 2014: make_br_delta_data
make_br_delta_data <- function(
    dat_br,
    br_var = "BR_phase_bcpm",
    pre_phases = "rs2",
    post_phases = "rs3"
) {

  pre_df <- dat_br %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      phase = as.character(phase),
      br_value = suppressWarnings(as.numeric(.data[[br_var]]))
    ) %>%
    dplyr::filter(phase %in% pre_phases) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::summarise(
      br_pre = mean(br_value[is.finite(br_value)], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      br_pre = dplyr::if_else(is.nan(br_pre), NA_real_, br_pre)
    )

  post_df <- dat_br %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      phase = as.character(phase),
      br_value = suppressWarnings(as.numeric(.data[[br_var]]))
    ) %>%
    dplyr::filter(phase %in% post_phases) %>%
    dplyr::group_by(subject, condition) %>%
    dplyr::summarise(
      br_post = mean(br_value[is.finite(br_value)], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      br_post = dplyr::if_else(is.nan(br_post), NA_real_, br_post)
    )

  pre_df %>%
    dplyr::inner_join(post_df, by = c("subject", "condition")) %>%
    dplyr::mutate(
      BR_delta = br_post - br_pre,
      BR_delta = zscore_safe(BR_delta)
    ) %>%
    dplyr::select(subject, condition, BR_delta)
}

# Source line 2064: build_hrvbr_delta_dataset
build_hrvbr_delta_dataset <- function(
    dat_outcome,
    dat_br,
    var_name,
    br_var = "BR_phase_bcpm",
    outcome_pre_phase = "rs2",
    outcome_post_phase = "rs3",
    br_pre_phases = "rs2",
    br_post_phases = "rs3",
    condition_keep = NULL
) {

  hrv_df <- make_delta_data(dat_outcome, var_name) %>%
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep"))
    ) %>%
    dplyr::select(subject, condition, delta)

  br_df <- make_br_delta_data(
    dat_br = dat_br,
    br_var = br_var,
    pre_phases = br_pre_phases,
    post_phases = br_post_phases
  )

  out <- hrv_df %>%
    dplyr::inner_join(br_df, by = c("subject", "condition")) %>%
    dplyr::filter(
      is.finite(delta),
      is.finite(BR_delta)
    ) %>%
    dplyr::mutate(
      subject = as.factor(subject),
      condition = stats::relevel(
        factor(condition, levels = c("control", "deep")),
        ref = reference_condition
      )
    )

  if (!is.null(condition_keep)) {
    out <- out %>%
      dplyr::filter(condition == condition_keep) %>%
      dplyr::select(-condition)
  }

  out %>% droplevels()
}

# Source line 2113: get_hrvbr_br_phases
get_hrvbr_br_phases <- function(model_type) {

  if (model_type %in% c(
    "delta_hrvbr_deep_only",
    "delta_hrvbr_control_only",
    "delta_hrvbr"
  )) {
    return(list(
      br_pre_phases = "rs2",
      br_post_phases = "rs3"
    ))
  }

  if (model_type %in% c(
    "deltai_hrvbr",
    "deltai_hrvbr_deep_only",
    "deltai_hrvbr_control_only"
  )) {
    return(list(
      br_pre_phases = "rs2",
      br_post_phases = c("test1", "test2")
    ))
  }

  if (model_type %in% c(
    "deltas_hrvbr_deep_only",
    "deltas_hrvbr_control_only"
  )) {
    return(list(
      br_pre_phases = "rs2",
      br_post_phases = "rs4"
    ))
  }

  stop("No BR phase settings for model_type: ", model_type)
}

# Source line 2150: make_model2_data
make_model2_data <- function(df, var_name) {

  prepost_col <- find_prepost_col(df)

  wide_df <- df %>%
    dplyr::mutate(
      prepost_tmp = standardize_prepost_label(.data[[prepost_col]])
    ) %>%
    dplyr::filter(prepost_tmp %in% c("pre", "post")) %>%
    dplyr::select(
      subject,
      condition,
      prepost_tmp,
      dplyr::all_of(var_name)
    ) %>%
    dplyr::mutate(
      value = as.numeric(.data[[var_name]])
    ) %>%
    dplyr::group_by(subject, condition, prepost_tmp) %>%
    dplyr::summarise(
      value = mean(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      value = dplyr::if_else(is.nan(value), NA_real_, value)
    ) %>%
    tidyr::pivot_wider(
      names_from = prepost_tmp,
      values_from = value
    )

  wide_df %>%
    dplyr::transmute(
      subject = subject,
      condition = factor(condition),
      y_pre = as.numeric(pre),
      y_post = as.numeric(post)
    ) %>%
    dplyr::filter(
      !is.na(subject),
      !is.na(condition),
      is.finite(y_pre),
      is.finite(y_post)
    )
}

# Source line 2199: collect_fixef_mixed_family
collect_fixef_mixed_family <- function(vars, out_dir, prefix_base, var_specs) {
  purrr::map_dfr(vars, function(v) {
    if (is.null(var_specs[[v]])) return(NULL)
    fam <- var_specs[[v]]$info$family_used[[1]]
    prefix <- make_save_prefix(prefix_base, fam)
    f <- file.path(out_dir, paste0("fixef_", prefix, "_", v, ".csv"))

    if (file.exists(f)) {
      readr::read_csv(f, show_col_types = FALSE) %>%
        dplyr::mutate(variable = v, .before = 1)
    } else {
      NULL
    }
  })
}

# Source line 2215: collect_bf_mixed_family
collect_bf_mixed_family <- function(vars, out_dir, prefix_base, var_specs) {
  out <- purrr::map_dfr(vars, function(v) {
    if (is.null(var_specs[[v]])) return(NULL)
    fam <- var_specs[[v]]$info$family_used[[1]]
    prefix <- make_save_prefix(prefix_base, fam)
    f <- file.path(out_dir, paste0("bf_", prefix, "_", v, ".csv"))

    if (file.exists(f)) {
      readr::read_csv(f, show_col_types = FALSE) %>%
        dplyr::mutate(variable = v, .before = 1)
    } else {
      NULL
    }
  })

  if (nrow(out) == 0) {
    out <- tibble::tibble(variable = character(), term = character())
  }

  out
}

# Source line 2239: should_run_variable
should_run_variable <- function(out_dir, prefix_base, var_name, var_specs, overwrite = FALSE) {
  fam <- var_specs[[var_name]]$info$family_used[[1]]
  prefix <- make_save_prefix(prefix_base, fam)
  fixef_file <- file.path(out_dir, paste0("fixef_", prefix, "_", var_name, ".csv"))
  overwrite || !file.exists(fixef_file)
}

# Source line 2253: run_model1_auto

# Audit the validated legacy model1 row-selection behaviour.
# This function records dropped rows but does not alter model data.
audit_model1_legacy_row_loss <- function(
    raw_data,
    transformed_data,
    var_name,
    out_dir
) {
  raw_model <- make_model1_data(
    raw_data,
    var_name
  ) |>
    dplyr::mutate(
      subject = as.character(subject),
      condition = as.character(condition)
    )

  transformed_model <- make_model1_data(
    transformed_data,
    var_name
  ) |>
    dplyr::mutate(
      subject = as.character(subject),
      condition = as.character(condition)
    )

  retained_keys <- transformed_model |>
    dplyr::distinct(subject, condition)

  dropped <- raw_model |>
    dplyr::anti_join(
      retained_keys,
      by = c("subject", "condition")
    ) |>
    dplyr::arrange(subject, condition)

  expected_n <- if (
    identical(var_name, "RSA_pv_phase_s")
  ) {
    2L
  } else {
    0L
  }

  if (nrow(dropped) != expected_n) {
    stop(
      "Unexpected model1 transformation row loss for ",
      var_name,
      ": observed ",
      nrow(dropped),
      ", expected ",
      expected_n,
      ".",
      call. = FALSE
    )
  }

  if (
    identical(var_name, "RSA_pv_phase_s") &&
    !setequal(
      as.character(dropped$condition),
      c("deep", "control")
    )
  ) {
    stop(
      "Unexpected condition distribution among dropped ",
      "model1 RSA observations.",
      call. = FALSE
    )
  }

  audit <- dropped |>
    dplyr::transmute(
      model_type = "model1",
      variable = var_name,
      subject,
      condition,
      y_pre_raw = y_pre,
      y_post_raw = y_post,
      reason = paste0(
        "Non-finite value after validated legacy ",
        "outcome-specific transformation"
      )
    )

  if (nrow(audit) > 0) {
    dir.create(
      out_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    readr::write_csv(
      audit,
      file.path(
        out_dir,
        paste0(
          "audit_model1_transformation_rows_",
          var_name,
          ".csv"
        )
      )
    )

    message(
      "Legacy-compatible model1 row loss | ",
      var_name,
      " | dropped rows = ",
      nrow(audit)
    )
  }

  invisible(audit)
}


run_model1_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("model1", family_name)

    if (!should_run_variable(out_dir, "model1", v, var_specs, overwrite = overwrite)) {
      message("Skipping model1 var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Model 1 (post-on-pre) [", family_name, "]: ", v)

    model_df <- make_model1_data(var_specs[[v]]$data, v)
    audit_model1_legacy_row_loss(
      raw_data = get(
        "dat_rs",
        envir = .GlobalEnv
      ),
      transformed_data = var_specs[[v]]$data,
      var_name = v,
      out_dir = file.path(
        out_dir,
        "audits"
      )
    )

    priors <- get_priors_generic("model1", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 2295: run_model1_deep_only_auto
run_model1_deep_only_auto <- function(vars, out_dir, var_specs, overwrite = FALSE) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("model1_deep_only", family_name)

    message("Model1 Deep-only [", family_name, "]: ", v)

    model_df <- make_model1_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == "deep") %>%
      dplyr::filter(is.finite(y_pre), is.finite(y_post)) %>%
      droplevels()

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid Deep rows.")
      next
    }

    priors <- c(
      prior(normal(0.2, 0.8), class = "b", coef = "y_pre")
    )

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(y_post ~ y_pre + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "y_pre",
      main_plot_term = "y_pre",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 2340: run_delta_deep_only_auto
run_delta_deep_only_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("delta_deep_only", family_name)

    message("Delta Deep-only [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == "deep") %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels()  %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "delta"
      )

    # sd scaling

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid Deep rows.")
      next
    }
    priors <- get_priors_generic("delta_deep_only", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 2390: run_deltai_deep_only_auto
run_deltai_deep_only_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("deltai_deep_only", family_name)

    message("Delta Deep-only [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == "deep") %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "deltai"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid Deep rows.")
      next
    }
    priors <- get_priors_generic("delta_deep_only", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 2438: run_delta_deep_only_dass_auto
run_delta_deep_only_dass_auto <- function(
    vars,
    out_dir,
    var_specs,
    overwrite = FALSE
, prior_setting) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("delta_deep_only_dass", family_name)

    message("Delta Deep-only DASS [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == "deep") %>%
      dplyr::select(-condition) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "delta"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few rows.")
      next
    }

    priors_use <- get_priors_generic(
      model_type = "delta_deep_only_dass",
      family_name = family_name,
      prior_setting = prior_setting
    )

    stopifnot(inherits(priors_use, "brmsprior"))

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors_use,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 2501: run_delta_control_only_auto
run_delta_control_only_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("delta_control_only", family_name)

    message("Delta control-only [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == "control") %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "delta"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid control rows.")
      next
    }
    priors <- get_priors_generic("delta_control_only", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 2549: run_deltai_control_only_auto
run_deltai_control_only_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("deltai_control_only", family_name)

    message("Delta control-only [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == "control") %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "deltai"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid control rows.")
      next
    }
    priors <- get_priors_generic("delta_control_only", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 2597: run_delta_control_only_dass_auto
run_delta_control_only_dass_auto <- function(
    vars,
    out_dir,
    var_specs,
    overwrite = FALSE
, prior_setting) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("delta_control_only_dass", family_name)

    message("Delta control-only DASS [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == "control") %>%
      dplyr::select(-condition) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "delta"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few rows.")
      next
    }

    priors_use <- get_priors_generic(
      model_type = "delta_control_only_dass",
      family_name = family_name,
      prior_setting = prior_setting
    )

    stopifnot(inherits(priors_use, "brmsprior"))

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors_use,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 2659: run_model2_auto
run_model2_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("model2", family_name)

    if (!should_run_variable(out_dir, "model2", v, var_specs, overwrite = overwrite)) {
      message("Skipping model2 var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Model 2 (DASS post-on-pre) [", family_name, "]: ", v)

    model_df <- make_model2_data(var_specs[[v]]$data, v)
    priors <- get_priors_generic("model2", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 2698: run_hrvbr_delta_auto
run_hrvbr_delta_auto <- function(
    vars,
    out_dir,
    var_specs,
    model_type,
    condition_keep = NULL,
    overwrite = FALSE
, prior_setting) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  phases <- get_hrvbr_br_phases(model_type)

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix(model_type, family_name)

    if (!should_run_variable(out_dir, model_type, v, var_specs, overwrite = overwrite)) {
      message("Skipping ", model_type, " var already fit: ", v, " [", family_name, "]")
      next
    }

    message(model_type, " HRV~BR delta model [", family_name, "]: ", v)

    model_df <- build_hrvbr_delta_dataset(
      dat_outcome = var_specs[[v]]$data,
      dat_br = dat_long_raw,
      var_name = v,
      br_var = "BR_phase_bcpm",
      br_pre_phases = phases$br_pre_phases,
      br_post_phases = phases$br_post_phases,
      condition_keep = condition_keep
    )

    model_df <- scale_delta_by_reference_sd(
      model_df = model_df,
      source_df = var_specs[[v]]$data,
      var_name = v,
      model_type = model_type
      ) %>%
      dplyr::filter(is.finite(delta), is.finite(BR_delta)) %>%
      droplevels()

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid rows.")
      next
    }

    priors <- get_priors_generic(
      model_type = model_type,
      family_name = family_name,
      prior_setting = prior_setting
    )

    stopifnot(inherits(priors, "brmsprior"))

    if (is.null(condition_keep)) {
      formula_obj_use <- brms::bf(delta ~ BR_delta + condition + (1 | subject))
      bf_terms_use <- c("conditiondeep","Intercept","BR_delta")
      main_plot_term_use <- "conditiondeep"
      allow_one_condition_use <- FALSE
    } else {
      formula_obj_use <- brms::bf(delta ~ BR_delta + (1 | subject))
      bf_terms_use <- "Intercept"
      main_plot_term_use <- "Intercept"
      allow_one_condition_use <- TRUE
    }

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = formula_obj_use,
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = bf_terms_use,
      main_plot_term = main_plot_term_use,
      allow_fallback = FALSE,
      allow_one_condition = allow_one_condition_use
    )
  }

  fits
}

# Source line 2790: run_delta_auto
run_delta_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("delta", family_name)

    if (!should_run_variable(out_dir, "delta", v, var_specs, overwrite = overwrite)) {
      message("Skipping delta var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Delta model [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "delta"
      )

    priors <- get_priors_generic("delta", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(delta ~ condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 2837: run_deltal_auto
run_deltal_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("deltal", family_name)

    if (!should_run_variable(out_dir, "deltal", v, var_specs, overwrite = overwrite)) {
      message("Skipping deltal var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Deltal rs4-rs3 condition model [", family_name, "]: ", v)

    model_df <- make_deltal_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "deltal"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid rows.")
      next
    }

    priors <- get_priors_generic(
      model_type = "deltal",
      family_name = family_name,
      prior_setting = prior_setting
    )

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 2894: run_deltal_condition_only_auto
run_deltal_condition_only_auto <- function(
    vars,
    out_dir,
    var_specs,
    model_type,
    condition_keep,
    overwrite = FALSE
, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix(model_type, family_name)

    if (!should_run_variable(out_dir, model_type, v, var_specs, overwrite = overwrite)) {
      message("Skipping ", model_type, " var already fit: ", v, " [", family_name, "]")
      next
    }

    message(model_type, " rs4-rs3 [", family_name, "]: ", v)

    model_df <- make_deltal_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == condition_keep) %>%
      dplyr::select(-condition) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "deltal"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid rows.")
      next
    }

    priors <- get_priors_generic(
      model_type = model_type,
      family_name = family_name,
      prior_setting = prior_setting
    )

    stopifnot(inherits(priors, "brmsprior"))

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 2962: run_delta_2_auto
run_delta_2_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("delta_2", family_name)

    if (!should_run_variable(out_dir, "delta_2", v, var_specs, overwrite = overwrite)) {
      message("Skipping delta_2 var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Delta_2 DASS model [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "delta"
      )

    priors <- get_priors_generic("delta_2", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(delta ~ condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3009: run_time2x2_auto
run_time2x2_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("time2x2", family_name)

    if (!should_run_variable(out_dir, "time2x2", v, var_specs, overwrite = overwrite)) {
      message("Skipping time2x2 var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Time2x2 HRV model [", family_name, "]: ", v)

    model_df <- make_time2x2_data(var_specs[[v]]$data, v)
    priors <- get_priors_generic("time2x2", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y ~ time * condition + (1 + time | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "timepost:conditiondeep",
      main_plot_term = "timepost:conditiondeep",
      allow_fallback = TRUE
    )
  }

  fits
}

# Source line 3048: run_time2x2_2_auto
run_time2x2_2_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("time2x2_2", family_name)

    if (!should_run_variable(out_dir, "time2x2_2", v, var_specs, overwrite = overwrite)) {
      message("Skipping time2x2_2 var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Time2x2_2 DASS model [", family_name, "]: ", v)

    model_df <- make_time2x2_data(var_specs[[v]]$data, v)
    priors <- get_priors_generic("time2x2_2", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y ~ time * condition + (1 + time | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "timepost:conditiondeep",
      main_plot_term = "timepost:conditiondeep",
      allow_fallback = TRUE
    )
  }

  fits
}

# Source line 3087: get_h3_moderator_data
get_h3_moderator_data <- function(x) {

  if (x %in% c("model3_h3a", "model3i_h3a")) {
    moderator_var <- h3a_moderator_var
  } else if (x %in% c("model4_h3b", "model4i_h3b")) {
    moderator_var <- h3b_moderator_var
  } else {
    moderator_var <- x
  }

  if (moderator_var %in% names(dat_long_raw)) {
    return(dat_long_raw)
  }

  if (moderator_var %in% names(dat_rs)) {
    return(dat_rs)
  }

  stop("No H3 moderator data found containing variable: ", moderator_var)
}

# Source line 3108: run_h3_auto
run_h3_auto <- function(
    vars,
    out_dir,
    var_specs,
    model_type,
    moderator_var,
    moderator_name,
    prefix_base = NULL,
    h3_post_phase = "rs3",
    overwrite = FALSE
, prior_setting){
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  moderator_data <- get_h3_moderator_data(model_type)

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix(prefix_base, family_name)

    if (!should_run_variable(out_dir, prefix_base, v, var_specs, overwrite = overwrite)) {
      message("Skipping ", model_type, " var already fit: ", v, " [", family_name, "]")
      next
    }

    message(model_type, " H3_4 moderation model [", family_name, "]: ", v)

    model_df <- build_h3_dataset_auto(
      dat_outcome = var_specs[[v]]$data,
      dat_moderator = moderator_data,
      var_name = v,
      moderator_var = moderator_var,
      moderator_name = moderator_name,
      h3_pre_phase = "rs2",
      h3_post_phase = h3_post_phase,
      h3_baseline_phases = c("rs1", "rs2")
    )

    priors <- get_priors_generic(
      model_type = model_type,
      family_name = family_name,
      prior_setting = prior_setting
    )

    interaction_term <- paste0("conditiondeep:", moderator_name)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(
        stats::as.formula(
          paste0("y_post ~ y_pre + condition * ", moderator_name, " + (1 | subject)")
        )
      ),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = interaction_term,
      main_plot_term = interaction_term,
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3179: run_model3_h3a_auto
run_model3_h3a_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  run_h3_auto(
    vars = vars,
    out_dir = out_dir,
    var_specs = var_specs,
    model_type = "model3_h3a",
    moderator_var = h3a_moderator_var,
    moderator_name = h3a_moderator_name,
    prefix_base = "model3_h3a",
    h3_post_phase = "rs3",
    overwrite = overwrite
  , prior_setting = prior_setting)
}

# Source line 3193: run_model3i_h3a_auto
run_model3i_h3a_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  run_h3_auto(
    vars = vars,
    out_dir = out_dir,
    var_specs = var_specs,
    model_type = "model3i_h3a",
    moderator_var = h3a_moderator_var,
    moderator_name = h3a_moderator_name,
    prefix_base = "model3i_h3a",
    h3_post_phase = "rs3",
    overwrite = overwrite
  , prior_setting = prior_setting)
}

# Source line 3207: run_model4_h3b_auto
run_model4_h3b_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  run_h3_auto(
    vars = vars,
    out_dir = out_dir,
    var_specs = var_specs,
    model_type = "model4_h3b",
    moderator_var = h3b_moderator_var,
    moderator_name = h3b_moderator_name,
    prefix_base = "model4_h3b",
    h3_post_phase = "rs3",
    overwrite = overwrite
  , prior_setting = prior_setting)
}

# Source line 3221: run_model4i_h3b_auto
run_model4i_h3b_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  run_h3_auto(
    vars = vars,
    out_dir = out_dir,
    var_specs = var_specs,
    model_type = "model4i_h3b",
    moderator_var = h3b_moderator_var,
    moderator_name = h3b_moderator_name,
    prefix_base = "model4i_h3b",
    h3_post_phase = "rs3",
    overwrite = overwrite
  , prior_setting = prior_setting)
}

# Source line 3235: run_c1a_auto
run_c1a_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c1a", family_name)

    if (!should_run_variable(out_dir, "c1a", v, var_specs, overwrite = overwrite)) {
      message("Skipping c1a var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C1A intervention model [", family_name, "]: ", v)

    model_df <- make_c1_data(var_specs[[v]]$data, v, predictor = "intervention")
    priors <- get_priors_generic("c1a", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + HRV_intervention * condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "HRV_intervention:conditiondeep",
      main_plot_term = "HRV_intervention:conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3274: run_c1b_auto
run_c1b_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c1b", family_name)

    if (!should_run_variable(out_dir, "c1b", v, var_specs, overwrite = overwrite)) {
      message("Skipping c1b var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C1B dose model [", family_name, "]: ", v)

    model_df <- make_c1_data(var_specs[[v]]$data, v, predictor = "dose")
    priors <- get_priors_generic("c1b", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + HRV_dose * condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "HRV_dose:conditiondeep",
      main_plot_term = "HRV_dose:conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3313: run_c2a_hrv_auto
run_c2a_hrv_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c2a_hrv", family_name)

    if (!should_run_variable(out_dir, "c2a_hrv", v, var_specs, overwrite = overwrite)) {
      message("Skipping c2a_hrv var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C2A HRV order model [", family_name, "]: ", v)

    model_df <- build_c2a_order_dataset_hrv(
      dat_proc = var_specs[[v]]$data,
      var_name = v,
      meta_order = meta_order_hrv
    )

    priors <- get_priors_generic(
      "c2a_hrv",
      family_name = family_name,
      prior_setting = prior_setting
    )

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * order_group + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:order_groupDB_first",
      main_plot_term = "conditiondeep:order_groupDB_first",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3360: run_c2b_hrv_auto
run_c2b_hrv_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c2b_hrv", family_name)

    if (!should_run_variable(out_dir, "c2b_hrv", v, var_specs, overwrite = overwrite)) {
      message("Skipping c2b_hrv var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C2B HRV true day model [", family_name, "]: ", v)

    model_df <- build_c2b_day_dataset_hrv(
      dat_proc = var_specs[[v]]$data,
      var_name = v,
      meta_day_long = meta_day_hrv
    )

    priors <- get_priors_generic(
      model_type = "c2b_hrv",
      family_name = family_name,
      prior_setting = prior_setting
    )

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(y_post ~ y_pre + condition * day + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = c(
        "conditiondeep",
        "dayDay2",
        "conditiondeep:dayDay2"
      ),
      main_plot_term = "conditiondeep:dayDay2",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3413: run_c3a_hrv_auto
run_c3a_hrv_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars)); names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next
    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c3a_hrv", family_name)

    if (!should_run_variable(out_dir, "c3a_hrv", v, var_specs, overwrite = overwrite)) {
      message("Skipping c3a_hrv var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C3A HRV age model [", family_name, "]: ", v)

    model_df <- build_c3a_age_dataset_hrv(var_specs[[v]]$data, v, meta_demo_hrv)
    priors <- get_priors_generic("c3a_hrv", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * age_years + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:age_years",
      main_plot_term = "conditiondeep:age_years",
      allow_fallback = FALSE
    )
  }
  fits
}

# Source line 3448: run_c3b_hrv_auto
run_c3b_hrv_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars)); names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next
    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c3b_hrv", family_name)

    if (!should_run_variable(out_dir, "c3b_hrv", v, var_specs, overwrite = overwrite)) {
      message("Skipping c3b_hrv var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C3B HRV sex model [", family_name, "]: ", v)

    model_df <- build_c3b_sex_dataset_hrv(var_specs[[v]]$data, v, meta_demo_hrv)
    priors <- get_priors_generic("c3b_hrv", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * sex_group + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:sex_groupmale",
      main_plot_term = "conditiondeep:sex_groupmale",
      allow_fallback = FALSE
    )
  }
  fits
}

# Source line 3483: run_c3c_hrv_auto
run_c3c_hrv_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars)); names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next
    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c3c_hrv", family_name)

    if (!should_run_variable(out_dir, "c3c_hrv", v, var_specs, overwrite = overwrite)) {
      message("Skipping c3c_hrv var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C3C HRV BMI model [", family_name, "]: ", v)

    model_df <- build_c3c_bmi_dataset_hrv(var_specs[[v]]$data, v, meta_demo_hrv)
    priors <- get_priors_generic("c3c_hrv", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * bmi_value + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:bmi_value",
      main_plot_term = "conditiondeep:bmi_value",
      allow_fallback = FALSE
    )
  }
  fits
}

# Source line 3518: run_c2a_dass_auto
run_c2a_dass_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c2a_dass", family_name)

    if (!should_run_variable(out_dir, "c2a_dass", v, var_specs, overwrite = overwrite)) {
      message("Skipping c2a_dass var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C2A DASS order model [", family_name, "]: ", v)

    model_df <- build_c2a_order_dataset_dass(
      dat_proc = var_specs[[v]]$data,
      var_name = v,
      meta_order = meta_order_dass
    )

    priors <- get_priors_generic(
      "c2a_dass",
      family_name = family_name,
      prior_setting = prior_setting
    )

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * order_group + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:order_groupDB_first",
      main_plot_term = "conditiondeep:order_groupDB_first",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3565: run_c2b_dass_auto
run_c2b_dass_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c2b_dass", family_name)

    if (!should_run_variable(out_dir, "c2b_dass", v, var_specs, overwrite = overwrite)) {
      message("Skipping c2b_dass var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C2B DASS true day model [", family_name, "]: ", v)

    model_df <- build_c2b_day_dataset_dass(
      dat_proc = var_specs[[v]]$data,
      var_name = v,
      meta_day_long = meta_day_dass
    )

    priors <- get_priors_generic(
      model_type = "c2b_dass",
      family_name = family_name,
      prior_setting = prior_setting
    )

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(y_post ~ y_pre + condition * day + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = c(
        "conditiondeep",
        "dayDay2",
        "conditiondeep:dayDay2"
      ),
      main_plot_term = "conditiondeep:dayDay2",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3618: run_c3a_dass_auto
run_c3a_dass_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars)); names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next
    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c3a_dass", family_name)

    if (!should_run_variable(out_dir, "c3a_dass", v, var_specs, overwrite = overwrite)) {
      message("Skipping c3a_dass var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C3A DASS age model [", family_name, "]: ", v)

    model_df <- build_c3a_age_dataset_dass(var_specs[[v]]$data, v, meta_demo_dass)
    priors <- get_priors_generic("c3a_dass", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * age_years + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:age_years",
      main_plot_term = "conditiondeep:age_years",
      allow_fallback = FALSE
    )
  }
  fits
}

# Source line 3653: run_c3b_dass_auto
run_c3b_dass_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars)); names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next
    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c3b_dass", family_name)

    if (!should_run_variable(out_dir, "c3b_dass", v, var_specs, overwrite = overwrite)) {
      message("Skipping c3b_dass var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C3B DASS sex model [", family_name, "]: ", v)

    model_df <- build_c3b_sex_dataset_dass(var_specs[[v]]$data, v, meta_demo_dass)
    priors <- get_priors_generic("c3b_dass", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * sex_group + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:sex_groupmale",
      main_plot_term = "conditiondeep:sex_groupmale",
      allow_fallback = FALSE
    )
  }
  fits
}

# Source line 3688: run_c3c_dass_auto
run_c3c_dass_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fits <- vector("list", length(vars)); names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next
    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("c3c_dass", family_name)

    if (!should_run_variable(out_dir, "c3c_dass", v, var_specs, overwrite = overwrite)) {
      message("Skipping c3c_dass var already fit: ", v, " [", family_name, "]")
      next
    }

    message("C3C DASS BMI model [", family_name, "]: ", v)

    model_df <- build_c3c_bmi_dataset_dass(var_specs[[v]]$data, v, meta_demo_dass)
    priors <- get_priors_generic("c3c_dass", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition * bmi_value + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep:bmi_value",
      main_plot_term = "conditiondeep:bmi_value",
      allow_fallback = FALSE
    )
  }
  fits
}

# Source line 3723: run_model1i_auto
run_model1i_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("model1i", family_name)

    if (!should_run_variable(out_dir, "model1i", v, var_specs, overwrite = overwrite)) {
      message("Skipping model1i var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Model 1i intervention test_avg post-on-pre [", family_name, "]: ", v)

    model_df <- make_model1_data(var_specs[[v]]$data, v)
    priors <- get_priors_generic("model1i", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3762: run_deltai_auto
run_deltai_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("deltai", family_name)

    if (!should_run_variable(out_dir, "deltai", v, var_specs, overwrite = overwrite)) {
      message("Skipping deltai var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Delta i intervention test_avg model [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "deltai"
      )

    priors <- get_priors_generic("deltai", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(delta ~ condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3809: run_model1s_auto
run_model1s_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("model1s", family_name)

    if (!should_run_variable(out_dir, "model1s", v, var_specs, overwrite = overwrite)) {
      message("Skipping model1s var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Model 1s sustained rs4 post-on-pre [", family_name, "]: ", v)

    model_df <- make_model1_data(var_specs[[v]]$data, v)
    priors <- get_priors_generic("model1s", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(y_post ~ y_pre + condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3848: run_deltas_auto
run_deltas_auto <- function(vars, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  for (v in vars) {
    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix("deltas", family_name)

    if (!should_run_variable(out_dir, "deltas", v, var_specs, overwrite = overwrite)) {
      message("Skipping deltas var already fit: ", v, " [", family_name, "]")
      next
    }

    message("Delta s sustained rs4 model [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "deltas"
      )

    priors <- get_priors_generic("deltas", family_name = family_name, prior_setting = prior_setting)

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = bf(delta ~ condition + (1 | subject)),
      priors = priors,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "conditiondeep",
      main_plot_term = "conditiondeep",
      allow_fallback = FALSE
    )
  }

  fits
}

# Source line 3895: run_delta_condition_only_auto
run_delta_condition_only_auto <- function(
    vars,
    out_dir,
    var_specs,
    model_type,
    condition_keep,
    overwrite = FALSE
, prior_setting) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  fits <- vector("list", length(vars))
  names(fits) <- vars

  priors_use <- get_priors_generic(
    model_type = model_type,
    family_name = "gaussian",
    prior_setting = prior_setting
  )

  stopifnot(inherits(priors_use, "brmsprior"))

  for (v in vars) {

    if (is.null(var_specs[[v]])) next

    family_name <- var_specs[[v]]$info$family_used[[1]]
    save_prefix <- make_save_prefix(model_type, family_name)

    if (!should_run_variable(out_dir, model_type, v, var_specs, overwrite = overwrite)) {
      message("Skipping ", model_type, " var already fit: ", v, " [", family_name, "]")
      next
    }

    message(model_type, " [", family_name, "]: ", v)

    model_df <- make_delta_data(var_specs[[v]]$data, v) %>%
      dplyr::filter(condition == condition_keep) %>%
      dplyr::select(-condition) %>%
      dplyr::filter(is.finite(delta)) %>%
      droplevels() %>%
      scale_delta_by_reference_sd(
        source_df = var_specs[[v]]$data,
        var_name = v,
        model_type = "delta"
      )

    if (nrow(model_df) < 5) {
      message("Skipping ", v, ": too few valid rows.")
      next
    }

    priors_use <- get_priors_generic(
      model_type = model_type,
      family_name = family_name,
      prior_setting = prior_setting
    )

    stopifnot(inherits(priors_use, "brmsprior"))

    fits[[v]] <- fit_model_by_family(
      family_name = family_name,
      data = model_df,
      formula_obj = brms::bf(delta ~ 1 + (1 | subject)),
      priors = priors_use,
      var_name = v,
      out_dir = out_dir,
      save_prefix = save_prefix,
      bf_terms = "Intercept",
      main_plot_term = "Intercept",
      allow_fallback = FALSE,
      allow_one_condition = TRUE
    )
  }

  fits
}

# Source line 3977: compute_bf_for_term
compute_bf_for_term <- function(fit, fixef_term) {
  if (is.null(fit) || is.na(fixef_term)) {
    return(tibble(term = character(), bayesf = numeric()))
  }

  bf_obj <- tryCatch(
    bayestestR::bayesfactor_parameters(fit, effects = "fixed"),
    error = function(e) {
      message("Bayes factor computation failed: ", e$message)
      return(NULL)
    }
  )

  if (is.null(bf_obj)) {
    return(tibble(term = character(), bayesf = numeric()))
  }

  bf <- as.data.frame(bf_obj)

  if (!all(c("Parameter", "log_BF") %in% names(bf))) {
    message("Unexpected bayestestR output columns: ", paste(names(bf), collapse = ", "))
    return(tibble(term = character(), bayesf = numeric()))
  }

  target_parameter <- paste0("b_", fixef_term)

  bf %>%
    filter(Parameter == target_parameter) %>%
    transmute(
      term = fixef_term,
      bayesf = exp(log_BF)
    )
}

# Source line 4011: extract_draws_for_term
extract_draws_for_term <- function(fit, fixef_term, variable, label) {
  if (is.null(fit) || is.na(fixef_term)) return(NULL)

  draws <- posterior::as_draws_df(fit)
  draw_term <- paste0("b_", fixef_term)

  if (!(draw_term %in% names(draws))) {
    message("Posterior term not found: ", draw_term, " for ", variable)
    return(NULL)
  }

  tibble(
    variable = variable,
    effect = label,
    draw = draws[[draw_term]]
  )
}

# Source line 4029: extract_within_condition_draws
extract_within_condition_draws <- function(fit, variable) {
  if (is.null(fit)) return(NULL)

  draws <- posterior::as_draws_df(fit)
  time_term <- detect_time_term(fit)
  int_term  <- detect_interaction_term(fit)

  if (is.na(time_term)) return(NULL)

  draw_time <- paste0("b_", time_term)
  if (!(draw_time %in% names(draws))) return(NULL)

  out <- list()

  out[[1]] <- tibble(
    variable = variable,
    effect = "control_pre_to_post",
    draw = draws[[draw_time]]
  )

  if (!is.na(int_term)) {
    draw_int <- paste0("b_", int_term)
    if (draw_int %in% names(draws)) {
      out[[2]] <- tibble(
        variable = variable,
        effect = "deep_pre_to_post",
        draw = draws[[draw_time]] + draws[[draw_int]]
      )

      out[[3]] <- tibble(
        variable = variable,
        effect = "difference_in_change",
        draw = draws[[draw_int]]
      )
    }
  }

  bind_rows(out)
}

# Source line 4069: extract_moderated_condition_draws
extract_moderated_condition_draws <- function(fit, variable, moderator_name) {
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
      effect = paste0("Condition effect @ ", moderator_name, " = -1 SD"),
      draw = draws[[cond_term]] - draws[[int_term]]
    ),
    tibble(
      variable = variable,
      effect = paste0("Condition effect @ ", moderator_name, " = Mean"),
      draw = draws[[cond_term]]
    ),
    tibble(
      variable = variable,
      effect = paste0("Condition effect @ ", moderator_name, " = +1 SD"),
      draw = draws[[cond_term]] + draws[[int_term]]
    ),
    tibble(
      variable = variable,
      effect = paste0("Interaction: condition × ", moderator_name),
      draw = draws[[int_term]]
    )
  )
}

# Source line 4113: save_basic_bayes_plots
save_basic_bayes_plots <- function(fit, var_name, out_dir, prefix, main_term = NULL) {
  if (is.null(fit)) return(invisible(NULL))

  draws <- posterior::as_draws_df(fit)

  trace_terms <- intersect(
    c("b_conditiondeep", "b_y_pre", "b_timepost", "b_timepost:conditiondeep"),
    names(draws)
  )

  if (length(trace_terms) > 0) {
    p_trace <- bayesplot::mcmc_trace(draws, pars = trace_terms)
    ggsave(
      filename = file.path(out_dir, paste0(prefix, "_", var_name, "_trace.png")),
      plot = p_trace,
      width = 8,
      height = 5,
      dpi = 300,
      bg = "white"
    )
  }

  p_ppc <- tryCatch(pp_check(fit), error = function(e) NULL)
  if (!is.null(p_ppc)) {
    ggsave(
      filename = file.path(out_dir, paste0(prefix, "_", var_name, "_ppc.png")),
      plot = p_ppc,
      width = 6,
      height = 4,
      dpi = 300,
      bg = "white"
    )
  }

  if (!is.null(main_term)) {
    draw_term <- paste0("b_", main_term)
    if (draw_term %in% names(draws)) {
      p_post <- bayesplot::mcmc_areas(draws, pars = draw_term, prob = 0.95)
      ggsave(
        filename = file.path(out_dir, paste0(prefix, "_", var_name, "_posterior_mainterm.png")),
        plot = p_post,
        width = 6,
        height = 4,
        dpi = 300,
        bg = "white"
      )
    }
  }
}

# Source line 4163: make_custom_posterior_panel
make_custom_posterior_panel <- function(
    posterior_df,
    out_dir,
    file_prefix,
    title_text,
    subtitle_text
) {
  if (is.null(posterior_df) || nrow(posterior_df) == 0) return(invisible(NULL))

  posterior_df <- posterior_df %>%
    dplyr::mutate(
      variable = factor(variable, levels = rev(model_vars)),
      variable_label = dplyr::recode(as.character(variable), !!!variable_labels)
    )

  label_order <- rev(unname(variable_labels[model_vars]))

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
    width = 10,
    height = 12,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(out_dir, paste0(file_prefix, ".pdf")),
    plot = p,
    width = 10,
    height = 12,
    bg = "white"
  )

  invisible(p)
}

# Source line 4230: fit_gaussian_model
fit_gaussian_model <- function(
    data,
    formula_obj,
    priors,
    var_name,
    out_dir,
    save_prefix,
    bf_terms = NULL,
    main_plot_term = NULL,
    allow_fallback = FALSE,
    allow_one_condition = FALSE
)  {
  if (nrow(data) < 5) {
    message("Skipping ", var_name, ": too few valid rows.")
    return(NULL)
  }

  if ( !isTRUE(allow_one_condition) &&
    "condition" %in% names(data) &&
    dplyr::n_distinct(data$condition) < 2
  ) {
    message("Skipping ", var_name, ": fewer than 2 condition levels.")
    return(NULL)
  }

  if ("subject" %in% names(data) && dplyr::n_distinct(data$subject) < 3) {
    message("Skipping ", var_name, ": too few subjects.")
    return(NULL)
  }

  if (
    !isTRUE(allow_one_condition) &&
    "condition" %in% names(data) &&
    dplyr::n_distinct(data$condition) < 2
  ) {
    message("Skipping ", var_name, ": fewer than 2 condition levels.")
    return(NULL)
  }

  formula_list <- list(formula_obj)

  if (allow_fallback) {
    formula_list <- list(
      bf(y ~ time * condition + (1 + time | subject)),
      bf(y ~ time * condition + (1 + time || subject)),
      bf(y ~ time * condition + (1 | subject))
    )
  }

  fit <- NULL
  used_formula <- NULL

  for (fml in formula_list) {
    fit_try <- tryCatch(
      brm(
        formula = fml,
        data = data,
        family = gaussian(),
        prior = priors,
        chains = n_chains,
        iter = n_iter,
        warmup = n_warmup,
        cores = n_cores,
        seed = seed_val,
        save_pars = save_pars(latent = FALSE),
        sample_prior = "yes",
        control = list(adapt_delta = 0.95, max_treedepth = 12),
        backend = "cmdstanr",
        refresh = 100
      ),
      error = function(e) {
        message("Gaussian model failed for ", var_name, " with formula ", deparse(fml), ": ", e$message)
        return(NULL)
      }
    )

    if (!is.null(fit_try)) {
      fit <- fit_try
      used_formula <- fml
      break
    }
  }

  if (is.null(fit)) return(NULL)

  saveRDS(fit, file.path(out_dir, paste0(save_prefix, "_", var_name, ".rds")), compress = "gzip")

  writeLines(
    paste(deparse(used_formula), collapse = "\n"),
    con = file.path(out_dir, paste0(save_prefix, "_", var_name, "_formula.txt"))
  )

  fixef_df <- as.data.frame(fixef(fit, summary = TRUE)) %>%
    tibble::rownames_to_column("term")
  safe_write_csv(
    fixef_df,
    file.path(out_dir, paste0("fixef_", save_prefix, "_", var_name, ".csv"))
  )

  posterior_summary_df <- posterior_summary(fit) %>%
    as.data.frame() %>%
    tibble::rownames_to_column("parameter")
  safe_write_csv(
    posterior_summary_df,
    file.path(out_dir, paste0("posterior_summary_", save_prefix, "_", var_name, ".csv"))
  )

  if (!is.null(bf_terms) && length(bf_terms) > 0) {
    bf_df <- purrr::map_dfr(bf_terms, ~ compute_bf_for_term(fit, .x))
    safe_write_csv(
      bf_df,
      file.path(out_dir, paste0("bf_", save_prefix, "_", var_name, ".csv"))
    )
  }

  save_basic_bayes_plots(
    fit = fit,
    var_name = var_name,
    out_dir = out_dir,
    prefix = save_prefix,
    main_term = main_plot_term
  )

  fit
}

# Source line 4356: fit_student_model
fit_student_model <- function(
    data,
    formula_obj,
    priors,
    var_name,
    out_dir,
    save_prefix,
    bf_terms = NULL,
    main_plot_term = NULL,
    allow_fallback = FALSE,
    allow_one_condition = FALSE
) {
  if (nrow(data) < 5) {
    message("Skipping ", var_name, ": too few valid rows.")
    return(NULL)
  }

  if (!isTRUE(allow_one_condition) &&
    "condition" %in% names(data) &&
    dplyr::n_distinct(data$condition) < 2
  ) {
    message("Skipping ", var_name, ": fewer than 2 condition levels.")
    return(NULL)
  }

  if ("subject" %in% names(data) && n_distinct(data$subject) < 3) {
    message("Skipping ", var_name, ": too few subjects.")
    return(NULL)
  }

  formula_list <- list(formula_obj)

  if (allow_fallback) {
    formula_list <- list(
      bf(y ~ time * condition + (1 + time | subject)),
      bf(y ~ time * condition + (1 + time || subject)),
      bf(y ~ time * condition + (1 | subject))
    )
  }

  fit <- NULL
  used_formula <- NULL

  for (fml in formula_list) {
    fit_try <- tryCatch(
      brm(
        formula = fml,
        data = data,
        family = student(),
        prior = priors,
        chains = n_chains,
        iter = n_iter,
        warmup = n_warmup,
        cores = n_cores,
        seed = seed_val,
        save_pars = save_pars(latent = FALSE),
        sample_prior = "yes",
        control = list(adapt_delta = 0.95, max_treedepth = 12),
        backend = "cmdstanr",
        refresh = 100
      ),
      error = function(e) {
        message("Model failed for ", var_name, " with formula ", deparse(fml), ": ", e$message)
        return(NULL)
      }
    )

    if (!is.null(fit_try)) {
      fit <- fit_try
      used_formula <- fml
      break
    }
  }

  if (is.null(fit)) return(NULL)

  saveRDS(fit, file.path(out_dir, paste0(save_prefix, "_", var_name, ".rds")), compress = "gzip")

  writeLines(
    paste(deparse(used_formula), collapse = "\n"),
    con = file.path(out_dir, paste0(save_prefix, "_", var_name, "_formula.txt"))
  )

  fixef_df <- as.data.frame(fixef(fit, summary = TRUE)) %>%
    rownames_to_column("term")
  safe_write_csv(fixef_df, file.path(out_dir, paste0("fixef_", save_prefix, "_", var_name, ".csv")))

  posterior_summary_df <- posterior_summary(fit) %>%
    as.data.frame() %>%
    rownames_to_column("parameter")
  safe_write_csv(
    posterior_summary_df,
    file.path(out_dir, paste0("posterior_summary_", save_prefix, "_", var_name, ".csv"))
  )

  if (!is.null(bf_terms) && length(bf_terms) > 0) {
    bf_df <- purrr::map_dfr(bf_terms, ~ compute_bf_for_term(fit, .x))
    safe_write_csv(
      bf_df,
      file.path(out_dir, paste0("bf_", save_prefix, "_", var_name, ".csv"))
    )
  }

  save_basic_bayes_plots(
    fit = fit,
    var_name = var_name,
    out_dir = out_dir,
    prefix = save_prefix,
    main_term = main_plot_term
  )

  fit
}

# Source line 4470: extract_lmem_fixed_effects
extract_lmem_fixed_effects <- function(fit, conf_method = "Wald") {
  out <- tryCatch(
    broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE, conf.method = conf_method),
    error = function(e) NULL
  )

  if (is.null(out)) {
    sm <- summary(fit)$coefficients
    out <- as.data.frame(sm) %>%
      rownames_to_column("term")

    names(out) <- make.names(names(out))

    estimate_col <- names(out)[str_detect(names(out), "^Estimate$|^estimate$")]
    se_col       <- names(out)[str_detect(names(out), "Std\\.Error|std\\.error")]
    stat_col     <- names(out)[str_detect(names(out), "t.value|statistic")]
    p_col        <- names(out)[str_detect(names(out), "Pr\\(>\\|t\\|\\)|p.value")]

    out <- out %>%
      transmute(
        term = term,
        estimate = .data[[estimate_col[1]]],
        std.error = if (length(se_col) > 0) .data[[se_col[1]]] else NA_real_,
        statistic = if (length(stat_col) > 0) .data[[stat_col[1]]] else NA_real_,
        p.value = if (length(p_col) > 0) .data[[p_col[1]]] else NA_real_,
        conf.low = NA_real_,
        conf.high = NA_real_
      )
  }

  out
}

# Source line 4503: extract_lmem_anova
extract_lmem_anova <- function(fit) {
  a <- tryCatch(anova(fit), error = function(e) NULL)
  if (is.null(a)) return(NULL)

  as.data.frame(a) %>%
    rownames_to_column("term")
}

# Source line 4511: extract_lmem_ranef_varcorr
extract_lmem_ranef_varcorr <- function(fit) {
  vc <- tryCatch(as.data.frame(VarCorr(fit)), error = function(e) NULL)
  if (is.null(vc)) return(NULL)
  vc
}

# Source line 4517: save_lmem_diagnostics
save_lmem_diagnostics <- function(fit, var_name, lmem_dir, prefix) {
  res_df <- tibble(
    fitted = fitted(fit),
    resid = resid(fit)
  )

  p_resid <- ggplot(res_df, aes(x = fitted, y = resid)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = 2) +
    labs(
      title = paste0("Residuals vs fitted: ", var_name),
      x = "Fitted values",
      y = "Residuals"
    ) +
    theme_classic(base_size = 12)

  ggsave(
    file.path(lmem_dir, paste0(prefix, "_", var_name, "_residuals_vs_fitted.png")),
    p_resid,
    width = 6,
    height = 4,
    dpi = 300,
    bg = "white"
  )

  qq_df <- tibble(sample = resid(fit))

  p_qq <- ggplot(qq_df, aes(sample = sample)) +
    stat_qq() +
    stat_qq_line() +
    labs(
      title = paste0("Residual QQ plot: ", var_name),
      x = "Theoretical quantiles",
      y = "Sample quantiles"
    ) +
    theme_classic(base_size = 12)

  ggsave(
    file.path(lmem_dir, paste0(prefix, "_", var_name, "_qq.png")),
    p_qq,
    width = 6,
    height = 4,
    dpi = 300,
    bg = "white"
  )
}

# Source line 4564: fit_lmem_model
fit_lmem_model <- function(
    data,
    formula_list,
    var_name,
    out_dir,
    save_prefix
) {
  lmem_dir <- file.path(out_dir, "lmem")
  dir.create(lmem_dir, recursive = TRUE, showWarnings = FALSE)

  if (nrow(data) < 5) {
    message("LMEM skipping ", var_name, ": too few valid rows.")
    return(NULL)
  }

  if ("condition" %in% names(data) && n_distinct(data$condition) < 2) {
    message("LMEM skipping ", var_name, ": fewer than 2 condition levels.")
    return(NULL)
  }

  if ("subject" %in% names(data) && n_distinct(data$subject) < 3) {
    message("LMEM skipping ", var_name, ": too few subjects.")
    return(NULL)
  }

  fit <- NULL
  used_formula <- NULL

  for (fml in formula_list) {
    fit_try <- tryCatch(
      lmerTest::lmer(
        formula = fml,
        data = data,
        REML = FALSE
      ),
      error = function(e) {
        message("LMEM failed for ", var_name, " with formula ", deparse(fml), ": ", e$message)
        return(NULL)
      }
    )

    if (!is.null(fit_try)) {
      fit <- fit_try
      used_formula <- fml
      break
    }
  }

  if (is.null(fit)) return(NULL)

  saveRDS(fit, file.path(lmem_dir, paste0(save_prefix, "_", var_name, "_lmem.rds")), compress='gzip')

  writeLines(
    paste(deparse(used_formula), collapse = "\n"),
    con = file.path(lmem_dir, paste0(save_prefix, "_", var_name, "_lmem_formula.txt"))
  )

  safe_capture_output(
    summary(fit),
    file.path(lmem_dir, paste0(save_prefix, "_", var_name, "_lmem_summary.txt"))
  )

  fixef_df <- extract_lmem_fixed_effects(fit)
  safe_write_csv(
    fixef_df,
    file.path(lmem_dir, paste0("fixef_", save_prefix, "_", var_name, "_lmem.csv"))
  )

  anova_df <- extract_lmem_anova(fit)
  safe_write_csv(
    anova_df,
    file.path(lmem_dir, paste0("anova_", save_prefix, "_", var_name, "_lmem.csv"))
  )

  ranef_df <- extract_lmem_ranef_varcorr(fit)
  safe_write_csv(
    ranef_df,
    file.path(lmem_dir, paste0("varcorr_", save_prefix, "_", var_name, "_lmem.csv"))
  )

  save_lmem_diagnostics(
    fit = fit,
    var_name = var_name,
    lmem_dir = lmem_dir,
    prefix = save_prefix
  )

  fit
}

# Source line 4655: fit_model_by_family
fit_model_by_family <- function(
    family_name = c("student", "gaussian"),
    data,
    formula_obj,
    priors,
    var_name,
    out_dir,
    save_prefix,
    bf_terms = NULL,
    main_plot_term = NULL,
    allow_fallback = FALSE,
    allow_one_condition = FALSE
) {
  family_name <- match.arg(family_name)

  if (family_name == "student") {
    return(
      fit_student_model(
        data = data,
        formula_obj = formula_obj,
        priors = priors,
        var_name = var_name,
        out_dir = out_dir,
        save_prefix = save_prefix,
        bf_terms = bf_terms,
        main_plot_term = main_plot_term,
        allow_fallback = allow_fallback,
        allow_one_condition = allow_one_condition
      )
    )
  }

  if (family_name == "gaussian") {
    return(
      fit_gaussian_model(
        data = data,
        formula_obj = formula_obj,
        priors = priors,
        var_name = var_name,
        out_dir = out_dir,
        save_prefix = save_prefix,
        bf_terms = bf_terms,
        main_plot_term = main_plot_term,
        allow_fallback = allow_fallback,
        allow_one_condition = allow_one_condition
      )
    )
  }
}

# Source line 4705: make_save_prefix
make_save_prefix <- function(prefix_base, family_name = c("student", "gaussian")) {
  family_name <- match.arg(family_name)
  paste0(prefix_base, "_", family_name)
}

# Source line 4714: collect_fixef
collect_fixef <- function(vars, out_dir, prefix) {
  purrr::map_dfr(vars, function(v) {
    f <- file.path(out_dir, paste0("fixef_", prefix, "_", v, ".csv"))
    if (file.exists(f)) {
      read_csv(f, show_col_types = FALSE) %>%
        mutate(variable = v, .before = 1)
    } else {
      NULL
    }
  })
}

# Source line 4726: collect_bf
collect_bf <- function(vars, out_dir, prefix) {
  out <- purrr::map_dfr(vars, function(v) {
    f <- file.path(out_dir, paste0("bf_", prefix, "_", v, ".csv"))
    if (file.exists(f)) {
      read_csv(f, show_col_types = FALSE) %>%
        mutate(variable = v, .before = 1)
    } else {
      NULL
    }
  })

  if (nrow(out) == 0) {
    out <- tibble(
      variable = character(),
      term = character()
    )
  }

  out
}

# Source line 4747: collect_lmem_fixef
collect_lmem_fixef <- function(vars, out_dir, prefix) {
  purrr::map_dfr(vars, function(v) {
    f <- file.path(out_dir, "lmem", paste0("fixef_", prefix, "_", v, "_lmem.csv"))
    if (file.exists(f)) {
      read_csv(f, show_col_types = FALSE) %>%
        mutate(variable = v, .before = 1)
    } else {
      NULL
    }
  })
}

# Source line 4759: collect_lmem_anova
collect_lmem_anova <- function(vars, out_dir, prefix) {
  purrr::map_dfr(vars, function(v) {
    f <- file.path(out_dir, "lmem", paste0("anova_", prefix, "_", v, "_lmem.csv"))
    if (file.exists(f)) {
      read_csv(f, show_col_types = FALSE) %>%
        mutate(variable = v, .before = 1)
    } else {
      NULL
    }
  })
}

# Source line 4771: save_bayes_summary_tables
save_bayes_summary_tables <- function(vars, out_dir, prefix) {
  all_fixef <- collect_fixef(vars, out_dir, prefix)
  all_bf    <- collect_bf(vars, out_dir, prefix)

  if (!is.null(all_fixef) && nrow(all_fixef) > 0) {

    if (!is.null(all_bf) && nrow(all_bf) > 0 &&
        all(c("variable", "term") %in% names(all_bf))) {

      out <- all_fixef %>%
        dplyr::left_join(all_bf, by = c("variable", "term"))

    } else {
      out <- all_fixef
    }

    safe_write_csv(
      out,
      file.path(out_dir, paste0("all_fixef_", prefix, "_summary.csv"))
    )
  }
}

# Source line 4794: save_lmem_summary_tables
save_lmem_summary_tables <- function(vars, out_dir, prefix) {
  all_fixef_lmem <- collect_lmem_fixef(vars, out_dir, prefix)
  all_anova_lmem <- collect_lmem_anova(vars, out_dir, prefix)

  lmem_dir <- file.path(out_dir, "lmem")
  dir.create(lmem_dir, recursive = TRUE, showWarnings = FALSE)

  if (!is.null(all_fixef_lmem) && nrow(all_fixef_lmem) > 0) {
    safe_write_csv(
      all_fixef_lmem,
      file.path(lmem_dir, paste0("all_fixef_", prefix, "_lmem_summary.csv"))
    )
  }

  if (!is.null(all_anova_lmem) && nrow(all_anova_lmem) > 0) {
    safe_write_csv(
      all_anova_lmem,
      file.path(lmem_dir, paste0("all_anova_", prefix, "_lmem_summary.csv"))
    )
  }
}

# Source line 4823: get_priors_generic
get_priors_generic <- function(
    model_type = c("model1", "delta_deep_only", "delta_deep_only_dass","deltai_deep_only",
                   "delta_control_only", "delta_control_only_dass","deltai_control_only",
                   "deltas_deep_only","deltas_control_only",
                   "deltal","deltal_deep_only","deltal_control_only",
                   "delta_hrvbr_deep_only","deltai_hrvbr_deep_only","deltas_hrvbr_deep_only",
                   "delta_hrvbr_control_only","deltai_hrvbr_control_only","deltas_hrvbr_control_only",
                   "deltai_hrvbr","delta_hrvbr",
                   "model1i","model1s",  "delta", "deltai", "deltas", "time2x2",
                   "model2", "delta_2", "time2x2_2",
                   "model3_h3a","model4_h3b",
                   "model3i_h3a","model4i_h3b",
                   "c1a", "c1b",
                   "c2a_hrv","c2a_dass",
                   "c2b_hrv", "c2b_dass",
                   "c3a_hrv", "c3b_hrv", "c3c_hrv",
                   "c3a_dass", "c3b_dass", "c3c_dass"
                   ),
    family_name = c("gaussian", "student"),
    prior_setting = c("default_brms", "skeptical", "narrow", "medium", "wide", "informed", "base")){
  model_type <- match.arg(model_type)
  family_name <- match.arg(family_name)
  prior_setting <- match.arg(prior_setting)

  # default brms priors
  if (prior_setting == "default_brms") {
    return(NULL)
  }

  # -------------------------
  # DELTA HRVBR: deltahrv ~ deltabr + (1 | subject)
  # -------------------------

  if (model_type %in% c("delta_hrvbr_deep_only","deltai_hrvbr_deep_only","deltas_hrvbr_deep_only",
                        "delta_hrvbr_control_only","deltai_hrvbr_control_only","deltas_hrvbr_control_only")) {

    if (prior_setting == "skeptical") {
      return(brms::prior(normal(0, 0.30), class = "b",  coef = "BR_delta"))
    }

    if (prior_setting == "narrow") {
      return(brms::prior(normal(0, 0.10), class = "b",  coef = "BR_delta"))
    }

    if (prior_setting == "medium") {
      return(brms::prior(normal(0, 0.20), class = "b",  coef = "BR_delta"))
    }

    if (prior_setting == "wide") {
      return(brms::prior(normal(0, 0.50), class = "b",  coef = "BR_delta"))
    }

    if (prior_setting == "informed") {
      return(brms::prior(normal(0, 0.15), class = "b",  coef = "BR_delta"))
    }

    if (prior_setting == "base") {
      return(brms::prior(normal(0, 1), class = "b",  coef = "BR_delta"))
    }
  }

  # -------------------------
  # DELTA HRVBR: deltahrv ~ deltabr + (1 | subject)
  # -------------------------

  if (model_type %in% c("deltai_hrvbr", "delta_hrvbr")) {

    if (prior_setting == "skeptical") {
      return(c(brms::prior(normal(0, 0.30), class = "b",  coef = "BR_delta"),
               brms::prior(normal(0, 0.30), class = "b",  coef = "conditiondeep")))
    }

    if (prior_setting == "narrow") {
      return(c(brms::prior(normal(0, 0.10), class = "b",  coef = "BR_delta"),
               brms::prior(normal(0, 0.10), class = "b",  coef = "conditiondeep")))
    }

    if (prior_setting == "medium") {
      return(c(brms::prior(normal(0, 0.20), class = "b",  coef = "BR_delta"),
               brms::prior(normal(0, 0.20), class = "b",  coef = "conditiondeep")))
    }

    if (prior_setting == "wide") {
      return(c(brms::prior(normal(0, 0.50), class = "b",  coef = "BR_delta"),
               brms::prior(normal(0, 0.50), class = "b",  coef = "conditiondeep")))
    }

    if (prior_setting == "informed") {
      return(c(brms::prior(normal(0, 0.15), class = "b",  coef = "BR_delta"),
               brms::prior(normal(0, 0.15), class = "b",  coef = "conditiondeep")))
    }

    if (prior_setting == "base") {
      return(c(brms::prior(normal(0, 1), class = "b",  coef = "BR_delta"),
               brms::prior(normal(0, 1), class = "b",  coef = "conditiondeep")))
    }
  }

  # -------------------------
  # DELTA: delta ~ 1 + (1 | subject)
  # -------------------------
  if (model_type %in% c("delta_deep_only","delta_control_only","delta_deep_only_dass","delta_control_only_dass",
                        "deltas_deep_only","deltas_control_only",
                        "deltai_deep_only","deltai_control_only",
                        "deltal_deep_only","deltal_control_only")) {

    if (prior_setting == "skeptical") {
      return(brms::prior(normal(0, 0.30), class = "Intercept"))
    }

    if (prior_setting == "narrow") {
      return(brms::prior(normal(0, 0.10), class = "Intercept"))
    }

    if (prior_setting == "medium") {
      return(brms::prior(normal(0, 0.20), class = "Intercept"))
    }

    if (prior_setting == "wide") {
      return(brms::prior(normal(0, 0.50), class = "Intercept"))
    }

    if (prior_setting == "informed") {
      return(brms::prior(normal(0, 0.15), class = "Intercept"))
    }

    if (prior_setting == "base") {
      return(brms::prior(normal(0, 1), class = "Intercept"))
    }
  }

  # -------------------------
  # EARLY RETURN: H3A / H3B PRIORS
  # y_post ~ y_pre + condition * BaselineBR/BaselineHR + (1 | subject)
  # -------------------------
  if (model_type %in% c("model3_h3a", "model3i_h3a")) {

    if (prior_setting == "skeptical") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.20), class = "b", coef = "BaselineBR"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep:BaselineBR")
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.10), class = "b", coef =  "BaselineBR"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep:BaselineBR")
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.20), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.30), class = "b", coef = "BaselineBR"),
        prior(normal(0, 0.30), class = "b", coef = "conditiondeep:BaselineBR")
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.50), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.50), class = "b", coef = "BaselineBR"),
        prior(normal(0, 0.50), class = "b", coef = "conditiondeep:BaselineBR")
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        prior(normal(0.1, 0.9), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.15), class = "b", coef =  "BaselineBR"),
        prior(normal(0, 0.15), class = "b", coef = "conditiondeep:BaselineBR")
      ))
    }

    if (prior_setting == "base") {
      return(c(
        prior(normal(0, 1), class = "b", coef = "y_pre"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep"),
        prior(normal(0, 1), class = "b", coef =  "BaselineBR"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep:BaselineBR")
      ))
    }
  }

  if (model_type %in% c("model4_h3b", "model4i_h3b")) {
    if (prior_setting == "skeptical") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.20), class = "b", coef = "BaselineHR"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep:BaselineHR")
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.10), class = "b", coef =  "BaselineHR"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep:BaselineHR")
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.20), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.30), class = "b", coef = "BaselineHR"),
        prior(normal(0, 0.30), class = "b", coef = "conditiondeep:BaselineHR")
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.50), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.50), class = "b", coef = "BaselineHR"),
        prior(normal(0, 0.50), class = "b", coef = "conditiondeep:BaselineHR")
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        prior(normal(0.1, 0.9), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.15), class = "b", coef =  "BaselineHR"),
        prior(normal(0, 0.15), class = "b", coef = "conditiondeep:BaselineHR")
      ))
    }

    if (prior_setting == "base") {
      return(c(
        prior(normal(0, 1), class = "b", coef = "y_pre"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep"),
        prior(normal(0, 1), class = "b", coef =  "BaselineHR"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep:BaselineHR")
      ))
    }
  }


  # -------------------------
  # MODEL 1: y_post ~ y_pre + condition + (1 | subject)
  # -------------------------
  if (model_type %in% c("model1", "model1i", "model1s", "model2")) {

    if (prior_setting == "skeptical") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.20), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.50), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        prior(normal(0.1, 0.9), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "base"){
      return(c(
        prior(normal(0, 1), class = "b", coef = "y_pre"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep")
      ))
    }
  }

  # -------------------------
  # TIME2X2: y ~ time * condition + (1 + time | subject)
  # -------------------------
  if (model_type %in% c("time2x2","time2x2_2")) {

    if (prior_setting == "skeptical") {
      return(c(
        prior(normal(0, 0.20), class = "b", coef = "timepost"),
        prior(normal(0, 0.20), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.20), class = "b", coef = "timepost:conditiondeep")
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        prior(normal(0, 0.10), class = "b", coef = "timepost"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.10), class = "b", coef = "timepost:conditiondeep")
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        prior(normal(0, 0.3), class = "b", coef = "timepost"),
        prior(normal(0, 0.3), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.3), class = "b", coef = "timepost:conditiondeep")
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        prior(normal(0, 0.5), class = "b", coef = "timepost"),
        prior(normal(0, 0.5), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.5), class = "b", coef = "timepost:conditiondeep")
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        prior(normal(0.1, 0.15), class = "b", coef = "timepost"),
        prior(normal(0, 0.15), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.15), class = "b", coef = "timepost:conditiondeep")
      ))
    }
    if (prior_setting == "base") {
      return(c(
        prior(normal(0, 1), class = "b", coef = "timepost"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep"),
        prior(normal(0, 1), class = "b", coef = "timepost:conditiondeep")
      ))
    }

  }

  # -------------------------
  # DELTA: delta ~ condition + (1 | subject)
  # -------------------------
  if (model_type %in% c("delta", "deltai","deltas", "delta_2","deltal")) {

    if (prior_setting == "skeptical") {
      return(c(
        prior(normal(0, 0.2), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        prior(normal(0, 0.3), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        prior(normal(0, 0.5), class = "b", coef = "conditiondeep")
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        prior(normal(0, 0.15), class = "b", coef = "conditiondeep")
      ))
    }
    if (prior_setting == "base") {
      return(c(
        prior(normal(0, 1), class = "b", coef = "conditiondeep")
      ))
    }
  }



  # -------------------------
  # C1A / C1B:
  # y_post ~ y_pre + intervention/dose * condition + (1 | subject)
  # -------------------------
  if (model_type %in% c("c1a", "c1b")) {

    predictor_coef <- if (model_type == "c1a") {
      "HRV_intervention"
    } else {
      "HRV_dose"
    }

    interaction_coef <- if (model_type == "c1a") {
      "HRV_intervention:conditiondeep"
    } else {
      "HRV_dose:conditiondeep"
    }

    if (prior_setting == "skeptical") {
      return(c(
        brms::set_prior("normal(0.2, 0.8)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.20)", class = "b", coef = predictor_coef),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        brms::set_prior("normal(0.5, 0.5)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = predictor_coef),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        brms::set_prior("normal(0.5, 0.5)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = predictor_coef),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        brms::set_prior("normal(0.2, 0.8)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = predictor_coef),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        brms::set_prior("normal(0.1, 0.9)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = predictor_coef),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "base") {
      return(c(
        brms::set_prior("normal(0, 1)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 1)", class = "b", coef = predictor_coef),
        brms::set_prior("normal(0, 1)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 1)", class = "b", coef = interaction_coef)
      ))
    }
  }

  if (model_type %in% c("c2a_hrv", "c2a_dass")) {

    order_coef <- "order_groupDB_first"
    interaction_coef <- "conditiondeep:order_groupDB_first"

    if (prior_setting == "skeptical") {
      return(c(
        brms::set_prior("normal(0.2, 0.8)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = order_coef),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        brms::set_prior("normal(0.5, 0.5)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = order_coef),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        brms::set_prior("normal(0.5, 0.5)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = order_coef),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        brms::set_prior("normal(0.2, 0.8)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = order_coef),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        brms::set_prior("normal(0.1, 0.9)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = order_coef),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "base") {
      return(c(
        brms::set_prior("normal(0, 1)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 1)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 1)", class = "b", coef = order_coef),
        brms::set_prior("normal(0, 1)", class = "b", coef = interaction_coef)
      ))
    }
  }

  # ============================================================
  # C2B TRUE DAY PRIORS
  # y_post ~ y_pre + condition * day + (1 | subject)
  # ============================================================

  if (model_type %in% c("c2b_hrv", "c2b_dass")) {

    if (prior_setting == "skeptical") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.10), class = "b", coef = "dayDay2"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep:dayDay2")
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.10), class = "b", coef = "dayDay2"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep:dayDay2")
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        prior(normal(0.5, 0.5), class = "b", coef = "y_pre"),
        prior(normal(0, 0.20), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.20), class = "b", coef = "dayDay2"),
        prior(normal(0, 0.20), class = "b", coef = "conditiondeep:dayDay2")
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        prior(normal(0.2, 0.8), class = "b", coef = "y_pre"),
        prior(normal(0, 0.50), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.50), class = "b", coef = "dayDay2"),
        prior(normal(0, 0.50), class = "b", coef = "conditiondeep:dayDay2")
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        prior(normal(0.1, 0.9), class = "b", coef = "y_pre"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep"),
        prior(normal(0, 0.10), class = "b", coef = "dayDay2"),
        prior(normal(0, 0.10), class = "b", coef = "conditiondeep:dayDay2")
      ))
    }

    if (prior_setting == "base") {
      return(c(
        prior(normal(0, 1), class = "b", coef = "y_pre"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep"),
        prior(normal(0, 1), class = "b", coef = "dayDay2"),
        prior(normal(0, 1), class = "b", coef = "conditiondeep:dayDay2")
      ))
    }
  }

  if (model_type %in% c("c3a_hrv", "c3a_dass", "c3b_hrv", "c3b_dass", "c3c_hrv", "c3c_dass")) {

    moderator_coef <- dplyr::case_when(
      model_type %in% c("c3a_hrv", "c3a_dass") ~ "age_years",
      model_type %in% c("c3b_hrv", "c3b_dass") ~ "sex_groupmale",
      model_type %in% c("c3c_hrv", "c3c_dass") ~ "bmi_value"
    )

    interaction_coef <- dplyr::case_when(
      model_type %in% c("c3a_hrv", "c3a_dass") ~ "conditiondeep:age_years",
      model_type %in% c("c3b_hrv", "c3b_dass") ~ "conditiondeep:sex_groupmale",
      model_type %in% c("c3c_hrv", "c3c_dass") ~ "conditiondeep:bmi_value"
    )

    if (prior_setting == "skeptical") {
      return(c(
        brms::set_prior("normal(0.2, 0.8)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = moderator_coef),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "narrow") {
      return(c(
        brms::set_prior("normal(0.5, 0.5)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = moderator_coef),
        brms::set_prior("normal(0, 0.10)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "medium") {
      return(c(
        brms::set_prior("normal(0.5, 0.5)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = moderator_coef),
        brms::set_prior("normal(0, 0.30)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "wide") {
      return(c(
        brms::set_prior("normal(0.2, 0.8)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = moderator_coef),
        brms::set_prior("normal(0, 0.50)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "informed") {
      return(c(
        brms::set_prior("normal(0.1, 0.9)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = moderator_coef),
        brms::set_prior("normal(0, 0.15)", class = "b", coef = interaction_coef)
      ))
    }

    if (prior_setting == "base") {
      return(c(
        brms::set_prior("normal(0, 1)", class = "b", coef = "y_pre"),
        brms::set_prior("normal(0, 1)", class = "b", coef = "conditiondeep"),
        brms::set_prior("normal(0, 1)", class = "b", coef = moderator_coef),
        brms::set_prior("normal(0, 1)", class = "b", coef = interaction_coef)
      ))
    }
  }

  NULL
}

# Source line 5588: get_vars_for_model
get_vars_for_model <- function(model_type) {
  if (model_type %in% c( "delta_control_only_dass", "delta_deep_only_dass", "model2", "delta_2", "time2x2_2","c2a_dass","c2b_dass","c3a_dass", "c3b_dass", "c3c_dass")) {
    return(model_dass_vars)
  } else {
    return(model_vars)
  }
}

# Source line 5599: relabel_sensitivity_variables
relabel_sensitivity_variables <- function(df) {
  df %>%
    dplyr::mutate(
      variable = dplyr::recode(
        variable,
        depression_score = "depression",
        anxiety_score = "anxiety",
        stress_score = "stress",
        .default = variable
      )
    )
}

# Source line 5615: describe_priors_generic
describe_priors_generic <- function(model_type, family_name, prior_setting) {
  pri_obj <- get_priors_generic(
    model_type = model_type,
    family_name = family_name,
    prior_setting = prior_setting
  )

  if (is.null(pri_obj)) {
    return(list(
      family = family_name,
      coefficients = "default brms priors"
    ))
  }

  pri_df <- as.data.frame(pri_obj)

  if (!all(c("prior", "class", "coef") %in% names(pri_df))) {
    return(list(
      family = family_name,
      coefficients = "custom priors (could not parse automatically)"
    ))
  }

  coef_df <- pri_df %>%
    dplyr::filter(class == "b") %>%
    dplyr::mutate(
      coef_label = dplyr::if_else(is.na(coef) | coef == "", "(all b terms)", coef),
      prior_text = paste0(coef_label, ": ", prior)
    )

  coef_text <- if (nrow(coef_df) > 0) {
    paste(coef_df$prior_text, collapse = "; ")
  } else {
    "no explicit coefficient priors"
  }

  list(
    family = family_name,
    coefficients = coef_text
  )
}

# Source line 5661: normalize_b_parameter
normalize_b_parameter <- function(x) {
  x <- as.character(x)
  ifelse(grepl("^b_", x), x, paste0("b_", x))
}

# Source line 5666: strip_b_parameter
strip_b_parameter <- function(x) {
  sub("^b_", "", as.character(x))
}

# Source line 5670: safe_file_token
safe_file_token <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
}

# Source line 5674: build_rope_range
build_rope_range <- function(rope_upper, coef_names) {
  if (is.null(rope_upper)) return(NULL)

  if (is.numeric(rope_upper) && length(rope_upper) == 1 && is.null(names(rope_upper))) {
    return(c(-abs(rope_upper), abs(rope_upper)))
  }

  if (is.numeric(rope_upper) && !is.null(names(rope_upper))) {
    out <- lapply(seq_along(rope_upper), function(i) {
      c(-abs(as.numeric(rope_upper[[i]])), abs(as.numeric(rope_upper[[i]])))
    })
    names(out) <- normalize_b_parameter(names(rope_upper))
    out <- out[names(out) %in% coef_names]
    return(out)
  }

  if (is.list(rope_upper)) {
    out <- lapply(rope_upper, function(z) {
      z <- as.numeric(z)
      if (length(z) == 1) c(-abs(z), abs(z)) else sort(z[1:2])
    })
    names(out) <- normalize_b_parameter(names(rope_upper))
    out <- out[names(out) %in% coef_names]
    return(out)
  }

  NULL
}

# Source line 5703: get_parameter_rope_range
get_parameter_rope_range <- function(rope_upper, parameter) {
  if (is.null(rope_upper)) return(c(NA_real_, NA_real_))

  parameter <- normalize_b_parameter(parameter)

  if (is.numeric(rope_upper) && length(rope_upper) == 1 && is.null(names(rope_upper))) {
    return(c(-abs(rope_upper), abs(rope_upper)))
  }

  if (is.numeric(rope_upper) && !is.null(names(rope_upper))) {
    rn <- normalize_b_parameter(names(rope_upper))
    idx <- match(parameter, rn)
    if (!is.na(idx)) {
      z <- as.numeric(rope_upper[[idx]])
      return(c(-abs(z), abs(z)))
    }
  }

  if (is.list(rope_upper)) {
    rn <- normalize_b_parameter(names(rope_upper))
    idx <- match(parameter, rn)
    if (!is.na(idx)) {
      z <- as.numeric(rope_upper[[idx]])
      if (length(z) == 1) return(c(-abs(z), abs(z)))
      return(sort(z[1:2]))
    }
  }

  c(NA_real_, NA_real_)
}

# Source line 5738: save_rope_graphics
save_rope_graphics <- function(
    fit,
    var_name,
    out_dir,
    save_prefix,
    parameters = NULL,
    rope_upper = 0.10
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # optional pretty names
  var_name_plot <- if (exists("model_vars_fignames") && var_name %in% names(model_vars_fignames)) {
    model_vars_fignames[[var_name]]
  } else {
    var_name
  }

  draws_df <- posterior::as_draws_df(fit) %>%
    as.data.frame()

  coef_names <- names(draws_df)[grepl("^b_", names(draws_df))]

  if (!is.null(parameters)) {
    coef_names <- intersect(coef_names, normalize_b_parameter(parameters))
  }

  if (length(coef_names) == 0) return(invisible(NULL))

  draws_long <- draws_df %>%
    dplyr::select(dplyr::all_of(coef_names)) %>%
    dplyr::mutate(.draw = dplyr::row_number()) %>%
    tidyr::pivot_longer(
      cols = -.draw,
      names_to = "Model_parameter",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      hypothesis_parameter = strip_b_parameter(Model_parameter),
      hypothesis_parameter = dplyr::if_else(
        hypothesis_parameter %in% names(model_vars_fignames),
        unname(model_vars_fignames[hypothesis_parameter]),
        hypothesis_parameter
      )
    )

  rope_tbl <- tibble::tibble(
    Model_parameter = coef_names
  ) %>%
    dplyr::mutate(
      hypothesis_parameter = strip_b_parameter(Model_parameter),
      hypothesis_parameter = dplyr::if_else(
        hypothesis_parameter %in% names(model_vars_fignames),
        unname(model_vars_fignames[hypothesis_parameter]),
        hypothesis_parameter
      ),
      rope_range = purrr::map(Model_parameter, ~ get_parameter_rope_range(rope_upper, .x)),
      ROPE_low = purrr::map_dbl(rope_range, 1),
      ROPE_high = purrr::map_dbl(rope_range, 2)
    ) %>%
    dplyr::select(-rope_range)

  p <- ggplot(draws_long, aes(x = value)) +
    geom_rect(
      data = rope_tbl,
      aes(xmin = ROPE_low, xmax = ROPE_high, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      fill = "#D4A017",
      alpha = 0.20
    ) +
    geom_density(linewidth = 1.1, na.rm = TRUE, color = "black") +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.8) +
    facet_wrap(~ hypothesis_parameter, scales = "free") +
    scale_x_continuous(
      limits = function(x) {
        range(c(x, -rope_upper, rope_upper), na.rm = TRUE)
      },
      breaks = function(x) {
        base_breaks <- pretty(x, n = 5)
        out <- sort(unique(c(base_breaks, -rope_upper, 0, rope_upper)))
        out[out >= x[1] & out <= x[2]]
      },
      labels = function(x) {
        labs <- dplyr::case_when(
          abs(x + rope_upper) < 1e-8 ~ sprintf("%.2f", -rope_upper),
          abs(x - rope_upper) < 1e-8 ~ sprintf("%.2f", rope_upper),
          abs(x) < 1e-8              ~ "0.00",
          TRUE                       ~ formatC(x, format = "f", digits = 2)
        )

        labs[abs(x + rope_upper) < 1e-8] <- paste0(
          "<span style='color:#8C6B00'><b>",
          labs[abs(x + rope_upper) < 1e-8],
          "</b></span>"
        )

        labs[abs(x - rope_upper) < 1e-8] <- paste0(
          "<span style='color:#8C6B00'><b>",
          labs[abs(x - rope_upper) < 1e-8],
          "</b></span>"
        )

        labs
      }
    ) +
    labs(
      title = var_name_plot,
      subtitle = "Posterior effect estimate with predefined ROPE",
      x = "Posterior effect estimate",
      y = "Density"
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = ggtext::element_markdown(face = "bold", size = 24),
      plot.subtitle = element_text(size = 16),
      strip.text = element_text(face = "bold", size = 14),
      axis.title = element_text(size = 16),
      axis.text.y = element_text(size = 12),
      axis.text.x = ggtext::element_markdown(size = 12),
      plot.margin = margin(20, 20, 20, 20)
    )

  ggsave(
    filename = file.path(
      out_dir,
      paste0("rope_", safe_file_token(save_prefix), "_", safe_file_token(var_name), ".png")
    ),
    plot = p,
    width = 7,
    height = 4.8,
    dpi = 300,
    bg = "white"
  )

  invisible(p)
}

# Source line 5878: interpret_fit
interpret_fit <- function(
    fit,
    rope_upper = 0.10,
    parameters = NULL,
    complete_verbal_description = TRUE,
    skip_rope_bf = FALSE,
    compute_model_fit = FALSE,
    save_rope_plot = FALSE,
    out_dir = NULL,
    var_name = NULL,
    save_prefix = NULL
) {

  draws_df <- posterior::as_draws_df(fit) %>%
    as.data.frame()

  coef_names <- names(draws_df)[grepl("^b_", names(draws_df))]

  if (!is.null(parameters)) {
    coef_names <- intersect(coef_names, normalize_b_parameter(parameters))
  }

  rope_range <- build_rope_range(rope_upper, coef_names)

  dp <- tryCatch(
    bayestestR::describe_posterior(
      fit,
      effects = "fixed",
      centrality = "MAP", # mode
      ci_method = "hdi",
      test = "all",
      rope_range = rope_range
    ),
    error = function(e) {
      message("describe_posterior failed: ", e$message)
      NULL
    }
  )

  if (is.null(dp)) return(NULL)

  dp <- as.data.frame(dp)

  # Retain the existing output-column name used throughout the pipeline.
  if ("MAP" %in% names(dp)) {
    names(dp)[names(dp) == "MAP"] <- "Mode"
  }

  if (!"Parameter" %in% names(dp)) {
    stop("describe_posterior output has no Parameter column.")
  }

  if (!is.null(parameters)) {
    dp <- dp %>%
      dplyr::filter(Parameter %in% normalize_b_parameter(parameters))
  }

  numeric_cols_needed <- c(
    "Mode", "CI_low", "CI_high", "pd", "ROPE_Percentage",
    "p_ROPE", "ROPE_low", "ROPE_high", "log_BF"
  )

  for (nm in numeric_cols_needed) {
    if (!nm %in% names(dp)) dp[[nm]] <- NA_real_
  }

  char_cols_needed <- c("ROPE_Equivalence")
  for (nm in char_cols_needed) {
    if (!nm %in% names(dp)) dp[[nm]] <- NA_character_
  }

  summary_df <- dp %>%
    dplyr::mutate(
      Model_parameter = Parameter,
      hypothesis_parameter = strip_b_parameter(Parameter),
      p_value_pd = dplyr::if_else(
        is.na(pd),
        NA_real_,
        bayestestR::pd_to_p(pd)
      ),
      ROPE_Percentage = dplyr::if_else(
        !is.na(ROPE_Percentage) & ROPE_Percentage > 1,
        ROPE_Percentage / 100,
        ROPE_Percentage
      ),
      bf_against_null = dplyr::if_else(
        is.na(log_BF),
        NA_real_,
        exp(log_BF)
      ),
      bf_for_null = dplyr::if_else(
        is.na(bf_against_null) | bf_against_null == 0,
        NA_real_,
        1 / bf_against_null
      )
    )

  if (!is.null(rope_upper)) {
    rb <- lapply(
      summary_df$Model_parameter,
      function(z) get_parameter_rope_range(rope_upper, z)
    )

    rb_low <- vapply(rb, function(z) z[1], numeric(1))
    rb_high <- vapply(rb, function(z) z[2], numeric(1))

    summary_df$ROPE_low <- ifelse(is.na(summary_df$ROPE_low), rb_low, summary_df$ROPE_low)
    summary_df$ROPE_high <- ifelse(is.na(summary_df$ROPE_high), rb_high, summary_df$ROPE_high)
  }

  if (!skip_rope_bf && !is.null(rope_range)) {

    bf_rope_df <- purrr::map_dfr(summary_df$Model_parameter, function(par) {

      current_range <- get_parameter_rope_range(rope_upper, par)

      if (any(is.na(current_range))) {
        return(tibble::tibble(
          Model_parameter = par,
          rope_outside = NA_real_,
          rope_bf_error = "Missing ROPE range"
        ))
      }

      out <- tryCatch(
        bayestestR::bayesfactor_parameters(
          fit,
          null = current_range,
          effects = "fixed",
          parameters = par
        ),
        error = function(e) {
          message("ROPE BF failed for ", par, ": ", e$message)
          return(NULL)
        }
      )

      if (is.null(out)) {
        return(tibble::tibble(
          Model_parameter = par,
          rope_outside = NA_real_,
          rope_bf_error = "bayesfactor_parameters returned NULL"
        ))
      }

      out_df <- as.data.frame(out)

      if (nrow(out_df) == 0) {
        return(tibble::tibble(
          Model_parameter = par,
          rope_outside = NA_real_,
          rope_bf_error = "bayesfactor_parameters returned zero rows"
        ))
      }

      if (!"log_BF" %in% names(out_df)) {
        return(tibble::tibble(
          Model_parameter = par,
          rope_outside = NA_real_,
          rope_bf_error = "No log_BF column returned"
        ))
      }

      tibble::tibble(
        Model_parameter = par,
        rope_outside = exp(as.numeric(out_df$log_BF[1])),
        rope_bf_error = NA_character_
      )
    })

    if (!"Model_parameter" %in% names(bf_rope_df)) {
      bf_rope_df <- tibble::tibble(
        Model_parameter = summary_df$Model_parameter,
        rope_outside = NA_real_,
        rope_bf_error = "bf_rope_df lost Model_parameter column"
      )
    }

    summary_df <- summary_df %>%
      dplyr::left_join(bf_rope_df, by = "Model_parameter") %>%
      dplyr::mutate(
        rope_inside = dplyr::if_else(
          is.na(rope_outside) | rope_outside == 0,
          NA_real_,
          1 / rope_outside
        )
      )

  } else {

    summary_df <- summary_df %>%
      dplyr::mutate(
        rope_outside = NA_real_,
        rope_inside = NA_real_,
        rope_bf_error = NA_character_
      )
  }

  summary_df <- summary_df %>%
    dplyr::mutate(
      interpretation_for_alternative = dplyr::if_else(
        is.na(bf_against_null),
        NA_character_,
        as.character(effectsize::interpret_bf(bf_against_null))
      ),
      interpretation_for_null = dplyr::if_else(
        is.na(bf_for_null),
        NA_character_,
        as.character(effectsize::interpret_bf(bf_for_null))
      ),
      interpretation_outside = dplyr::if_else(
        is.na(rope_outside),
        NA_character_,
        as.character(effectsize::interpret_bf(rope_outside))
      ),
      interpretation_inside = dplyr::if_else(
        is.na(rope_inside),
        NA_character_,
        as.character(effectsize::interpret_bf(rope_inside))
      ),
      rope_local_fdr = ROPE_Percentage,
      rope_discovery_score = 1 - ROPE_Percentage,
      rope_decision = dplyr::case_when(
        is.na(ROPE_Percentage) ~ NA_character_,
        ROPE_Percentage <= 0.025 ~ "outside_ROPE",
        ROPE_Percentage >= 0.975 ~ "inside_ROPE",
        TRUE ~ "undecided"
      )
    )

  fix_sum <- tryCatch(
    {
      x <- as.data.frame(summary(fit)$fixed)
      x$hypothesis_parameter <- rownames(x)
      x %>%
        dplyr::select(
          hypothesis_parameter,
          dplyr::any_of(c("Rhat", "Bulk_ESS", "Tail_ESS"))
        )
    },
    error = function(e) NULL
  )

  if (!is.null(fix_sum)) {
    summary_df <- summary_df %>%
      dplyr::left_join(fix_sum, by = "hypothesis_parameter")
  }

  prior_df <- tryCatch(
    {
      prior_summary(fit) %>%
        as.data.frame() %>%
        dplyr::mutate(prior = dplyr::if_else(prior == "", NA_character_, prior)) %>%
        tidyr::fill(prior, .direction = "down")
    },
    error = function(e) NULL
  )

  if (!is.null(prior_df) && nrow(prior_df) > 0) {
    intercept_prior <- prior_df %>%
      dplyr::filter(class == "Intercept") %>%
      dplyr::pull(prior)

    other_priors <- prior_df %>%
      dplyr::filter(class == "b")

    summary_df <- summary_df %>%
      dplyr::left_join(
        other_priors %>% dplyr::select(coef, prior),
        by = c("hypothesis_parameter" = "coef")
      ) %>%
      dplyr::mutate(
        prior_info = dplyr::case_when(
          hypothesis_parameter == "Intercept" & length(intercept_prior) > 0 ~ intercept_prior[1],
          TRUE ~ prior
        )
      ) %>%
      dplyr::select(-prior)
  }

  hdi_res <- tryCatch(
    bayestestR::hdi(fit, ci = c(0.5, 0.75, 0.89, 0.95)),
    error = function(e) NULL
  )

  si_res <- tryCatch(
    bayestestR::si(fit, BF = c(1, 3, 10)),
    error = function(e) NULL
  )

  verbal_description <- NULL

  if (complete_verbal_description) {
    verbal_texts <- summary_df %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        text = paste0(
          "The coefficient for ", hypothesis_parameter,
          " has a posterior mode of ", round(Mode, 3),
          " and a 95% HDI of [", round(CI_low, 3), ", ", round(CI_high, 3), "]. ",
          "The probability of direction is ", round(pd * 100, 3), "%. ",
          "The posterior probability inside the ROPE [",
          round(ROPE_low, 3), ", ", round(ROPE_high, 3),
          "] is ", round(ROPE_Percentage * 100, 3), "%."
        )
      ) %>%
      dplyr::ungroup() %>%
      dplyr::select(hypothesis_parameter, text)

    verbal_description <- setNames(
      as.list(verbal_texts$text),
      verbal_texts$hypothesis_parameter
    )
  }

  loo_fit <- NULL
  waic_fit <- NULL
  bR2 <- NULL

  if (compute_model_fit) {
    loo_fit <- tryCatch(loo(fit), error = function(e) NULL)
    waic_fit <- tryCatch(waic(fit), error = function(e) NULL)
    bR2 <- tryCatch(bayes_R2(fit), error = function(e) NULL)
  }

  posterior_samples <- tryCatch(
    as.matrix(fit, pars = "^b_"),
    error = function(e) NULL
  )

  if (!is.null(posterior_samples) && ncol(posterior_samples) > 1) {
    cor_matrix <- cor(posterior_samples)
    abs_cor <- abs(cor_matrix)
    diag(abs_cor) <- NA
    max_abs_corr <- max(abs_cor, na.rm = TRUE)
    eigen_values <- eigen(cor_matrix)$values
    condition_index <- sqrt(max(eigen_values) / min(eigen_values))
  } else {
    max_abs_corr <- NA_real_
    condition_index <- NA_real_
  }

  model_info <- list(
    family = fit$family$family,
    n_obs = nrow(fit$data),
    max_abs_corr = max_abs_corr,
    condition_index = condition_index
  )

  if (!is.null(loo_fit)) {
    model_info$looic <- loo_fit$estimates["looic", "Estimate"]
    model_info$p_loo <- loo_fit$estimates["p_loo", "Estimate"]
  }

  if (!is.null(waic_fit)) {
    model_info$waic <- waic_fit$estimates["waic", "Estimate"]
    model_info$p_waic <- waic_fit$estimates["p_waic", "Estimate"]
  }

  if (!is.null(bR2)) {
    model_info$bR2 <- bR2["R2", "Estimate"]
  }

  if (
    isTRUE(save_rope_plot) &&
    !is.null(out_dir) &&
    !is.null(var_name) &&
    !is.null(save_prefix)
  ) {
    save_rope_graphics(
      fit = fit,
      var_name = var_name,
      out_dir = out_dir,
      save_prefix = save_prefix,
      parameters = parameters,
      rope_upper = rope_upper
    )
  }

  list(
    describe_posterior = dp,
    hdi = hdi_res,
    support_intervals = si_res,
    summary_df = summary_df,
    verbal_description = verbal_description,
    model_info = model_info,
    loo_fit = loo_fit,
    waic_fit = waic_fit,
    bR2 = bR2
  )
}

# Source line 6270: bayes_fdr_group
bayes_fdr_group <- function(
    group_block,
    coef = NULL,
    coef_col = c("hypothesis_parameter", "Model_parameter", "param", "term"),
    q = 0.05,
    lfdr_col = "ROPE_Percentage",
    exclude_intercept = FALSE
) {
  coef_col <- match.arg(coef_col)

  if (is.data.frame(group_block)) {
    df <- group_block
  } else if (is.list(group_block) && !is.null(group_block$summaries)) {
    sums <- group_block$summaries
    df <- do.call(rbind, lapply(seq_along(sums), function(i) {
      x <- sums[[i]]
      x$model_index <- i
      x
    }))
  } else {
    stop("group_block must be either a data frame or a list with element $summaries.")
  }

  if (!coef_col %in% names(df)) {
    stop("Column not found in FDR input: ", coef_col)
  }

  if (!lfdr_col %in% names(df)) {
    stop("lfdr_col not found in FDR input: ", lfdr_col)
  }

  if (exclude_intercept && "hypothesis_parameter" %in% names(df)) {
    df <- df[df$hypothesis_parameter != "Intercept", , drop = FALSE]
  }

  if (!is.null(coef)) {
    coef_use <- if (coef_col == "Model_parameter") {
      normalize_b_parameter(coef)
    } else {
      strip_b_parameter(coef)
    }

    df <- df[df[[coef_col]] %in% coef_use, , drop = FALSE]
  }

  if (nrow(df) == 0) {
    return(list(
      q = q,
      n_tested = 0,
      n_discoveries = 0,
      lfdr_cutoff = NA_real_,
      results = df
    ))
  }

  df$lfdr <- suppressWarnings(as.numeric(df[[lfdr_col]]))

  if (all(is.na(df$lfdr))) {
    df$rank <- NA_integer_
    df$cum_fdr <- NA_real_
    df$discover <- FALSE

    return(list(
      q = q,
      n_tested = nrow(df),
      n_discoveries = 0,
      lfdr_cutoff = NA_real_,
      results = df
    ))
  }

  if (max(df$lfdr, na.rm = TRUE) > 1) {
    df$lfdr <- df$lfdr / 100
  }

  df <- df[!is.na(df$lfdr), , drop = FALSE]
  df <- df[order(df$lfdr, na.last = TRUE), , drop = FALSE]

  df$rank <- seq_len(nrow(df))
  df$cum_fdr <- cumsum(df$lfdr) / df$rank

  ok <- which(df$cum_fdr <= q)
  k <- if (length(ok) == 0) 0 else max(ok)

  df$discover <- FALSE
  if (k > 0) df$discover[seq_len(k)] <- TRUE

  list(
    q = q,
    n_tested = nrow(df),
    n_discoveries = sum(df$discover),
    lfdr_cutoff = if (k > 0) max(df$lfdr[seq_len(k)], na.rm = TRUE) else NA_real_,
    results = df
  )
}

# Source line 6366: run_model_by_type

get_model_domain <- function(model_type) {
  variables <- get_vars_for_model(model_type)

  if (length(variables) == 0L) {
    stop(
      "No variables registered for model type: ",
      model_type,
      call. = FALSE
    )
  }

  is_hrv <- all(variables %in% model_vars)
  is_dass <- all(variables %in% model_dass_vars)

  if (is_hrv && !is_dass) {
    return("hrv")
  }

  if (is_dass && !is_hrv) {
    return("dass")
  }

  stop(
    "Mixed or unrecognised model domain for ",
    model_type,
    ": ",
    paste(variables, collapse = ", "),
    call. = FALSE
  )
}

get_allowed_priors_for_model <- function(model_type) {
  switch(
    get_model_domain(model_type),
    hrv = c("narrow", "medium", "wide"),
    dass = c("medium", "wide", "base"),
    stop(
      "Unsupported model domain for: ",
      model_type,
      call. = FALSE
    )
  )
}

is_valid_model_prior <- function(
    model_type,
    prior_setting
) {
  prior_setting %in%
    get_allowed_priors_for_model(model_type)
}


run_model_by_type <- function(model_type, out_dir, var_specs, overwrite = FALSE, prior_setting) {
  vars_use <- get_vars_for_model(model_type)

  if (model_type == "delta_deep_only") {
    return(run_delta_deep_only_auto(vars_use, out_dir, var_specs, overwrite, prior_setting = prior_setting))
  }
  if (model_type == "delta_deep_only_dass") {

    return(run_delta_deep_only_dass_auto(vars_use, out_dir, var_specs, overwrite, prior_setting = prior_setting))
  }
  if (model_type == "deltai_deep_only") {

    return(run_deltai_deep_only_auto(vars_use, out_dir, var_specs, overwrite, prior_setting = prior_setting))
  }
  if (model_type == "deltas_deep_only") {
    return(run_delta_condition_only_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "deep", overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "delta_control_only") {
    return(run_delta_control_only_auto(vars_use, out_dir, var_specs, overwrite, prior_setting = prior_setting))
  }
  if (model_type == "delta_control_only_dass") {
    return(run_delta_control_only_dass_auto(vars_use, out_dir, var_specs, overwrite, prior_setting = prior_setting))
  }
  if (model_type == "deltai_control_only") {
    return(run_deltai_control_only_auto(vars_use, out_dir, var_specs, overwrite, prior_setting = prior_setting))
  }
  if (model_type == "deltas_control_only") {
    return(run_delta_condition_only_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "control", overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltal") {
    return(run_deltal_auto(vars_use,out_dir,var_specs,overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltal_deep_only") {
    return(run_deltal_condition_only_auto(vars_use,out_dir,var_specs,model_type,condition_keep = "deep",overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltal_control_only") {
    return(run_deltal_condition_only_auto(vars_use,out_dir,var_specs,model_type,condition_keep = "control",overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "delta_hrvbr_deep_only") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "deep", overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "delta_hrvbr_control_only") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "control", overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltai_hrvbr_deep_only") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "deep", overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltai_hrvbr_control_only") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "control", overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltas_hrvbr_deep_only") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "deep", overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltas_hrvbr_control_only") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = "control", overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "deltai_hrvbr") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = NULL, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "delta_hrvbr") {
    return(run_hrvbr_delta_auto(vars_use, out_dir, var_specs, model_type, condition_keep = NULL, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "model1") {
    return(run_model1_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "model2") {
    return(run_model2_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "delta") {
    return(run_delta_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "model1i") {
    return(run_model1i_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "deltai") {
    return(run_deltai_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "model1s") {
    return(run_model1s_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "deltas") {
    return(run_deltas_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "delta_2") {
    return(run_delta_2_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "time2x2") {
    return(run_time2x2_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "time2x2_2") {
    return(run_time2x2_2_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "model3_h3a") {
    return(run_model3_h3a_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "model3i_h3a") {
    return(run_model3i_h3a_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "model4_h3b") {
    return(run_model4_h3b_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "model4i_h3b") {
    return(run_model4i_h3b_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c1a") {
    return(run_c1a_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c1b") {
    return(run_c1b_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "c2a_hrv") {
    return(run_c2a_hrv_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  if (model_type == "c2a_dass") {
    return(run_c2a_dass_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c2b_hrv") {
    return(run_c2b_hrv_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c2b_dass") {
    return(run_c2b_dass_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c3a_hrv") {
    return(run_c3a_hrv_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c3b_hrv") {
    return(run_c3b_hrv_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c3c_hrv") {
    return(run_c3c_hrv_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c3a_dass") {
    return(run_c3a_dass_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c3b_dass") {
    return(run_c3b_dass_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }

  if (model_type == "c3c_dass") {
    return(run_c3c_dass_auto(vars_use, out_dir, var_specs, overwrite = overwrite, prior_setting = prior_setting))
  }
  stop("Unsupported model_type: ", model_type)
}

# Source line 7108: get_specs_for_model
get_specs_for_model <- function(model_type) {

  if (isTRUE(outcome_specific_family_mode)) {
    return(make_outcome_specific_specs_for_model(model_type))
  }

  get_source_specs_for_model(model_type)
}

# Source line 7117: get_source_specs_for_model
get_source_specs_for_model <- function(model_type) {

  if (model_type %in% c(
    "model1i",
    "deltai", "deltai_deep_only", "deltai_control_only",
    "model3i_h3a",
    "model4i_h3b",
    "deltai_hrvbr",
    "deltai_hrvbr_deep_only",
    "deltai_hrvbr_control_only"
  )) {
    return(var_specs_i_raw)
  }

  if (model_type %in% c(
    "model1s",
    "deltas", "deltas_control_only", "deltas_deep_only",
    "deltas_hrvbr_deep_only",
    "deltas_hrvbr_control_only"
  )) {
    return(var_specs_s_raw)
  }

  if (model_type %in% c("c1a", "c1b")) {
    return(var_specs_c1_raw)
  }

  return(var_specs_raw)
}

# Source line 7153: should_run_any_variable
should_run_any_variable <- function(out_dir, prefix_base, vars, var_specs, overwrite = FALSE) {

  if (isTRUE(overwrite)) return(TRUE)

  run_flags <- purrr::map_lgl(vars, function(v) {
    if (is.null(var_specs[[v]])) return(FALSE)
    should_run_variable(
      out_dir = out_dir,
      prefix_base = prefix_base,
      var_name = v,
      var_specs = var_specs,
      overwrite = overwrite
    )
  })

  any(run_flags, na.rm = TRUE)
}

# Source line 7184: get_model_outcome_vector
get_model_outcome_vector <- function(model_type, dat_use, var_name) {

  out <- tryCatch({
    if (model_type %in% c("delta_deep_only", "delta_deep_only_dass", "deltai_deep_only","deltas_deep_only")) {

      make_delta_data(dat_use, var_name) %>%
        dplyr::filter(condition == "deep") %>%
        dplyr::transmute(outcome_value = delta)

   } else if (model_type %in% c("delta_control_only", "delta_control_only_dass", "deltai_control_only", "deltas_control_only")) {

     make_delta_data(dat_use, var_name) %>%
       dplyr::filter(condition == "control") %>%
       dplyr::transmute(outcome_value = delta)

   } else if (model_type %in% c(
     "delta_hrvbr",
     "delta_hrvbr_deep_only",
     "delta_hrvbr_control_only",
     "deltai_hrvbr_deep_only",
     "deltai_hrvbr_control_only",
     "deltas_hrvbr_deep_only",
     "deltas_hrvbr_control_only"
   )) {

     phases <- get_hrvbr_br_phases(model_type)

     condition_keep <- dplyr::case_when(
       grepl("_deep_only$", model_type) ~ "deep",
       grepl("_control_only$", model_type) ~ "control",
       TRUE ~ NA_character_
     )

     condition_keep_use <- if (is.na(condition_keep)) NULL else condition_keep

     build_hrvbr_delta_dataset(
       dat_outcome = dat_use,
       dat_br = dat_long_raw,
       var_name = var_name,
       br_var = "BR_phase_bcpm",
       br_pre_phases = phases$br_pre_phases,
       br_post_phases = phases$br_post_phases,
       condition_keep = condition_keep_use
     ) %>%
       dplyr::transmute(outcome_value = delta)

   } else if (model_type == "deltai_hrvbr") {

     hrv_df <- make_delta_data(dat_use, var_name) %>%
       dplyr::mutate(
         subject = clean_subject_id(subject),
         condition = factor(as.character(condition), levels = c("control", "deep"))
       ) %>%
       dplyr::select(subject, condition, delta)

     br_df <- dat_long_raw %>%
       dplyr::mutate(
         subject = clean_subject_id(subject),
         condition = factor(as.character(condition), levels = c("control", "deep")),
         phase = as.character(phase),
         br_value = suppressWarnings(as.numeric(.data[["BR_phase_bcpm"]]))
       ) %>%
       dplyr::filter(phase %in% c("rs2", "test1", "test2")) %>%
       dplyr::mutate(
         br_phase = dplyr::case_when(
           phase == "rs2" ~ "br_pre",
           phase %in% c("test1", "test2") ~ "br_intervention",
           TRUE ~ NA_character_
         )
       ) %>%
       dplyr::filter(!is.na(br_phase)) %>%
       dplyr::group_by(subject, condition, br_phase) %>%
       dplyr::summarise(
         br_value = mean(br_value[is.finite(br_value)], na.rm = TRUE),
         .groups = "drop"
       ) %>%
       dplyr::mutate(
         br_value = dplyr::if_else(is.nan(br_value), NA_real_, br_value)
       ) %>%
       tidyr::pivot_wider(
         names_from = br_phase,
         values_from = br_value
       ) %>%
       dplyr::mutate(
         BR_delta = br_intervention - br_pre,
         BR_delta = zscore_safe(BR_delta)
       ) %>%
       dplyr::select(subject, condition, BR_delta)

     hrv_df %>%
       dplyr::inner_join(br_df, by = c("subject", "condition")) %>%
       dplyr::filter(
         is.finite(delta),
         is.finite(BR_delta)
       ) %>%
       dplyr::transmute(outcome_value = delta)

    }else if (model_type == "deltal") {

     make_deltal_data(dat_use, var_name) %>%
       dplyr::transmute(outcome_value = delta)

   } else if (model_type == "deltal_deep_only") {

     make_deltal_data(dat_use, var_name) %>%
       dplyr::filter(condition == "deep") %>%
       dplyr::transmute(outcome_value = delta)

   } else if (model_type == "deltal_control_only") {

     make_deltal_data(dat_use, var_name) %>%
       dplyr::filter(condition == "control") %>%
       dplyr::transmute(outcome_value = delta)

   } else if (model_type %in% c("model1", "model1i", "model1s")) {
      make_model1_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type %in% c("delta", "deltai", "deltas")) {
      make_delta_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = delta)

    } else if (model_type == "model2") {
      make_model2_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "delta_2") {
      make_delta_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = delta)

    } else if (model_type == "time2x2") {
      make_time2x2_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = y)

    } else if (model_type == "time2x2_2") {
      make_time2x2_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = y)

    } else if (model_type %in% c("model3_h3a", "model3i_h3a")) {

      h3_post_phase_use <- "rs3"

      build_h3_dataset_auto(
        dat_outcome = dat_use,
        dat_moderator = get_h3_moderator_data(h3a_moderator_var),
        var_name = var_name,
        moderator_var = h3a_moderator_var,
        moderator_name = h3a_moderator_name,
        h3_pre_phase = "rs2",
        h3_post_phase = h3_post_phase_use,
        h3_baseline_phases = c("rs1", "rs2")
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type %in% c("model4_h3b", "model4i_h3b")) {

      h3_post_phase_use <- "rs3"

      build_h3_dataset_auto(
        dat_outcome = dat_use,
        dat_moderator = get_h3_moderator_data(h3b_moderator_var),
        var_name = var_name,
        moderator_var = h3b_moderator_var,
        moderator_name = h3b_moderator_name,
        h3_pre_phase = "rs2",
        h3_post_phase = h3_post_phase_use,
        h3_baseline_phases = c("rs1", "rs2")
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c1a") {
      make_c1_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c1b") {
      make_c1_data(dat_use, var_name) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c2a_hrv") {
      build_c2a_order_dataset_hrv(
        dat_proc = dat_use,
        var_name = var_name,
        meta_order = meta_order_hrv
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c2a_dass") {
      build_c2a_order_dataset_dass(
        dat_proc = dat_use,
        var_name = var_name,
        meta_order = meta_order_dass
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c2b_hrv") {

      build_c2b_day_dataset_hrv(
        dat_proc = dat_use,
        var_name = var_name,
        meta_day_long = meta_day_hrv
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c2b_dass") {

      build_c2b_day_dataset_dass(
        dat_proc = dat_use,
        var_name = var_name,
        meta_day_long = meta_day_dass
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c3a_hrv") {
      build_c3a_age_dataset_hrv(
        dat_proc = dat_use,
        var_name = var_name,
        meta_demo = meta_demo_hrv
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c3a_dass") {
      build_c3a_age_dataset_dass(
        dat_proc = dat_use,
        var_name = var_name,
        meta_demo = meta_demo_dass
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c3b_hrv") {
      build_c3b_sex_dataset_hrv(
        dat_proc = dat_use,
        var_name = var_name,
        meta_demo = meta_demo_hrv
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c3b_dass") {
      build_c3b_sex_dataset_dass(
        dat_proc = dat_use,
        var_name = var_name,
        meta_demo = meta_demo_dass
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c3c_hrv") {
      build_c3c_bmi_dataset_hrv(
        dat_proc = dat_use,
        var_name = var_name,
        meta_demo = meta_demo_hrv
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else if (model_type == "c3c_dass") {
      build_c3c_bmi_dataset_dass(
        dat_proc = dat_use,
        var_name = var_name,
        meta_demo = meta_demo_dass
      ) %>%
        dplyr::transmute(outcome_value = y_post)

    } else {
      stop("No outcome builder specified for model_type: ", model_type)
    }

  }, error = function(e) {
    message(
      "Outcome-specific family selection failed | model = ", model_type,
      " | variable = ", var_name,
      " | ", e$message
    )
    return(NULL)
  })

  if (is.null(out)) return(numeric())
  if (!is.data.frame(out)) return(as.numeric(out))
  if (nrow(out) == 0) return(numeric())
  if (!"outcome_value" %in% names(out)) return(numeric())

  as.numeric(out$outcome_value)
}

# Source line 7465: apply_transform_label
apply_transform_label <- function(x, transform_used) {

  x <- suppressWarnings(as.numeric(x))

  if (is.null(transform_used) ||
      is.na(transform_used) ||
      transform_used %in% c("none", "insufficient_data",
                            "raw_until_outcome_specific_transform")) {
    return(x)
  }

  if (transform_used == "zscale_raw") {
    return(standardize_safe(x))
  }

  if (transform_used == "log_then_zscale") {
    return(standardize_safe(log(x)))
  }

  if (transform_used == "log1p_then_zscale") {
    return(standardize_safe(log1p(x)))
  }

  if (stringr::str_starts(transform_used, "log_shift_")) {
    shift_txt <- stringr::str_remove(transform_used, "^log_shift_")
    shift_txt <- stringr::str_remove(shift_txt, "_then_zscale$")
    shift_val <- suppressWarnings(as.numeric(shift_txt))

    if (!is.finite(shift_val)) {
      stop("Could not parse shift value from transform label: ", transform_used)
    }

    return(standardize_safe(log(x + shift_val)))
  }

  stop("Unknown transform label: ", transform_used)
}

# Source line 7504: make_outcome_specific_spec_one
make_outcome_specific_spec_one <- function(model_type, var_name, spec_one) {

  if (is.null(spec_one)) return(NULL)
  if (!var_name %in% names(spec_one$data)) return(spec_one)

  # ------------------------------------------------------------
  # Delta-outcome models:
  # keep outcome as raw post - pre delta.
  # Do not z-scale/log-transform delta. only pre SD scaled
  # ------------------------------------------------------------
  if (is_delta_outcome_model(model_type)) {
    spec_one$info$skew_raw[[1]] <- NA_real_
    spec_one$info$transform_used[[1]] <- "delta_divided_by_reference_sd_no_mean_centering"
    spec_one$info$suggested_family[[1]] <- "student"
    spec_one$info$family_used[[1]] <- "student"
    spec_one$info$transform_applied_to[[1]] <- "delta_after_construction"
    return(spec_one)
  }

  outcome_values <- get_model_outcome_vector(
    model_type = model_type,
    dat_use = spec_one$data,
    var_name = var_name
  )

  outcome_values <- outcome_values[is.finite(outcome_values)]

  if (length(outcome_values) < 5) {
    spec_one$info$skew_raw[[1]] <- NA_real_
    spec_one$info$transform_used[[1]] <- "insufficient_data"
    spec_one$info$suggested_family[[1]] <- NA_character_
    spec_one$info$family_used[[1]] <- "student"
    spec_one$info$transform_applied_to[[1]] <- "variable_before_model_building"
    return(spec_one)
  }

  new_info <- infer_family_from_vector(outcome_values)

  spec_one$info$skew_raw[[1]] <- new_info$skew_raw[[1]]
  spec_one$info$transform_used[[1]] <- new_info$transform_used[[1]]
  spec_one$info$suggested_family[[1]] <- new_info$suggested_family[[1]]
  spec_one$info$family_used[[1]] <- new_info$family_used[[1]]

  spec_one$data[[var_name]] <- apply_transform_label(
    x = spec_one$data[[var_name]],
    transform_used = new_info$transform_used[[1]]
  )

  spec_one$info$transform_applied_to[[1]] <- "variable_before_model_building"

  spec_one
}

# Source line 7557: apply_outcome_transform_to_model_df
apply_outcome_transform_to_model_df <- function(model_df, outcome_col, spec_one) {

  transform_used <- spec_one$info$transform_used[[1]]

  if (is.null(transform_used) ||
      is.na(transform_used) ||
      transform_used %in% c("none", "insufficient_data")) {
    return(
      model_df %>%
        dplyr::filter(is.finite(.data[[outcome_col]])) %>%
        droplevels()
    )
  }

  model_df[[outcome_col]] <- apply_transform_label(
    x = model_df[[outcome_col]],
    transform_used = transform_used
  )

  model_df %>%
    dplyr::filter(is.finite(.data[[outcome_col]])) %>%
    droplevels()
}

# Source line 7581: make_outcome_specific_specs_for_model
make_outcome_specific_specs_for_model <- function(model_type) {

  specs_use <- get_source_specs_for_model(model_type)
  vars_use <- get_vars_for_model(model_type)

  for (v in vars_use) {

    if (is.null(specs_use[[v]])) next

    specs_use[[v]] <- make_outcome_specific_spec_one(
      model_type = model_type,
      var_name = v,
      spec_one = specs_use[[v]]
    )

    message(
      "Outcome-specific spec | model = ", model_type,
      " | variable = ", v,
      " | family = ", specs_use[[v]]$info$family_used[[1]],
      " | transform = ", specs_use[[v]]$info$transform_used[[1]]
    )
  }
  specs_use
}

# Source line 7787: has_required_rope_rows
has_required_rope_rows <- function(
    rope_file,
    rope_terms,
    compute_rope_bf = FALSE
) {
  if (!file.exists(rope_file)) return(FALSE)

  old_rope <- tryCatch(
    readr::read_csv(rope_file, show_col_types = FALSE),
    error = function(e) NULL
  )

  if (is.null(old_rope) || nrow(old_rope) == 0) return(FALSE)

  if (!"hypothesis_parameter" %in% names(old_rope)) return(FALSE)

  rope_terms_safe <- gsub(":", "_", rope_terms)

  needed_terms_present <- vapply(seq_along(rope_terms), function(i) {
    rope_terms[[i]] %in% old_rope$hypothesis_parameter ||
      rope_terms_safe[[i]] %in% old_rope$hypothesis_parameter
  }, logical(1))

  if (!all(needed_terms_present)) return(FALSE)

  if (isTRUE(compute_rope_bf)) {
    if (!all(c("rope_outside", "rope_inside") %in% names(old_rope))) {
      return(FALSE)
    }

    bf_ok <- old_rope %>%
      dplyr::filter(
        hypothesis_parameter %in% rope_terms |
          hypothesis_parameter %in% rope_terms_safe
      ) %>%
      dplyr::summarise(
        ok = all(!is.na(rope_outside) | !is.na(rope_inside)),
        .groups = "drop"
      ) %>%
      dplyr::pull(ok)

    if (!isTRUE(bf_ok)) return(FALSE)
  }

  TRUE
}

# Source line 7838: get_rope_terms_for_model
get_rope_terms_for_model <- function(model_type, target_term) {

  if (model_type %in% c("time2x2", "time2x2_2")) {
    return(c(
      "timepost",
      "conditiondeep",
      "timepost:conditiondeep"
    ))
  }

  if (model_type %in% c("c1a")) {
    return(c(
      "conditiondeep",
      "HRV_intervention",
      "conditiondeep:HRV_intervention"
    ))
  }

  if (model_type %in% c("c1b")) {
    return(c(
      "conditiondeep",
      "HRV_dose",
      "conditiondeep:HRV_dose"
    ))
  }

  if (model_type %in% c("c2a_hrv", "c2a_dass")) {
    return(c(
      "conditiondeep",
      "order_groupDB_first",
      "conditiondeep:order_groupDB_first"
    ))
  }

  # -------------------------
  # C2B day control
  # true day model: Day1 vs Day2
  # -------------------------
  if (model_type %in% c("c2b_hrv", "c2b_dass")) {
    return(c(
      "conditiondeep",
      "dayDay2",
      "conditiondeep:dayDay2"
    ))
  }


  if (model_type %in% c("c3a_hrv", "c3a_dass")) {
    return(c(
      "conditiondeep",
      "age_years",
      "conditiondeep:age_years"
    ))
  }

  if (model_type %in% c("c3b_hrv", "c3b_dass")) {
    return(c(
      "conditiondeep",
      "sex_groupmale",
      "conditiondeep:sex_groupmale"
    ))
  }

  if (model_type %in% c("c3c_hrv", "c3c_dass")) {
    return(c(
      "conditiondeep",
      "bmi_value",
      "conditiondeep:bmi_value"
    ))
  }

  if (model_type %in% c("model3_h3a", "model3i_h3a")) {
    return(c(
      "conditiondeep",
      "BaselineBR",
      "conditiondeep:BaselineBR"
    ))
  }

  if (model_type %in% c("model4_h3b", "model4i_h3b")) {
    return(c(
      "conditiondeep",
      "BaselineHR",
      "conditiondeep:BaselineHR"
    ))
  }

  if (model_type %in% c(
    "delta_hrvbr_deep_only", "delta_hrvbr_control_only",
    "deltai_hrvbr_deep_only", "deltai_hrvbr_control_only",
    "deltas_hrvbr_deep_only", "deltas_hrvbr_control_only"
  )) {
    return("Intercept")
  }
  # -------------------------
  # HRV intervention delta predicted by BR intervention delta + condition
  # deltai_hrvbr = HRV_deltai ~ BR_delta + condition + (1|subject)
  # -------------------------
  if (model_type %in% c("deltai_hrvbr","delta_hrvbr")) {
    return(c(
      "conditiondeep"
    ))
  }

  target_term
}

# Source line 7945: append_new_rows_to_csv_by_key
append_new_rows_to_csv_by_key <- function(new_df, csv_path, key_cols) {

  if (is.null(new_df) || nrow(new_df) == 0) {
    if (file.exists(csv_path)) {
      return(readr::read_csv(csv_path, show_col_types = FALSE))
    } else {
      return(new_df)
    }
  }

  if (file.exists(csv_path)) {
    old_df <- readr::read_csv(csv_path, show_col_types = FALSE)

    for (nm in setdiff(names(new_df), names(old_df))) old_df[[nm]] <- NA
    for (nm in setdiff(names(old_df), names(new_df))) new_df[[nm]] <- NA

    new_df <- new_df[, names(old_df), drop = FALSE]

    out <- dplyr::bind_rows(new_df, old_df) %>%
      dplyr::distinct(dplyr::across(dplyr::all_of(key_cols)), .keep_all = TRUE)
  } else {
    out <- new_df
  }

  readr::write_csv(out, csv_path, na = "")
  out
}

# Source line 7973: rope_log
rope_log <- function(..., .line = TRUE) {
  msg <- paste0(...)
  if (.line) {
    message("\n", paste(rep("=", 80), collapse = ""))
    message(msg)
    message(paste(rep("=", 80), collapse = ""))
  } else {
    message(msg)
  }
}

# Source line 7984: should_run_rope_model_prior
should_run_rope_model_prior <- function(model_type, prior_setting, final_fdr_path, overwrite_rope = FALSE) {

  if (isTRUE(overwrite_rope)) return(TRUE)

  if (!file.exists(final_fdr_path)) return(TRUE)

  old_fdr <- readr::read_csv(final_fdr_path, show_col_types = FALSE)

  if (!all(c("model", "prior") %in% names(old_fdr))) return(TRUE)

  already_done <- old_fdr %>%
    dplyr::filter(
      model == model_type,
      prior == prior_setting
    )

  nrow(already_done) == 0
}

# Source line 8278: standardize_sensitivity_variable_names
standardize_sensitivity_variable_names <- function(df) {

  if (is.null(df) || nrow(df) == 0 || !"variable" %in% names(df)) {
    return(df)
  }

  df %>%
    dplyr::mutate(
      variable = dplyr::recode(
        variable,
        depression = "depression_score",
        anxiety = "anxiety_score",
        stress = "stress_score",
        .default = variable
      )
    )
}

# Source line 8296: append_new_rows_to_csv
append_new_rows_to_csv <- function(new_df, csv_path, key_cols) {

  if (is.null(new_df) || nrow(new_df) == 0) {
    message("No new rows to append: ", csv_path)

    if (file.exists(csv_path)) {
      return(readr::read_csv(csv_path, show_col_types = FALSE))
    }

    return(tibble::tibble())
  }

  new_df <- standardize_sensitivity_variable_names(new_df)

  missing_key_cols <- setdiff(key_cols, names(new_df))

  if (length(missing_key_cols) > 0) {
    message(
      "New table is missing key columns: ",
      paste(missing_key_cols, collapse = ", "),
      ". Not appending to: ",
      csv_path
    )

    if (file.exists(csv_path)) {
      return(readr::read_csv(csv_path, show_col_types = FALSE))
    }

    return(new_df)
  }

  if (file.exists(csv_path)) {

    old_df <- readr::read_csv(csv_path, show_col_types = FALSE)

    for (nm in setdiff(names(new_df), names(old_df))) {
      old_df[[nm]] <- NA
    }

    for (nm in setdiff(names(old_df), names(new_df))) {
      new_df[[nm]] <- NA
    }

    new_df <- new_df[, names(old_df), drop = FALSE]

    out <- dplyr::bind_rows(old_df, new_df) %>%
      dplyr::distinct(
        dplyr::across(dplyr::all_of(key_cols)),
        .keep_all = TRUE
      )

  } else {

    out <- new_df
  }

  readr::write_csv(out, csv_path, na = "")
  out
}
