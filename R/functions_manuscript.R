# ============================================================
# Manuscript table and figure functions
#
# Structurally extracted from DeerghaPraaNa_BreathingHeart.R.
# Function bodies are retained unless explicitly documented in
# docs/refactor_audit.md. Generated code contains no local paths.
# ============================================================

# Source line 8500: get_if_exists
get_if_exists <- function(obj_name) {
  if (exists(obj_name, envir = .GlobalEnv)) {
    get(obj_name, envir = .GlobalEnv)
  } else {
    NULL
  }
}

# Source line 8558: clean_subject
clean_subject <- function(x) {
  as.character(as.integer(as.character(x)))
}

# Source line 8562: fmt_mean_sd_range
fmt_mean_sd_range <- function(x, digits = 1) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) == 0) return("—")

  paste0(
    round(mean(x), digits),
    " ± ",
    round(sd(x), digits),
    " [",
    round(min(x), digits),
    "–",
    round(max(x), digits),
    "]"
  )
}

# Source line 8580: fmt_sex
fmt_sex <- function(x) {
  x <- tolower(trimws(as.character(x)))

  n_female <- sum(x == "female", na.rm = TRUE)
  n_male <- sum(x == "male", na.rm = TRUE)
  n_missing <- sum(is.na(x) | !x %in% c("female", "male"))

  out <- paste0(n_female, " / ", n_male)

  if (n_missing > 0) {
    out <- paste0(out, "; ", n_missing, " missing/uncoded")
  }

  out
}

# Source line 8596: fmt_order
fmt_order <- function(x) {
  x <- as.character(x)

  n_deep_first <- sum(x %in% c("DB_first", "Deep first", "deep_first", "deep-first"), na.rm = TRUE)
  n_control_first <- sum(x %in% c("CB_first", "Control first", "control_first", "control-first"), na.rm = TRUE)
  n_missing <- sum(is.na(x) | !x %in% c(
    "DB_first", "Deep first", "deep_first", "deep-first",
    "CB_first", "Control first", "control_first", "control-first"
  ))

  out <- paste0(n_deep_first, " / ", n_control_first)

  if (n_missing > 0) {
    out <- paste0(out, "; ", n_missing, " missing/uncoded")
  }

  out
}

# Source line 8647: summarise_sample_row
summarise_sample_row <- function(sample_name, subject_ids, exclusion_notes) {

  subject_ids <- clean_subject(subject_ids)

  dat <- meta_supp %>%
    filter(subject %in% subject_ids)

  tibble(
    Sample = sample_name,
    N = length(unique(subject_ids)),
    `Female / Male` = fmt_sex(dat$Sex),
    `Age, mean ± SD [range]` = fmt_mean_sd_range(dat$Age, digits = 1),
    `BMI, mean ± SD [range]` = fmt_mean_sd_range(dat$BMI, digits = 1),
    `Deep-first / Control-first` = fmt_order(dat$order_group),
    `Exclusion notes` = exclusion_notes
  )
}

# Source line 9114: get_global_if_exists
get_global_if_exists <- function(name) {
  if (exists(name, envir = .GlobalEnv, inherits = FALSE)) {
    get(name, envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
}

# Source line 9129: %||%
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Source line 9133: p_to_star
p_to_star <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "",
    p < 0.0001 ~ "****",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    TRUE       ~ "n.s."
  )
}

# Source line 9144: fmt_p
fmt_p <- function(p) {
  if (length(p) == 0 || is.na(p)) return("NA")
  format.pval(p, digits = 2, eps = 1e-4)
}

# Source line 9149: safe_file_key
safe_file_key <- function(x) {
  x <- paste(x, collapse = "_")
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

# Source line 9156: get_var_label_safe
get_var_label_safe <- function(var) {
  if (exists("get_fig_label", mode = "function")) {
    return(get_fig_label(var))
  }

  lab <- gsub("_", " ", var)
  paste0(toupper(substr(lab, 1, 1)), substr(lab, 2, nchar(lab)))
}

# Source line 9165: normalise_condition
normalise_condition <- function(x) {
  y <- tolower(trimws(as.character(x)))

  dplyr::case_when(
    y %in% c(
      "deep",
      "deep coherent breathing",
      "deep coherent",
      "deep breathing",
      "6 bcpm",
      "6bpm",
      "deep coherent breathing (6 bcpm)"
    ) ~ "deep",

    y %in% c(
      "control",
      "control breathing",
      "normal",
      "normal breathing",
      "n bcpm",
      "spontaneous breathing"
    ) ~ "control",

    TRUE ~ y
  )
}

# Source line 9192: infer_condition_from_model
infer_condition_from_model <- function(model_name) {
  model_name <- tolower(model_name)

  if (stringr::str_detect(model_name, "control")) return("control")
  if (stringr::str_detect(model_name, "deep")) return("deep")

  NULL
}

# Source line 9201: infer_parameter_from_model
infer_parameter_from_model <- function(
    model_name,
    mode = c("comparative_delta", "within_phase"),
    parameter = NULL,
    model_meta = get0("model_meta", ifnotfound = NULL)
) {
  mode <- match.arg(mode)

  if (!is.null(parameter)) return(parameter)

  if (!is.null(model_meta) && "model_type" %in% names(model_meta)) {
    meta_row <- model_meta[
      as.character(model_meta$model_type) == as.character(model_name),
      ,
      drop = FALSE
    ]

    if (nrow(meta_row) == 1 && "target_term" %in% names(meta_row)) {
      target_term <- as.character(meta_row$target_term[[1]])

      if (exists("get_rope_terms_for_model", mode = "function")) {
        rope_terms <- get_rope_terms_for_model(model_name, target_term)
        if (length(rope_terms) > 0) return(as.character(rope_terms[[1]]))
      }

      return(target_term)
    }
  }

  if (mode == "comparative_delta") {
    return("conditiondeep")
  }

  "Intercept"
}

# Source line 9237: find_draw_column
find_draw_column <- function(draw_names, parameter) {

  parameter <- as.character(parameter)
  parameter_clean <- gsub("^b_", "", parameter)

  # ------------------------------------------------------------
  # Intercept: always prefer brms population-level b_Intercept
  # ------------------------------------------------------------
  if (parameter_clean %in% c("Intercept", "intercept", "(Intercept)")) {

    if ("b_Intercept" %in% draw_names) {
      return("b_Intercept")
    }

    if ("Intercept" %in% draw_names) {
      return("Intercept")
    }

    stop(
      "Could not find an intercept draw column. Expected `b_Intercept` or `Intercept`.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # Non-intercept fixed effects: prefer b_* population-level terms
  # ------------------------------------------------------------
  candidates <- unique(c(
    paste0("b_", parameter_clean),
    paste0("b_", gsub(":", "_", parameter_clean)),
    paste0("b_", gsub(":", ".", parameter_clean)),
    parameter
  ))

  hit <- intersect(candidates, draw_names)

  if (length(hit) >= 1) {
    return(hit[[1]])
  }

  loose_pattern <- paste0(
    "^b_.*",
    gsub("[^A-Za-z0-9_]+", ".*", parameter_clean),
    "$"
  )

  loose_hit <- grep(loose_pattern, draw_names, value = TRUE)

  if (length(loose_hit) == 1) {
    return(loose_hit)
  }

  stop(
    "Could not find posterior draw column for parameter `",
    parameter,
    "`.\nAvailable b_ columns include:\n",
    paste(head(grep("^b_", draw_names, value = TRUE), 40), collapse = ", "),
    call. = FALSE
  )
}

# Source line 9298: resolve_model_files
resolve_model_files <- function(
    model_name,
    variable,
    prior,
    hrv_processed_dir = NULL,
    model_meta = NULL,
    fit_path = NULL,
    model_dir = NULL,
    family_name = NULL,
    save_prefix = NULL
) {

  if (is.null(hrv_processed_dir)) {
    hrv_processed_dir <- get_global_if_exists("hrv_processed_dir")
  }

  if (is.null(model_meta)) {
    model_meta <- get_global_if_exists("model_meta")
  }
  if (!is.null(fit_path)) {
    return(list(
      fit_path = fit_path,
      model_dir = dirname(fit_path),
      family_name = family_name,
      save_prefix = save_prefix
    ))
  }

  if (is.null(model_meta)) {
    stop("`model_meta` was not found. Pass `fit_path` manually, or keep `model_meta` in the environment.", call. = FALSE)
  }

  meta_row <- model_meta[
    as.character(model_meta$model_type) == as.character(model_name),
    ,
    drop = FALSE
  ]

  if (nrow(meta_row) != 1) {
    stop("Could not uniquely identify `model_name = ", model_name, "` in `model_meta`.", call. = FALSE)
  }

  dir_name <- as.character(meta_row$dir_name[[1]])
  prefix_base <- as.character(meta_row$prefix_base[[1]])

  if (is.null(family_name)) {
    if (!exists("get_specs_for_model", mode = "function")) {
      stop("`get_specs_for_model()` was not found. Pass `family_name` or `fit_path` manually.", call. = FALSE)
    }

    var_specs_use <- get_specs_for_model(model_name)

    if (is.null(var_specs_use[[variable]])) {
      stop("No variable spec found for `", variable, "` in model `", model_name, "`.", call. = FALSE)
    }

    family_name <- as.character(var_specs_use[[variable]]$info$family_used[[1]])
  }

  if (is.null(save_prefix)) {
    if (!exists("make_save_prefix", mode = "function")) {
      stop("`make_save_prefix()` was not found. Pass `save_prefix` or `fit_path` manually.", call. = FALSE)
    }

    save_prefix <- make_save_prefix(prefix_base, family_name)
  }

  if (is.null(model_dir)) {
    if (is.null(hrv_processed_dir)) {
      stop("`hrv_processed_dir` was not found. Pass `model_dir` or `fit_path` manually.", call. = FALSE)
    }

    model_root <- if (exists("output_paths", inherits = TRUE)) {
      get("output_paths", inherits = TRUE)$models
    } else {
      file.path(hrv_processed_dir, "models")
    }
    model_dir <- file.path(
      model_root,
      paste0("prior_", prior),
      dir_name
    )
  }

  fit_path <- file.path(model_dir, paste0(save_prefix, "_", variable, ".rds"))

  if (!file.exists(fit_path)) {
    stop("Fit file does not exist:\n", fit_path, call. = FALSE)
  }

  list(
    fit_path = fit_path,
    model_dir = model_dir,
    family_name = family_name,
    save_prefix = save_prefix
  )
}

# Source line 9391: extract_rope_row
extract_rope_row <- function(
    tbl,
    model_name,
    variable,
    parameter,
    prior = NULL,
    family_name = NULL
) {
  if (is.null(tbl) || nrow(tbl) == 0) return(tibble())

  out <- tbl

  if ("param" %in% names(out)) {
    out$.param_tmp <- as.character(out$param)
  } else if ("hypothesis_parameter" %in% names(out)) {
    out$.param_tmp <- as.character(out$hypothesis_parameter)
  } else {
    return(tibble())
  }

  parameter_safe <- gsub(":", "_", parameter)

  out <- out %>%
    filter(
      .data$variable == !!variable,
      .data$.param_tmp %in% c(parameter, parameter_safe)
    )

  if ("model" %in% names(out)) {
    out <- out %>% filter(.data$model == !!model_name)
  }

  if (!is.null(prior) && "prior" %in% names(out)) {
    out <- out %>% filter(.data$prior == !!prior)
  }

  if (!is.null(family_name) && "family" %in% names(out)) {
    out <- out %>% filter(.data$family == !!family_name)
  }

  out %>% slice(1)
}

# Source line 9434: first_num
first_num <- function(row, cols) {
  if (is.null(row) || nrow(row) == 0) return(NA_real_)

  for (nm in cols) {
    if (nm %in% names(row)) {
      val <- suppressWarnings(as.numeric(row[[nm]][1]))
      if (length(val) == 1 && !is.na(val)) return(val)
    }
  }

  NA_real_
}

# Source line 9447: first_chr
first_chr <- function(row, cols) {
  if (is.null(row) || nrow(row) == 0) return(NA_character_)

  for (nm in cols) {
    if (nm %in% names(row)) {
      val <- as.character(row[[nm]][1])
      if (length(val) == 1 && !is.na(val) && nzchar(val)) return(val)
    }
  }

  NA_character_
}

# Source line 9460: format_rope_note
format_rope_note <- function(rope_row, fdr_row) {
  rope_pct <- first_num(rope_row, c("ROPE_Percentage", "p_ROPE"))
  bf_val <- first_num(rope_row, c("bayes_factor", "bf_against_null", "BF10"))
  rope_bf_val <- first_num(rope_row, c("rope_inside"))

  if (!is.na(rope_pct) && rope_pct <= 1) {
    rope_pct <- 100 * rope_pct
  }

  parts <- c()

  if (!is.na(bf_val)) {
    parts <- c(parts, glue("BF = {formatC(bf_val, digits = 3, format = 'fg')}"))
  }

  if (!is.na(rope_pct)) {
    parts <- c(parts, glue("ROPE = {sprintf('%.1f', rope_pct)}%"))
  }

  if (!is.na(rope_bf_val)){
    parts <- c(parts, glue("BF_ROPE = {formatC(rope_bf_val, digits = 3, format = 'fg')}"))
  }

  paste(parts, collapse = " | ")
}

# Source line 9490: prepare_phase_observed_df
prepare_phase_observed_df <- function(
    dat_df,
    variable,
    pre_phase,
    post_phase,
    phase_col = "phase",
    subject_col = "subject",
    condition_col = "condition",
    analytic_subjects = NULL,
    phase_name = c(
      rs2 = "Pre",
      test_avg = "Intervention",
      rs3 = "Post",
      rs4 = "Late recovery",
      pre = "Pre",
      post = "Post"
    ),
    condition_map = c(
      control = "Control breathing",
      deep = "Deep coherent breathing"
    )
) {
  needed_cols <- c(subject_col, condition_col, phase_col, variable)
  missing_cols <- setdiff(needed_cols, names(dat_df))

  if (length(missing_cols) > 0) {
    stop(
      "These columns are missing from `dat_df`: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  pre_lab <- unname(phase_name[pre_phase])
  post_lab <- unname(phase_name[post_phase])

  if (is.na(pre_lab) || is.na(post_lab)) {
    stop("`phase_name` must contain labels for both `pre_phase` and `post_phase`.", call. = FALSE)
  }

  df <- dat_df %>%
    mutate(
      .subject = as.character(.data[[subject_col]]),
      .condition = normalise_condition(.data[[condition_col]]),
      .condition_label = dplyr::case_when(
        .condition == "control" ~ unname(condition_map["control"]),
        .condition == "deep" ~ unname(condition_map["deep"]),
        TRUE ~ .condition
      ),
      .phase_raw = as.character(.data[[phase_col]]),
      .phase_label = unname(phase_name[.phase_raw]),
      .value = suppressWarnings(as.numeric(.data[[variable]]))
    ) %>%
    filter(
      .phase_raw %in% c(pre_phase, post_phase),
      !is.na(.value),
      !is.na(.condition),
      !is.na(.phase_label)
    )

  if (!is.null(analytic_subjects)) {
    df <- df %>%
      filter(.subject %in% as.character(analytic_subjects))
  }

  df %>%
    group_by(.subject, .condition, .condition_label, .phase_label) %>%
    summarise(.value = mean(.value, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      .phase_label = factor(.phase_label, levels = c(pre_lab, post_lab))
    )
}

# Source line 9567: make_rope_density_panel
make_rope_density_panel <- function(
    fit,
    parameter,
    variable_label,
    rope_low = -0.10,
    rope_high = 0.10,
    rope_note = NULL,
    base_size = 16
) {
  draw_df <- posterior::as_draws_df(fit)
  draw_col <- find_draw_column(names(draw_df), parameter)

  draws <- suppressWarnings(as.numeric(draw_df[[draw_col]]))
  draws <- draws[is.finite(draws)]

  if (length(draws) < 10) {
    stop(
      "Too few finite posterior draws found for parameter `",
      parameter,
      "`.",
      call. = FALSE
    )
  }

  parameter_label <- ifelse(
    parameter %in% c("Intercept", "b_Intercept", "(Intercept)"),
    "Intercept",
    parameter
  )

  dens <- density(draws)

  dens_df <- tibble::tibble(
    x = dens$x,
    y = dens$y,
    parameter_label = parameter_label
  )

  x_q <- quantile(draws, probs = c(0.001, 0.999), na.rm = TRUE)

  x_min <- min(c(x_q[1], rope_low, rope_high, 0), na.rm = TRUE)
  x_max <- max(c(x_q[2], rope_low, rope_high, 0), na.rm = TRUE)

  x_rng <- x_max - x_min
  if (is.na(x_rng) || x_rng == 0) x_rng <- 1

  x_lims <- c(
    x_min - 0.07 * x_rng,
    x_max + 0.07 * x_rng
  )

  ggplot(dens_df, aes(x = x, y = y)) +
    annotate(
      "rect",
      xmin = rope_low,
      xmax = rope_high,
      ymin = -Inf,
      ymax = Inf,
      fill = "#F4E6B1",
      alpha = 0.55
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.65,
      color = "grey35"
    ) +
    geom_line(
      linewidth = 1.05,
      color = "black"
    ) +
    facet_grid(. ~ parameter_label) +
    coord_cartesian(
      xlim = x_lims,
      expand = FALSE
    ) +
    labs(
      title = variable_label,
      subtitle = rope_note,
      x = "Posterior effect estimate",
      y = "Density"
    ) +
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = base_size + 2
      ),
      plot.subtitle = element_text(
        size = base_size - 3,
        margin = margin(b = 4)
      ),
      strip.background = element_rect(
        fill = "white",
        color = "grey30",
        linewidth = 0.5
      ),
      strip.text = element_text(
        face = "bold",
        size = base_size - 2
      ),
      axis.title = element_text(size = base_size - 2),
      axis.text = element_text(size = base_size - 4),
      plot.margin = margin(6, 8, 4, 8)
    )
}

# Source line 9678: make_comparative_delta_panel
make_comparative_delta_panel <- function(
    obs_df,
    variable,
    pre_phase,
    post_phase,
    phase_name,
    condition_cols,
    control_first = TRUE,
    base_size = 16
) {
  pre_lab <- unname(phase_name[pre_phase])
  post_lab <- unname(phase_name[post_phase])
  delta_lab <- glue("{post_lab}–{pre_lab}")

  condition_order <- if (control_first) {
    c("Control breathing", "Deep coherent breathing")
  } else {
    c("Deep coherent breathing", "Control breathing")
  }

  deep_lab <- "Deep coherent breathing"
  control_lab <- "Control breathing"

  wide_delta <- obs_df %>%
    dplyr::select(.subject, .condition_label, .phase_label, .value) %>%
    tidyr::pivot_wider(
      names_from = .phase_label,
      values_from = .value
    ) %>%
    mutate(.delta = .data[[post_lab]] - .data[[pre_lab]]) %>%
    dplyr::select(.subject, .condition_label, .delta) %>%
    tidyr::pivot_wider(
      names_from = .condition_label,
      values_from = .delta
    )

  missing_conditions <- setdiff(c(deep_lab, control_lab), names(wide_delta))
  if (length(missing_conditions) > 0) {
    stop(
      "Comparative plot needs both conditions. Missing: ",
      paste(missing_conditions, collapse = ", "),
      call. = FALSE
    )
  }

  wide_delta <- wide_delta %>%
    tidyr::drop_na(all_of(c(deep_lab, control_lab))) %>%
    mutate(.diff_deep_minus_control = .data[[deep_lab]] - .data[[control_lab]])

  if (nrow(wide_delta) == 0) {
    stop("No complete paired Deep/Control delta rows were available.", call. = FALSE)
  }

  delta_long <- wide_delta %>%
    dplyr::select(.subject, all_of(condition_order)) %>%
    pivot_longer(
      cols = all_of(condition_order),
      names_to = ".condition_label",
      values_to = ".delta"
    ) %>%
    mutate(.condition_label = factor(.condition_label, levels = condition_order))

  p_val <- if (nrow(wide_delta) >= 2) {
    wilcox.test(
      wide_delta[[deep_lab]],
      wide_delta[[control_lab]],
      paired = TRUE,
      exact = FALSE
    )$p.value
  } else {
    NA_real_
  }

  star <- p_to_star(p_val)
  star_lab <- ifelse(star == "n.s.", "", star)

  y_min <- min(c(delta_long$.delta, 0), na.rm = TRUE)
  y_max <- max(c(delta_long$.delta, 0), na.rm = TRUE)
  y_rng <- y_max - y_min
  if (is.na(y_rng) || y_rng == 0) y_rng <- 1

  mean_labels <- delta_long %>%
    group_by(.condition_label) %>%
    summarise(
      mean_delta = mean(.delta, na.rm = TRUE),
      y = y_max + 0.06 * y_rng,
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("%.3f", mean_delta))

  p <- ggplot(
    delta_long,
    aes(x = .condition_label, y = .delta, fill = .condition_label, color = .condition_label)
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.65,
      color = "grey40"
    ) +
    geom_violin(
      trim = FALSE,
      alpha = 0.32,
      color = NA
    ) +
    geom_boxplot(
      width = 0.18,
      outlier.shape = NA,
      alpha = 0.78,
      linewidth = 0.45,
      color = "black"
    ) +
    geom_line(
      aes(group = .subject),
      color = "grey45",
      alpha = 0.16,
      linewidth = 0.28
    ) +
    geom_point(
      position = position_jitter(width = 0.075, height = 0),
      alpha = 0.50,
      size = 1.65
    ) +
    stat_summary(
      fun = mean,
      geom = "point",
      size = 3.9,
      shape = 23,
      fill = "white",
      color = "black"
    ) +
    stat_summary(
      fun.data = mean_cl_normal,
      geom = "errorbar",
      width = 0.13,
      linewidth = 0.65,
      color = "black"
    ) +
    geom_text(
      data = mean_labels,
      aes(x = .condition_label, y = y, label = label),
      inherit.aes = FALSE,
      size = 4.4,
      fontface = "bold"
    ) +
    annotate(
      "segment",
      x = 1,
      xend = 2,
      y = y_max + 0.14 * y_rng,
      yend = y_max + 0.14 * y_rng,
      linewidth = 0.8
    ) +
    annotate(
      "segment",
      x = c(1, 2),
      xend = c(1, 2),
      y = y_max + 0.105 * y_rng,
      yend = y_max + 0.14 * y_rng,
      linewidth = 0.8
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_max + 0.20 * y_rng,
      label = star_lab,
      size = 6.2,
      fontface = "bold"
    ) +
    scale_fill_manual(values = condition_cols) +
    scale_color_manual(values = condition_cols) +
    scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 18)) +
    coord_cartesian(
      ylim = c(y_min - 0.02 * y_rng, y_max + 0.31 * y_rng),
      clip = "off"
    ) +
    labs(
      title = NULL,
      subtitle = NULL,
      x = NULL,
      y = glue("Δ ({delta_lab})")
    )+
    theme_classic(base_size = base_size) +
    theme(
      legend.position = "none",
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      axis.title = element_text(size = base_size - 2),
      axis.text = element_text(size = base_size - 4),
      axis.text.x = element_blank(), #element_text(angle = 12, hjust = 1),
      plot.margin = margin(2, 8, 8, 8)
    )

  results <- tibble(
    variable = variable,
    plot_mode = "comparative_delta",
    pre_label = pre_lab,
    post_label = post_lab,
    N = nrow(wide_delta),
    control_delta_M = mean(wide_delta[[control_lab]], na.rm = TRUE),
    control_delta_SD = sd(wide_delta[[control_lab]], na.rm = TRUE),
    deep_delta_M = mean(wide_delta[[deep_lab]], na.rm = TRUE),
    deep_delta_SD = sd(wide_delta[[deep_lab]], na.rm = TRUE),
    mean_difference_deep_minus_control = mean(wide_delta$.diff_deep_minus_control, na.rm = TRUE),
    V = suppressWarnings(unname(
      wilcox.test(
        wide_delta[[deep_lab]],
        wide_delta[[control_lab]],
        paired = TRUE,
        exact = FALSE
      )$statistic
    )),
    p_value = p_val,
    star = star
  )

  list(plot = p, results = results)
}

# Source line 9902: make_within_phase_panel
make_within_phase_panel <- function(
    obs_df,
    variable,
    pre_phase,
    post_phase,
    phase_name,
    phase_cols,
    condition_filter,
    base_size = 16
) {
  pre_lab <- unname(phase_name[pre_phase])
  post_lab <- unname(phase_name[post_phase])
  delta_lab <- glue("{post_lab}–{pre_lab}")

  condition_filter <- normalise_condition(condition_filter)

  df <- obs_df %>%
    filter(.condition == !!condition_filter)

  if (nrow(df) == 0) {
    stop("No rows found for condition_filter = `", condition_filter, "`.", call. = FALSE)
  }

  condition_label <- unique(df$.condition_label)
  condition_label <- condition_label[!is.na(condition_label)][1]

  wide_phase <- df %>%
    dplyr::select(.subject, .phase_label, .value) %>%
    pivot_wider(
      names_from = .phase_label,
      values_from = .value
    ) %>%
    tidyr::drop_na(all_of(c(pre_lab, post_lab))) %>%
    mutate(.delta = .data[[post_lab]] - .data[[pre_lab]])

  if (nrow(wide_phase) == 0) {
    stop("No complete paired phase rows were available for this condition.", call. = FALSE)
  }

  df_complete <- df %>%
    filter(.subject %in% wide_phase$.subject) %>%
    mutate(.phase_label = factor(.phase_label, levels = c(pre_lab, post_lab)))

  p_val <- if (nrow(wide_phase) >= 2) {
    wilcox.test(
      wide_phase[[post_lab]],
      wide_phase[[pre_lab]],
      paired = TRUE,
      exact = FALSE
    )$p.value
  } else {
    NA_real_
  }

  star <- p_to_star(p_val)
  star_lab <- ifelse(star == "n.s.", "", star)

  y_min <- min(df_complete$.value, na.rm = TRUE)
  y_max <- max(df_complete$.value, na.rm = TRUE)
  y_rng <- y_max - y_min
  if (is.na(y_rng) || y_rng == 0) y_rng <- 1

  mean_labels <- df_complete %>%
    group_by(.phase_label) %>%
    summarise(
      mean_value = mean(.value, na.rm = TRUE),
      y = y_max + 0.06 * y_rng,
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("%.2f", mean_value))

  star_df <- tibble(
    .phase_label = factor(post_lab, levels = c(pre_lab, post_lab)),
    y = y_max + 0.18 * y_rng,
    label = star_lab
  )

  p <- ggplot(
    df_complete,
    aes(x = .phase_label, y = .value, fill = .phase_label, color = .phase_label)
  ) +
    geom_violin(
      trim = FALSE,
      alpha = 0.32,
      color = NA
    ) +
    geom_boxplot(
      width = 0.18,
      outlier.shape = NA,
      alpha = 0.78,
      linewidth = 0.45,
      color = "black"
    ) +
    geom_line(
      aes(group = .subject),
      color = "grey45",
      alpha = 0.16,
      linewidth = 0.28
    ) +
    geom_point(
      position = position_jitter(width = 0.075, height = 0),
      alpha = 0.50,
      size = 1.65
    ) +
    stat_summary(
      fun = mean,
      geom = "point",
      size = 3.9,
      shape = 23,
      fill = "white",
      color = "black"
    ) +
    stat_summary(
      fun.data = mean_cl_normal,
      geom = "errorbar",
      width = 0.13,
      linewidth = 0.65,
      color = "black"
    ) +
    geom_text(
      data = mean_labels,
      aes(x = .phase_label, y = y, label = label),
      inherit.aes = FALSE,
      size = 4.4,
      fontface = "bold"
    ) +
    geom_text(
      data = star_df,
      aes(x = .phase_label, y = y, label = label),
      inherit.aes = FALSE,
      size = 6.2,
      fontface = "bold"
    ) +
    scale_fill_manual(values = phase_cols) +
    scale_color_manual(values = phase_cols) +
    coord_cartesian(
      ylim = c(y_min, y_max + 0.28 * y_rng),
      clip = "off"
    ) +
    labs(
      title = NULL,
      subtitle = NULL,
      x = NULL,
      y = get_var_label_safe(variable)
    ) +
    theme_classic(base_size = base_size) +
    theme(
      legend.position = "none",
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      axis.title = element_text(size = base_size - 2),
      axis.text = element_text(size = base_size - 4),
      axis.text.x = element_blank(), #element_text(angle = 12, hjust = 1),
      plot.margin = margin(2, 8, 8, 8)
    )

  results <- tibble(
    variable = variable,
    plot_mode = "within_phase",
    condition = condition_filter,
    condition_label = condition_label,
    pre_label = pre_lab,
    post_label = post_lab,
    N = nrow(wide_phase),
    pre_M = mean(wide_phase[[pre_lab]], na.rm = TRUE),
    pre_SD = sd(wide_phase[[pre_lab]], na.rm = TRUE),
    post_M = mean(wide_phase[[post_lab]], na.rm = TRUE),
    post_SD = sd(wide_phase[[post_lab]], na.rm = TRUE),
    delta_M = mean(wide_phase$.delta, na.rm = TRUE),
    delta_SD = sd(wide_phase$.delta, na.rm = TRUE),
    V = suppressWarnings(unname(
      wilcox.test(
        wide_phase[[post_lab]],
        wide_phase[[pre_lab]],
        paired = TRUE,
        exact = FALSE
      )$statistic
    )),
    p_value = p_val,
    star = star
  )

  list(plot = p, results = results)
}

# Source line 10091: save_pub_rope_violin
save_pub_rope_violin <- function(
    model_name,
    dat_df,
    variable,
    pre_phase,
    post_phase,
    mode = c("comparative_delta", "within_phase"),
    condition_filter = NULL,
    prior = "medium",
    parameter = NULL,

    # data columns
    phase_col = "phase",
    subject_col = "subject",
    condition_col = "condition",
    analytic_subjects = NULL,

    # labels / colors
    phase_name = c(
      rs2 = "Pre",
      test_avg = "Intervention",
      rs3 = "Post",
      rs4 = "Late recovery",
      pre = "Pre",
      post = "Post"
    ),
    phase_cols = c(
      "Pre" = "#4E79A7",
      "Intervention" = "#E15759",
      "Post" = "#59A14F",
      "Late recovery" = "#B07AA1"
    ),
    condition_cols = c(
      "Control breathing" = "#FF914C",
      "Deep coherent breathing" = "#16F3FD"
    ),
    control_first = TRUE,

    # model / rope objects
    hrv_processed_dir = NULL,
    model_meta = NULL,
    rope_summary_tbl = NULL,
    rope_fdr_tbl = NULL,
    fit_path = NULL,
    model_dir = NULL,
    family_name = NULL,
    save_prefix = NULL,

    # ROPE
    rope_upper = 0.10,

    # saving
    fig_out_dir,
    save_plot = TRUE,
    save_pdf = FALSE,
    width = 9.2,
    height = 8.6,
    dpi = 600,
    base_size = 20,
    include_condition_in_filename = FALSE
) {

  mode <- match.arg(mode)

  if (is.null(hrv_processed_dir)) {
    hrv_processed_dir <- get_global_if_exists("hrv_processed_dir")
  }

  if (is.null(model_meta)) {
    model_meta <- get_global_if_exists("model_meta")
  }

  if (is.null(rope_summary_tbl)) {
    rope_summary_tbl <- get_global_if_exists("rope_summary_table")
  }

  if (is.null(rope_fdr_tbl)) {
    rope_fdr_tbl <- get_global_if_exists("rope_fdr_table")
  }

  if (!dir.exists(fig_out_dir)) {
    dir.create(fig_out_dir, recursive = TRUE, showWarnings = FALSE)
  }

  if (mode == "within_phase" && is.null(condition_filter)) {
    condition_filter <- infer_condition_from_model(model_name)

    if (is.null(condition_filter)) {
      stop(
        "`condition_filter` is required for within-condition plots unless it can be inferred from `model_name`.",
        call. = FALSE
      )
    }
  }

  parameter <- infer_parameter_from_model(
    model_name = model_name,
    mode = mode,
    parameter = parameter,
    model_meta = model_meta
  )

  file_info <- resolve_model_files(
    model_name = model_name,
    variable = variable,
    prior = prior,
    hrv_processed_dir = hrv_processed_dir,
    model_meta = model_meta,
    fit_path = fit_path,
    model_dir = model_dir,
    family_name = family_name,
    save_prefix = save_prefix
  )

  fit <- readRDS(file_info$fit_path)

  rope_row <- extract_rope_row(
    tbl = rope_summary_tbl,
    model_name = model_name,
    variable = variable,
    parameter = parameter,
    prior = prior,
    family_name = file_info$family_name
  )

  fdr_row <- extract_rope_row(
    tbl = rope_fdr_tbl,
    model_name = model_name,
    variable = variable,
    parameter = parameter,
    prior = prior,
    family_name = file_info$family_name
  )

  rope_low <- first_num(rope_row, c("ROPE_low"))
  rope_high <- first_num(rope_row, c("ROPE_high"))

  if (is.na(rope_low)) rope_low <- -abs(rope_upper)
  if (is.na(rope_high)) rope_high <- abs(rope_upper)

  rope_note <- format_rope_note(rope_row, fdr_row)
  if (!nzchar(rope_note)) {
    rope_note <- "BF = NA | ROPE = NA | BF_ROPE = NA"
  }

  obs_df <- prepare_phase_observed_df(
    dat_df = dat_df,
    variable = variable,
    pre_phase = pre_phase,
    post_phase = post_phase,
    phase_col = phase_col,
    subject_col = subject_col,
    condition_col = condition_col,
    analytic_subjects = analytic_subjects,
    phase_name = phase_name
  )

  variable_label <- get_var_label_safe(variable)

  rope_panel <- make_rope_density_panel(
    fit = fit,
    parameter = parameter,
    variable_label = variable_label,
    rope_low = rope_low,
    rope_high = rope_high,
    rope_note = rope_note,
    base_size = base_size
  )

  violin_obj <- if (mode == "comparative_delta") {
    make_comparative_delta_panel(
      obs_df = obs_df,
      variable = variable,
      pre_phase = pre_phase,
      post_phase = post_phase,
      phase_name = phase_name,
      condition_cols = condition_cols,
      control_first = control_first,
      base_size = base_size
    )
  } else {
    make_within_phase_panel(
      obs_df = obs_df,
      variable = variable,
      pre_phase = pre_phase,
      post_phase = post_phase,
      phase_name = phase_name,
      phase_cols = phase_cols,
      condition_filter = condition_filter,
      base_size = base_size
    )
  }

  combined_plot <- rope_panel / violin_obj$plot +
    patchwork::plot_layout(heights = c(0.95, 2.15))

  condition_filter <- if (
    isTRUE(include_condition_in_filename) &&
    !is.null(condition_filter) &&
    !identical(condition_filter, "both_conditions")
  ) {
    paste0(sanitize_filename(condition_filter))
  } else {
    ""
  }

  file_base <- file.path(
    fig_out_dir,
    safe_file_key(c(
      "Figure_ROPE_violin",
      model_name,
      prior,
      variable,
      pre_phase,
      "to",
      post_phase,
      mode,
      condition_filter
    ))
  )

  png_path <- paste0(file_base, ".png")
  pdf_path <- paste0(file_base, ".pdf")

  if (save_plot) {
    png_device <- if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png
    } else {
      "png"
    }

    ggsave(
      filename = png_path,
      plot = combined_plot,
      width = width,
      height = height,
      dpi = dpi,
      device = png_device,
      bg = "white"
    )

    if (isTRUE(save_pdf)) {
      ggsave(
        filename = pdf_path,
        plot = combined_plot,
        width = width,
        height = height,
        device = grDevices::cairo_pdf,
        bg = "white"
      )
    }
  }

  results <- violin_obj$results %>%
    mutate(
      model = model_name,
      prior = prior,
      family = file_info$family_name,
      parameter = parameter,
      rope_low = rope_low,
      rope_high = rope_high,
      rope_percentage = first_num(rope_row, c("ROPE_Percentage", "p_ROPE")),
      bayes_factor = first_num(rope_row, c("bayes_factor", "bf_against_null", "BF10")),
      rope_decision = first_chr(fdr_row, c("rope_decision", "decision")),
      png_path = png_path,
      pdf_path = ifelse(save_pdf, pdf_path, NA_character_)
    )

  list(
    plot = combined_plot,
    rope_plot = rope_panel,
    violin_plot = violin_obj$plot,
    results = results,
    files = list(
      png = png_path,
      pdf = if (save_pdf) pdf_path else NULL,
      fit = file_info$fit_path
    )
  )
}

# Source line 10376: save_pub_rope_violin_batch
save_pub_rope_violin_batch <- function(
    variables,
    ...
) {
  out <- purrr::map(
    variables,
    function(v) save_pub_rope_violin(variable = v, ...)
  )

  names(out) <- variables

  list(
    results = dplyr::bind_rows(purrr::map(out, "results")),
    plots = purrr::map(out, "plot"),
    objects = out
  )
}

# Source line 10638: auto_rope_panel_spec
auto_rope_panel_spec <- function(
    rope_summary_table,
    rope_fdr_table,
    model_name,
    prior = "medium",
    parameter = "conditiondeep",
    variables = NULL,
    strong_bf_min = 3,
    suggestive_bf_min = 3,
    equivalence_rope_pct_min = 95
) {

  get_num <- function(df, cols) {
    hit <- intersect(cols, names(df))
    if (length(hit) == 0) return(rep(NA_real_, nrow(df)))
    out <- suppressWarnings(as.numeric(df[[hit[1]]]))
    if (length(hit) > 1) {
      for (h in hit[-1]) {
        out <- dplyr::coalesce(out, suppressWarnings(as.numeric(df[[h]])))
      }
    }
    out
  }

  get_lgl <- function(df, cols) {
    hit <- intersect(cols, names(df))
    if (length(hit) == 0) return(rep(FALSE, nrow(df)))
    dplyr::coalesce(as.logical(df[[hit[1]]]), FALSE)
  }

  get_chr <- function(df, cols) {
    hit <- intersect(cols, names(df))
    if (length(hit) == 0) return(rep("", nrow(df)))
    dplyr::coalesce(as.character(df[[hit[1]]]), "")
  }

  param_use <- c(parameter, gsub(":", "_", parameter))

  rope_i <- rope_summary_table %>%
    dplyr::filter(
      model == model_name,
      prior == !!prior,
      param %in% param_use
    )

  fdr_i <- rope_fdr_table %>%
    dplyr::filter(
      model == model_name,
      prior == !!prior,
      param %in% param_use
    )

  if (!is.null(variables)) {
    rope_i <- rope_i %>% dplyr::filter(variable %in% variables)
    fdr_i  <- fdr_i  %>% dplyr::filter(variable %in% variables)
  }

  joined <- rope_i %>%
    dplyr::left_join(
      fdr_i %>%
        dplyr::select(
          model, prior, family, variable, param,
          dplyr::any_of(c(
            "discover",
            "rope_decision",
            "rope_local_fdr",
            "cum_fdr"
          ))
        ),
      by = c("model", "prior", "family", "variable", "param")
    )

  joined %>%
    dplyr::mutate(
      bf = get_num(
        joined,
        c("bayes_factor", "bf_against_null", "BF10", "bf_for_alternative")
      ),
      rope_pct = get_num(
        joined,
        c("ROPE_Percentage", "p_ROPE", "rope_percentage")
      ),
      rope_pct = dplyr::if_else(
        !is.na(rope_pct) & rope_pct <= 1,
        100 * rope_pct,
        rope_pct
      ),
      discover = get_lgl(joined, "discover"),
      decision = tolower(get_chr(joined, c("rope_decision", "decision"))),

      equivalent_flag =
        stringr::str_detect(decision, "equiv|null|inside|practical") |
        (!is.na(rope_pct) & rope_pct >= equivalence_rope_pct_min),

      strong_flag =
        discover &
        !equivalent_flag &
        !is.na(bf) &
        bf >= strong_bf_min,

      suggestive_flag =
        !strong_flag &
        !equivalent_flag &
        !is.na(bf) &
        bf >= suggestive_bf_min,

      section = dplyr::case_when(
        strong_flag ~ "strong",
        suggestive_flag ~ "suggestive",
        equivalent_flag ~ "equivalent",
        TRUE ~ "hide"
      ),

      section_rank = dplyr::case_when(
        section == "strong" ~ 1L,
        section == "suggestive" ~ 2L,
        section == "equivalent" ~ 3L,
        TRUE ~ 4L
      ),
      evidence_rank = dplyr::case_when(
        section == "equivalent" ~ rope_pct,
        TRUE ~ bf
      )
    ) %>%
    dplyr::arrange(section_rank, dplyr::desc(evidence_rank)) %>%
    dplyr::filter(section != "hide") %>%
    dplyr::distinct(section, variable, .keep_all = TRUE) %>%
    dplyr::select(
      section,
      variable,
      bf,
      rope_pct,
      discover,
      decision,
      dplyr::any_of(c("rope_local_fdr", "cum_fdr"))
    )
}

# Source line 10780: find_saved_rope_png
find_saved_rope_png <- function(
    fig_dir,
    model_name,
    prior,
    variable,
    pre_phase,
    post_phase,
    mode,
    condition = "both_conditions"
) {

  pngs <- list.files(
    fig_dir,
    pattern = "\\.png$",
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(pngs) == 0) {
    warning("No PNG files found in: ", fig_dir, call. = FALSE)
    return(NA_character_)
  }

  bn <- basename(pngs)

  # Old filename style:
  # Figure_ROPE_violin_model1i_medium_lf_hf_ratio_rs2_to_rs3_comparative_delta.png
  old_exact <- paste0(
    "Figure_ROPE_violin_",
    model_name, "_",
    prior, "_",
    variable, "_",
    pre_phase, "_to_",
    post_phase, "_",
    mode,
    ".png"
  )

  # New filename style:
  # Figure_ROPE_violin_model_model1i_prior_medium_var_lf_hf_ratio_pre_rs2_Pre_...
  new_bits <- c(
    "Figure_ROPE_violin",
    paste0("model_", model_name),
    paste0("prior_", prior),
    paste0("var_", variable),
    paste0("pre_", pre_phase),
    paste0("post_", post_phase),
    paste0("mode_", mode)
  )

  old_hit <- pngs[bn == old_exact]

  new_hit <- pngs[
    purrr::map_lgl(
      bn,
      function(x) {
        all(purrr::map_lgl(
          new_bits,
          function(b) stringr::str_detect(x, stringr::fixed(b))
        ))
      }
    )
  ]

  hit <- unique(c(old_hit, new_hit))

  if (length(hit) == 0) {
    warning(
      "Missing PNG for: ", variable,
      "\nExpected old style: ", old_exact,
      "\nOr newer style containing: ", paste(new_bits, collapse = " | "),
      call. = FALSE
    )
    return(NA_character_)
  }

  hit[which.max(file.info(hit)$mtime)]
}

# Source line 10863: img_cell
img_cell <- function(
    path,
    w = 1800,
    h = 1700,
    bg = "white",
    remove_x_axis_text = TRUE,
    bottom_crop_px = 270
) {

  img <- magick::image_read(path)

  # IMPORTANT: do NOT trim, otherwise each panel gets a different bounding box
  # img <- magick::image_trim(img)

  if (isTRUE(remove_x_axis_text) && bottom_crop_px > 0) {
    info <- magick::image_info(img)
    img <- magick::image_crop(
      img,
      geometry = paste0(info$width, "x", max(1, info$height - bottom_crop_px), "+0+0")
    )
  }

  img %>%
    magick::image_resize(paste0(w, "x", h - 80, "!")) %>%
    magick::image_extent(
      paste0(w, "x", h),
      gravity = "south",
      color = bg
    )
}

# Source line 10894: heading_img
heading_img <- function(text, width, height = 220, size = 120, color = "black" ,bg = "white",left_pad=30) {
  magick::image_blank(
    width = width,
    height = height,
    color = bg
  ) %>%
    magick::image_annotate(
      text = text,
      gravity = "west",
      location = paste0("+", left_pad, "+0"),
      size = size,
      weight = 700,
      color = color
    )
}

# Source line 10910: section_grid
section_grid <- function(
    paths,
    heading,
    ncol = 3,
    cell_w = 2500,
    cell_h = 2300,
    remove_x_axis_text = TRUE,
    bottom_crop_px = 95,
    heading_color = "black"
) {

  paths <- paths[!is.na(paths)]
  if (length(paths) == 0) return(NULL)

  cells <- purrr::map(
    paths,
    img_cell,
    w = cell_w,
    h = cell_h,
    remove_x_axis_text = remove_x_axis_text,
    bottom_crop_px = bottom_crop_px
  )

  nrow <- ceiling(length(cells) / ncol)
  n_blank <- nrow * ncol - length(cells)

  if (n_blank > 0) {
    cells <- c(
      cells,
      replicate(
        n_blank,
        magick::image_blank(cell_w, cell_h, "white"),
        simplify = FALSE
      )
    )
  }

  rows <- purrr::map(seq_len(nrow), \(i) {
    idx <- ((i - 1) * ncol + 1):(i * ncol)
    magick::image_append(magick::image_join(cells[idx]), stack = FALSE)
  })

  grid <- magick::image_append(magick::image_join(rows), stack = TRUE)
  head <- heading_img(heading, width = cell_w * ncol, color = heading_color)

  magick::image_append(magick::image_join(list(head, grid)), stack = TRUE)
}

# Source line 10958: make_shared_x_legend
make_shared_x_legend <- function(
    width,
    mode,
    pre_phase,
    post_phase,
    phase_name = c(
      rs2 = "Pre",
      test_avg = "Intervention",
      rs3 = "Post",
      rs4 = "Late recovery",
      pre = "Pre",
      post = "Post"
    ),
    condition_cols = c(
      "Control breathing" = "#FF914C",
      "Deep coherent breathing" = "#16F3FD"
    ),
    phase_cols = c(
      "Pre" = "#4E79A7",
      "Intervention" = "#E15759",
      "Post" = "#59A14F",
      "Late recovery" = "#B07AA1"
    ),
    height = 320,
    item_h = 260,
    box = 82,
    text_size = 92,
    bg = "white"
) {

  if (mode == "comparative_delta") {
    legend_labels <- c("Control", "Deep coherent")
    legend_cols <- unname(condition_cols[c(
      "Control breathing",
      "Deep coherent breathing"
    )])
  } else {
    legend_labels <- unname(phase_name[c(pre_phase, post_phase)])
    legend_cols <- unname(phase_cols[legend_labels])
  }

  if (any(is.na(legend_cols))) {
    stop(
      "Legend colors could not be resolved. Check `mode`, `phase_cols`, and `condition_cols`.",
      call. = FALSE
    )
  }

  one_item <- function(label, col) {

    box_img <- magick::image_blank(box, box, col) %>%
      magick::image_border("black", "2x2") %>%
      magick::image_extent(
        paste0(box + 40, "x", item_h),
        gravity = "center",
        color = bg
      )

    text_img <- magick::image_blank(900, item_h, bg) %>%
      magick::image_annotate(
        text = label,
        gravity = "west",
        location = "+0+0",
        size = text_size,
        color = "black"
      )

    magick::image_append(
      magick::image_join(list(box_img, text_img)),
      stack = FALSE
    )
  }

  items <- purrr::map2(legend_labels, legend_cols, one_item)

  legend_row <- magick::image_append(
    magick::image_join(items),
    stack = FALSE
  )

  magick::image_extent(
    legend_row,
    geometry = paste0(width, "x", height),
    gravity = "center",
    color = bg
  )
}

# Source line 11050: save_auto_rope_panel
save_auto_rope_panel <- function(
    fig_dir,
    out_file,
    rope_summary_table,
    rope_fdr_table,
    model_name,
    prior = c(model1 = "medium", model2 = "wide"),
    parameter = "conditiondeep",
    variables,
    variable_order = NULL,
    pre_phase,
    post_phase,
    mode = "comparative_delta",
    condition = "both_conditions",
    strong_bf_min = 3,
    suggestive_bf_min = 2,
    equivalence_bf_rope_min = 3,
    sections_to_include = c("strong", "equivalent", "suggestive"),
    max_panels_per_section = Inf,
    max_ncol = 3,
    strong_ncol = 3,
    other_ncol = 3,
    cell_w = 2500,
    cell_h = 2300,
    dpi = 600,
    outcome_label = "HRV",
    remove_x_axis_text = TRUE,
    bottom_crop_px = 560,
    add_shared_x_legend = TRUE,
    legend_h = 600,
    # labels / colors
    phase_name = c(
      rs2 = "Pre",
      test_avg = "Intervention",
      rs3 = "Post",
      rs4 = "Late recovery",
      pre = "Pre",
      post = "Post"
    ),
    phase_cols = c(
      "Pre" = "#4E79A7",
      "Intervention" = "#E15759",
      "Post" = "#59A14F",
      "Late recovery" = "#B07AA1"
    ),
    condition_cols = c(
      "Control breathing" = "#FF914C",
      "Deep coherent breathing" = "#16F3FD"
    ),
    show_inconclusive = TRUE,
    section_headings = NULL,
    section_heading_colors = NULL
) {

  # ------------------------------------------------------------
  # Helpers
  # ------------------------------------------------------------

  get_by_model <- function(x, model_i) {
    if (length(x) == 1) return(unname(x))
    if (!is.null(names(x)) && model_i %in% names(x)) return(unname(x[[model_i]]))

    stop(
      "Argument must be length 1 or a named vector containing model `",
      model_i,
      "`.",
      call. = FALSE
    )
  }

  get_num1 <- function(df, cols) {
    hit <- intersect(cols, names(df))
    if (nrow(df) == 0 || length(hit) == 0) return(NA_real_)

    out <- suppressWarnings(as.numeric(df[[hit[1]]][1]))

    if (length(hit) > 1) {
      for (h in hit[-1]) {
        out <- dplyr::coalesce(
          out,
          suppressWarnings(as.numeric(df[[h]][1]))
        )
      }
    }

    out
  }

  get_chr1 <- function(df, cols) {
    hit <- intersect(cols, names(df))
    if (nrow(df) == 0 || length(hit) == 0) return("")

    out <- as.character(df[[hit[1]]][1])

    if (length(hit) > 1) {
      for (h in hit[-1]) {
        out <- dplyr::coalesce(out, as.character(df[[h]][1]))
      }
    }

    dplyr::coalesce(out, "")
  }

  get_lgl1 <- function(df, cols) {
    hit <- intersect(cols, names(df))
    if (nrow(df) == 0 || length(hit) == 0) return(FALSE)
    dplyr::coalesce(as.logical(df[[hit[1]]][1]), FALSE)
  }

  standardize_param_col <- function(df) {
    if (!"param" %in% names(df) && "hypothesis_parameter" %in% names(df)) {
      df <- df %>%
        dplyr::mutate(param = .data$hypothesis_parameter)
    }
    df
  }

  rope_summary_table <- standardize_param_col(rope_summary_table)
  rope_fdr_table <- standardize_param_col(rope_fdr_table)

  contrast_label <- dplyr::case_when(
    mode[1] == "comparative_delta" ~ "Between-condition",
    mode[1] == "within_phase" ~ "Within-condition",
    TRUE ~ "Model-based"
  )

  model_candidates <- as.character(model_name)

  # ------------------------------------------------------------
  # Build mixed-model specification
  # ------------------------------------------------------------

  spec <- purrr::map_dfr(variables, function(variable_i) {

    hits <- purrr::map_dfr(model_candidates, function(model_i) {

      prior_i <- get_by_model(prior, model_i)
      parameter_i <- get_by_model(parameter, model_i)
      pre_i <- get_by_model(pre_phase, model_i)
      post_i <- get_by_model(post_phase, model_i)
      mode_i <- get_by_model(mode, model_i)
      condition_i <- get_by_model(condition, model_i)

      param_use <- c(parameter_i, gsub(":", "_", parameter_i))

      rope_row <- rope_summary_table %>%
        dplyr::filter(
          .data$model == model_i,
          .data$prior == prior_i,
          .data$variable == variable_i,
          .data$param %in% param_use
        ) %>%
        dplyr::slice(1)

      fdr_row <- rope_fdr_table %>%
        dplyr::filter(
          .data$model == model_i,
          .data$prior == prior_i,
          .data$variable == variable_i,
          .data$param %in% param_use
        ) %>%
        dplyr::slice(1)

      if (nrow(rope_row) == 0) {
        return(tibble::tibble())
      }

      bf <- get_num1(
        rope_row,
        c(
          "bayes_factor",
          "bf_against_null",
          "BF",
          "BF10",
          "bf_for_alternative"
        )
      )

      bf_rope <- get_num1(
        rope_row,
        c("rope_inside")
      )

      rope_pct <- get_num1(
        rope_row,
        c("p_ROPE")
      )

      if (!is.na(rope_pct) && rope_pct <= 1) {
        rope_pct <- 100 * rope_pct
      }

      discover <- get_lgl1(fdr_row, "discover")
      decision <- tolower(get_chr1(fdr_row, c("rope_decision", "decision")))

      strong_flag <-
        discover &&
        !is.na(bf) &&
        bf >= strong_bf_min

      suggestive_flag <-
        !strong_flag &&
        !is.na(bf) &&
        bf > suggestive_bf_min

      equivalent_flag <-
        !strong_flag &&
        !suggestive_flag &&
        !is.na(bf_rope) &&
        bf_rope >= equivalence_bf_rope_min

      inconclusive_flag <-
        !equivalent_flag &&
        !strong_flag &&
        !suggestive_flag

      section <- dplyr::case_when(
        equivalent_flag ~ "equivalent",
        strong_flag ~ "strong",
        suggestive_flag ~ "suggestive",
        isTRUE(show_inconclusive) && inconclusive_flag ~ "inconclusive",
        TRUE ~ "hide"
      )

      evidence_rank <- dplyr::case_when(
        section == "equivalent" ~ bf_rope,
        TRUE ~ bf
      )

      png_i <- find_saved_rope_png(
        fig_dir = fig_dir,
        model_name = model_i,
        prior = prior_i,
        variable = variable_i,
        pre_phase = pre_i,
        post_phase = post_i,
        mode = mode_i,
        condition = condition_i
      )

      tibble::tibble(
        section = section,
        section_rank = dplyr::case_when(
          section == "strong" ~ 1L,
          section == "equivalent" ~ 2L,
          section == "suggestive" ~ 3L,
          TRUE ~ 4L
        ),
        variable = variable_i,
        model = model_i,
        prior = prior_i,
        parameter = parameter_i,
        pre_phase = pre_i,
        post_phase = post_i,
        mode = mode_i,
        condition = condition_i,
        bf = bf,
        bf_rope = bf_rope,
        rope_pct = rope_pct,
        discover = discover,
        decision = decision,
        evidence_rank = evidence_rank,
        png = png_i
      )
    })

    if (nrow(hits) == 0) {
      warning("No ROPE row found for variable: ", variable_i, call. = FALSE)
      return(tibble::tibble())
    }

    hits %>%
      dplyr::arrange(
        .data$section_rank,
        dplyr::desc(.data$evidence_rank)
      ) %>%
      dplyr::slice(1)
  }) %>%
    dplyr::filter(section != "hide") %>%
    dplyr::arrange(
      section_rank,
      dplyr::desc(evidence_rank)
    )

  missing_pngs <- spec %>%
    dplyr::filter(is.na(png)) %>%
    dplyr::pull(variable)

  if (length(missing_pngs) > 0) {
    message(
      "Missing PNGs for these variables:\n",
      paste(missing_pngs, collapse = ", ")
    )
  }

  spec_present <- spec %>%
    dplyr::filter(
      !is.na(png),
      section %in% sections_to_include
    ) %>%
    dplyr::group_by(section) %>%
    dplyr::arrange(
      dplyr::desc(evidence_rank),
      .by_group = TRUE
    ) %>%
    dplyr::ungroup()

  if (is.finite(max_panels_per_section)) {
    spec_present <- spec_present %>%
      dplyr::group_by(section) %>%
      dplyr::slice_head(n = max_panels_per_section) %>%
      dplyr::ungroup()
  }

  if (nrow(spec_present) == 0) {
    stop(
      "No matching PNGs were found. Check `fig_dir`, `model_name`, `prior`, ",
      "`pre_phase`, `post_phase`, `mode`, and filename pattern.\n\n",
      "Current fig_dir:\n", fig_dir,
      call. = FALSE
    )
  }

  has_strong <- any(spec_present$section == "strong")
  has_equivalent <- any(spec_present$section == "equivalent")
  has_suggestive <- any(spec_present$section == "suggestive")

  resolve_section_heading <- function(section_name, default_heading) {

    if (is.null(section_headings)) {
      return(default_heading)
    }

    if (is.null(names(section_headings))) {
      stop(
        "`section_headings` must be a named character vector, e.g. ",
        'c(equivalent = "a. Practical equivalence", suggestive = "b. Candidate effects").',
        call. = FALSE
      )
    }

    if (section_name %in% names(section_headings)) {
      return(unname(section_headings[[section_name]]))
    }

    default_heading
  }

  resolve_section_heading_color <- function(section_name) {

    if (is.null(section_heading_colors)) {
      return("black")
    }

    if (is.null(names(section_heading_colors))) {
      stop("`section_heading_colors` must be a named character vector.", call. = FALSE)
    }

    if (section_name %in% names(section_heading_colors)) {
      return(unname(section_heading_colors[[section_name]]))
    }

    "black"
  }

  # single_lower_panel <- xor(has_suggestive, has_equivalent)
  #
  # suggestive_ncol <- if (single_lower_panel) strong_ncol else other_ncol
  # equivalent_ncol <- if (single_lower_panel) strong_ncol else other_ncol

  n_suggestive <- sum(spec_present$section == "suggestive")
  n_equivalent <- sum(spec_present$section == "equivalent")
  n_strong <- sum(spec_present$section == "strong")

  section_ncol <- function(n) {
    if (n <= 0) {
      1L
    } else {
      min(as.integer(max_ncol), as.integer(n))
    }
  }

  n_strong <- sum(spec_present$section == "strong")
  n_suggestive <- sum(spec_present$section == "suggestive")
  n_equivalent <- sum(spec_present$section == "equivalent")

  strong_ncol_use <- section_ncol(n_strong)
  suggestive_ncol <- section_ncol(n_suggestive)
  equivalent_ncol <- section_ncol(n_equivalent)

  arrange_for_plot <- function(df) {

    if (is.null(variable_order)) {
      return(
        df %>%
          dplyr::arrange(dplyr::desc(.data$evidence_rank))
      )
    }

    df %>%
      dplyr::mutate(
        .manual_order = match(.data$variable, variable_order),
        .manual_order = dplyr::if_else(
          is.na(.data$.manual_order),
          Inf,
          as.numeric(.data$.manual_order)
        )
      ) %>%
      dplyr::arrange(
        .data$.manual_order,
        dplyr::desc(.data$evidence_rank)
      ) %>%
      dplyr::select(-.data$.manual_order)
  }

  make_panel <- function(section_name, heading, ncol) {

    heading <- resolve_section_heading(
      section_name = section_name,
      default_heading = heading
    )

    section_grid(
      paths = spec_present %>%
        dplyr::filter(section == section_name) %>%
        arrange_for_plot() %>%
        dplyr::pull(png),
      heading = heading,
      heading_color = resolve_section_heading_color(section_name),
      ncol = ncol,
      cell_w = cell_w,
      cell_h = cell_h,
      remove_x_axis_text = remove_x_axis_text,
      bottom_crop_px = bottom_crop_px
    )
  }
  # ------------------------------------------------------------
  # Layout
  # ------------------------------------------------------------

  if (has_strong) {

    strong <- make_panel(
      section_name = "strong",
      heading = paste0(
        "a. Strong ",
        contrast_label,
        " ",
        outcome_label,
        " changes"
      ),
      ncol = strong_ncol_use
    )

    suggestive <- if (has_suggestive) {
      make_panel(
        section_name = "suggestive",
        heading = paste0(
          "b. Suggestive but inconclusive ",
          outcome_label,
          " changes"
        ),
        ncol = suggestive_ncol
      )
    } else {
      NULL
    }

    equivalent <- if (has_equivalent) {
      make_panel(
        section_name = "equivalent",
        heading = if (has_suggestive) {
          paste0("c. Practically equivalent ", outcome_label, " changes")
        } else {
          paste0("b. Practically equivalent ", outcome_label, " changes")
        },
        ncol = equivalent_ncol
      )
    } else {
      NULL
    }

    lower_panels <- purrr::compact(list(suggestive, equivalent))

    if (length(lower_panels) >= 2) {

      lower_w <- max(
        purrr::map_int(lower_panels, \(x) magick::image_info(x)$width)
      )

      lower_panels <- purrr::map(
        lower_panels,
        \(x) magick::image_extent(
          x,
          geometry = paste0(lower_w, "x", magick::image_info(x)$height),
          gravity = "northwest",
          color = "white"
        )
      )

      lower <- magick::image_append(
        magick::image_join(lower_panels),
        stack = TRUE
      )

    } else if (length(lower_panels) == 1) {
      lower <- lower_panels[[1]]
    } else {
      lower <- NULL
    }

    panels <- purrr::compact(list(strong, lower))
  }

  if (!has_strong) {

    equivalent <- if (has_equivalent) {
      make_panel(
        section_name = "equivalent",
        heading = paste0(
          "a. Practically equivalent ",
          contrast_label,
          " ",
          outcome_label,
          " changes"
        ),
        ncol = equivalent_ncol
      )
    } else {
      NULL
    }

    suggestive <- if (has_suggestive) {
      make_panel(
        section_name = "suggestive",
        heading = if (has_equivalent) {
          paste0(
            "b. Suggestive but inconclusive ",
            outcome_label,
            " changes"
          )
        } else {
          paste0(
            "a. Suggestive but inconclusive ",
            contrast_label,
            " ",
            outcome_label,
            " changes"
          )
        },
        ncol = suggestive_ncol
      )
    } else {
      NULL
    }

    panels <- purrr::compact(list(equivalent, suggestive))
  }

  if (length(panels) == 0) {
    stop("No non-empty section panels could be created.", call. = FALSE)
  }

  final_w <- max(
    purrr::map_int(panels, \(x) magick::image_info(x)$width)
  )

  panels <- purrr::map(
    panels,
    \(x) magick::image_extent(
      x,
      geometry = paste0(final_w, "x", magick::image_info(x)$height),
      gravity = "northwest",
      color = "white"
    )
  )

  final <- magick::image_append(
    magick::image_join(panels),
    stack = TRUE
  )

  if (isTRUE(add_shared_x_legend)) {

    shared_legend <- make_shared_x_legend(
      width = final_w,
      mode = mode[1],
      pre_phase = pre_phase[1],
      post_phase = post_phase[1],
      phase_name = phase_name,
      condition_cols = condition_cols,
      phase_cols = phase_cols,
      height = legend_h
    )

    final <- magick::image_append(
      magick::image_join(list(final, shared_legend)),
      stack = TRUE
    )
  }

  magick::image_write(
    final,
    path = out_file,
    density = dpi
  )

  message("Saved final panel: ", out_file)

  invisible(
    list(
      panel = final,
      spec = spec_present,
      missing = missing_pngs
    )
  )
}

# Source line 11965: get_fixed_effect_params_from_fit
get_fixed_effect_params_from_fit <- function(fit) {
  posterior::as_draws_df(fit) %>%
    as.data.frame() %>%
    names() %>%
    purrr::keep(~ grepl("^b_", .x)) %>%
    strip_b_parameter()
}

# Source line 11973: should_compute_allcoef_rope_for_variable
should_compute_allcoef_rope_for_variable <- function(
    existing_tbl,
    model_type,
    family_name,
    prior_setting,
    variable,
    expected_params,
    overwrite = FALSE
) {
  if (isTRUE(overwrite)) return(TRUE)
  if (is.null(existing_tbl) || nrow(existing_tbl) == 0) return(TRUE)

  needed <- tibble::tibble(
    model = model_type,
    family = family_name,
    prior = prior_setting,
    variable = variable,
    param = expected_params
  )

  existing_keys <- existing_tbl %>%
    dplyr::select(dplyr::any_of(c("model", "family", "prior", "variable", "param"))) %>%
    dplyr::distinct()

  missing_rows <- needed %>%
    dplyr::anti_join(
      existing_keys,
      by = c("model", "family", "prior", "variable", "param")
    )

  nrow(missing_rows) > 0
}

# Source line 12006: run_model_specific_allcoef_rope_tables
run_model_specific_allcoef_rope_tables <- function(
    model_types_to_process = model_types,
    prior_settings_to_process = prior_settings,
    rope_upper = rope_upper_default,
    fdr_q = 0.05,
    overwrite = overwrite_model_specific_rope
) {

  for (model_type in model_types_to_process) {
    for (priors in prior_settings_to_process) {

      prior_setting <- priors
      prior_tag <- prior_setting

      meta_row <- model_meta %>%
        dplyr::filter(model_type == !!model_type)

      if (nrow(meta_row) != 1) {
        message("Skipping all-coef ROPE; model_meta missing/duplicated: ", model_type)
        next
      }

      dir_name <- meta_row$dir_name[[1]]
      prefix_base <- meta_row$prefix_base[[1]]
      vars_use <- get_vars_for_model(model_type)
      var_specs_use <- get_specs_for_model(model_type)

      out_dir <- file.path(
        hrv_processed_dir,
        paste0("brms_confirmatory_models_auto_family_", prior_tag),
        dir_name
      )

      if (!dir.exists(out_dir)) {
        message("Skipping all-coef ROPE because folder does not exist: ", out_dir)
        next
      }

      allcoef_rope_path <- file.path(
        out_dir,
        paste0("all_rope_allcoef_", prefix_base, "_mixed_family_summary.csv")
      )

      allcoef_fdr_path <- file.path(
        out_dir,
        paste0("bayesian_fdr_rope_allcoef_", prefix_base, "_mixed_family.csv")
      )

      existing_allcoef <- if (file.exists(allcoef_rope_path)) {
        readr::read_csv(allcoef_rope_path, show_col_types = FALSE)
      } else {
        NULL
      }

      new_allcoef_list <- list()

      message(
        "Model-specific all-coef ROPE | model = ", model_type,
        " | prior = ", prior_setting
      )

      for (v in vars_use) {

        if (is.null(var_specs_use[[v]])) next

        family_name <- var_specs_use[[v]]$info$family_used[[1]]
        save_prefix <- make_save_prefix(prefix_base, family_name)

        fit_file <- file.path(out_dir, paste0(save_prefix, "_", v, ".rds"))

        if (!file.exists(fit_file)) {
          message("Skipping all-coef ROPE because fit file does not exist: ", fit_file)
          next
        }

        fit <- readRDS(fit_file)
        expected_params <- get_fixed_effect_params_from_fit(fit)

        if (
          !should_compute_allcoef_rope_for_variable(
            existing_tbl = existing_allcoef,
            model_type = model_type,
            family_name = family_name,
            prior_setting = prior_setting,
            variable = v,
            expected_params = expected_params,
            overwrite = overwrite
          )
        ) {
          message(
            "Skipping all-coef ROPE already complete | ",
            "model = ", model_type,
            " | prior = ", prior_setting,
            " | variable = ", v
          )
          next
        }

        rope_res <- interpret_fit(
          fit = fit,
          rope_upper = rope_upper,
          parameters = NULL,   # all fixed coefficients
          complete_verbal_description = FALSE,
          skip_rope_bf = FALSE,
          compute_model_fit = FALSE,
          save_rope_plot = FALSE,
          out_dir = out_dir,
          var_name = v,
          save_prefix = save_prefix
        )

        if (is.null(rope_res)) next

        one_allcoef <- rope_res$summary_df %>%
          dplyr::mutate(
            model = model_type,
            family = family_name,
            prior = prior_setting,
            variable = v,
            param = hypothesis_parameter,
            skew_raw = var_specs_use[[v]]$info$skew_raw[[1]],
            transform_used = var_specs_use[[v]]$info$transform_used[[1]],
            suggested_family = var_specs_use[[v]]$info$suggested_family[[1]],
            family_used = var_specs_use[[v]]$info$family_used[[1]],
            .before = 1
          )

        safe_write_csv(
          one_allcoef,
          file.path(out_dir, paste0("rope_allcoef_", save_prefix, "_", v, ".csv"))
        )

        new_allcoef_list[[v]] <- one_allcoef
      }

      new_allcoef_tbl <- dplyr::bind_rows(new_allcoef_list)

      allcoef_tbl <- append_new_rows_to_csv_by_key(
        new_df = new_allcoef_tbl,
        csv_path = allcoef_rope_path,
        key_cols = c("model", "family", "prior", "variable", "param")
      )

      if (is.null(allcoef_tbl) || nrow(allcoef_tbl) == 0) {
        message("No all-coef ROPE table available for ", model_type, " | ", prior_setting)
        next
      }

      # ------------------------------------------------------------
      # FDR separately for each coefficient
      # DO NOT combine y_pre, Intercept, conditiondeep, etc.
      # Each coefficient is corrected across variables only.
      # ------------------------------------------------------------

      coef_names <- allcoef_tbl %>%
        dplyr::filter(!is.na(hypothesis_parameter)) %>%
        dplyr::pull(hypothesis_parameter) %>%
        unique()

      fdr_by_coef_list <- purrr::map(coef_names, function(coef_name) {

        coef_tbl <- allcoef_tbl %>%
          dplyr::filter(hypothesis_parameter == coef_name)

        if (nrow(coef_tbl) == 0) return(NULL)

        exclude_intercept = TRUE
        if (model_type %in% c("delta_deep_only","deltai_deep_only","delta_deep_only_dass","deltas_deep_only","deltal_deep_only",
                              "delta_control_only", "delta_control_only_dass","deltai_control_only","deltas_control_only","deltal_control_only",
                              "delta_hrvbr_deep_only", "delta_hrvbr_control_only",
                              "deltai_hrvbr_deep_only", "deltai_hrvbr_control_only",
                              "deltas_hrvbr_deep_only", "deltas_hrvbr_control_only")){
          exclude_intercept = FALSE
        }

        fdr_res <- bayes_fdr_group(
          group_block = coef_tbl,
          coef = coef_name,
          coef_col = "hypothesis_parameter",
          q = fdr_q,
          lfdr_col = "ROPE_Percentage",
          exclude_intercept = exclude_intercept # FALSE only for delta_deep_only models
        )

        fdr_res$results %>%
          dplyr::mutate(
            fdr_family = "within_coefficient_across_variables",
            fdr_coefficient = coef_name,
            bayes_fdr_q = fdr_q,
            bayes_fdr_n_tested = fdr_res$n_tested,
            bayes_fdr_n_discoveries = fdr_res$n_discoveries,
            bayes_fdr_lfdr_cutoff = fdr_res$lfdr_cutoff
          )
      })

      fdr_allcoef_tbl <- dplyr::bind_rows(fdr_by_coef_list)

      safe_write_csv(
        fdr_allcoef_tbl,
        allcoef_fdr_path
      )

      message(
        "Saved model-specific all-coef ROPE/FDR | model = ", model_type,
        " | prior = ", prior_setting,
        " | allcoef rows = ", nrow(allcoef_tbl),
        " | FDR rows = ", nrow(fdr_allcoef_tbl)
      )
    }
  }

  invisible(TRUE)
}

# Source line 12224: check_model_data_by_variable
check_model_data_by_variable <- function(model_data, outcome_var) {

  model_data %>%
    mutate(
      subject_clean = as.character(as.integer(as.character(subject))),
      condition = as.character(condition),
      value = suppressWarnings(as.numeric(.data[[outcome_var]]))
    ) %>%
    filter(is.finite(value)) %>%
    distinct(subject_clean, condition) %>%
    count(subject_clean, name = "n_conditions_with_valid_outcome") %>%
    arrange(n_conditions_with_valid_outcome, as.integer(subject_clean))
}

# Source line 12307: write_csv_safe
write_csv_safe <- function(x, path) {
  if (exists("safe_write_csv")) {
    safe_write_csv(x, path)
  } else {
    readr::write_csv(x, path)
  }
}

# Source line 12318: safe_cor_test
safe_cor_test <- function(x, y, method = "pearson") {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)

  if (n < 3) {
    return(tibble(
      n = n,
      r = NA_real_,
      p = NA_real_,
      conf_low = NA_real_,
      conf_high = NA_real_,
      method = method
    ))
  }

  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = method))

  tibble(
    n = n,
    r = unname(ct$estimate),
    p = ct$p.value,
    conf_low = if (!is.null(ct$conf.int)) ct$conf.int[1] else NA_real_,
    conf_high = if (!is.null(ct$conf.int)) ct$conf.int[2] else NA_real_,
    method = method
  )
}

# Source line 12351: build_prepost_wide
build_prepost_wide <- function(dat_proc, var_name) {

  time_col <- find_prepost_col(dat_proc)

  dat_proc %>%
    mutate(
      subject = clean_subject_id(subject),
      prepost_tmp = standardize_prepost_label(.data[[time_col]]),
      value = suppressWarnings(as.numeric(.data[[var_name]]))
    ) %>%
    filter(prepost_tmp %in% c("pre", "post")) %>%
    select(subject, condition, prepost_tmp, value) %>%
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
      condition = as.character(condition),
      y_pre = suppressWarnings(as.numeric(pre)),
      y_post = suppressWarnings(as.numeric(post))
    )
}

# Source line 12387: condition_to_group
condition_to_group <- function(x) {
  x <- str_trim(str_to_lower(as.character(x)))
  case_when(
    x %in% c("control", "cb") ~ "control",
    x %in% c("deep", "db") ~ "deep",
    TRUE ~ x
  )
}

# Source line 12409: add_day_index
add_day_index <- function(wide_dat) {
  wide_dat %>%
    mutate(
      subject = clean_subject_id(subject),
      condition_key = condition_to_group(condition)
    ) %>%
    left_join(
      meta_day_lookup,
      by = c("subject", "condition_key")
    )
}

# Source line 12425: summarise_dass_zero_change
summarise_dass_zero_change <- function(dat_proc, dass_vars) {

  map_dfr(dass_vars, function(v) {

    wide <- build_prepost_wide(dat_proc, v)

    paired <- wide %>%
      filter(is.finite(y_pre), is.finite(y_post))

    tibble(
      variable = v,

      n_pre = sum(is.finite(wide$y_pre)),
      n_pre_zero = sum(wide$y_pre == 0, na.rm = TRUE),
      pct_pre_zero = 100 * n_pre_zero / n_pre,

      n_post = sum(is.finite(wide$y_post)),
      n_post_zero = sum(wide$y_post == 0, na.rm = TRUE),
      pct_post_zero = 100 * n_post_zero / n_post,

      n_paired = nrow(paired),

      n_zero_both_pre_post = sum(paired$y_pre == 0 & paired$y_post == 0, na.rm = TRUE),
      pct_zero_both_pre_post = 100 * n_zero_both_pre_post / n_paired,

      n_unchanged_pre_post = sum(paired$y_pre == paired$y_post, na.rm = TRUE),
      pct_unchanged_pre_post = 100 * n_unchanged_pre_post / n_paired,

      n_changed_pre_post = sum(paired$y_pre != paired$y_post, na.rm = TRUE),
      pct_changed_pre_post = 100 * n_changed_pre_post / n_paired,

      mean_change_post_minus_pre = mean(paired$y_post - paired$y_pre, na.rm = TRUE),
      sd_change_post_minus_pre = sd(paired$y_post - paired$y_pre, na.rm = TRUE)
    )
  }) %>%
    mutate(
      across(
        starts_with("pct_"),
        ~ round(.x, 2)
      ),
      across(
        c(mean_change_post_minus_pre, sd_change_post_minus_pre),
        ~ round(.x, 3)
      )
    )
}

# Source line 12481: reliability_within_day
reliability_within_day <- function(dat_proc, vars, measure_family = "DASS", method = "pearson") {

  map_dfr(vars, function(v) {

    wide <- build_prepost_wide(dat_proc, v) %>%
      filter(is.finite(y_pre), is.finite(y_post))

    safe_cor_test(wide$y_pre, wide$y_post, method = method) %>%
      mutate(
        measure_family = measure_family,
        variable = v,
        reliability_type = "within_day_pre_vs_post",
        x = "pre",
        y = "post"
      )
  }) %>%
    select(measure_family, variable, reliability_type, x, y, n, r, p, conf_low, conf_high, method)
}

# Source line 12504: reliability_within_day_by_condition
reliability_within_day_by_condition <- function(dat_proc, vars, measure_family = "DASS", method = "pearson") {

  map_dfr(vars, function(v) {

    wide <- build_prepost_wide(dat_proc, v) %>%
      filter(is.finite(y_pre), is.finite(y_post))

    wide %>%
      group_by(condition) %>%
      group_modify(~ safe_cor_test(.x$y_pre, .x$y_post, method = method)) %>%
      ungroup() %>%
      mutate(
        measure_family = measure_family,
        variable = v,
        reliability_type = "within_day_pre_vs_post_by_condition",
        x = "pre",
        y = "post"
      )
  }) %>%
    select(measure_family, variable, condition, reliability_type, x, y, n, r, p, conf_low, conf_high, method)
}

# Source line 12536: reliability_between_days
reliability_between_days <- function(dat_proc, vars, measure_family = "DASS", method = "pearson") {

  map_dfr(vars, function(v) {

    wide_day <- build_prepost_wide(dat_proc, v) %>%
      add_day_index() %>%
      filter(day_index %in% c(1, 2)) %>%
      select(subject, condition, day_index, y_pre, y_post)

    # Collapse duplicates before pivoting.
    # This prevents list-columns in pivot_wider().
    wide_day_collapsed <- wide_day %>%
      group_by(subject, day_index) %>%
      summarise(
        y_pre = mean(y_pre, na.rm = TRUE),
        y_post = mean(y_post, na.rm = TRUE),
        n_rows_collapsed = n(),
        .groups = "drop"
      ) %>%
      mutate(
        y_pre = if_else(is.nan(y_pre), NA_real_, y_pre),
        y_post = if_else(is.nan(y_post), NA_real_, y_post)
      )

    day_wide <- wide_day_collapsed %>%
      pivot_wider(
        names_from = day_index,
        values_from = c(y_pre, y_post),
        names_glue = "{.value}_day{day_index}"
      )

    bind_rows(
      safe_cor_test(day_wide$y_pre_day1, day_wide$y_pre_day2, method = method) %>%
        mutate(
          measure_family = measure_family,
          variable = v,
          reliability_type = "between_days_pre_day1_vs_pre_day2",
          x = "day1_pre",
          y = "day2_pre"
        ),

      safe_cor_test(day_wide$y_post_day1, day_wide$y_post_day2, method = method) %>%
        mutate(
          measure_family = measure_family,
          variable = v,
          reliability_type = "between_days_post_day1_vs_post_day2",
          x = "day1_post",
          y = "day2_post"
        )
    )
  }) %>%
    select(
      measure_family,
      variable,
      reliability_type,
      x,
      y,
      n,
      r,
      p,
      conf_low,
      conf_high,
      method
    )
}

# Source line 12604: make_reliability_table
make_reliability_table <- function(dat_proc, vars, measure_family, method = "pearson") {

  bind_rows(
    reliability_within_day(
      dat_proc = dat_proc,
      vars = vars,
      measure_family = measure_family,
      method = method
    ),
    reliability_between_days(
      dat_proc = dat_proc,
      vars = vars,
      measure_family = measure_family,
      method = method
    )
  ) %>%
    mutate(
      r = round(as.numeric(r), 3),
      p = signif(as.numeric(p), 3),
      conf_low = round(as.numeric(conf_low), 3),
      conf_high = round(as.numeric(conf_high), 3)
    )
}
