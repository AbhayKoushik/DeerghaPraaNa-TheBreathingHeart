# ============================================================
# Additional exploratory variable-analysis functions
#
# Structurally extracted from DeerghaPraaNa_BreathingHeart.R.
# Function bodies are retained unless explicitly documented in
# docs/refactor_audit.md. Generated code contains no local paths.
# ============================================================

# Source line 18075: plot_variable_histograms
plot_variable_histograms <- function(
    df,
    vars,
    out_dir,
    prefix = "",
    n_breaks = 20,
    width = 1200,
    height = 900,
    res = 150
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  vars <- vars[vars %in% names(df)]

  for (v in vars) {
    x <- df[[v]]
    x <- x[is.finite(x)]

    if (length(x) < 2) {
      message("Skipping ", v, ": too few finite values.")
      next
    }

    file_name <- file.path(out_dir, paste0(prefix, "distribution_", v, ".png"))

    png(file_name, width = width, height = height, res = res)
    hist(
      x,
      breaks = n_breaks,
      main = paste("Distribution of", figure_labels(v)),
      xlab = get_fig_label(v),
      ylab = "Frequency",
      col = "gray",
      border = "white"
    )
    rug(x)
    dev.off()
  }
}

# Source line 18115: plot_variable_histograms_panel
plot_variable_histograms_panel <- function(
    df,
    vars,
    out_file,
    n_breaks = 20,
    ncol = 2,
    width = 1600,
    height = 1200,
    res = 150
) {
  vars <- vars[vars %in% names(df)]
  vars <- vars[sapply(df[vars], function(x) sum(is.finite(x)) >= 2)]

  if (length(vars) == 0) {
    message("No valid variables to plot.")
    return(invisible(NULL))
  }

  nrow_panel <- ceiling(length(vars) / ncol)

  png(out_file, width = width, height = height, res = res)
  old_par <- par(no.readonly = TRUE)
  on.exit({
    par(old_par)
    dev.off()
  })

  par(mfrow = c(nrow_panel, ncol), mar = c(4, 4, 3, 1))

  for (v in vars) {
    x <- df[[v]]
    x <- x[is.finite(x)]

    hist(
      x,
      breaks = n_breaks,
      main = get_fig_label(v),
      xlab = get_fig_label(v),
      ylab = "Frequency",
      col = "gray",
      border = "white"
    )
    rug(x)
  }

  invisible(NULL)
}

# Source line 18166: plot_distributions
plot_distributions <- function(df, plot_vars, vis_path, plot_factors = FALSE, plot_width = 8, plot_height = 6,
                               show_plots = FALSE, save_plots = TRUE, plot_format = "svg",
                               fill_color = "gray", show_title = TRUE, title_string = "", units_string = "", dpi = 150) {

  plot_vars <- plot_vars[plot_vars %in% names(df)]

  numeric_vars <- plot_vars[sapply(df[plot_vars], is.numeric)]
  factor_vars <- plot_vars[sapply(df[plot_vars], is.factor)]

  p <- NULL

  for (var in numeric_vars) {
    final_title <- if (title_string == "") get_fig_label(var) else title_string
    final_x_label <- get_fig_label(var)
    final_y_label <- "Count"
    final_units <- if (units_string == "") map_variable_units(var) else units_string

    if (!is.na(final_units) && nzchar(final_units)) {
      final_x_label <- paste0(final_x_label, " (", final_units, ")")
    }

    x <- df[[var]]
    x <- x[is.finite(x)]
    if (length(x) < 2) next

    binwidth_val <- (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)) / 30
    if (!is.finite(binwidth_val) || binwidth_val <= 0) binwidth_val <- NULL

    p <- ggplot(df, aes(.data[[var]])) +
      geom_histogram(binwidth = binwidth_val, fill = fill_color, color = "white") +
      labs(title = if (show_title) final_title else NULL,
           x = final_x_label, y = final_y_label)

    if (save_plots) {
      file_name <- file.path(vis_path, paste0("distribution_", var, ".", plot_format))
      ggsave(file_name, p, width = plot_width, height = plot_height, dpi = dpi)
    }
    if (show_plots) {
      print(p)
    }
  }

  if (plot_factors) {
    for (var in factor_vars) {
      final_title <- if (title_string == "") get_fig_label(var) else title_string
      final_x_label <- get_fig_label(var)
      final_y_label <- "Count"

      p <- ggplot(df, aes(.data[[var]])) +
        geom_bar(fill = fill_color, color = "white") +
        labs(title = if (show_title) final_title else NULL,
             x = final_x_label, y = final_y_label) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))

      if (save_plots) {
        file_name <- file.path(vis_path, paste0("distribution_", var, ".", plot_format))
        ggsave(file_name, p, width = plot_width, height = plot_height, dpi = dpi)
      }
      if (show_plots) {
        print(p)
      }
    }
  }

  invisible(p)
}

# Source line 18236: suggest_brms_family
suggest_brms_family <- function(variable,
                                output_results = FALSE,
                                limit_student_df = FALSE,
                                df_threshold = 30,
                                default_family = "student",
                                verbose = FALSE) {

  dstudent_t <- function(x, mu, sigma, df) {
    dt((x - mu) / sigma, df = df) / sigma
  }

  variable <- na.omit(variable)
  results <- list()

  gamma1_est <- NA_real_
  gamma1_se  <- NA_real_
  z_value    <- NA_real_
  skew_p     <- NA_real_

  var_mean   <- NA_real_
  var_var    <- NA_real_
  var_ratio  <- NA_real_

  if (is.factor(variable)) {
    n_levels <- length(levels(variable))
    suggested_family <- if (n_levels == 2) "bernoulli" else "categorical"

    if (output_results) {
      return(list(
        "Variable Type" = "Factor",
        "Number of Levels" = n_levels,
        "Suggested Family" = suggested_family
      ))
    } else {
      return(suggested_family)
    }
  }

  if (all(variable %in% c(0, 1))) {
    suggested_family <- "binomial"

    if (output_results) {
      return(list(
        "Variable Type" = "Binary (Numeric 0/1)",
        "Suggested Family" = suggested_family
      ))
    } else {
      return(suggested_family)
    }
  }

  attributes(variable) <- NULL

  if (!is.numeric(variable)) {
    warning("Variable is not numeric. Attempting to convert to numeric.")
    variable <- as.numeric(as.character(variable))
    variable <- na.omit(variable)
  }

  if (length(variable) <= 1) {
    stop("Error: Variable must have at least two numeric values for distribution fitting.")
  }

  suggested_family_count <- NA_character_
  if (all(variable == floor(variable)) && all(variable >= 0)) {
    var_mean <- mean(variable)
    var_var <- var(variable)
    var_ratio <- var_var / var_mean

    if (var_var > var_mean) {
      suggested_family_count <- "negbinomial"
    } else {
      suggested_family_count <- "poisson"
    }
  }

  suggested_family_uniform <- NA_character_
  skew_val <- moments::skewness(variable)
  kurt <- moments::kurtosis(variable)

  ks_unif <- tryCatch(
    ks.test(variable, "punif", min(variable), max(variable)),
    error = function(e) NULL
  )

  cvm_unif <- tryCatch(
    goftest::cvm.test((variable - min(variable)) / (max(variable) - min(variable)), "punif"),
    error = function(e) NULL
  )

  is_uniform <- !is.null(ks_unif) && !is.null(cvm_unif) &&
    (ks_unif$p.value > 0.05) &&
    (cvm_unif$p.value > 0.05) &&
    (abs(skew_val) < 0.1) &&
    (abs(kurt - 1.8) < 0.3)

  if (is_uniform) {
    if (all(variable >= 0) && all(variable <= 1)) {
      suggested_family_uniform <- "beta"
    } else {
      suggested_family_uniform <- default_family
    }
  }

  sample_size <- length(variable)

  if (sample_size <= 5000) {
    nw_test <- shapiro.test(variable)
    normality_p <- nw_test$p.value
    normality_stat <- unname(nw_test$statistic)
    normality_test_name <- "Shapiro-Wilk"
  } else {
    ad_test <- nortest::ad.test(variable)
    normality_p <- ad_test$p.value
    normality_stat <- unname(ad_test$statistic)
    normality_test_name <- "Anderson-Darling"
  }

  ks_test <- tryCatch(
    ks.test(variable, "pnorm", mean = mean(variable), sd = sd(variable)),
    error = function(e) NULL
  )

  fit_gaussian <- fitdistrplus::fitdist(variable, "norm")
  fit_student <- fitdistrplus::fitdist(
    variable, "student_t",
    start = list(mu = mean(variable), sigma = sd(variable), df = 10)
  )
  gof_results <- fitdistrplus::gofstat(list(fit_gaussian, fit_student))

  df_est <- fit_student$estimate["df"]

  if (!is.null(ks_test) && normality_p > 0.05 && ks_test$p.value > 0.05) {
    suggested_family <- "gaussian"
  } else if (kurt > 3 && gof_results$aic[2] < gof_results$aic[1]) {
    if (limit_student_df) {
      if (df_est <= df_threshold) {
        suggested_family <- "student"
      } else {
        suggested_family <- "gaussian"
      }
    } else {
      suggested_family <- "student"
    }
  } else {
    skew_model <- tryCatch(
      sn::selm(variable ~ 1, family = "SN"),
      error = function(e) NULL
    )

    if (!is.null(skew_model)) {
      cp_params <- skew_model@param$cp
      gamma1_est <- unname(cp_params["gamma1"])

      cp_var <- skew_model@param.var$cp
      if ("gamma1" %in% rownames(cp_var) && "gamma1" %in% colnames(cp_var)) {
        gamma1_se <- sqrt(cp_var["gamma1", "gamma1"])
      }

      if (!is.na(gamma1_se) && gamma1_se > 0) {
        z_value <- gamma1_est / gamma1_se
        skew_p <- 2 * (1 - pnorm(abs(z_value)))
      }
    }

    if (!is.na(skew_p) && abs(skew_val) > 0.5 && skew_p < 0.05) {
      suggested_family <- "skew_normal"
    } else if (skew_val > 1) {
      suggested_family <- "exgaussian"
    } else {
      suggested_family <- default_family
    }
  }

  if (output_results) {
    return(list(
      "Variable Type" = "Continuous",
      "Sample Size" = sample_size,
      "Normality Test" = normality_test_name,
      "Normality Test Statistic" = normality_stat,
      "Normality Test p-value" = normality_p,
      "KS Test Statistic" = if (!is.null(ks_test)) unname(ks_test$statistic) else NA_real_,
      "KS Test p-value" = if (!is.null(ks_test)) ks_test$p.value else NA_real_,
      "Skewness (sample)" = skew_val,
      "Kurtosis" = kurt,
      "AIC (Normal)" = gof_results$aic[1],
      "AIC (Student)" = gof_results$aic[2],
      "Estimated df from Student-t" = unname(df_est),
      "Gamma1 (CP) Estimate" = gamma1_est,
      "Gamma1 Standard Error" = gamma1_se,
      "Gamma1 Z-value" = z_value,
      "Gamma1 p-value" = skew_p,
      "Mean" = mean(variable),
      "Variance" = var(variable),
      "Variance-to-Mean Ratio" = if (mean(variable) != 0) var(variable) / mean(variable) else NA_real_,
      "KS Test p-value (Uniformity Check)" = if (!is.null(ks_unif)) ks_unif$p.value else NA_real_,
      "CvM Test p-value (Uniformity Check)" = if (!is.null(cvm_unif)) cvm_unif$p.value else NA_real_,
      "Hartigan's Dip Test p-value" = tryCatch(diptest::dip.test(variable)$p.value, error = function(e) NA_real_),
      "Default Family" = default_family,
      "Suggested Count Family" = suggested_family_count,
      "Suggested Uniform Family" = suggested_family_uniform,
      "Suggested Family (Continuous)" = suggested_family
    ))
  } else {
    return(suggested_family)
  }
}

# Source line 18454: corr_and_plot_safe
corr_and_plot_safe <- function(df, cols, method = "spearman", min_complete = 3) {

  cols <- cols[cols %in% names(df)]
  if (length(cols) < 2) {
    stop("Need at least 2 variables for correlation.")
  }

  for (col in cols) {
    if (is.factor(df[[col]]) && length(levels(df[[col]])) == 2) {
      df[[col]] <- as.numeric(df[[col]]) - 1
    }
  }

  sub_df <- df[, cols, drop = FALSE]
  keep_cols <- names(sub_df)[sapply(sub_df, function(x) sum(is.finite(x)) >= min_complete)]
  sub_df <- sub_df[, keep_cols, drop = FALSE]

  if (ncol(sub_df) < 2) {
    stop("Too few variables with sufficient non-missing values for correlation.")
  }

  cor_mat <- cor(sub_df, use = "pairwise.complete.obs", method = method)

  mapped_names <- sapply(rownames(cor_mat), get_fig_label)
  rownames(cor_mat) <- mapped_names
  colnames(cor_mat) <- mapped_names

  cor_df <- as.data.frame(cor_mat)

  cor_melt <- reshape2::melt(cor_mat)
  cor_melt$Var2 <- factor(cor_melt$Var2, levels = rev(unique(cor_melt$Var2)))
  cor_melt$Correlation <- cor_melt$value

  p <- ggplot(cor_melt, aes(x = Var1, y = Var2, fill = Correlation)) +
    geom_tile() +
    scale_fill_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "PuOr"))) +
    geom_text(aes(label = round(value, 2)), color = "black", size = 2) +
    theme_minimal() +
    labs(title = "Correlation Matrix of Variables", x = "", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  return(list(correlation_matrix = cor_df, plot = p))
}

# Source line 18501: make_variable_distribution_summary
make_variable_distribution_summary <- function(
    df,
    vars,
    dataset_label = "",
    default_family = "student"
) {
  vars <- vars[vars %in% names(df)]

  out <- lapply(vars, function(v) {
    x <- df[[v]]
    x <- x[is.finite(x)]

    if (length(x) < 3) {
      return(data.frame(
        dataset = dataset_label,
        variable = v,
        n = length(x),
        mean = NA_real_,
        sd = NA_real_,
        median = NA_real_,
        min = NA_real_,
        max = NA_real_,
        skewness = NA_real_,
        kurtosis = NA_real_,
        shapiro_p = NA_real_,
        ad_p = NA_real_,
        suggested_family = NA_character_
      ))
    }

    shapiro_p <- NA_real_
    if (length(x) <= 5000) {
      shapiro_p <- tryCatch(shapiro.test(x)$p.value, error = function(e) NA_real_)
    }

    ad_p <- tryCatch(nortest::ad.test(x)$p.value, error = function(e) NA_real_)

    suggested_family <- tryCatch(
      suggest_brms_family(
        variable = x,
        output_results = FALSE,
        default_family = default_family,
        verbose = FALSE
      ),
      error = function(e) NA_character_
    )

    data.frame(
      dataset = dataset_label,
      variable = v,
      n = length(x),
      mean = mean(x, na.rm = TRUE),
      sd = sd(x, na.rm = TRUE),
      median = median(x, na.rm = TRUE),
      min = min(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE),
      skewness = moments::skewness(x),
      kurtosis = moments::kurtosis(x),
      shapiro_p = shapiro_p,
      ad_p = ad_p,
      suggested_family = suggested_family
    )
  })

  dplyr::bind_rows(out)
}
