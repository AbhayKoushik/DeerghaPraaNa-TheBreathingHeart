# ============================================================
# ROPE interpretation and Bayesian FDR
# ============================================================

if (!exists(
  ".deergha_bootstrapped",
  envir = .GlobalEnv,
  inherits = FALSE
)) {
  source(file.path("analysis", "bootstrap.R"))
}

if (!exists(
  "var_specs_raw",
  envir = .GlobalEnv,
  inherits = FALSE
)) {
  source(file.path("analysis", "bayesian_models.R"))
}

run_rope_fdr_pipeline <- function(
    model_types_to_run = model_types,
    priors_to_run = prior_settings,
    overwrite = overwrite_rope
) {
  rope_rows <- list()
  fdr_rows <- list()

  for (prior_name in priors_to_run) {

    for (model_type in model_types_to_run) {
      if (!is_valid_model_prior(
        model_type = model_type,
        prior_setting = prior_name
      )) {
        next
      }

      registry <- model_meta |>
        dplyr::filter(.data$model_type == .env$model_type)
      if (nrow(registry) != 1) next

      vars_use <- get_vars_for_model(model_type)
      var_specs_use <- get_specs_for_model(model_type)
      out_dir <- file.path(
        output_paths$models,
        paste0("prior_", prior_name),
        registry$dir_name[[1]]
      )
      if (!dir.exists(out_dir)) next

      rope_terms <- get_rope_terms_for_model(
        model_type,
        registry$target_term[[1]]
      )
      one_model <- list()

      for (variable in vars_use) {
        if (is.null(var_specs_use[[variable]])) next
        family_name <- var_specs_use[[variable]]$info$family_used[[1]]
        prefix <- make_save_prefix(registry$prefix_base[[1]], family_name)
        fit_path <- file.path(out_dir, paste0(prefix, "_", variable, ".rds"))
        rope_path <- file.path(out_dir, paste0("rope_", prefix, "_", variable, ".csv"))
        if (!file.exists(fit_path)) next

        if (!overwrite && has_required_rope_rows(rope_path, rope_terms, compute_rope_bf = TRUE)) {
          one <- readr::read_csv(rope_path, show_col_types = FALSE)
        } else {
          fit <- readRDS(fit_path)
          interpreted <- interpret_fit(
            fit = fit,
            rope_upper = rope_upper_default,
            parameters = rope_terms,
            complete_verbal_description = FALSE,
            skip_rope_bf = FALSE,
            compute_model_fit = FALSE,
            save_rope_plot = TRUE,
            out_dir = out_dir,
            var_name = variable,
            save_prefix = prefix
          )
          if (is.null(interpreted)) next
          one <- interpreted$summary_df
          safe_write_csv(one, rope_path)
        }

        one_model[[variable]] <- one |>
          dplyr::mutate(
            model = model_type,
            prior = prior_name,
            variable = variable,
            family = family_name,
            param = strip_b_parameter(hypothesis_parameter),
            .before = 1
          )
      }

      model_rope <- dplyr::bind_rows(one_model)
      if (nrow(model_rope) == 0) next
      rope_rows[[paste(model_type, prior_name, sep = "__")]] <- model_rope

      # Apply FDR separately within each coefficient across outcomes.
      # This retains every coefficient required by Supplementary Data 1.
      fdr <- purrr::map_dfr(
        sort(unique(model_rope$hypothesis_parameter)),
        function(term_i) {
          fdr_result <- bayes_fdr_group(
            model_rope,
            coef = term_i,
            coef_col = "hypothesis_parameter",
            q = bayes_fdr_q,
            lfdr_col = "ROPE_Percentage",
            exclude_intercept = FALSE
          )

          fdr_result$results |>
            dplyr::mutate(
              fdr_scope = "within_coefficient_across_variables",
              fdr_coefficient = term_i,
              bayes_fdr_q = fdr_result$q,
              bayes_fdr_n_tested = fdr_result$n_tested,
              bayes_fdr_n_discoveries = fdr_result$n_discoveries,
              bayes_fdr_lfdr_cutoff = fdr_result$lfdr_cutoff
            )
        }
      )


      fdr_rows[[paste(model_type, prior_name, sep = "__")]] <- fdr
    }
  }

  rope_summary <- dplyr::bind_rows(rope_rows)
  fdr_summary <- dplyr::bind_rows(fdr_rows)

  safe_write_csv(
    rope_summary,
    file.path(output_paths$summaries, "rope_summary_table_long_auto_family.csv")
  )
  safe_write_csv(
    fdr_summary,
    file.path(output_paths$summaries, "rope_bayesian_fdr_table_long_auto_family.csv")
  )

  invisible(list(rope = rope_summary, fdr = fdr_summary))
}

if (sys.nframe() == 0L) {
  run_rope_fdr_pipeline()
  writeLines(capture.output(sessionInfo()), file.path(output_paths$session, "sessionInfo_rope_fdr.txt"))
}
