# ============================================================
# Bayesian manuscript and control models
# ============================================================

if (!exists(
  ".deergha_bootstrapped",
  envir = .GlobalEnv,
  inherits = FALSE
)) {
  source(file.path("analysis", "bootstrap.R"))
}

prepare_variable_specs <- function() {
  raw_dir <- file.path(output_paths$summaries, "variable_specs", "post")
  intervention_dir <- file.path(output_paths$summaries, "variable_specs", "intervention")
  sustained_dir <- file.path(output_paths$summaries, "variable_specs", "late_recovery")
  c1_dir <- file.path(output_paths$summaries, "variable_specs", "c1")
  time2x4_dir <- file.path(output_paths$summaries, "variable_specs", "time2x4")

  dat_rs_i <- make_intervention_test_avg_raw(dat_long_raw, model_vars)
  dat_rs_s <- make_sustained_rs4_raw(dat_long_raw, model_vars)
  dat_time2x4_raw <- make_time2x4_source(dat_long_raw, model_vars)

  raw <- build_variable_family_specs_raw(dat_rs, dat_dass, model_vars, model_dass_vars, raw_dir)
  intervention <- build_variable_family_specs_raw(dat_rs_i, dat_dass, model_vars, character(), intervention_dir)
  sustained <- build_variable_family_specs_raw(dat_rs_s, dat_dass, model_vars, character(), sustained_dir)
  c1 <- build_variable_family_specs_raw(dat_long_raw, dat_dass, model_vars, character(), c1_dir)
  time2x4 <- build_variable_family_specs_raw(dat_time2x4_raw, dat_dass, model_vars, character(), time2x4_dir)

  list(
    var_specs_raw = raw$specs,
    var_specs_i_raw = intervention$specs,
    var_specs_s_raw = sustained$specs,
    var_specs_c1_raw = c1$specs,
    var_specs_time2x4_raw = time2x4$specs,
    dat_rs_i = dat_rs_i,
    dat_rs_s = dat_rs_s,
    dat_time2x4_raw = dat_time2x4_raw
  )
}

spec_objects <- prepare_variable_specs()
list2env(spec_objects, envir = .GlobalEnv)
outcome_specific_family_mode <- TRUE

run_bayesian_pipeline <- function(
    model_types_to_run = model_types,
    priors_to_run = prior_settings,
    overwrite = overwrite_models
) {
  sensitivity_rows <- list()

  for (prior_name in priors_to_run) {
    prior_setting <- prior_name

    for (model_type in model_types_to_run) {
      if (!is_valid_model_prior(
        model_type = model_type,
        prior_setting = prior_name
      )) {
        next
      }

      registry <- model_meta |>
        dplyr::filter(.data$model_type == .env$model_type)
      if (nrow(registry) != 1) stop("Model registry error for: ", model_type)

      vars_use <- get_vars_for_model(model_type)
      var_specs_use <- get_specs_for_model(model_type)
      out_dir <- file.path(
        output_paths$models,
        paste0("prior_", prior_name),
        registry$dir_name[[1]]
      )
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      family_reference <- purrr::map_dfr(vars_use, function(variable) {
        if (is.null(var_specs_use[[variable]])) return(NULL)
        var_specs_use[[variable]]$info |>
          dplyr::mutate(variable = variable, .before = 1)
      })
      safe_write_csv(
        family_reference,
        file.path(out_dir, paste0("outcome_specific_family_reference_", registry$prefix_base[[1]], ".csv"))
      )

      if (should_run_any_variable(
        out_dir = out_dir,
        prefix_base = registry$prefix_base[[1]],
        vars = vars_use,
        var_specs = var_specs_use,
        overwrite = overwrite
      )) {
        run_model_by_type(model_type, out_dir, var_specs_use, overwrite = overwrite, prior_setting = prior_setting)
      }

      all_fixef <- collect_fixef_mixed_family(
        vars_use, out_dir, registry$prefix_base[[1]], var_specs_use
      )
      all_bf <- collect_bf_mixed_family(
        vars_use, out_dir, registry$prefix_base[[1]], var_specs_use
      )

      if (nrow(all_fixef) == 0) next
      joined <- if (nrow(all_bf) > 0) {
        dplyr::left_join(all_fixef, all_bf, by = c("variable", "term"))
      } else all_fixef

      safe_write_csv(
        joined,
        file.path(out_dir, paste0("all_fixef_", registry$prefix_base[[1]], "_mixed_family_summary.csv"))
      )

      target <- joined |>
        dplyr::filter(term == registry$target_term[[1]]) |>
        dplyr::left_join(family_reference, by = "variable") |>
        dplyr::mutate(
          model = model_type,
          prior = prior_name,
          param = term,
          family = family_used
        )

      sensitivity_rows[[paste(model_type, prior_name, sep = "__")]] <- target
    }
  }

  sensitivity <- dplyr::bind_rows(sensitivity_rows)
  safe_write_csv(
    sensitivity,
    file.path(output_paths$summaries, "sensitivity_bf_table_long_auto_family.csv")
  )
  invisible(sensitivity)
}

if (sys.nframe() == 0L) {
  run_bayesian_pipeline()
  writeLines(capture.output(sessionInfo()), file.path(output_paths$session, "sessionInfo_bayesian.txt"))
}
