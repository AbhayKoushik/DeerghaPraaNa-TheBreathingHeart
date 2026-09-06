# ============================================================
# Manuscript and supplementary tables
# ============================================================

if (!exists(
  ".deergha_bootstrapped",
  envir = .GlobalEnv,
  inherits = FALSE
)) {
  source(file.path("analysis", "bootstrap.R"))
}

table_dir <- output_paths$manuscript_tables
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

format_mean_sd <- function(x, digits = 1) {
  x <- suppressWarnings(as.numeric(x))
  if (!any(is.finite(x))) return(NA_character_)
  paste0(
    formatC(mean(x, na.rm = TRUE), format = "f", digits = digits),
    " (",
    formatC(stats::sd(x, na.rm = TRUE), format = "f", digits = digits),
    ")"
  )
}

sample_row <- function(label, subjects, exclusion_note = "") {
  demo <- meta_demo_all |>
    dplyr::filter(subject %in% subjects)
  sex <- table(droplevels(demo$sex_group), useNA = "no")
  female <- if ("female" %in% names(sex)) unname(sex[["female"]]) else 0L
  male <- if ("male" %in% names(sex)) unname(sex[["male"]]) else 0L

  tibble::tibble(
    Sample = label,
    N = length(unique(subjects)),
    `Female / Male` = paste0(female, " / ", male),
    `Age, mean (SD)` = format_mean_sd(demo$age_years),
    `BMI, mean (SD)` = format_mean_sd(demo$bmi_value),
    `Exclusion notes` = exclusion_note
  )
}

completed_subjects <- unique(meta_subject_all$subject)
overlap_subjects <- intersect(valid_hrv_subjects, valid_dass_subjects)

supplementary_table_1 <- dplyr::bind_rows(
  sample_row("Completed both sessions", completed_subjects),
  sample_row(
    "Physiology / HRV analysis",
    valid_hrv_subjects,
    paste0(length(hrv_exclusions$subject), " participants excluded for ECG/RESP quality or incomplete condition coverage")
  ),
  sample_row(
    "DASS-21 analysis",
    valid_dass_subjects,
    paste0(length(setdiff(completed_subjects, valid_dass_subjects)), " participants excluded for incomplete questionnaire data")
  ),
  sample_row(
    "Physiology and DASS overlap",
    overlap_subjects,
    "Descriptive overlap only; no model combines HRV and DASS outcomes"
  )
)

readr::write_csv(
  supplementary_table_1,
  file.path(table_dir, "Supplementary_Table_1_sample_characteristics.csv")
)

# Copy the final long-form analysis summaries into the manuscript-artifact
# directory using stable publication-facing filenames.
summary_files <- c(
  "sensitivity_bf_table_long_auto_family.csv" = "Supplementary_Data_sensitivity_BF.csv",
  "rope_summary_table_long_auto_family.csv" = "Supplementary_Data_ROPE.csv",
  "rope_bayesian_fdr_table_long_auto_family.csv" = "Supplementary_Data_Bayesian_FDR.csv"
)
for (source_name in names(summary_files)) {
  source_path <- file.path(output_paths$summaries, source_name)
  if (file.exists(source_path)) {
    file.copy(
      source_path,
      file.path(table_dir, unname(summary_files[[source_name]])),
      overwrite = TRUE
    )
  }
}

# Build the complete Bayesian ROPE/FDR supplementary table.
fdr_source_path <- file.path(
  output_paths$summaries,
  "rope_bayesian_fdr_table_long_auto_family.csv"
)

if (!file.exists(fdr_source_path)) {
  stop(
    "Missing ROPE/FDR source table: ",
    fdr_source_path,
    call. = FALSE
  )
}

reported_models <- c(
  "model1",
  "model2",
  "model1i",
  "delta",
  "delta_2",
  "delta_deep_only",
  "delta_control_only",
  "delta_deep_only_dass",
  "delta_control_only_dass",
  "deltal",
  "deltas",
  "deltal_deep_only",
  "deltal_control_only",
  "deltas_deep_only",
  "deltas_control_only",
  "delta_hrvbr",
  "delta_hrvbr_deep_only",
  "delta_hrvbr_control_only",
  "deltai_hrvbr",
  "deltai_hrvbr_deep_only",
  "deltai_hrvbr_control_only",
  "deltas_hrvbr_deep_only",
  "deltas_hrvbr_control_only",
  "model3_h3a",
  "model4_h3b",
  "c1a",
  "c2a_hrv",
  "c2a_dass",
  "c3a_hrv",
  "c3a_dass",
  "c3b_hrv",
  "c3b_dass",
  "c3c_hrv",
  "c3c_dass",
  "time2x4"
)

dass_models <- c(
  "model2",
  "delta_2",
  "delta_deep_only_dass",
  "delta_control_only_dass",
  "c2a_dass",
  "c3a_dass",
  "c3b_dass",
  "c3c_dass"
)

fdr_source <- readr::read_csv(
  fdr_source_path,
  show_col_types = FALSE
)

required_source_columns <- c(
  "model",
  "family",
  "prior",
  "prior_info",
  "variable",
  "param",
  "Mode",
  "CI",
  "CI_low",
  "CI_high",
  "bf_against_null",
  "bf_for_null",
  "ROPE_Percentage",
  "rope_inside",
  "rope_decision",
  "bayes_fdr_q",
  "bayes_fdr_n_tested",
  "bayes_fdr_n_discoveries",
  "discover",
  "Rhat.y",
  "Bulk_ESS",
  "Tail_ESS",
  "fdr_scope"
)

missing_source_columns <- setdiff(
  required_source_columns,
  names(fdr_source)
)

if (length(missing_source_columns) > 0L) {
  stop(
    "ROPE/FDR source table is missing: ",
    paste(missing_source_columns, collapse = ", "),
    call. = FALSE
  )
}

supplementary_data_1 <- fdr_source |>
  dplyr::mutate(
    prior_clean = tolower(as.character(prior)),
    outcome_family_clean = dplyr::if_else(
      model %in% dass_models,
      "dass",
      "hrv"
    )
  ) |>
  dplyr::filter(
    model %in% reported_models,
    (
      outcome_family_clean == "hrv" &
        prior_clean %in% c("narrow", "medium", "wide")
    ) |
      (
        outcome_family_clean == "dass" &
          prior_clean %in% c("base", "medium", "wide")
      )
  ) |>
  dplyr::select(
    model,
    outcome_family_clean,
    family,
    prior,
    prior_info,
    variable,
    param,
    Mode,
    CI,
    CI_low,
    CI_high,
    bf_against_null,
    bf_for_null,
    ROPE_Percentage,
    BF_ROPE = rope_inside,
    rope_decision,
    bayes_fdr_q,
    bayes_fdr_n_tested,
    bayes_fdr_n_discoveries,
    discover,
    Rhat.y,
    Bulk_ESS,
    Tail_ESS,
    fdr_scope
  )

  supplementary_key <- c(
  "model",
  "family",
  "prior",
  "variable",
  "param"
)

stopifnot(
  nrow(supplementary_data_1) == 1938L,
  ncol(supplementary_data_1) == 24L,
  !anyDuplicated(supplementary_data_1[supplementary_key]),
  sum(supplementary_data_1$model == "time2x4") == 273L,
  setequal(
    unique(supplementary_data_1$model),
    reported_models
  )
)

expected_bf_rope_na <- tibble::tribble(
  ~model, ~family, ~prior, ~variable, ~param,
  "delta_deep_only_dass",
  "student",
  "base",
  "depression_score",
  "Intercept",
  "delta_deep_only_dass",
  "student",
  "medium",
  "depression_score",
  "Intercept",
  "delta_deep_only_dass",
  "student",
  "wide",
  "depression_score",
  "Intercept"
)

actual_bf_rope_na <- supplementary_data_1 |>
  dplyr::filter(is.na(BF_ROPE)) |>
  dplyr::select(dplyr::all_of(supplementary_key))

stopifnot(
  nrow(
    dplyr::anti_join(
      actual_bf_rope_na,
      expected_bf_rope_na,
      by = supplementary_key
    )
  ) == 0L,
  nrow(
    dplyr::anti_join(
      expected_bf_rope_na,
      actual_bf_rope_na,
      by = supplementary_key
    )
  ) == 0L
)

readr::write_csv(
  supplementary_data_1,
  file.path(
    table_dir,
    "Supplementary_Data_1_complete_Bayesian_ROPE_FDR_model_summary.csv"
  ),
  na = "NA"
)

model_key_source <- file.path(
  project_root,
  "config",
  "supplementary_data_1_model_code_key.csv"
)

model_code_key <- readr::read_csv(
  model_key_source,
  show_col_types = FALSE
)

stopifnot(
  nrow(model_code_key) == length(reported_models),
  !anyDuplicated(model_code_key$model),
  setequal(
    model_code_key$model,
    reported_models
  )
)

readr::write_csv(
  model_code_key,
  file.path(
    table_dir,
    "Supplementary_Data_1_model_code_key.csv"
  )
)

writeLines(capture.output(sessionInfo()), file.path(output_paths$session, "sessionInfo_tables.txt"))
message("Final manuscript tables written to: ", table_dir)
