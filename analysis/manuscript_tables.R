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

writeLines(capture.output(sessionInfo()), file.path(output_paths$session, "sessionInfo_tables.txt"))
message("Final manuscript tables written to: ", table_dir)
