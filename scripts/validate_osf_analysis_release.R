#!/usr/bin/env Rscript

# Validate a pseudonymised DeerghaPraaNa OSF analysis release
# through the same loader used by the Bayesian analysis.

args <- commandArgs(
  trailingOnly = TRUE
)

release_dir <- if (length(args) >= 1L) {
  args[[1]]
} else {
  file.path(
    "..",
    "DeerghaPraaNa_OSF_analysis_release_v1"
  )
}

release_dir <- normalizePath(
  release_dir,
  mustWork = TRUE
)

source("R/packages.R")
load_analysis_packages()

source("R/config.R")
source("R/functions_bayesian.R")
source("R/data_loading.R")

release_paths <- list(
  physiology = file.path(
    release_dir,
    "DeerghaPraaNa_phase_hrv_resp_summmary.csv"
  ),
  dass = file.path(
    release_dir,
    "DASS_score.csv"
  ),
  metadata_subject = file.path(
    release_dir,
    "metadata_subject_level_processed.csv"
  ),
  metadata_day = file.path(
    release_dir,
    "metadata_day_long_processed.csv"
  ),
  exclusions = file.path(
    release_dir,
    "exclusions.csv"
  )
)

missing_files <- names(
  release_paths
)[
  !vapply(
    release_paths,
    file.exists,
    logical(1)
  )
]

if (length(missing_files) > 0L) {
  stop(
    "Missing release files: ",
    paste(
      missing_files,
      collapse = ", "
    ),
    call. = FALSE
  )
}

tables <- list(
  physiology = readr::read_csv(
    release_paths$physiology,
    show_col_types = FALSE
  ),
  dass = readr::read_csv(
    release_paths$dass,
    show_col_types = FALSE
  ),
  metadata_subject = readr::read_csv(
    release_paths$metadata_subject,
    show_col_types = FALSE
  ),
  metadata_day = readr::read_csv(
    release_paths$metadata_day,
    show_col_types = FALSE
  ),
  exclusions = readr::read_csv(
    release_paths$exclusions,
    show_col_types = FALSE
  )
)

subject_columns <- c(
  physiology = "subject",
  dass = "subject",
  metadata_subject = "subject",
  metadata_day = "subject",
  exclusions = "subject_id"
)

for (table_name in names(subject_columns)) {
  subject_column <- subject_columns[[table_name]]

  ids <- as.character(
    tables[[table_name]][[subject_column]]
  )

  if (
    anyNA(ids) ||
      !all(
        grepl(
          "^P[0-9]{3}$",
          ids
        )
      )
  ) {
    stop(
      "Invalid public subject identifiers in ",
      table_name,
      ".",
      call. = FALSE
    )
  }
}

expected_dimensions <- list(
  physiology_rows = 1192L,
  physiology_subjects = 75L,
  dass_rows = 312L,
  dass_subjects = 79L,
  metadata_subject_rows = 79L,
  metadata_day_rows = 158L,
  exclusion_rows = 8L
)

observed_dimensions <- list(
  physiology_rows = nrow(
    tables$physiology
  ),
  physiology_subjects = dplyr::n_distinct(
    tables$physiology$subject
  ),
  dass_rows = nrow(
    tables$dass
  ),
  dass_subjects = dplyr::n_distinct(
    tables$dass$subject
  ),
  metadata_subject_rows = nrow(
    tables$metadata_subject
  ),
  metadata_day_rows = nrow(
    tables$metadata_day
  ),
  exclusion_rows = nrow(
    tables$exclusions
  )
)

if (
  !identical(
    observed_dimensions,
    expected_dimensions
  )
) {
  print(observed_dimensions)

  stop(
    "Unexpected release dimensions.",
    call. = FALSE
  )
}

expected_metadata_columns <- c(
  "subject",
  "Age",
  "Sex",
  "BMI",
  "order_group"
)

if (
  !identical(
    names(tables$metadata_subject),
    expected_metadata_columns
  )
) {
  stop(
    "Unexpected subject metadata columns.",
    call. = FALSE
  )
}

if (
  anyDuplicated(
    tables$metadata_subject$subject
  )
) {
  stop(
    "Duplicated subject metadata rows.",
    call. = FALSE
  )
}

age <- suppressWarnings(
  as.numeric(
    tables$metadata_subject$Age
  )
)

bmi <- suppressWarnings(
  as.numeric(
    tables$metadata_subject$BMI
  )
)

sex <- tolower(
  trimws(
    as.character(
      tables$metadata_subject$Sex
    )
  )
)

order_group <- as.character(
  tables$metadata_subject$order_group
)

stopifnot(
  all(!is.na(age)),
  all(age >= 18),
  all(age < 36),
  all(!is.na(bmi)),
  all(is.finite(bmi)),
  all(
    sex %in% c(
      "female",
      "male"
    )
  ),
  all(
    order_group %in% c(
      "CB_first",
      "DB_first"
    )
  )
)

forbidden_columns <- tolower(
  c(
    "day1_date",
    "day2_date",
    "birthdate",
    "birth_date",
    "date_of_birth",
    "source_record",
    "original_subject",
    "internal_subject",
    "name",
    "email",
    "telephone",
    "phone"
  )
)

released_columns <- tolower(
  unique(
    unlist(
      lapply(
        tables,
        names
      )
    )
  )
)

present_forbidden <- intersect(
  forbidden_columns,
  released_columns
)

if (length(present_forbidden) > 0L) {
  stop(
    "Forbidden released columns: ",
    paste(
      present_forbidden,
      collapse = ", "
    ),
    call. = FALSE
  )
}

analysis_data <- load_analysis_data(
  release_paths
)

observed_samples <- c(
  hrv = length(
    unique(
      analysis_data$valid_hrv_subjects
    )
  ),
  dass = length(
    unique(
      analysis_data$valid_dass_subjects
    )
  ),
  overlap = length(
    intersect(
      unique(
        analysis_data$valid_hrv_subjects
      ),
      unique(
        analysis_data$valid_dass_subjects
      )
    )
  )
)

expected_samples <- c(
  hrv = 71L,
  dass = 76L,
  overlap = 69L
)

if (
  !identical(
    as.integer(observed_samples),
    as.integer(expected_samples)
  )
) {
  print(observed_samples)

  stop(
    "Unexpected analytic sample sizes.",
    call. = FALSE
  )
}

cat(
  "\n===== OSF RELEASE VALIDATION PASSED =====\n"
)

cat(
  "Release directory:",
  release_dir,
  "\n"
)

cat(
  sprintf(
    "Age range: %.2f–%.2f years\n",
    min(age),
    max(age)
  )
)

cat(
  sprintf(
    "BMI range: %.2f–%.2f\n",
    min(bmi),
    max(bmi)
  )
)

cat(
  "HRV analytic N: 71\n"
)

cat(
  "DASS analytic N: 76\n"
)

cat(
  "HRV–DASS overlap: 69\n"
)

cat(
  "Public subject identifiers preserved.\n"
)

cat(
  "Direct identifiers, visit dates, and private provenance absent.\n"
)
