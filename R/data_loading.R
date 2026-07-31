# ============================================================
# Analysis-ready data loading
# ============================================================

assert_file_exists <- function(path, label) {
  if (!file.exists(path)) {
    stop(label, " not found: ", path, call. = FALSE)
  }
  invisible(path)
}

read_physiology_exclusions <- function(path) {
  assert_file_exists(path, "Physiology exclusion manifest")

  exclusions <- readr::read_csv(
    path,
    show_col_types = FALSE
  )

  subject_column <- intersect(
    c("subject_id", "subject"),
    names(exclusions)
  )

  if (length(subject_column) == 0) {
    stop(
      "The exclusion manifest must contain `subject_id` or `subject`.",
      call. = FALSE
    )
  }

  if ("domain" %in% names(exclusions)) {
    exclusions <- exclusions |>
      dplyr::filter(
        tolower(trimws(as.character(domain))) == "physiology"
      )
  }

  if ("include" %in% names(exclusions)) {
    include_value <- tolower(
      trimws(as.character(exclusions$include))
    )

    exclusions <- exclusions |>
      dplyr::filter(
        !include_value %in% c("true", "1", "yes", "y")
      )
  }

  reason_column <- intersect(
    c("reason_detail", "reason_code", "reason"),
    names(exclusions)
  )

  reason <- if (length(reason_column) > 0) {
    as.character(exclusions[[reason_column[[1]]]])
  } else {
    rep("Documented physiology exclusion", nrow(exclusions))
  }

  tibble::tibble(
    subject = clean_subject_id(
      exclusions[[subject_column[[1]]]]
    ),
    reason = reason
  ) |>
    dplyr::filter(!is.na(subject), subject != "") |>
    dplyr::distinct(subject, .keep_all = TRUE)
}

validate_unique_rows <- function(data, keys, label) {
  duplicates <- data |>
    dplyr::count(dplyr::across(dplyr::all_of(keys)), name = "n") |>
    dplyr::filter(n > 1)
  if (nrow(duplicates) > 0) {
    print(duplicates)
    stop("Duplicate rows in ", label, " for keys: ", paste(keys, collapse = ", "), call. = FALSE)
  }
  invisible(data)
}


validate_analysis_sample_sizes <- function(
    valid_hrv_subjects,
    valid_dass_subjects,
    expected = expected_sample_sizes
) {
  observed <- c(
    hrv = length(unique(valid_hrv_subjects)),
    dass = length(unique(valid_dass_subjects)),
    overlap = length(base::intersect(
      unique(valid_hrv_subjects),
      unique(valid_dass_subjects)
    ))
  )

  expected <- expected[names(observed)]

  if (
    anyNA(expected) ||
    !identical(
      as.integer(observed),
      as.integer(expected)
    )
  ) {
    comparison <- paste(
      sprintf(
        "%s: observed=%s, expected=%s",
        names(observed),
        observed,
        expected
      ),
      collapse = "; "
    )

    stop(
      "Analysis sample-size validation failed. ",
      comparison,
      call. = FALSE
    )
  }

  invisible(observed)
}

load_analysis_data <- function(paths = analysis_paths) {
  assert_file_exists(paths$physiology, "Physiology input")
  assert_file_exists(paths$dass, "DASS input")
  assert_file_exists(paths$metadata_subject, "Subject metadata input")
  assert_file_exists(paths$metadata_day, "Day metadata input")

  physiology_full <- readr::read_csv(paths$physiology, show_col_types = FALSE)
  dass_full <- readr::read_csv(paths$dass, show_col_types = FALSE)
  metadata_subject <- readr::read_csv(paths$metadata_subject, show_col_types = FALSE)
  metadata_day <- readr::read_csv(paths$metadata_day, show_col_types = FALSE)

  required_phys <- c("subject", "condition", "phase", model_vars, "BR_phase_bcpm")
  required_dass <- c("subject", "condition", "time", model_dass_vars)
  required_meta_subject <- c("subject", "order_group")
  required_meta_day <- c("subject", "condition", "day")

  missing_phys <- setdiff(required_phys, names(physiology_full))
  missing_dass <- setdiff(required_dass, names(dass_full))
  missing_meta_subject <- setdiff(required_meta_subject, names(metadata_subject))
  missing_meta_day <- setdiff(required_meta_day, names(metadata_day))

  if (length(missing_phys)) stop("Missing physiology columns: ", paste(missing_phys, collapse = ", "))
  if (length(missing_dass)) stop("Missing DASS columns: ", paste(missing_dass, collapse = ", "))
  if (length(missing_meta_subject)) stop("Missing subject metadata columns: ", paste(missing_meta_subject, collapse = ", "))
  if (length(missing_meta_day)) stop("Missing day metadata columns: ", paste(missing_meta_day, collapse = ", "))

  physiology_full <- physiology_full |>
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      phase = as.character(phase)
    )

  dass_full <- dass_full |>
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      time = tolower(trimws(as.character(time)))
    ) |>
    dplyr::filter(time %in% c(dass_pre_time, dass_post_time))

  metadata_subject <- metadata_subject |>
    dplyr::mutate(
      subject = clean_subject_id(subject),
      order_group = factor(order_group, levels = c("CB_first", "DB_first"))
    )

  metadata_day <- metadata_day |>
    dplyr::mutate(
      subject = clean_subject_id(subject),
      condition = factor(as.character(condition), levels = c("control", "deep")),
      day = factor(as.character(day), levels = c("Day1", "Day2"))
    )

  validate_unique_rows(physiology_full, c("subject", "condition", "phase"), "physiology data")
  validate_unique_rows(dass_full, c("subject", "condition", "time"), "DASS data")
  validate_unique_rows(metadata_day, c("subject", "condition"), "day metadata")

  configured_exclusions <- read_physiology_exclusions(paths$exclusions)

  incomplete_hrv <- physiology_full |>
    dplyr::filter(phase %in% c("rs2", "rs3")) |>
    dplyr::distinct(subject, condition) |>
    dplyr::count(subject, name = "n_conditions") |>
    dplyr::filter(n_conditions < 2) |>
    dplyr::transmute(subject, reason = "Incomplete HRV condition coverage")

  hrv_exclusions <- dplyr::bind_rows(configured_exclusions, incomplete_hrv) |>
    dplyr::distinct(subject, .keep_all = TRUE)

  physiology <- physiology_full |>
    dplyr::filter(!subject %in% hrv_exclusions$subject)

  valid_hrv_subjects <- unique(physiology$subject)

  required_dass_grid <- tidyr::expand_grid(
    condition = c("control", "deep"),
    time = c(dass_pre_time, dass_post_time)
  )

  dass_completeness <- purrr::map_dfr(unique(dass_full$subject), function(id) {
    present <- dass_full |>
      dplyr::filter(subject == id) |>
      dplyr::distinct(condition, time)
    missing <- dplyr::anti_join(required_dass_grid, present, by = c("condition", "time"))
    tibble::tibble(subject = id, complete = nrow(missing) == 0)
  })

  valid_dass_subjects <- dass_completeness |>
    dplyr::filter(complete) |>
    dplyr::pull(subject)

  sample_sizes <- validate_analysis_sample_sizes(
    valid_hrv_subjects = valid_hrv_subjects,
    valid_dass_subjects = valid_dass_subjects
  )

  dass <- dass_full |>
    dplyr::filter(subject %in% valid_dass_subjects) |>
    droplevels()

  dat_rs <- physiology |>
    dplyr::filter(phase %in% c("rs1", "rs2", "rs3", "rs4")) |>
    dplyr::mutate(
      subject = factor(subject),
      condition = stats::relevel(condition, ref = reference_condition),
      phase = factor(phase)
    )

  dat_dass <- dass |>
    dplyr::mutate(
      subject = factor(subject),
      condition = stats::relevel(condition, ref = reference_condition),
      time = factor(time, levels = c(dass_pre_time, dass_post_time))
    )

  meta_order_all <- metadata_subject |>
    dplyr::select(subject, order_group)

  pick_numeric_column <- function(data, candidates) {
    hit <- intersect(candidates, names(data))
    if (length(hit) == 0) return(rep(NA_real_, nrow(data)))
    suppressWarnings(as.numeric(data[[hit[[1]]]]))
  }

  pick_sex_column <- function(data) {
    hit <- intersect(c("sex_group", "Sex", "gender"), names(data))
    if (length(hit) == 0) {
      return(factor(rep(NA_character_, nrow(data)), levels = c("female", "male")))
    }
    value <- tolower(trimws(as.character(data[[hit[[1]]]])))
    value <- dplyr::case_when(
      value %in% c("female", "f") ~ "female",
      value %in% c("male", "m") ~ "male",
      TRUE ~ NA_character_
    )
    factor(value, levels = c("female", "male"))
  }

  meta_demo_all <- tibble::tibble(
    subject = metadata_subject$subject,
    age_years = pick_numeric_column(metadata_subject, c("age_years", "Age", "age")),
    sex_group = pick_sex_column(metadata_subject),
    bmi_value = pick_numeric_column(metadata_subject, c("bmi_value", "BMI", "bmi_kgm2"))
  )

  meta_order_hrv <- meta_order_all |> dplyr::filter(subject %in% valid_hrv_subjects)
  meta_order_dass <- meta_order_all |> dplyr::filter(subject %in% valid_dass_subjects)
  meta_day_hrv <- metadata_day |> dplyr::filter(subject %in% valid_hrv_subjects)
  meta_day_dass <- metadata_day |> dplyr::filter(subject %in% valid_dass_subjects)
  meta_demo_hrv <- meta_demo_all |> dplyr::filter(subject %in% valid_hrv_subjects)
  meta_demo_dass <- meta_demo_all |> dplyr::filter(subject %in% valid_dass_subjects)

  list(
    dat_long_raw_full = physiology_full,
    dat_long_raw = physiology,
    dat_rs = dat_rs,
    dat_dass_raw = dass_full,
    dat_dass = dat_dass,
    meta_subject_all = metadata_subject,
    meta_order_all = meta_order_all,
    meta_day_all = metadata_day,
    meta_demo_all = meta_demo_all,
    meta_order_hrv = meta_order_hrv,
    meta_order_dass = meta_order_dass,
    meta_day_hrv = meta_day_hrv,
    meta_day_dass = meta_day_dass,
    meta_demo_hrv = meta_demo_hrv,
    meta_demo_dass = meta_demo_dass,
    meta_order = meta_order_hrv,
    meta_day_long = meta_day_hrv,
    meta_demo = meta_demo_hrv,
    valid_hrv_subjects = valid_hrv_subjects,
    valid_dass_subjects = valid_dass_subjects,
    sample_sizes = sample_sizes,
    hrv_exclusions = hrv_exclusions
  )
}
