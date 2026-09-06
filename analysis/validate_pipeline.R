# ============================================================
# Validate the R analysis pipeline without Bayesian sampling
# ============================================================

validation_root <- tempfile("deerghapraana-validation-")

Sys.setenv(
  DEERGHA_OUTPUT_DIR = validation_root
)

on.exit(
  unlink(
    validation_root,
    recursive = TRUE,
    force = TRUE
  ),
  add = TRUE
)

source(file.path("analysis", "bootstrap.R"))
source(file.path("analysis", "bayesian_models.R"))
source(file.path("analysis", "rope_fdr_sensitivity.R"))

library(dplyr)
library(purrr)
library(tibble)

cat("\n===== DATA VALIDATION =====\n")

hrv_n <- n_distinct(dat_rs$subject)
dass_n <- n_distinct(dat_dass$subject)

overlap_n <- length(
  intersect(
    as.character(unique(dat_rs$subject)),
    as.character(unique(dat_dass$subject))
  )
)

cat("HRV subjects:", hrv_n, "\n")
cat("DASS subjects:", dass_n, "\n")
cat("HRV-DASS overlap:", overlap_n, "\n")

stopifnot(
  hrv_n == 71L,
  dass_n == 76L,
  overlap_n == 69L
)

cat("\n===== MODEL REGISTRY =====\n")

registry_counts <- vapply(
  model_types,
  function(current_model_type) {
    sum(
      model_meta$model_type ==
        current_model_type
    )
  },
  integer(1)
)

stopifnot(
  length(model_types) == 46L,
  all(registry_counts == 1L)
)

cat("Configured model types:", length(model_types), "\n")
cat("Every model has exactly one registry entry.\n")

cat("\n===== MODEL-PRIOR ROUTING =====\n")

model_prior_matrix <- tidyr::expand_grid(
  model_type = model_types,
  prior = prior_settings
) |>
  mutate(
    domain = map_chr(
      model_type,
      get_model_domain
    ),
    allowed = map2_lgl(
      model_type,
      prior,
      is_valid_model_prior
    )
  )

allowed_matrix <- model_prior_matrix |>
  filter(allowed)

allowed_counts <- allowed_matrix |>
  count(model_type)

stopifnot(
  all(allowed_counts$n == 3L),
  !any(
    allowed_matrix$domain == "hrv" &
      allowed_matrix$prior == "base"
  ),
  !any(
    allowed_matrix$domain == "dass" &
      allowed_matrix$prior == "narrow"
  )
)

cat(
  "Every model has exactly three intended prior settings.\n"
)
cat(
  "HRV priors: narrow, medium, wide.\n"
)
cat(
  "DASS priors: medium, wide, base.\n"
)

cat("\n===== MODEL-CONSTRUCTION DRY RUN =====\n")

original_fit_model_by_family <-
  fit_model_by_family

fit_records <- list()
fit_counter <- 0L

validation_fit_model_stub <- function(...) {
  arguments <- list(...)

  fit_counter <<- fit_counter + 1L

  fit_records[[fit_counter]] <<- tibble(
    variable = as.character(
      arguments$var_name
    ),
    family = as.character(
      arguments$family_name
    ),
    rows = nrow(
      arguments$data
    ),
    has_priors = inherits(
      arguments$priors,
      "brmsprior"
    )
  )

  structure(
    list(
      dry_run = TRUE,
      variable = arguments$var_name,
      family = arguments$family_name
    ),
    class = "deerghapraana_validation_fit"
  )
}

assign(
  "fit_model_by_family",
  validation_fit_model_stub,
  envir = .GlobalEnv
)

on.exit(
  assign(
    "fit_model_by_family",
    original_fit_model_by_family,
    envir = .GlobalEnv
  ),
  add = TRUE
)

validation_results <- map_dfr(
  model_types,
  function(current_model_type) {
    domain <- get_model_domain(
      current_model_type
    )

    primary_prior <- if (
      identical(domain, "hrv")
    ) {
      "medium"
    } else {
      "wide"
    }

    specifications <- suppressWarnings(
      get_specs_for_model(
        current_model_type
      )
    )

    output_directory <- file.path(
      validation_root,
      "models",
      current_model_type
    )

    tryCatch(
      {
        fits <- run_model_by_type(
          model_type = current_model_type,
          out_dir = output_directory,
          var_specs = specifications,
          overwrite = TRUE,
          prior_setting = primary_prior
        )

        tibble(
          model_type = current_model_type,
          domain = domain,
          prior = primary_prior,
          expected_variables = length(
            get_vars_for_model(
              current_model_type
            )
          ),
          returned_fits = length(fits),
          status = "passed",
          error = NA_character_
        )
      },
      error = function(error) {
        tibble(
          model_type = current_model_type,
          domain = domain,
          prior = primary_prior,
          expected_variables = length(
            get_vars_for_model(
              current_model_type
            )
          ),
          returned_fits = NA_integer_,
          status = "failed",
          error = conditionMessage(error)
        )
      }
    )
  }
)

assign(
  "fit_model_by_family",
  original_fit_model_by_family,
  envir = .GlobalEnv
)

fit_audit <- bind_rows(
  fit_records
)

failures <- validation_results |>
  filter(status == "failed")

invalid_fits <- fit_audit |>
  filter(
    !has_priors |
      rows == 0L
  )

cat(
  "Model types tested:",
  nrow(validation_results),
  "\n"
)

cat(
  "Model-variable paths tested:",
  nrow(fit_audit),
  "\n"
)

cat(
  "Paths without valid priors:",
  sum(!fit_audit$has_priors),
  "\n"
)

cat(
  "Paths with zero rows:",
  sum(fit_audit$rows == 0L),
  "\n"
)

if (nrow(failures) > 0L) {
  cat("\n===== FAILED MODEL TYPES =====\n")

  print(
    failures,
    n = Inf,
    width = Inf
  )
}

if (nrow(invalid_fits) > 0L) {
  cat("\n===== INVALID MODEL CALLS =====\n")

  print(
    invalid_fits,
    n = Inf,
    width = Inf
  )
}

stopifnot(
  nrow(validation_results) == 46L,
  nrow(failures) == 0L,
  nrow(fit_audit) == 498L,
  all(fit_audit$has_priors),
  all(fit_audit$rows > 0L),
  !exists(
    "prior_setting",
    envir = .GlobalEnv,
    inherits = FALSE
  )
)

cat(
  "\nR pipeline validation passed:\n",
  "  46 model types\n",
  "  498 model-variable paths\n",
  "  no Bayesian sampling performed\n",
  sep = ""
)
