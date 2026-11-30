# ============================================================
# Publication Figures 2, 3, 3S and 4 (figure-only entry point).
# Run from the repository root. Never fits models or rewrites results.
# ============================================================
if (!exists(".deergha_bootstrapped", envir = .GlobalEnv, inherits = FALSE)) {
  source(file.path("analysis", "bootstrap.R"))
}
source(file.path("R", "functions_publication_figures.R"))

# Explicit release CSV overrides the generated FDR table. The latter remains
# the default for analysis/run_all.R, preserving the full reproduction workflow.
# For the exact submitted figures, explicitly set DEERGHA_PUBLICATION_RESULTS
# to Supplementary_Data_1_complete_Bayesian_ROPE_FDR_model_summary_v5_MAP_corrected_with_BF_ROPE.csv.
publication_release_file <- Sys.getenv("DEERGHA_PUBLICATION_RESULTS", unset = "")
publication_results_file <- if (nzchar(publication_release_file)) {
  path.expand(publication_release_file)
} else {
  file.path(output_paths$summaries, "rope_bayesian_fdr_table_long_auto_family.csv")
}
message("Publication results source: ", publication_results_file)
message(if (nzchar(publication_release_file)) {
  "Rendering the explicitly selected release."
} else {
  "Rendering generated results; not a pinned manuscript release."
})
publication_results <- load_publication_results(publication_results_file)

# Select a single storage layout for the entire run. Legacy-root points at
# resp_hrv_excluded, NOT at a prior-specific subdirectory.
publication_legacy_root <- Sys.getenv("DEERGHA_LEGACY_FIT_ROOT", unset = "")
publication_legacy_root <- if (nzchar(publication_legacy_root)) {
  path.expand(publication_legacy_root)
} else NULL
publication_model_root <- path.expand(Sys.getenv(
  "DEERGHA_PUBLICATION_MODEL_ROOT", unset = output_paths$models
))
if (!is.null(publication_legacy_root) && !dir.exists(publication_legacy_root)) {
  stop("Legacy model root does not exist: ", publication_legacy_root)
}
if (is.null(publication_legacy_root) && !dir.exists(publication_model_root)) {
  stop("Model root does not exist: ", publication_model_root)
}

# Production defaults: 600-dpi lossless PNG and vector PDF. Optional TIFF.
publication_figure_dir <- path.expand(Sys.getenv(
  "DEERGHA_FIGURE_DIR", unset = output_paths$manuscript_figures
))
publication_dpi <- as.integer(Sys.getenv("DEERGHA_FIGURE_DPI", unset = "600"))
publication_formats <- trimws(strsplit(
  Sys.getenv("DEERGHA_FIGURE_FORMATS", unset = "png,pdf"), ",", fixed = TRUE
)[[1]])
stopifnot(is.finite(publication_dpi), publication_dpi > 0)

# Explicit manuscript palette, shared by violins and legends.
publication_condition_cols <- c(
  "Control breathing" = "#FF914C",
  "Deep coherent breathing" = "#04CDCD"
)
publication_phase_cols <- phase_cols

# Build the intervention alias exactly as the original model1i workflow.
# This only averages existing test1/test2 summary values, without rebuilding
# transformation specifications or executing the Bayesian fitting runner.
publication_dat_rs_i <- make_intervention_test_avg_raw(dat_long_raw, model_vars)

# One reusable component helper; the family is taken from the chosen table.
make_publication_batch <- function(model, data, variables, subjects,
                                   prior, parameter, phase_name,
                                   phase_col = "phase", condition = NULL) {
  publication_batch(
    model = model, prior = prior, parameter = parameter, variables = variables,
    data = data, phase_col = phase_col, phase_name = phase_name,
    subjects = subjects, results = publication_results, model_meta = model_meta,
    model_root = publication_model_root, legacy_root = publication_legacy_root,
    condition = condition, phase_cols = publication_phase_cols,
    condition_cols = publication_condition_cols
  )
}

# Figure 2: fixed manuscript selection, shown in BOTH conditions.
# Only 8 component fits are needed, not all 32 within-condition fits.
figure2_hrv_vars <- c("sdnn", "lf_hf_ratio", "PLV_resp_phase")
figure2_dass_vars <- "stress_score"
rest_phase_labels <- c(rs2 = "Pre", rs3 = "Post")
dass_phase_labels <- c(pre = "Pre", post = "Post")
within_batches <- list()
for (condition in c("deep", "control")) {
  condition_label <- if (condition == "deep") {
    "Deep coherent breathing"
  } else "Control breathing"
  hrv_model <- paste0("delta_", condition, "_only")
  dass_model <- paste0(hrv_model, "_dass")
  within_batches[[hrv_model]] <- make_publication_batch(
    hrv_model, dat_rs, figure2_hrv_vars, valid_hrv_subjects,
    "medium", "Intercept", rest_phase_labels, condition = condition_label
  )
  within_batches[[dass_model]] <- make_publication_batch(
    dass_model, dat_dass, figure2_dass_vars, valid_dass_subjects,
    "wide", "Intercept", dass_phase_labels,
    phase_col = "time", condition = condition_label
  )
}

# Figures 3 and 3S: all post-rest outcomes, with the appropriate prior by domain.
post_batches <- list(
  model1 = make_publication_batch(
    "model1", dat_rs, model_vars, valid_hrv_subjects,
    "medium", "conditiondeep", rest_phase_labels
  ),
  model2 = make_publication_batch(
    "model2", dat_dass, model_dass_vars, valid_dass_subjects,
    "wide", "conditiondeep", dass_phase_labels, phase_col = "time"
  )
)
post_priors <- c(model1 = "medium", model2 = "wide")

# Figure 4: a single intervention batch. rs3 is the intervention alias only
# in publication_dat_rs_i; it is not the actual immediate post-rest phase.
intervention_batches <- list(
  model1i = make_publication_batch(
    "model1i", publication_dat_rs_i, model_vars, valid_hrv_subjects,
    "medium", "conditiondeep", c(rs2 = "Pre", rs3 = "Intervention")
  )
)

# Every required fit has passed the family and HDI consistency check before
# any final output is overwritten. Save a read-only provenance audit locally.
publication_fit_audit <- dplyr::bind_rows(lapply(
  c(within_batches, post_batches, intervention_batches), `[[`, "audit"
))
publication_fit_audit$results_file <- basename(publication_results_file)
publication_fit_audit$results_md5 <- unname(tools::md5sum(publication_results_file))
stopifnot(nrow(publication_fit_audit) ==
            2L * (length(figure2_hrv_vars) + length(figure2_dass_vars)) +
            2L * length(model_vars) + length(model_dass_vars))
readr::write_csv(publication_fit_audit,
                 file.path(output_paths$session, "publication_fit_audit.csv"))

# Render only after the fit checks succeed. Reuse the same result table.
# All comparison figures use the shared spacing, tick and annotation defaults
# in save_comparison_figure(). Only the canvas height varies by figure.
fig2_final <- save_figure2(
  pub_hrv_deep = within_batches$delta_deep_only,
  pub_dass_deep = within_batches$delta_deep_only_dass,
  pub_hrv_control = within_batches$delta_control_only,
  pub_dass_control = within_batches$delta_control_only_dass,
  fig_out_dir = publication_figure_dir,
  width = 7.2, height = 10, dpi = publication_dpi, formats = publication_formats,
  show_means = TRUE, pair_gap_pt = 14, lfhf_ymin = -5, lfhf_ymax = 18
)

fig3_final <- save_comparison_figure(
  batches = post_batches, priors = post_priors, results = publication_results,
  fig_out_dir = publication_figure_dir,
  file_stub = "FIG3_Post_Intervention_publication",
  sections_to_include = c("equivalent", "suggestive"),
  section_headings = c(
    equivalent = "Evidence favouring practical equivalence",
    suggestive = "Inconclusive HRV condition effects"
  ),
  ncol = 3, width = 8.8, height = 10.2,
  dpi = publication_dpi, formats = publication_formats
)

# Supplement contains every outcome not already included in Figure 3.
main_displayed_vars <- unique(fig3_final$spec$variable)
remaining_vars <- setdiff(c(model_vars, model_dass_vars), main_displayed_vars)
fig3S_final <- NULL
if (length(remaining_vars)) {
  fig3S_final <- save_comparison_figure(
    batches = post_batches, priors = post_priors, results = publication_results,
    variables = remaining_vars,
    fig_out_dir = publication_figure_dir,
    file_stub = "FIG3S_Remaining_Outcomes_publication",
    sections_to_include = c("strong", "equivalent", "suggestive", "inconclusive"),
    section_headings = c(strong = "FDR-retained effects",
      equivalent = "Evidence favouring practical equivalence",
      suggestive = "Inconclusive condition effects",
      inconclusive = "Remaining inconclusive outcomes"),
    ncol = 3, width = 8.8, height = 5.5,
    dpi = publication_dpi, formats = publication_formats
  )
  stopifnot(setequal(c(fig3_final$spec$variable, fig3S_final$spec$variable),
                     c(model_vars, model_dass_vars)))
  stopifnot(!length(intersect(fig3_final$spec$variable, fig3S_final$spec$variable)))
}

fig4_final <- save_comparison_figure(
  batches = intervention_batches, priors = c(model1i = "medium"),
  results = publication_results, fig_out_dir = publication_figure_dir,
  file_stub = "FIG4_Intervention_publication",
  sections_to_include = c("strong", "equivalent", "suggestive"),
  section_headings = c(
    strong = "FDR-retained intervention effects (BF ≥ 3)",
    equivalent = "Evidence favouring practical equivalence",
    suggestive = "Limited Bayes-factor evidence"
  ),
  ncol = 3, width = 8.8, height = 13,
  dpi = publication_dpi, formats = publication_formats
)

omitted_intervention <- setdiff(model_vars, fig4_final$spec$variable)
if (length(omitted_intervention)) {
  warning("Figure 4 does not display these other inconclusive outcomes: ",
          paste(omitted_intervention, collapse = ", "), call. = FALSE)
}

# Record the exact outcome classifications used for the published panels.
# Do not put these local verification artifacts into the Git commit.
publication_selection <- dplyr::bind_rows(
  dplyr::mutate(fig3_final$spec, figure = "3"),
  if (!is.null(fig3S_final)) dplyr::mutate(fig3S_final$spec, figure = "3S"),
  dplyr::mutate(fig4_final$spec, figure = "4")
)
readr::write_csv(publication_selection,
                 file.path(output_paths$session, "publication_figure_selection.csv"))
writeLines(capture.output(sessionInfo()),
           file.path(output_paths$session, "sessionInfo_publication_figures.txt"))
message("Publication figures written to: ", publication_figure_dir)
