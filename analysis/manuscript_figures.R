# ============================================================
# Manuscript figures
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

rope_summary_table <- readr::read_csv(
  file.path(output_paths$summaries, "rope_summary_table_long_auto_family.csv"),
  show_col_types = FALSE
)
rope_fdr_table <- readr::read_csv(
  file.path(output_paths$summaries, "rope_bayesian_fdr_table_long_auto_family.csv"),
  show_col_types = FALSE
)

analytic_subjects_hrv <- valid_hrv_subjects
analytic_subjects_dass <- valid_dass_subjects
component_dir <- file.path(output_paths$figures, "intermediate", "publication_rope_violin")
figure_dir <- output_paths$manuscript_figures
dir.create(component_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)


# Figure 1b: breathing manipulation check.
fig1b_df <- dat_long_raw |>
  dplyr::filter(
    phase %in% c("rs2", "test1", "test2", "rs3", "rs4"),
    is.finite(BR_phase_bcpm)
  ) |>
  dplyr::mutate(
    condition = factor(
      as.character(condition),
      levels = c("control", "deep"),
      labels = c("Control breathing", "Deep coherent breathing")
    ),
    phase_fig = dplyr::case_when(
      phase == "rs2" ~ "Pre",
      phase %in% c("test1", "test2") ~ "Intervention",
      phase == "rs3" ~ "Post",
      phase == "rs4" ~ "Late recovery",
      TRUE ~ NA_character_
    )
  ) |>
  dplyr::filter(!is.na(phase_fig)) |>
  dplyr::group_by(subject, condition, phase_fig) |>
  dplyr::summarise(
    BR_phase_bcpm = mean(BR_phase_bcpm, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    phase_fig = factor(
      phase_fig,
      levels = c("Pre", "Intervention", "Post", "Late recovery")
    )
  )

intervention_wide <- fig1b_df |>
  dplyr::filter(phase_fig == "Intervention") |>
  dplyr::select(subject, condition, BR_phase_bcpm) |>
  tidyr::pivot_wider(names_from = condition, values_from = BR_phase_bcpm) |>
  tidyr::drop_na(`Control breathing`, `Deep coherent breathing`)

post_pre_wide <- fig1b_df |>
  dplyr::filter(phase_fig %in% c("Pre", "Post")) |>
  dplyr::select(subject, condition, phase_fig, BR_phase_bcpm) |>
  tidyr::pivot_wider(names_from = phase_fig, values_from = BR_phase_bcpm) |>
  dplyr::mutate(delta = Post - Pre) |>
  dplyr::select(subject, condition, delta) |>
  tidyr::pivot_wider(names_from = condition, values_from = delta) |>
  tidyr::drop_na(`Control breathing`, `Deep coherent breathing`)

intervention_test <- stats::wilcox.test(
  intervention_wide$`Deep coherent breathing`,
  intervention_wide$`Control breathing`,
  paired = TRUE,
  exact = FALSE
)
delta_test <- stats::wilcox.test(
  post_pre_wide$`Deep coherent breathing`,
  post_pre_wide$`Control breathing`,
  paired = TRUE,
  exact = FALSE
)

mean_labels <- fig1b_df |>
  dplyr::group_by(condition, phase_fig) |>
  dplyr::summarise(mean_br = mean(BR_phase_bcpm), .groups = "drop")

y_min <- min(fig1b_df$BR_phase_bcpm, na.rm = TRUE)
y_max <- max(fig1b_df$BR_phase_bcpm, na.rm = TRUE)
y_span <- y_max - y_min
mean_labels$y <- y_max + 0.06 * y_span
mean_labels$label <- sprintf("%.2f", mean_labels$mean_br)

star_labels <- tibble::tibble(
  condition = factor(
    c("Deep coherent breathing", "Deep coherent breathing"),
    levels = levels(fig1b_df$condition)
  ),
  phase_fig = factor(
    c("Intervention", "Post"),
    levels = levels(fig1b_df$phase_fig)
  ),
  y = y_max + 0.18 * y_span,
  label = c(p_to_star(intervention_test$p.value), paste0("Δ", p_to_star(delta_test$p.value)))
)

figure_1b <- ggplot2::ggplot(
  fig1b_df,
  ggplot2::aes(x = phase_fig, y = BR_phase_bcpm, fill = phase_fig, color = phase_fig)
) +
  ggplot2::geom_violin(trim = FALSE, alpha = 0.30, color = NA) +
  ggplot2::geom_boxplot(
    width = 0.18, outlier.shape = NA, alpha = 0.70,
    linewidth = 0.35, color = "black"
  ) +
  ggplot2::geom_line(
    ggplot2::aes(group = subject),
    color = "grey45", alpha = 0.14, linewidth = 0.25
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_jitter(width = 0.08),
    alpha = 0.45, size = 1.35
  ) +
  ggplot2::stat_summary(
    fun = mean, geom = "point", size = 3.3, shape = 23,
    fill = "white", color = "black"
  ) +
  ggplot2::stat_summary(
    fun.data = ggplot2::mean_cl_normal,
    geom = "errorbar", width = 0.12, linewidth = 0.55, color = "black"
  ) +
  ggplot2::geom_text(
    data = mean_labels,
    ggplot2::aes(x = phase_fig, y = y, label = label),
    inherit.aes = FALSE, size = 3.3, fontface = "bold"
  ) +
  ggplot2::geom_text(
    data = star_labels,
    ggplot2::aes(x = phase_fig, y = y, label = label),
    inherit.aes = FALSE, size = 5.5, fontface = "bold"
  ) +
  ggplot2::facet_wrap(
    ~ condition,
    nrow = 1,
    labeller = ggplot2::labeller(
      condition = c(
        "Control breathing" = paste0(
          "<span style='color:", condition_cols[["Control breathing"]],
          ";'>Control breathing</span>"
        ),
        "Deep coherent breathing" = paste0(
          "<span style='color:", condition_cols[["Deep coherent breathing"]],
          ";'>Deep coherent breathing</span>"
        )
      )
    )
  ) +
  ggplot2::scale_fill_manual(values = phase_cols) +
  ggplot2::scale_color_manual(values = phase_cols) +
  ggplot2::geom_hline(
    yintercept = 6, linetype = "dashed", linewidth = 0.8,
    color = condition_cols[["Deep coherent breathing"]]
  ) +
  ggplot2::coord_cartesian(
    ylim = c(y_min, y_max + 0.27 * y_span),
    clip = "off"
  ) +
  ggplot2::labs(
    title = paste0(
      "b. Breathing manipulation check (N = ",
      dplyr::n_distinct(fig1b_df$subject), ")"
    ),
    subtitle = paste0(
      "Paired Wilcoxon: intervention p = ",
      format.pval(intervention_test$p.value, digits = 2),
      "; post–pre Δ p = ", format.pval(delta_test$p.value, digits = 2)
    ),
    x = NULL,
    y = "Breathing rate, cycles/min (bcpm)"
  ) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    legend.position = "none",
    strip.background = ggplot2::element_blank(),
    strip.text = ggtext::element_markdown(face = "bold", size = 13),
    plot.title = ggplot2::element_text(face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 10),
    axis.text.x = ggplot2::element_text(angle = 20, hjust = 1),
    panel.spacing.x = grid::unit(1.2, "lines"),
    plot.margin = ggplot2::margin(8, 12, 8, 8)
  )

ggplot2::ggsave(
  file.path(figure_dir, "Figure_1b_breathing_manipulation_check.png"),
  figure_1b, width = 10, height = 5.8, dpi = 600, bg = "white"
)
ggplot2::ggsave(
  file.path(figure_dir, "Figure_1b_breathing_manipulation_check.pdf"),
  figure_1b, width = 10, height = 5.8, bg = "white"
)

readr::write_csv(
  dplyr::bind_rows(
    tibble::tibble(
      contrast = "Intervention: deep minus control",
      n = nrow(intervention_wide),
      statistic = unname(intervention_test$statistic),
      p_value = intervention_test$p.value
    ),
    tibble::tibble(
      contrast = "Post-pre delta: deep minus control",
      n = nrow(post_pre_wide),
      statistic = unname(delta_test$statistic),
      p_value = delta_test$p.value
    )
  ),
  file.path(output_paths$summaries, "Figure_1b_breathing_manipulation_tests.csv")
)

# Individual posterior + observed-data panels. These are generated first and
# are subsequently assembled into the final multi-panel manuscript figures.
pub_post_hrv <- save_pub_rope_violin_batch(
  model_name = "model1",
  dat_df = dat_rs,
  variables = model_vars,
  pre_phase = "rs2",
  post_phase = "rs3",
  mode = "comparative_delta",
  prior = "medium",
  parameter = "conditiondeep",
  hrv_processed_dir = output_dir,
  rope_summary_tbl = rope_summary_table,
  rope_fdr_tbl = rope_fdr_table,
  analytic_subjects = analytic_subjects_hrv,
  phase_name = c(rs2 = "Pre", rs3 = "Post", rs4 = "Late recovery"),
  phase_cols = phase_cols,
  condition_cols = condition_cols,
  control_first = TRUE,
  fig_out_dir = component_dir
)

pub_post_dass <- save_pub_rope_violin_batch(
  model_name = "model2",
  dat_df = dat_dass,
  variables = model_dass_vars,
  pre_phase = "pre",
  post_phase = "post",
  phase_col = "time",
  mode = "comparative_delta",
  prior = "wide",
  parameter = "conditiondeep",
  hrv_processed_dir = output_dir,
  rope_summary_tbl = rope_summary_table,
  rope_fdr_tbl = rope_fdr_table,
  analytic_subjects = analytic_subjects_dass,
  phase_name = c(pre = "Pre", post = "Post"),
  phase_cols = phase_cols,
  condition_cols = condition_cols,
  control_first = TRUE,
  fig_out_dir = component_dir
)

pub_intervention_hrv <- save_pub_rope_violin_batch(
  model_name = "model1i",
  dat_df = dat_rs_i,
  variables = model_vars,
  pre_phase = "rs2",
  post_phase = "rs3",
  mode = "comparative_delta",
  prior = "medium",
  parameter = "conditiondeep",
  hrv_processed_dir = output_dir,
  rope_summary_tbl = rope_summary_table,
  rope_fdr_tbl = rope_fdr_table,
  analytic_subjects = analytic_subjects_hrv,
  phase_name = c(rs2 = "Pre", rs3 = "Intervention"),
  phase_cols = phase_cols,
  condition_cols = condition_cols,
  control_first = TRUE,
  fig_out_dir = component_dir
)

for (condition_name in c("Deep coherent breathing", "Control breathing")) {
  suffix <- if (condition_name == "Deep coherent breathing") "deep_only" else "control_only"
  hrv_model <- paste0("delta_", suffix)
  dass_model <- paste0("delta_", suffix, "_dass")

  save_pub_rope_violin_batch(
    model_name = hrv_model,
    dat_df = dat_rs,
    variables = model_vars,
    pre_phase = "rs2",
    post_phase = "rs3",
    mode = "within_phase",
    condition_filter = condition_name,
    prior = "medium",
    parameter = "Intercept",
    hrv_processed_dir = output_dir,
    rope_summary_tbl = rope_summary_table,
    rope_fdr_tbl = rope_fdr_table,
    analytic_subjects = analytic_subjects_hrv,
    phase_name = c(rs2 = "Pre", rs3 = "Post"),
    phase_cols = phase_cols,
    condition_cols = condition_cols,
    fig_out_dir = component_dir
  )

  save_pub_rope_violin_batch(
    model_name = dass_model,
    dat_df = dat_dass,
    variables = model_dass_vars,
    pre_phase = "pre",
    post_phase = "post",
    phase_col = "time",
    mode = "within_phase",
    condition_filter = condition_name,
    prior = "wide",
    parameter = "Intercept",
    hrv_processed_dir = output_dir,
    rope_summary_tbl = rope_summary_table,
    rope_fdr_tbl = rope_fdr_table,
    analytic_subjects = analytic_subjects_dass,
    phase_name = c(pre = "Pre", post = "Post"),
    phase_cols = phase_cols,
    condition_cols = condition_cols,
    fig_out_dir = component_dir
  )
}

# Figure 2: within-condition changes.
fig2_deep <- save_auto_rope_panel(
  fig_dir = component_dir,
  out_file = file.path(figure_dir, "Figure_2a_deep_breathing_HRV_DASS.png"),
  rope_summary_table = rope_summary_table,
  rope_fdr_table = rope_fdr_table,
  model_name = c("delta_deep_only", "delta_deep_only_dass"),
  prior = c(delta_deep_only = "medium", delta_deep_only_dass = "wide"),
  parameter = "Intercept",
  variables = c(model_vars, model_dass_vars),
  pre_phase = c(delta_deep_only = "rs2", delta_deep_only_dass = "pre"),
  post_phase = c(delta_deep_only = "rs3", delta_deep_only_dass = "post"),
  mode = "within_phase",
  condition = c(
    delta_deep_only = "Deep coherent breathing",
    delta_deep_only_dass = "Deep coherent breathing"
  ),
  sections_to_include = c("strong", "suggestive", "equivalent"),
  section_headings = c(
    strong = "Deep breathing: retained changes",
    suggestive = "Candidate but inconclusive changes",
    equivalent = "Practically equivalent changes"
  ),
  section_heading_colors = c(
    strong = condition_cols[["Deep coherent breathing"]],
    suggestive = condition_cols[["Deep coherent breathing"]],
    equivalent = condition_cols[["Deep coherent breathing"]]
  ),
  outcome_label = "HRV/DASS",
  bottom_crop_px = 0,
  show_inconclusive = TRUE
)

fig2_control <- save_auto_rope_panel(
  fig_dir = component_dir,
  out_file = file.path(figure_dir, "Figure_2b_control_breathing_HRV_DASS.png"),
  rope_summary_table = rope_summary_table,
  rope_fdr_table = rope_fdr_table,
  model_name = c("delta_control_only", "delta_control_only_dass"),
  prior = c(delta_control_only = "medium", delta_control_only_dass = "wide"),
  parameter = "Intercept",
  variables = c(model_vars, model_dass_vars),
  pre_phase = c(delta_control_only = "rs2", delta_control_only_dass = "pre"),
  post_phase = c(delta_control_only = "rs3", delta_control_only_dass = "post"),
  mode = "within_phase",
  condition = c(
    delta_control_only = "Control breathing",
    delta_control_only_dass = "Control breathing"
  ),
  sections_to_include = c("strong", "suggestive", "equivalent"),
  section_headings = c(
    strong = "Control breathing: retained changes",
    suggestive = "Candidate but inconclusive changes",
    equivalent = "Practically equivalent changes"
  ),
  section_heading_colors = c(
    strong = condition_cols[["Control breathing"]],
    suggestive = condition_cols[["Control breathing"]],
    equivalent = condition_cols[["Control breathing"]]
  ),
  outcome_label = "HRV/DASS",
  bottom_crop_px = 0,
  show_inconclusive = TRUE
)

# Figure 3: adjusted post-rest condition effects.
fig3_equivalent <- save_auto_rope_panel(
  fig_dir = component_dir,
  out_file = file.path(figure_dir, "Figure_3a_practical_equivalence_HRV_DASS.png"),
  rope_summary_table = rope_summary_table,
  rope_fdr_table = rope_fdr_table,
  model_name = c("model1", "model2"),
  prior = c(model1 = "medium", model2 = "wide"),
  parameter = "conditiondeep",
  mode = "comparative_delta",
  condition = "both_conditions",
  variables = c(model_vars, model_dass_vars),
  pre_phase = c(model1 = "rs2", model2 = "pre"),
  post_phase = c(model1 = "rs3", model2 = "post"),
  sections_to_include = "equivalent",
  section_headings = c(equivalent = "Practically equivalent HRV/DASS outcomes"),
  outcome_label = "HRV/DASS",
  bottom_crop_px = 0
)

fig3_candidates <- save_auto_rope_panel(
  fig_dir = component_dir,
  out_file = file.path(figure_dir, "Figure_3b_candidate_HRV_effects.png"),
  rope_summary_table = rope_summary_table,
  rope_fdr_table = rope_fdr_table,
  model_name = "model1",
  prior = c(model1 = "medium"),
  parameter = "conditiondeep",
  mode = "comparative_delta",
  condition = "both_conditions",
  variables = c("lf_hf_ratio", "SAI"),
  pre_phase = "rs2",
  post_phase = "rs3",
  sections_to_include = "suggestive",
  section_headings = c(suggestive = "Candidate but inconclusive HRV condition effects"),
  outcome_label = "HRV",
  bottom_crop_px = 0
)

# Figure 4: intervention-period condition effects.
for (section in c("strong", "equivalent", "suggestive")) {
  save_auto_rope_panel(
    fig_dir = component_dir,
    out_file = file.path(figure_dir, paste0("Figure_4_", section, "_intervention_HRV.png")),
    rope_summary_table = rope_summary_table,
    rope_fdr_table = rope_fdr_table,
    model_name = "model1i",
    prior = c(model1i = "medium"),
    variables = model_vars,
    pre_phase = "rs2",
    post_phase = "rs3",
    sections_to_include = section,
    section_headings = stats::setNames(
      switch(
        section,
        strong = "HRV indices sensitive to breathing frequency",
        equivalent = "HRV indices showing practical equivalence",
        suggestive = "Candidate but inconclusive HRV effects"
      ),
      section
    ),
    outcome_label = "HRV",
    bottom_crop_px = 0
  )
}

writeLines(capture.output(sessionInfo()), file.path(output_paths$session, "sessionInfo_figures.txt"))
message("Final manuscript figures written to: ", figure_dir)
