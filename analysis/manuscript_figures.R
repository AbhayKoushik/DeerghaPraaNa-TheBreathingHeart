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


figure_dir <- output_paths$manuscript_figures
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

# Figures 2–4 and supplementary Figure 3: publication layout.
source(file.path("analysis", "publication_figures.R"))

writeLines(capture.output(sessionInfo()),
           file.path(output_paths$session, "sessionInfo_figures.txt"))
message("Final manuscript figures written to: ", figure_dir)
