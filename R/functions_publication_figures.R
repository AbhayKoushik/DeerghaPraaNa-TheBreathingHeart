# Publication Figures 2, 3, 3S and 4.
# Refactored from the final manuscript plotting code (2026-11-30).
# Uses existing fitted models only; no model fitting, ROPE/FDR recomputation,
# transformation inference, or modification of analysis-ready data.
# Source R/functions_manuscript.R (existing component builders) before use.

# Read the single selected results source: the immutable supplementary release
# or a newly generated complete FDR table. Both contain the summary statistics.
load_publication_results <- function(path) {
  if (!file.exists(path)) stop("Results CSV not found: ", path, call. = FALSE)
  x <- readr::read_csv(path, show_col_types = FALSE)
  required <- c("model", "prior", "variable", "param", "family", "Mode",
                "CI", "CI_low", "CI_high", "bf_against_null",
                "ROPE_Percentage", "discover", "rope_decision")
  missing <- setdiff(required, names(x))
  if (length(missing)) stop("Missing result columns: ", paste(missing, collapse = ", "))
  if ("BF_ROPE" %in% names(x)) {
    if ("rope_inside" %in% names(x) &&
        !isTRUE(all.equal(x$rope_inside, x$BF_ROPE, tolerance = 1e-8))) {
      stop("Conflicting BF_ROPE and rope_inside columns.")
    }
    x$rope_inside <- x$BF_ROPE
  }
  if (!"rope_inside" %in% names(x)) stop("Missing BF_ROPE / rope_inside column.")
  if (any(x$ROPE_Percentage < 0 | x$ROPE_Percentage > 1, na.rm = TRUE)) {
    stop("Expected ROPE_Percentage on the 0–1 scale.")
  }
  if (!is.logical(x$discover)) {
    x$discover <- as.logical(x$discover)
  }
  # Compatibility aliases; no changes to the source file or values.
  x$bayes_factor <- x$bf_against_null
  x$p_ROPE <- x$ROPE_Percentage
  if (!"ROPE_low" %in% names(x)) x$ROPE_low <- -0.10
  if (!"ROPE_high" %in% names(x)) x$ROPE_high <- 0.10
  x
}

publication_result_row <- function(results, model, prior, variable, parameter) {
  keep <- !is.na(results$model) & !is.na(results$prior) &
    !is.na(results$variable) & !is.na(results$param) &
    results$model == model & results$prior == prior &
    results$variable == variable & results$param == parameter
  row <- results[keep, , drop = FALSE]
  key <- paste(model, prior, variable, parameter, sep = " | ")
  if (nrow(row) != 1L) stop("Expected exactly one results row: ", key)
  if (is.na(row$discover[[1]]) || is.na(row$bf_against_null[[1]]) ||
      is.na(row$ROPE_Percentage[[1]]) || is.na(row$family[[1]])) {
    stop("Incomplete publication result: ", key)
  }
  if (!all(is.finite(c(row$CI_low[[1]], row$CI_high[[1]], row$CI[[1]]))) ||
      row$CI_low[[1]] >= row$CI_high[[1]] ||
      row$CI[[1]] <= 0 || row$CI[[1]] >= 1) {
    stop("Missing or invalid credible interval: ", key)
  }
  if (!isTRUE(all.equal(c(row$ROPE_low[[1]], row$ROPE_high[[1]]),
                        c(-0.1, 0.1), tolerance = 1e-8))) {
    stop("Unexpected ROPE bounds: ", key)
  }
  row
}

# One explicit storage layout per run. Do not silently search across versions.
# In particular, do not infer family/transform from the current input data.
publication_fit_path <- function(row, model_meta, model_root, legacy_root = NULL) {
  m <- as.character(row$model[[1]])
  p <- as.character(row$prior[[1]])
  v <- as.character(row$variable[[1]])
  fam <- as.character(row$family[[1]])
  meta <- model_meta[as.character(model_meta$model_type) == m, , drop = FALSE]
  if (nrow(meta) != 1L) stop("Non-unique model registry entry: ", m)
  if (!fam %in% c("student", "gaussian")) stop("Unsupported family: ", fam)
  prefix <- make_save_prefix(as.character(meta$prefix_base[[1]]), fam)
  folder <- if (is.null(legacy_root)) {
    file.path(model_root, paste0("prior_", p), meta$dir_name[[1]])
  } else {
    file.path(legacy_root, paste0("brms_confirmatory_models_auto_family_", p),
              meta$dir_name[[1]])
  }
  path <- file.path(folder, paste0(prefix, "_", v, ".rds"))
  if (!file.exists(path)) stop("Existing fit not found: ", path, call. = FALSE)
  path
}

# A lightweight read-only provenance check. Same filename and family are not
# sufficient (e.g. original log-RSA vs temporary raw-scaled RSA).
# The HDI is used only to detect mismatched draws, never to update the results.
publication_verify_fit <- function(fit, row) {
  key <- paste(row$model, row$prior, row$variable, row$param, sep = " | ")
  if (!identical(as.character(fit$family$family), as.character(row$family[[1]]))) {
    stop("Saved-fit family differs from results table: ", key)
  }
  draws <- posterior::as_draws_df(fit)
  par <- find_draw_column(names(draws), row$param[[1]])
  v <- as.numeric(draws[[par]])
  v <- v[is.finite(v)]
  if (length(v) < 10L) stop("Too few posterior draws: ", key)
  h <- bayestestR::hdi(v, ci = row$CI[[1]])
  actual <- c(h$CI_low[[1]], h$CI_high[[1]])
  expected <- c(row$CI_low[[1]], row$CI_high[[1]])
  # Allow small implementation/rounding differences across package versions.
  tol <- max(1e-4, 0.005 * diff(expected))
  if (any(!is.finite(actual)) || any(abs(actual - expected) > tol)) {
    stop("Posterior HDI does not match the selected result: ", key,
         "\n  Saved fit: ", paste(signif(actual, 7), collapse = ", "),
         "\n  Table:     ", paste(signif(expected, 7), collapse = ", "),
         "\nLocate the matching archived fit; do not relabel or refit it here.",
         call. = FALSE)
  }
  actual
}

# Build only editable components, using the repository's existing statistical
# plot builders. The existing fit is read once per component and not retained.
# This deliberately bypasses save_pub_rope_violin()'s spec inference and PNG cache.
publication_batch <- function(model, prior, parameter, variables, data,
                              phase_col, phase_name, subjects, results,
                              model_meta, model_root, legacy_root = NULL,
                              condition = NULL, phase_cols, condition_cols) {
  stopifnot(length(phase_name) == 2L)
  pre <- names(phase_name)[[1]]
  post <- names(phase_name)[[2]]
  objects <- setNames(vector("list", length(variables)), variables)
  audit <- vector("list", length(variables))
  for (i in seq_along(variables)) {
    v <- variables[[i]]
    row <- publication_result_row(results, model, prior, v, parameter)
    fit_path <- publication_fit_path(row, model_meta, model_root, legacy_root)
    message("Reading existing fit: ", model, " | ", prior, " | ", v)
    fit <- readRDS(fit_path)
    hdi <- publication_verify_fit(fit, row)
    rp <- make_rope_density_panel(
      fit = fit, parameter = parameter, variable_label = get_var_label_safe(v),
      rope_low = row$ROPE_low[[1]], rope_high = row$ROPE_high[[1]],
      rope_note = format_rope_note(row, row), base_size = 20
    )
    rm(fit)
    obs <- prepare_phase_observed_df(
      dat_df = data, variable = v, pre_phase = pre, post_phase = post,
      phase_col = phase_col, analytic_subjects = subjects, phase_name = phase_name
    )
    vp <- if (is.null(condition)) {
      make_comparative_delta_panel(
        obs_df = obs, variable = v, pre_phase = pre, post_phase = post,
        phase_name = phase_name, condition_cols = condition_cols,
        control_first = TRUE, base_size = 20
      )
    } else {
      make_within_phase_panel(
        obs_df = obs, variable = v, pre_phase = pre, post_phase = post,
        phase_name = phase_name, phase_cols = phase_cols,
        condition_filter = condition, base_size = 20
      )
    }
    r <- dplyr::mutate(vp$results,
      model = model, prior = prior, family = row$family[[1]],
      parameter = parameter, rope_low = row$ROPE_low[[1]],
      rope_high = row$ROPE_high[[1]],
      rope_percentage = row$ROPE_Percentage[[1]],
      bayes_factor = row$bf_against_null[[1]],
      rope_decision = row$rope_decision[[1]])
    objects[[v]] <- list(rope_plot = rp, violin_plot = vp$plot, results = r)
    audit[[i]] <- data.frame(model = model, prior = prior, variable = v,
      family = row$family[[1]], parameter = parameter,
      fit_file = basename(fit_path),
      fit_layout = if (is.null(legacy_root)) "repository" else "legacy",
      fitted_CI_low = hdi[[1]], fitted_CI_high = hdi[[2]],
      table_CI_low = row$CI_low[[1]], table_CI_high = row$CI_high[[1]],
      BF10 = row$bf_against_null[[1]], BF_ROPE = row$rope_inside[[1]],
      ROPE_Percentage = row$ROPE_Percentage[[1]], discover = row$discover[[1]])
    rm(rp, vp, obs)
    invisible(gc())
  }
  list(objects = objects,
       results = dplyr::bind_rows(lapply(objects, `[[`, "results")),
       audit = dplyr::bind_rows(audit))
}

publication_theme <- function(subtitle_size = 6.5) {
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      size = 8.5,
      face = "bold",
      hjust = 0,
      margin = ggplot2::margin(b = 2)
    ),
    plot.subtitle = ggplot2::element_text(
      size = subtitle_size,
      face = "plain",
      colour = "grey20",
      margin = ggplot2::margin(b = 2)
    ),
    axis.title = ggplot2::element_text(size = 7),
    axis.text = ggplot2::element_text(
      size = 7,
      colour = "grey15"
    ),
    axis.line = ggplot2::element_line(
      linewidth = 0.25,
      colour = "grey20"
    ),
    axis.ticks = ggplot2::element_line(
      linewidth = 0.20,
      colour = "grey20"
    ),
    axis.ticks.length = grid::unit(1.1, "mm"),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    panel.background = ggplot2::element_blank(),
    legend.position = "none",
    plot.margin = ggplot2::margin(2, 5, 2, 4)
  )
}

publication_style_layers <- function(p, posterior = FALSE, comparison = FALSE) {

  if (!posterior) {

    # Remove old annotations and comparison brackets.
    # These will be repositioned below.

    p$layers <- p$layers[
      !vapply(
        p$layers,
        function(layer) {
          inherits(
            layer$geom,
            c("GeomText", "GeomLabel", if (comparison) "GeomSegment")
          )
        },
        logical(1)
      )
    ]
  }

  p$layers <- lapply(p$layers, function(layer) {

    a <- layer$aes_params
    g <- layer$geom

    if (posterior) {

      if (inherits(
        g,
        c("GeomDensity", "GeomLine", "GeomPath")
      )) {
        a$linewidth <- 0.45
      }

      if (inherits(g, c("GeomVline", "GeomHline"))) {
        a$linewidth <- 0.25
        a$alpha <- 0.65
      }

      if (inherits(g, "GeomRect")) {
        a$alpha <- 0.20
      }

    } else {

      if (inherits(g, c("GeomLine", "GeomPath"))) {
        a$linewidth <- 0.15
        a$alpha <- 0.13
        a$colour <- "grey65"
      }

      if (inherits(g, "GeomHline")) {
        a$linewidth <- 0.25
        a$alpha <- 0.65
      }

      if (inherits(g, "GeomViolin")) {
        a$linewidth <- 0.18
        a$alpha <- 0.28
      }

      if (inherits(g, "GeomBoxplot")) {
        a$linewidth <- 0.25
        a$alpha <- 0.60
      }

      if (inherits(g, "GeomPoint")) {

        summary_point <-
          inherits(layer$stat, "StatSummary") ||
          isTRUE(a$shape == 23)

        a$size <- if (summary_point) 1.9 else 0.85
        a$stroke <- if (summary_point) 0.35 else 0.12
        a$alpha <- if (summary_point) 1 else 0.40
      }

      if (inherits(
        g,
        c(
          "GeomErrorbar",
          "GeomPointrange",
          "GeomLinerange",
          "GeomCrossbar"
        )
      )) {
        a$linewidth <- 0.25
      }
    }

    # Stable jitter across PNG/PDF/TIFF exports; only the display is changed.
    pos <- layer$position
    if (inherits(pos, "PositionJitter")) {
      pos <- ggplot2::position_jitter(width = pos$width, height = pos$height, seed = 1234L)
    }
    ggplot2::ggproto(NULL, layer, aes_params = a, position = pos)
  })

  p
}

publication_legend_item <- function(x, colour, label) {
  grid::grobTree(
    grid::rectGrob(
      x = x, y = 0.5,
      width = grid::unit(2.5, "mm"),
      height = grid::unit(2.5, "mm"),
      gp = grid::gpar(fill = colour, col = NA)
    ),
    grid::textGrob(
      label, x = x + 0.02, y = 0.5, just = "left",
      gp = grid::gpar(fontsize = 8, col = "grey20")
    )
  )
}

publication_legend <- function(labels, colours, positions) {
  stopifnot(length(labels) == length(colours),
            length(labels) == length(positions))
  items <- Map(publication_legend_item, positions, colours, labels)
  patchwork::wrap_elements(full = do.call(grid::grobTree, items))
}

# Export original ggplots directly, not enlarged component PNGs.
# PNG/TIFF: lossless, anti-aliased raster; PDF: scalable vector graphics.
publication_export <- function(plot, fig_out_dir, file_stub,
                               width, height, dpi = 600,
                               formats = c("png", "pdf")) {
  formats <- unique(tolower(formats))
  if (!length(formats) || any(!formats %in% c("png", "pdf", "tiff"))) {
    stop("formats must contain png, pdf and/or tiff.", call. = FALSE)
  }
  stopifnot(length(dpi) == 1L, is.finite(dpi), dpi > 0,
            is.finite(width), width > 0, is.finite(height), height > 0)
  dir.create(fig_out_dir, recursive = TRUE, showWarnings = FALSE)
  for (fmt in formats) {
    path <- file.path(fig_out_dir, paste0(file_stub, ".", fmt))
    args <- list(filename = path, plot = plot, width = width,
                 height = height, units = "in", dpi = dpi, bg = "white")
    if (fmt == "png") {
      if (requireNamespace("ragg", quietly = TRUE)) {
        args$device <- ragg::agg_png
      } else {
        args$device <- "png"
        if (capabilities("cairo")) args$type <- "cairo"
      }
    } else if (fmt == "pdf") {
      if (capabilities("cairo")) {
        args$device <- grDevices::cairo_pdf
      } else {
        args$device <- grDevices::pdf
        args$useDingbats <- FALSE
      }
    } else {
      if (requireNamespace("ragg", quietly = TRUE)) {
        args$device <- ragg::agg_tiff
      } else {
        args$device <- "tiff"
        if (capabilities("cairo")) args$type <- "cairo"
      }
      args$compression <- "lzw"
    }
    do.call(ggplot2::ggsave, args)
    message("Saved: ", path)
    invisible(gc())
  }
  invisible(plot)
}

save_figure2 <- function(
    pub_hrv_deep,
    pub_dass_deep,
    pub_hrv_control,
    pub_dass_control,
    fig_out_dir,
    width = 7.2,
    height = 10.0,
    dpi = 600,
    show_means = TRUE,
    pair_gap_pt = 14,
    lfhf_ymax = 18,
    lfhf_ymin = -5,
    formats = c("png", "pdf"),
    file_stub = "FIG2_Deep_Control_publication_v3"
) {

  # LF/HF zoom is display-only; NULL retains the full range.
  if (!is.null(lfhf_ymax)) {
    stopifnot(length(lfhf_ymax) == 1L,
              is.finite(lfhf_ymax), lfhf_ymax > 0)
  }
  if (!is.null(lfhf_ymin)) {
    stopifnot(length(lfhf_ymin) == 1L,
              is.finite(lfhf_ymin), lfhf_ymin <= 0)
  }

  if (!is.null(lfhf_ymax) && is.null(lfhf_ymin)) {
    stop("lfhf_ymin must be provided when zooming LF/HF.")
  }
  # 1. OUTCOMES AND LABELS
  variables <- c(
    "sdnn",
    "lf_hf_ratio",
    "stress_score",
    "PLV_resp_phase"
  )

  labels <- c(
    sdnn = "SDNN",
    lf_hf_ratio = "LF/HF Ratio",
    stress_score = "DASS-21 Stress Score",
    PLV_resp_phase = "Respiration–Cardiac PLV"
  )

  y_labels <- c(
    sdnn = "SDNN (s)",
    lf_hf_ratio = "LF/HF Ratio",
    stress_score = "Stress Score",
    PLV_resp_phase = "PLV"
  )
  # 2. COLLECT EXISTING PLOT OBJECTS
  deep <- c(
    pub_hrv_deep$objects,
    pub_dass_deep$objects
  )

  control <- c(
    pub_hrv_control$objects,
    pub_dass_control$objects
  )

  for (v in variables) {
    for (objects in list(deep, control)) {
      if (
        is.null(objects[[v]]$rope_plot) ||
        is.null(objects[[v]]$violin_plot)
      ) {
        stop(
          "Missing rope_plot or violin_plot in $objects for: ",
          v
        )
      }
    }
  }
  # 3. PUBLICATION THEME
  plot_theme <- publication_theme(subtitle_size = 7)
  # 4. EXTRACT ORIGINAL MEANS AND ASTERISKS
  is_text_layer <- function(layer) {

    inherits(
      layer$geom,
      c("GeomText", "GeomLabel")
    )
  }

  extract_annotations <- function(p) {

    idx <- which(
      vapply(
        p$layers,
        is_text_layer,
        logical(1)
      )
    )

    if (!length(idx)) {
      stop("No text annotations found in observed-value plot.")
    }

    built <- ggplot2::ggplot_build(p)

    ann <- dplyr::bind_rows(
      lapply(idx, function(i) {

        d <- built$data[[i]]

        if (!all(c("x", "label") %in% names(d))) {
          return(NULL)
        }

        data.frame(
          x = round(as.numeric(d$x)),
          label = trimws(as.character(d$label))
        )
      })
    )

    if (!nrow(ann)) {
      stop("Could not recover original text annotations.")
    }

    ann <- unique(
      ann[
        !is.na(ann$label) & nzchar(ann$label),
        ,
        drop = FALSE
      ]
    )

    number_pattern <- "^[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)$"
    star_pattern <- "^\\*+$|^n\\.?s\\.?$"

    numbers <- ann[
      grepl(number_pattern, ann$label),
      ,
      drop = FALSE
    ]

    stars <- ann[
      grepl(
        star_pattern,
        ann$label,
        ignore.case = TRUE
      ),
      ,
      drop = FALSE
    ]

    recognized <-
      grepl(number_pattern, ann$label) |
      grepl(star_pattern, ann$label, ignore.case = TRUE)

    if (
      any(!recognized) ||
      any(!ann$x %in% c(1, 2))
    ) {
      stop(
        "Unexpected text annotations; inspect original plot."
      )
    }

    phase_label <- function(x, phase) {

      value <- unique(
        numbers$label[numbers$x == x]
      )

      star <- unique(
        stars$label[stars$x == x]
      )

      if (
        length(value) != 1L ||
        length(star) > 1L
      ) {
        stop(
          "Missing or ambiguous annotation for ",
          phase
        )
      }

      paste(
        c(
          if (show_means) value,
          star
        ),
        collapse = " "
      )
    }

    data.frame(
      x = c(1, 2),
      label = c(
        phase_label(1, "Pre"),
        phase_label(2, "Post")
      )
    )
  }
  # 6. MATCH AXIS RANGES ACROSS CONDITIONS
  common_range <- function(p1, p2, axis) {

    get_range <- function(p) {

      ggplot2::ggplot_build(p)$layout$panel_params[[1]][[
        paste0(axis, ".range")
      ]]
    }

    lim <- range(
      get_range(p1),
      get_range(p2),
      finite = TRUE
    )

    stopifnot(
      length(lim) == 2L,
      all(is.finite(lim))
    )

    lim
  }
  # 7. CONDITION HEADINGS
  heading <- function(label, colour) {

    patchwork::wrap_elements(
      full = grid::textGrob(
        label,
        gp = grid::gpar(
          fontsize = 11,
          fontface = "bold",
          col = colour
        )
      )
    )
  }

  plots <- list(
    heading(
      "a. Deep breathing",
      "#04B8B8"
    ),
    heading(
      "b. Control breathing",
      "#E88740"
    )
  )
  # 8. BUILD MATCHED OUTCOME ROWS
  for (v in variables) {

    # Retrieve and lighten posterior plots

    dr <- publication_style_layers(
      deep[[v]]$rope_plot,
      posterior = TRUE
    )

    cr <- publication_style_layers(
      control[[v]]$rope_plot,
      posterior = TRUE
    )

    # Extract original means and significance asterisks

    da <- extract_annotations(
      deep[[v]]$violin_plot
    )

    ca <- extract_annotations(
      control[[v]]$violin_plot
    )

    # Lighten original violin plots

    dv <- publication_style_layers(
      deep[[v]]$violin_plot
    )

    cv <- publication_style_layers(
      control[[v]]$violin_plot
    )

    # Common posterior and observed-value ranges

    px <- common_range(dr, cr, "x")
    py <- common_range(dr, cr, "y")
    vy <- common_range(dv, cv, "y")
    zoom_lfhf <- identical(v, "lf_hf_ratio") && !is.null(lfhf_ymax)
    if (zoom_lfhf) {
      vy <- c(lfhf_ymin, lfhf_ymax)
    }
    # Format posterior plots
    format_rope <- function(p) {

      p$coordinates <- ggplot2::coord_cartesian(
        xlim = px,
        ylim = py,
        expand = FALSE
      )

      p +
        ggplot2::labs(
          title = labels[[v]],
          x = NULL
        ) +
        plot_theme
    }
    # Format violin plots
    format_violin <- function(
    p,
    annotation,
    y_rng,
    y_label
    ) {

      # LF/HF only: move means/stars into a top x-axis and clip
      # the plotting window, rather than filtering observations.
      if (zoom_lfhf) {
        built <- ggplot2::ggplot_build(p)
        xs <- built$layout$panel_scales_x[[1]]
        ann_labels <- annotation$label[match(c(1, 2), annotation$x)]
        stopifnot(length(ann_labels) == 2L, !anyNA(ann_labels))

        if (xs$is_discrete()) {
          x_levels <- xs$get_limits()
          stopifnot(length(x_levels) == 2L)
          x_axis <- ggplot2::scale_x_discrete(
            limits = x_levels,
            breaks = x_levels,
            labels = ann_labels,
            position = "top"
          )
        } else {
          x_axis <- ggplot2::scale_x_continuous(
            breaks = c(1, 2),
            labels = ann_labels,
            position = "top"
          )
        }

        # Replacing the x scale only changes where labels appear.
        p <- suppressMessages(p + x_axis)
        p$coordinates <- ggplot2::coord_cartesian(
          ylim = y_rng,
          expand = c(top = FALSE, bottom = FALSE),
          clip = "on"
        )

        return(
          p +
            ggplot2::labs(
              title = NULL, subtitle = NULL, x = NULL,
              y = paste0(y_label, " (zoomed)")
            ) +
            plot_theme +
            ggplot2::theme(
              axis.text.x.bottom = ggplot2::element_blank(),
              axis.text.x.top = ggplot2::element_text(
                size = 7.7, face = "bold", colour = "black",
                margin = ggplot2::margin(b = 3)
              ),
              axis.ticks.x = ggplot2::element_blank(),
              axis.line.x.top = ggplot2::element_blank(),
              plot.margin = ggplot2::margin(
                t = 2, r = 5, b = pair_gap_pt, l = 4
              )
            )
        )
      }

      span <- diff(y_rng)

      stopifnot(
        is.finite(span),
        span > 0
      )

      # Position bold means and stars above each violin

      annotation$y <- y_rng[2] + 0.12 * span

      # Reserve space above the observed data

      p$coordinates <- ggplot2::coord_cartesian(
        ylim = c(
          y_rng[1],
          y_rng[2] + 0.24 * span
        ),
        expand = FALSE,
        clip = "off"
      )

      p +
        ggplot2::geom_text(
          data = annotation,
          mapping = ggplot2::aes(
            x = x,
            y = y,
            label = label
          ),
          inherit.aes = FALSE,
          fontface = "bold",
          size = 2.7,
          colour = "black",
          vjust = 0.5
        ) +
        ggplot2::labs(
          title = NULL,
          subtitle = NULL,
          x = NULL,
          y = y_label
        ) +
        plot_theme +
        ggplot2::theme(

          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),

          plot.margin = ggplot2::margin(
            t = 2,
            r = 5,
            b = pair_gap_pt,
            l = 4
          )
        )
    }

    # Add matched Deep and Control plots

    plots <- c(
      plots,
      list(
        format_rope(dr),
        format_rope(cr),

        format_violin(
          dv,
          da,
          vy,
          y_labels[[v]]
        ),

        format_violin(
          cv,
          ca,
          vy,
          y_labels[[v]]
        )
      )
    )
  }
  # 9. SINGLE SHARED PRE/POST LEGEND
  legend <- publication_legend(c("Pre", "Post"),
                               c("#4E79A7", "#59A14F"), c(0.42, 0.54))

  plots <- c(
    plots,
    list(legend)
  )
  # 10. FINAL SINGLE-PAGE LAYOUT
  design <- paste(
    c(
      "AB",
      "CD",
      "EF",
      "GH",
      "IJ",
      "KL",
      "MN",
      "OP",
      "QR",
      "SS"
    ),
    collapse = "\n"
  )

  figure2 <- patchwork::wrap_plots(
    plots,
    design = design,
    heights = c(
      0.32,
      rep(c(1, 1.45), 4),
      0.35
    ),
    widths = c(1, 1)
  )
  # 11. EXPORT PUBLICATION FILES
  publication_export(figure2, fig_out_dir, file_stub, width, height, dpi, formats)

  return(figure2)
}

save_comparison_figure <- function(
    batches,
    priors,
    results,
    fig_out_dir,
    file_stub,
    sections_to_include = c(
      "strong", "equivalent", "suggestive"
    ),
    section_headings = c(
      strong = "FDR-retained effects",
      equivalent = "Evidence favouring practical equivalence",
      suggestive = "Inconclusive condition effects",
      inconclusive = "Other inconclusive outcomes"
    ),
    variables = NULL,
    strong_bf_min = 3,
    suggestive_bf_min = 2,
    equivalence_bf_rope_min = 3,
    ncol = 3,
    width = 8.8,
    height = 10.2,
    dpi = 600,
    within_pair_gap_pt = 1,
    between_pair_gap_pt = 16,
    annotation_band_pt = 22,
    delta_axis_label = "Δ",
    density_headroom = 1.12,
    density_n_breaks = 3,
    delta_n_breaks = 3,
    hide_repeated_y_titles = TRUE,
    subtitle_size = 5.8,
    formats = c("png", "pdf")
) {
  stopifnot(is.finite(annotation_band_pt), annotation_band_pt >= 18,
            is.finite(within_pair_gap_pt), within_pair_gap_pt >= 0,
            is.finite(between_pair_gap_pt), between_pair_gap_pt >= 0,
            is.finite(density_headroom), density_headroom >= 1,
            density_n_breaks >= 2, delta_n_breaks >= 2,
            ncol >= 1, ncol == as.integer(ncol))
  # 1. SHORT PUBLICATION LABELS
  labels <- c(
    mean_hr = "Mean heart rate",
    rmssd = "RMSSD",
    sdnn = "SDNN",
    cvrmssd = "CVRMSSD",
    lf_power = "LF power",
    hf_power = "HF power",
    lf_hf_ratio = "LF/HF ratio",
    SAI = "SAI",
    PAI = "PAI",
    SAI_PAI = "SAI/PAI",
    RSA_pv_phase_s = "RSA peak-valley",
    HF_resp_power_phase = "Respiration-coupled HF",
    PLV_resp_phase = "Respiration-cardiac PLV",
    depression_score = "DASS-21 Depression",
    anxiety_score = "DASS-21 Anxiety",
    stress_score = "DASS-21 Stress"
  )

  get_label <- function(v) {
    if (v %in% names(labels)) {
      unname(labels[[v]])
    } else {
      v
    }
  }
  # 2. PUBLICATION THEME
  plot_theme <- publication_theme(subtitle_size = subtitle_size)
  # 4. CLASSIFY OUTCOMES USING FINAL TABLES
  spec_rows <- list()

  for (model_i in names(batches)) {

    prior_i <- unname(priors[[model_i]])
    objects <- batches[[model_i]]$objects

    if (is.null(objects)) {
      stop("Missing plot objects for: ", model_i)
    }

    available <- names(objects)

    if (!is.null(variables)) {
      available <- intersect(available, variables)
    }

    for (v in available) {

      sr <- publication_result_row(results, model_i, prior_i, v,
                                   "conditiondeep")
      bf <- sr$bf_against_null[[1]]
      bf_rope <- sr$rope_inside[[1]]
      rope_pct <- 100 * sr$ROPE_Percentage[[1]]
      discover <- sr$discover[[1]]

      section <- if (
        discover &&
        !is.na(bf) &&
        bf >= strong_bf_min
      ) {
        "strong"
      } else if (
        !is.na(bf) &&
        bf > suggestive_bf_min
      ) {
        "suggestive"
      } else if (
        !is.na(bf_rope) &&
        bf_rope >= equivalence_bf_rope_min
      ) {
        "equivalent"
      } else {
        "inconclusive"
      }

      spec_rows[[length(spec_rows) + 1L]] <-
        data.frame(
          model = model_i,
          prior = prior_i,
          variable = v,
          bf = bf,
          bf_rope = bf_rope,
          rope_pct = rope_pct,
          discover = discover,
          section = section,
          evidence_rank = if (
            section == "equivalent"
          ) bf_rope else bf
        )
    }
  }

  spec <- dplyr::bind_rows(spec_rows)

  spec <- spec[
    spec$section %in% sections_to_include,
    ,
    drop = FALSE
  ]

  spec <- spec[
    order(
      match(spec$section, sections_to_include),
      -spec$evidence_rank
    ),
    ,
    drop = FALSE
  ]

  if (!nrow(spec)) {
    stop("No outcomes matched the requested sections.")
  }
  # 6. FORMAT BF ANNOTATIONS
  format_bf <- function(x) {

    if (is.na(x)) return("NA")
    if (is.infinite(x)) return("Inf")

    if (x >= 10000 || (x > 0 && x < 0.001)) {
      sub("e([+-])0+", "e\\1", formatC(x, digits = 2, format = "e"))
    } else {
      format(signif(x, 3), trim = TRUE)
    }
  }
  # 7. CREATE ONE OUTCOME PANEL
  make_outcome_panel <- function(row, column_id) {

    show_y_title <- !hide_repeated_y_titles || column_id == 1L

    v <- as.character(row$variable)
    model_i <- as.character(row$model)

    obj <- batches[[model_i]]$objects[[v]]

    r <- obj$results

    stopifnot(
      nrow(r) == 1L,
      as.character(r$prior[1]) == row$prior,
      as.character(r$model[1]) == model_i,
      as.character(r$parameter[1]) == "conditiondeep"
    )

    # Prevent accidental mixing of an old plot object
    # and a newer results table.

    old_bf <- as.numeric(r$bayes_factor[1])

    if (
      !is.na(old_bf) &&
      !is.na(row$bf) &&
      !isTRUE(all.equal(
        old_bf,
        as.numeric(row$bf),
        tolerance = 1e-5
      ))
    ) {
      stop(
        "Existing plot BF differs from final table: ",
        model_i, " | ", v,
        ". Regenerate this component plot first."
      )
    }
    # Posterior distribution
    note <- paste0(
      "BF=", format_bf(row$bf),
      " | ROPE=", sprintf("%.1f%%", row$rope_pct),
      " | BF_ROPE=", format_bf(row$bf_rope)
    )

    rp <- publication_style_layers(
      obj$rope_plot,
      posterior = TRUE
    ) +
      ggplot2::labs(
        title = get_label(v),
        subtitle = note,
        x = NULL,
        y = if (show_y_title) "Density" else NULL
      ) +
      plot_theme +
      ggplot2::theme(
        axis.title.y = if (show_y_title) ggplot2::element_text(size = 7) else ggplot2::element_blank(),
        plot.margin = ggplot2::margin(2, 5, within_pair_gap_pt, 4),
        plot.title.position = "plot",
        plot.subtitle = ggplot2::element_text(size = subtitle_size, hjust = 0,
          lineheight = 0.95, margin = ggplot2::margin(b = 2))
      )

    # Retain the original posterior window, with headroom above the density.
    # The numerical tick labels remain visible in every column: scales differ.
    rp_built <- ggplot2::ggplot_build(rp)
    posterior_x <- rp_built$layout$panel_params[[1]]$x.range
    density_values <- rp$data$y
    density_values <- density_values[is.finite(density_values)]
    stopifnot(length(density_values) > 0L, max(density_values) > 0)
    rp$coordinates <- ggplot2::coord_cartesian(
      xlim = posterior_x, ylim = c(0, max(density_values) * density_headroom),
      expand = FALSE, clip = "on"
    )
    rp <- suppressMessages(rp + ggplot2::scale_y_continuous(
      breaks = scales::breaks_extended(n = density_n_breaks)
    ))
    # Observed paired change scores
    vp <- publication_style_layers(
      obj$violin_plot,
      posterior = FALSE, comparison = TRUE
    )

    # Use the original observed-value data.
    # No participant data are filtered.

    stopifnot(".delta" %in% names(vp$data))

    values <- vp$data$.delta
    values <- values[is.finite(values)]

    if (!length(values)) {
      stop("No observed changes for: ", v)
    }

    # Restore the actual plotted condition order.

    condition_order <- levels(
      vp$data$.condition_label
    )

    if (
      length(condition_order) != 2L ||
      !all(
        c(
          "Control breathing",
          "Deep coherent breathing"
        ) %in% condition_order
      )
    ) {
      stop("Unexpected condition order for: ", v)
    }

    mean_lookup <- c(
      "Control breathing" = r$control_delta_M[1],
      "Deep coherent breathing" = r$deep_delta_M[1]
    )

    mean_labels <- data.frame(
      x = c(1, 2),
      label = vapply(unname(mean_lookup[condition_order]), function(x) {
        if (!is.finite(x)) return("NA")
        if (x != 0 && abs(x) < 0.001) {
          return(trimws(formatC(x, digits = 3, format = "g")))
        }
        sprintf("%.3f", x)
      }, character(1))
    )

    # Retain the original Wilcoxon stars.

    star <- as.character(r$star[1])

    if (is.na(star) || star %in% c("", "n.s.")) {
      star <- ""
    }

    # Obtain the plotting range after removing the
    # original text annotations.

    vp$coordinates <- ggplot2::coord_cartesian()

    built <- ggplot2::ggplot_build(vp)

    yr <- range(
      values,
      0,
      built$layout$panel_params[[1]]$y.range,
      finite = TRUE
    )

    # Keep the entire observed-value range. Annotation spacing is
    # now independent of the outcome's numerical scale.
    if (!all(is.finite(yr)) || diff(yr) <= 0) {
      stop("Invalid observed-value range for: ", v)
    }

    vp$coordinates <- ggplot2::coord_cartesian(
      ylim = yr,
      expand = FALSE,
      clip = "on"
    )

    # Match the annotation panel to the exact rendered x coordinates
    # of the two violins (Control / Deep).
    x_rng <- ggplot2::ggplot_build(vp)$layout$panel_params[[1]]$x.range
    if (length(x_rng) != 2L || any(!is.finite(x_rng)) ||
        diff(x_rng) <= 0 || x_rng[1] > 1 || x_rng[2] < 2) {
      stop("Invalid condition-axis range for: ", v)
    }

    # Dedicated fixed-height annotation band:
    # stars at the top, then the comparison bracket, then the means.
    mean_labels$y <- 0.18

    annotation_panel <- ggplot2::ggplot() +
      ggplot2::geom_text(
        data = mean_labels,
        mapping = ggplot2::aes(x = x, y = y, label = label),
        inherit.aes = FALSE,
        size = 2.6,
        fontface = "bold",
        colour = "black"
      ) +
      ggplot2::scale_x_continuous(
        limits = x_rng, expand = c(0, 0)
      ) +
      ggplot2::scale_y_continuous(
        limits = c(0, 1), expand = c(0, 0)
      ) +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.margin = ggplot2::margin(0, 5, 0, 4),
        legend.position = "none"
      )

    if (nzchar(star)) {
      annotation_panel <- annotation_panel +
        ggplot2::annotate(
          "segment",
          x = 1, xend = 2,
          y = 0.52, yend = 0.52,
          linewidth = 0.25
        ) +
        ggplot2::annotate(
          "segment",
          x = c(1, 2), xend = c(1, 2),
          y = 0.44, yend = 0.52,
          linewidth = 0.25
        ) +
        ggplot2::annotate(
          "text",
          x = 1.5, y = 0.70,
          label = star,
          size = 2.7,
          fontface = "bold"
        )
    }

    vp <- vp +
      ggplot2::labs(
        title = NULL,
        subtitle = NULL,
        x = NULL
      ) +
      plot_theme +
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.title.y = if (show_y_title) ggplot2::element_text(size = 7) else ggplot2::element_blank(),
        plot.margin = ggplot2::margin(within_pair_gap_pt, 5, between_pair_gap_pt, 4)
      )

    vp <- vp + ggplot2::labs(y = if (show_y_title) delta_axis_label else NULL)
    vp <- suppressMessages(vp + ggplot2::scale_y_continuous(
      breaks = scales::breaks_extended(n = delta_n_breaks)
    ))

    # Physical height (points) for the annotation band; posterior
    # and observed-value panels divide the remaining available space.
    patchwork::wrap_plots(
      rp,
      annotation_panel,
      vp,
      ncol = 1,
      heights = grid::unit(
        c(1, annotation_band_pt, 1.65),
        c("null", "pt", "null")
      )
    )
  }
  # 8. ASSEMBLE EVIDENCE SECTIONS
  sections_present <- intersect(
    sections_to_include,
    unique(spec$section)
  )

  section_plots <- list()
  section_heights <- numeric()

  for (i in seq_along(sections_present)) {

    section_i <- sections_present[i]

    sub <- spec[
      spec$section == section_i,
      ,
      drop = FALSE
    ]

    panels <- lapply(
      seq_len(nrow(sub)),
      function(j) {
        make_outcome_panel(
          sub[j, , drop = FALSE],
          column_id = ((j - 1L) %% ncol) + 1L
        )
      }
    )

    heading <- paste0(
      letters[i], ". ",
      unname(section_headings[[section_i]])
    )

    heading_plot <- patchwork::wrap_elements(
      full = grid::textGrob(
        heading,
        x = 0.015,
        just = "left",
        gp = grid::gpar(
          fontsize = 10,
          fontface = "bold"
        )
      )
    )

    section_grid <- patchwork::wrap_plots(
      panels,
      ncol = ncol
    )

    section_plots <- c(
      section_plots,
      list(heading_plot, section_grid)
    )

    section_heights <- c(
      section_heights,
      0.22,
      ceiling(length(panels) / ncol)
    )
  }
  # 9. SHARED CONDITION LEGEND
  legend <- publication_legend(c("Control", "Deep"),
                               c("#FF914C", "#04CDCD"), c(0.35, 0.55))

  figure <- patchwork::wrap_plots(
    c(section_plots, list(legend)),
    ncol = 1,
    heights = c(section_heights, 0.18)
  )
  # 10. EXPORT ONLY REQUESTED FORMATS
  publication_export(figure, fig_out_dir, file_stub, width, height, dpi, formats)

  invisible(list(
    plot = figure,
    spec = spec
  ))
}
