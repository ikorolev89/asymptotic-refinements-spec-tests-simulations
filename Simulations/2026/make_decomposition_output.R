# Five-way null decomposition: sizes, paired errors, and normalization errors.
# Can also read new results produced by the canonical run_simulation.R runner;
# component diagnostics require the detailed results from run_decomposition.R.

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "make_decomposition_output.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "functions.R"))

decomposition_contrasts <- function() {
  variants <- decomposition_variants()
  weights <- rbind(
    F_estimated_variance = c(1, -1, 0, 0, 0),
    F_known_variance = c(0, 0, 1, -1, 0),
    variance_estimated_F = c(1, 0, -1, 0, 0),
    variance_known_F = c(0, 1, 0, -1, 0),
    interaction = c(1, -1, -1, 1, 0),
    normalization_total = c(1, 0, 0, -1, 0),
    residual_approximation = c(0, 0, 0, 1, -1),
    total_to_projected_oracle = c(1, 0, 0, 0, -1)
  )
  colnames(weights) <- variants
  weights
}

error_summary <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(data.frame(valid = 0L, mean = NA_real_, rmse = NA_real_,
                      p95_abs = NA_real_, max_abs = NA_real_))
  }
  data.frame(valid = length(x), mean = mean(x), rmse = sqrt(mean(x^2)),
             p95_abs = unname(quantile(abs(x), 0.95)), max_abs = max(abs(x)))
}

decomposition_tables <- function(results_list, alpha = 0.05) {
  variants <- decomposition_variants()
  weights <- decomposition_contrasts()
  critical_value <- qnorm(1 - alpha)
  size_rows <- paired_rows <- normalization_rows <- list()

  for (result in results_list) {
    cfg <- result$params
    for (test in names(test_label_map())) {
      columns <- paste0(test, "_", variants)
      missing <- setdiff(columns, colnames(result$test_stats_h0))
      if (length(missing)) {
        stop(sprintf("Missing decomposition columns: %s. Rerun this cell with include_true_M_route=TRUE.",
                     paste(missing, collapse = ", ")))
      }
      stats <- result$test_stats_h0[, columns, drop = FALSE]
      # All reported versions use exactly the same valid Monte Carlo draws.
      valid <- apply(is.finite(stats), 1L, all)
      paired <- stats[valid, , drop = FALSE]
      meta <- data.frame(model_type = cfg$model_type, n = cfg$n, J = cfg$J,
                         null_mean = if (is.null(cfg$null_mean_label)) "Mean = 1" else cfg$null_mean_label,
                         null_calibration = if (is.null(cfg$null_spec)) "none" else cfg$null_spec$calibration,
                         population_mean = if (is.null(cfg$null_spec)) 1 else cfg$null_spec$mean,
                         population_mean_variance = if (is.null(cfg$null_spec)) 0 else cfg$null_spec$variance,
                         error_type = cfg$error_type, heteroskedastic = cfg$heteroskedastic,
                         delta_het = cfg$delta_het, variance_estimator = cfg$variance_estimator,
                         k_n = cfg$k_n, h_bw = cfg$h_bw, test_key = test,
                         replications = nrow(stats), common_valid = sum(valid),
                         excluded_share = mean(!valid), alpha = alpha)
      for (i in seq_along(variants)) {
        values <- paired[, i]
        rate <- if (length(values)) mean(values > critical_value) else NA_real_
        size_rows[[length(size_rows) + 1L]] <- cbind(
          meta, data.frame(variant_key = variants[i], variant = unname(variant_label_map()[variants[i]]),
                           rejection_rate = rate,
                           mcse = if (length(values)) sqrt(rate * (1 - rate) / length(values)) else NA_real_,
                           mean = if (length(values)) mean(values) else NA_real_,
                           sd = if (length(values) > 1L) sd(values) else NA_real_)
        )
      }

      for (contrast in rownames(weights)) {
        w <- weights[contrast, ]
        difference <- as.vector(paired %*% w)
        # Paired differences in rejection indicators also quantify interaction.
        rejection_difference <- as.vector((paired > critical_value) %*% w)
        is_pair <- sum(w != 0) == 2L
        paired_rows[[length(paired_rows) + 1L]] <- cbind(
          meta, data.frame(contrast = contrast), error_summary(difference),
          data.frame(rejection_rate_difference = if (length(difference)) mean(rejection_difference) else NA_real_,
                     rejection_difference_mcse = if (length(difference) > 1L) sd(rejection_difference) / sqrt(length(difference)) else NA_real_,
                     rejection_disagreement = if (is_pair && length(difference)) mean(rejection_difference != 0) else NA_real_)
        )
      }

      components <- result$decomposition_components_h0
      if (is.null(components) || !nrow(components)) next
      components <- components[components$test_key == test & components$replication %in% which(valid), , drop = FALSE]
      oracle <- components[components$variant_key == "oraclem_corr", , drop = FALSE]
      for (variant in variants[1:4]) {
        observed <- components[components$variant_key == variant, , drop = FALSE]
        reference <- oracle[match(observed$replication, oracle$replication), , drop = FALSE]
        errors <- list(
          center_over_oracle_scale = (observed$center - reference$center) / reference$scale,
          scale_ratio_minus_one = observed$scale / reference$scale - 1
        )
        for (metric in names(errors)) {
          normalization_rows[[length(normalization_rows) + 1L]] <- cbind(
            meta, data.frame(variant_key = variant, metric = metric), error_summary(errors[[metric]])
          )
        }
      }
    }
  }
  list(size = do.call(rbind, size_rows), paired_errors = do.call(rbind, paired_rows),
       normalization_errors = do.call(rbind, normalization_rows))
}

plot_decomposition <- function(results_list, config, test) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for plots.")
  variants <- decomposition_variants()
  groups <- list(
    known_F_path = list(indices = c(1, 2, 4), title = "Normalization: F first", held = "Fitted residuals held fixed"),
    known_Sigma_path = list(indices = c(1, 3, 4), title = "Normalization: variance first", held = "Fitted residuals held fixed"),
    residual_approximation = list(indices = c(4, 5), title = "Residual approximation", held = "Oracle normalization held fixed")
  )
  labels <- setNames(c("Feasible", "Known F", "Known variance", "Oracle normalization", "Projected oracle"), variants)
  colors <- setNames(c("#0072B2", "#009E73", "#009E73", "#D55E00", "#7A5195"), variants)
  line_types <- setNames(c("solid", "longdash", "longdash", "dotted", "solid"), variants)
  samples <- list()
  for (result in results_list) {
    stats <- result$test_stats_h0[, paste0(test, "_", variants), drop = FALSE]
    stats <- stats[apply(is.finite(stats), 1L, all), , drop = FALSE]
    if (nrow(stats) < 2L) next
    samples[[paste0("J = ", result$params$J)]] <- stats
  }
  if (!length(samples)) return(invisible(NULL))
  ensure_dir(figures_dir(config))
  paths <- character()
  for (name in names(groups)) {
    group <- groups[[name]]
    selected <- variants[group$indices]
    reference <- length(selected)
    density_rows <- cdf_rows <- list()
    for (j in names(samples)) {
      values <- samples[[j]][, group$indices, drop = FALSE]
      # Use the feasible statistic's bandwidth in all three plots. Shared
      # endpoints then have identical curves across the two normalization paths.
      bandwidth <- bw.nrd0(samples[[j]][, 1L])
      for (i in seq_along(selected)) {
        d <- density(values[, i], bw = bandwidth, from = -4, to = 4, n = 1024)
        density_rows[[length(density_rows) + 1L]] <- data.frame(
          x = d$x, y = d$y, variant = selected[i], panel = "Density", J = j
        )
      }
      # Evaluate unsmoothed empirical CDFs on a common fine grid. Evaluating
      # every nearly tied observation would turn roundoff into visible spikes.
      grid <- sort(unique(c(seq(-4, 4, length.out = 1601), qnorm(1 - config$alpha))))
      reference_cdf <- ecdf(values[, reference])(grid)
      for (i in seq_len(reference - 1L)) {
        gap <- 100 * (ecdf(values[, i])(grid) - reference_cdf)
        cdf_rows[[length(cdf_rows) + 1L]] <- data.frame(
          x = grid, y = gap, variant = selected[i], panel = "CDF gap (percentage points)", J = j
        )
      }
    }
    densities <- do.call(rbind, density_rows)
    differences <- do.call(rbind, cdf_rows)
    panels <- c("Density", "CDF gap (percentage points)")
    densities$panel <- factor(densities$panel, levels = panels)
    differences$panel <- factor(differences$panel, levels = panels)
    # Draw the dotted oracle curve over the solid projected curve so exact
    # overlap still displays both styles in the residual comparison.
    drawing_order <- if (length(selected) == 2L) rev(selected) else selected
    densities$variant <- factor(densities$variant, levels = drawing_order)
    differences$variant <- factor(differences$variant, levels = selected)
    p <- ggplot2::ggplot() +
      ggplot2::geom_line(data = densities, ggplot2::aes(x, y, color = variant, linetype = variant), linewidth = 0.9) +
      ggplot2::geom_hline(data = unique(differences[, c("panel", "J")]),
                         ggplot2::aes(yintercept = 0), color = "grey65", linewidth = 0.4) +
      ggplot2::geom_step(data = differences, ggplot2::aes(x, y, color = variant, linetype = variant), linewidth = 0.6) +
      ggplot2::facet_grid(panel ~ J, scales = "free_y") +
      ggplot2::coord_cartesian(xlim = c(-4, 4)) +
      ggplot2::scale_color_manual(values = colors[selected], breaks = selected, labels = labels[selected], drop = FALSE) +
      ggplot2::scale_linetype_manual(values = line_types[selected], breaks = selected, labels = labels[selected], drop = FALSE) +
      ggplot2::labs(
        title = sprintf("%s: %s", test_label_map()[test], group$title),
        subtitle = sprintf("%s | %s, n = %d, %s\n%s", group$held, toupper(config$model_type), config$n,
                           if (config$heteroskedastic) "heteroskedastic" else "homoskedastic",
                           if (is.null(config$null_mean_label)) "Mean = 1" else config$null_mean_label),
        x = "Statistic", y = NULL, color = NULL, linetype = NULL,
        caption = sprintf("Same Monte Carlo draws and density bandwidth across all three plots within each J.\nLower panels: empirical CDF differences relative to %s, in percentage points.",
                          tolower(labels[selected[reference]]))
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = "bottom", strip.text.y = ggplot2::element_text(size = 9),
                     panel.grid.minor = ggplot2::element_blank(),
                     plot.caption = ggplot2::element_text(hjust = 0, size = 9),
                     plot.margin = ggplot2::margin(8, 22, 8, 8))
    path <- sub("\\.pdf$", ".png", figure_file(config, paste0(test, "_decomposition_", name)))
    ggplot2::ggsave(path, p, width = max(8, 2.6 * length(samples)), height = 6.5, dpi = 160)
    paths <- c(paths, path)
    # The default preview follows the first requested normalization path.
    if (name == "known_F_path") {
      preview <- sub("\\.pdf$", ".png", figure_file(config, paste0(test, "_decomposition")))
      file.copy(path, preview, overwrite = TRUE)
    }
  }
  invisible(paths)
}

write_decomposition_output <- function(results_list, config) {
  tables <- decomposition_tables(results_list, config$alpha)
  ensure_dir(tables_dir(config))
  for (name in names(tables)) {
    if (!is.null(tables[[name]])) {
      write.csv(tables[[name]], table_file(config, paste0("decomposition_", name)), row.names = FALSE)
    }
  }
  # This file makes the signs and interaction contrast explicit and reproducible.
  write.csv(decomposition_contrasts(), table_file(config, "decomposition_contrasts"), row.names = TRUE)
  if (isTRUE(config$make_plots)) {
    for (test in names(test_label_map())) plot_decomposition(results_list, config, test)
  }
  invisible(tables)
}

make_decomposition_output_main <- function() {
  config <- parse_cli_args(default_output_config())
  config$base_dir <- script_dir
  results <- lapply(config$J_values, function(J) readRDS(result_file(config, J)))
  config$null_mean_label <- results[[1L]]$params$null_mean_label
  write_decomposition_output(results, config)
  cat(sprintf("Wrote decomposition output to %s\n", tables_dir(config)))
}

if (sys.nframe() == 0) make_decomposition_output_main()
