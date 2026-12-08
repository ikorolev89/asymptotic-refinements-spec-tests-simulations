# make_output.R
# Load simulation results and produce paper-style tables and figures
#
# Example:
# Rscript make_output.R model_type=nls n=100 alpha=0.05 scenario_name=paper_n100

library(ggplot2)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "make_output.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "make_decomposition_output.R"))

load_results_list <- function(config) {
  results <- list()
  for (J in config$J_values) {
    filename <- result_file(config, J, legacy_ok = TRUE)
    if (!file.exists(filename)) {
      stop(sprintf(
        "Results file not found: %s\nRun run_simulation.R first.",
        filename
      ))
    }
    results[[as.character(J)]] <- readRDS(filename)
  }
  results
}

rejection_table <- function(results_list, which_sample, crit_val) {
  stat_names <- colnames(results_list[[1]][[which_sample]])
  out <- matrix(NA_real_, nrow = length(stat_names), ncol = length(results_list))
  rownames(out) <- pretty_stat_labels(stat_names)
  colnames(out) <- paste0("J=", names(results_list))

  for (j_name in names(results_list)) {
    stats <- results_list[[j_name]][[which_sample]]
    out[, paste0("J=", j_name)] <- colMeans(stats > crit_val, na.rm = TRUE)
  }
  out
}

na_table <- function(results_list, which_sample) {
  stat_names <- colnames(results_list[[1]][[which_sample]])
  out <- matrix(NA_real_, nrow = length(stat_names), ncol = length(results_list))
  rownames(out) <- pretty_stat_labels(stat_names)
  colnames(out) <- paste0("J=", names(results_list))

  for (j_name in names(results_list)) {
    stats <- results_list[[j_name]][[which_sample]]
    out[, paste0("J=", j_name)] <- colMeans(is.na(stats))
  }
  out
}

paper_size_subset <- function(size_table) {
  keep <- grepl(
    "Feasible, conventional|Fully infeasible, conventional|Feasible, corrected|Projected oracle",
    rownames(size_table)
  )
  size_table[keep, , drop = FALSE]
}

paper_power_subset <- function(power_table) {
  keep <- grepl("Feasible, conventional|Feasible, corrected", rownames(power_table))
  keep <- keep & !grepl("Estimated residuals, true variance, true M", rownames(power_table))
  power_table[keep, , drop = FALSE]
}

plot_pair_panel <- function(results_list, config, test_type, left_variant, right_variant,
                            title_suffix, prefix,
                            left_label = "Feasible",
                            right_label = "Fully infeasible",
                            fill_values = NULL, compact = FALSE) {
  test_labels <- test_label_map()
  left_col <- paste0(test_type, "_", left_variant)
  right_col <- paste0(test_type, "_", right_variant)
  if (is.null(fill_values)) {
    fill_values <- c("Feasible" = "red", "Fully infeasible" = "blue")
  }

  df_all <- data.frame()
  for (j_name in names(results_list)) {
    stats <- results_list[[j_name]]$test_stats_h0
    left_vals <- stats[!is.na(stats[, left_col]), left_col]
    right_vals <- stats[!is.na(stats[, right_col]), right_col]

    df_j <- data.frame(
      value = c(left_vals, right_vals),
      type = factor(
        rep(c(left_label, right_label),
            c(length(left_vals), length(right_vals))),
        levels = c(left_label, right_label)
      ),
      J = paste0("J = ", j_name)
    )
    df_all <- rbind(df_all, df_j)
  }

  p <- ggplot(df_all, aes(x = value, fill = type)) +
    geom_histogram(aes(y = after_stat(density)), alpha = 0.4,
                   position = "identity", bins = 30, color = "white", linewidth = 0.2) +
    stat_function(fun = dnorm, inherit.aes = FALSE, color = "black",
                  linetype = "dashed", linewidth = 0.7) +
    coord_cartesian(xlim = c(-4, 4)) +
    facet_wrap(~ J, nrow = 2) +
    labs(
      title = sprintf("%s Test, %s, n = %d, %s",
                      test_labels[[test_type]], toupper(config$model_type), config$n, title_suffix),
      x = "Test Statistic",
      y = "Density"
    ) +
    scale_fill_manual(values = fill_values) +
    theme_minimal(base_size = 11) +
    theme(legend.title = element_blank(), legend.position = "bottom")

  if (compact) {
    # Short paper export: the LaTeX caption and notes supply title and color key.
    p <- p + labs(title = NULL) +
      theme(legend.position = "none", axis.text = element_text(size = 9.5),
            strip.text = element_text(size = 10),
            panel.spacing = grid::unit(0.45, "lines"),
            plot.margin = margin(3, 3, 3, 3))
  }
  ggsave(figure_file(config, sprintf("%s_%s_panel", test_type, prefix)), p,
         width = if (compact) 6 else 9, height = if (compact) 3 else 7)
}

plot_oracle_route_panel <- function(results_list, config, test_type) {
  oracle_col <- paste0(test_type, "_oraclem_corr")
  if (!oracle_col %in% colnames(results_list[[1]]$test_stats_h0)) {
    return(invisible(NULL))
  }

  test_labels <- test_label_map()
  df_all <- data.frame()
  for (j_name in names(results_list)) {
    stats <- results_list[[j_name]]$test_stats_h0
    cols <- c(
      paste0(test_type, "_partinfeas_corr"),
      oracle_col,
      paste0(test_type, "_fullinfeas_corr")
    )
    labels <- c("Known variance", "Oracle normalization", "Projected oracle")

    df_j <- data.frame(
      value = c(stats[, cols[1]], stats[, cols[2]], stats[, cols[3]]),
      type = factor(
        rep(labels, each = nrow(stats)),
        levels = labels
      ),
      J = paste0("J = ", j_name)
    )
    df_j <- df_j[!is.na(df_j$value), , drop = FALSE]
    df_all <- rbind(df_all, df_j)
  }

  p <- ggplot(df_all, aes(x = value, fill = type)) +
    geom_histogram(aes(y = after_stat(density)), alpha = 0.35,
                   position = "identity", bins = 30, color = "white", linewidth = 0.2) +
    stat_function(fun = dnorm, inherit.aes = FALSE, color = "black",
                  linetype = "dashed", linewidth = 0.7) +
    coord_cartesian(xlim = c(-4, 4)) +
    facet_wrap(~ J, nrow = 2) +
    labs(
      title = sprintf("%s Test, %s, n = %d, corrected route diagnostics",
                      test_labels[[test_type]], toupper(config$model_type), config$n),
      x = "Test Statistic",
      y = "Density"
    ) +
    scale_fill_manual(values = c(
      "Known variance" = "orange",
      "Oracle normalization" = "purple",
      "Projected oracle" = "blue"
    )) +
    theme_minimal(base_size = 11) +
    theme(legend.title = element_blank(), legend.position = "bottom")

  ggsave(figure_file(config, sprintf("%s_oraclem_corr_panel", test_type)), p,
         width = 9, height = 7)
}

make_output_config_main <- function(config) {
  config$scenario_name <- resolve_scenario_name(config)
  ensure_dir(tables_dir(config))
  ensure_dir(figures_dir(config))

  results_list <- load_results_list(config)
  crit_val <- qnorm(1 - config$alpha)

  size_all <- rejection_table(results_list, "test_stats_h0", crit_val)
  power_all <- rejection_table(results_list, "test_stats_h1", crit_val)
  na_h0 <- na_table(results_list, "test_stats_h0")
  na_h1 <- na_table(results_list, "test_stats_h1")

  size_paper <- paper_size_subset(size_all)
  power_paper <- paper_power_subset(power_all)

  write.csv(size_all, table_file(config, "size_all"), row.names = TRUE)
  write.csv(power_all, table_file(config, "power_all"), row.names = TRUE)
  write.csv(size_paper, table_file(config, "size_paper"), row.names = TRUE)
  write.csv(power_paper, table_file(config, "power_paper"), row.names = TRUE)
  write.csv(na_h0, table_file(config, "na_h0"), row.names = TRUE)
  write.csv(na_h1, table_file(config, "na_h1"), row.names = TRUE)

  # Old saved results do not contain the known-F/estimated-variance version.
  # Continue rendering them; only produce the five-way output for complete data.
  decomposition_columns <- unlist(lapply(names(test_label_map()), function(test) {
    paste0(test, "_", decomposition_variants())
  }))
  if (all(vapply(results_list, function(result) {
    all(decomposition_columns %in% colnames(result$test_stats_h0))
  }, logical(1)))) {
    write_decomposition_output(results_list, config)
  }

  cat("=== SIZE (paper subset) ===\n\n")
  print(round(size_paper, 3))
  cat("\n=== POWER (paper subset) ===\n\n")
  print(round(power_paper, 3))

  should_make_plots <- !("make_plots" %in% names(config)) || isTRUE(config$make_plots)
  if (should_make_plots) {
    for (test_type in c("hw", "sl", "ker")) {
      plot_pair_panel(
        results_list, config, test_type,
        "feas_conv", "fullinfeas_conv",
        "conventional theory",
        "conv"
      )
      plot_pair_panel(
        results_list, config, test_type,
        "feas_conv", "feas_corr",
        "feasible conventional vs corrected",
        "feas_conv_corr",
        left_label = "Feasible conventional",
        right_label = "Feasible corrected",
        fill_values = c("Feasible conventional" = "blue", "Feasible corrected" = "red")
      )
      plot_pair_panel(
        results_list, config, test_type,
        "feas_corr", "fullinfeas_corr",
        "corrected theory",
        "corr",
        left_label = "Feasible corrected",
        right_label = "Projected oracle",
        fill_values = c("Feasible corrected" = "red", "Projected oracle" = "blue")
      )
      plot_oracle_route_panel(results_list, config, test_type)
    }
  }

  invisible(list(
    size_all = size_all,
    power_all = power_all,
    size_paper = size_paper,
    power_paper = power_paper,
    na_h0 = na_h0,
    na_h1 = na_h1
  ))
}

stat_metadata <- function(stat_names) {
  test_map <- test_label_map()
  variant_map <- variant_label_map()

  rows <- lapply(stat_names, function(stat_name) {
    parts <- strsplit(stat_name, "_", fixed = TRUE)[[1]]
    test_key <- parts[[1L]]
    variant_key <- paste(parts[-1L], collapse = "_")
    data.frame(
      stat_name = stat_name,
      test_key = test_key,
      test = unname(test_map[[test_key]]),
      variant_key = variant_key,
      variant = unname(variant_map[[variant_key]]),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

error_design_label <- function(config) {
  if (isTRUE(config$heteroskedastic)) {
    sprintf("het_dh%s", format_tag(config$delta_het))
  } else {
    "hom"
  }
}

tuning_rejection_long <- function(config, which_sample, crit_val) {
  config$scenario_name <- resolve_scenario_name(config)
  results_list <- load_results_list(config)
  stat_names <- colnames(results_list[[1L]][[which_sample]])
  stat_meta <- stat_metadata(stat_names)

  rows <- list()
  for (j_name in names(results_list)) {
    stats <- results_list[[j_name]][[which_sample]]
    rates <- colMeans(stats > crit_val, na.rm = TRUE)
    df_j <- merge(
      stat_meta,
      data.frame(stat_name = names(rates), rejection_rate = as.numeric(rates),
                 stringsAsFactors = FALSE),
      by = "stat_name",
      sort = FALSE
    )
    df_j$model_type <- config$model_type
    df_j$n <- config$n
    df_j$error_type <- config$error_type
    df_j$heteroskedastic <- config$heteroskedastic
    df_j$delta_het <- config$delta_het
    df_j$error_design <- error_design_label(config)
    df_j$J <- as.integer(j_name)
    df_j$tuning_label <- config$tuning_label
    df_j$k_label <- config$k_label
    df_j$k_n <- config$k_n
    df_j$h_label <- config$h_label
    df_j$h_bw <- config$h_bw
    df_j$scenario_name <- config$scenario_name
    rows[[length(rows) + 1L]] <- df_j
  }

  do.call(rbind, rows)
}

make_tuning_wide <- function(long_df, family = c("series", "kernel")) {
  family <- match.arg(family)
  feasible <- long_df[long_df$variant_key %in% c("feas_conv", "feas_corr"), , drop = FALSE]

  if (family == "series") {
    keep <- feasible$test_key %in% c("hw", "sl")
    column_var <- "k_label"
    ordered_cols <- c("klow", "k0", "khigh")
  } else {
    keep <- feasible$test_key == "ker"
    column_var <- "h_label"
    ordered_cols <- c("hlow", "h0", "hhigh")
  }

  df <- feasible[keep, , drop = FALSE]
  df$tuning_column <- df[[column_var]]

  row_vars <- c(
    "model_type", "n", "error_design", "test", "variant", "J"
  )
  wide <- reshape(
    df[, c(row_vars, "tuning_column", "rejection_rate")],
    idvar = row_vars,
    timevar = "tuning_column",
    direction = "wide"
  )
  names(wide) <- sub("^rejection_rate\\.", "", names(wide))

  present_cols <- intersect(ordered_cols, names(wide))
  wide <- wide[, c(row_vars, present_cols), drop = FALSE]
  wide[order(wide$model_type, wide$n, wide$error_design, wide$test, wide$variant, wide$J), ,
       drop = FALSE]
}

tuning_grid_table <- function(configs) {
  grid <- do.call(rbind, lapply(configs, function(config) {
    data.frame(
      n = config$n,
      tuning_label = config$tuning_label,
      k_label = config$k_label,
      k_n = config$k_n,
      h_label = config$h_label,
      h_bw = config$h_bw,
      stringsAsFactors = FALSE
    )
  }))
  unique(grid[order(grid$n, grid$tuning_label), , drop = FALSE])
}

make_tuning_combined_tables <- function(configs, base_dir, alpha = 0.05,
                                        output_name = NULL) {
  if (!length(configs)) {
    stop("No configs supplied to make_tuning_combined_tables().")
  }

  for (i in seq_along(configs)) {
    configs[[i]]$base_dir <- base_dir
    configs[[i]]$scenario_name <- resolve_scenario_name(configs[[i]])
  }

  if (is.null(output_name) || !nzchar(output_name)) {
    prefix <- sub("_n[0-9]+_.*$", "", configs[[1L]]$scenario_name)
    output_name <- sprintf("%s_tuning_combined", prefix)
  }

  out_dir <- ensure_dir(file.path(base_dir, "tables", output_name))
  crit_val <- qnorm(1 - alpha)

  size_long <- do.call(rbind, lapply(configs, tuning_rejection_long,
                                     which_sample = "test_stats_h0",
                                     crit_val = crit_val))
  power_long <- do.call(rbind, lapply(configs, tuning_rejection_long,
                                      which_sample = "test_stats_h1",
                                      crit_val = crit_val))

  write.csv(tuning_grid_table(configs), file.path(out_dir, "tuning_grid.csv"), row.names = FALSE)
  write.csv(size_long, file.path(out_dir, "size_tuning_long.csv"), row.names = FALSE)
  write.csv(power_long, file.path(out_dir, "power_tuning_long.csv"), row.names = FALSE)

  write.csv(make_tuning_wide(size_long, "series"),
            file.path(out_dir, "size_series_by_k_feasible.csv"), row.names = FALSE)
  write.csv(make_tuning_wide(power_long, "series"),
            file.path(out_dir, "power_series_by_k_feasible.csv"), row.names = FALSE)
  write.csv(make_tuning_wide(size_long, "kernel"),
            file.path(out_dir, "size_kernel_by_h_feasible.csv"), row.names = FALSE)
  write.csv(make_tuning_wide(power_long, "kernel"),
            file.path(out_dir, "power_kernel_by_h_feasible.csv"), row.names = FALSE)

  cat(sprintf("Wrote combined tuning tables to %s\n", out_dir))
  invisible(list(size_long = size_long, power_long = power_long, output_dir = out_dir))
}

make_output_main <- function() {
  config <- parse_cli_args(default_output_config())
  config$base_dir <- script_dir
  make_output_config_main(config)
}

if (sys.nframe() == 0) {
  make_output_main()
}
