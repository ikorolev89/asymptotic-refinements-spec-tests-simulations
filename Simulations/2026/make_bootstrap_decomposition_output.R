# Rebuild paired bootstrap tables and calibration plots without simulation.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "make_bootstrap_decomposition_output.R"
script_dir <- dirname(normalizePath(script_path))
if (!exists("bootstrap_decomposition_labels", mode = "function")) {
  source(file.path(script_dir, "run_bootstrap_decomposition.R"))
}

bootstrap_decomposition_tables <- function(rows) {
  variants <- names(bootstrap_decomposition_labels())
  group_vars <- c("n", "J", "model_type", "dgp", "heteroskedastic", "delta_het",
                  "k_n", "h_bw", "multiplier_type", "variance_estimator", "B", "alpha", "test_key")
  groups <- split(rows, interaction(rows[group_vars], drop = TRUE, sep = ":"))
  size <- paired <- calibration <- list()
  safe_mean <- function(x) if (length(x)) mean(x) else NA_real_
  safe_se <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
  for (df in groups) {
    seeds <- sort(unique(df$rep_seed))
    if (anyDuplicated(paste(df$rep_seed, df$variant_key)) || any(!df$variant_key %in% variants)) {
      stop("Duplicate or unknown bootstrap variants in saved output.")
    }
    method <- lapply(variants, function(v) {
      z <- df[df$variant_key == v, ]
      z[match(seeds, z$rep_seed), ]
    })
    names(method) <- variants
    valid <- Reduce(`&`, lapply(method, function(z) {
      !is.na(z$fit_converged) & z$fit_converged &
        is.finite(z$pvalue) & is.finite(z$critical_value) &
        is.finite(z$observed_stat) & !is.na(z$valid_draws) & z$valid_draws == z$B
    }))
    valid[is.na(valid)] <- FALSE
    p <- do.call(cbind, lapply(method, function(z) z$pvalue[valid]))
    critical <- do.call(cbind, lapply(method, function(z) z$critical_value[valid]))
    p <- matrix(p, nrow = sum(valid), ncol = length(variants), dimnames = list(NULL, variants))
    critical <- matrix(critical, nrow = sum(valid), ncol = length(variants), dimnames = list(NULL, variants))
    meta <- df[1, group_vars, drop = FALSE]
    meta$replications <- length(seeds)
    meta$common_valid <- sum(valid)
    meta$excluded_share <- mean(!valid)
    observed <- method[[1]]$observed_stat[valid]
    for (v in variants) {
      rate <- safe_mean(p[, v] <= meta$alpha)
      size[[length(size) + 1L]] <- cbind(meta, data.frame(variant_key = v,
        variant = unname(bootstrap_decomposition_labels()[v]), rejection_rate = rate,
        mcse = if (sum(valid)) sqrt(rate * (1 - rate) / sum(valid)) else NA_real_,
        mean_pvalue = safe_mean(p[, v]), mean_critical_value = safe_mean(critical[, v]),
        corrected_normal_rejection_rate = safe_mean(observed > qnorm(1 - meta$alpha))))
      levels <- sort(unique(c(seq(0, .2, by = .001), meta$alpha)))
      calibration[[length(calibration) + 1L]] <- cbind(meta[rep(1L, length(levels)), ],
        data.frame(variant_key = v, nominal_level = levels,
          rejection_rate = vapply(levels, function(a) safe_mean(p[, v] <= a), numeric(1))))
    }
    pairs <- list(variance_reestimation = c("fixed", "variance"),
                  nonlinear_reestimation = c("variance", "full"),
                  total = c("fixed", "full"))
    for (key in names(pairs)) {
      a <- pairs[[key]][1]; b <- pairs[[key]][2]
      dp <- p[, a] - p[, b]
      dc <- critical[, a] - critical[, b]
      dr <- as.numeric(p[, a] <= meta$alpha) - as.numeric(p[, b] <= meta$alpha)
      paired[[length(paired) + 1L]] <- cbind(meta, data.frame(contrast = key,
        first = a, second = b, mean_pvalue_difference = safe_mean(dp),
        pvalue_rmse = sqrt(safe_mean(dp^2)), max_abs_pvalue_difference = if (length(dp)) max(abs(dp)) else NA_real_,
        mean_critical_difference = safe_mean(dc), critical_rmse = sqrt(safe_mean(dc^2)),
        rejection_rate_difference = safe_mean(dr), rejection_difference_mcse = safe_se(dr),
        rejection_disagreement = safe_mean(dr != 0)))
    }
  }
  list(size = do.call(rbind, size), paired = do.call(rbind, paired),
       calibration = do.call(rbind, calibration))
}

plot_bootstrap_decomposition <- function(calibration, figure_dir) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for bootstrap plots.")
  labels <- bootstrap_decomposition_labels()
  colors <- c(fixed = "#0072B2", variance = "#009E73", full = "#7A5195")
  linetypes <- c(fixed = "solid", variance = "longdash", full = "dotted")
  paths <- list(variance_reestimation = c("fixed", "variance"),
                nonlinear_reestimation = c("variance", "full"))
  panels <- c("Rejection rate (%)", "First minus second (pp)")
  for (n in unique(calibration$n)) for (test in unique(calibration$test_key)) {
    df <- calibration[calibration$n == n & calibration$test_key == test & calibration$nominal_level <= .2, ]
    for (path in names(paths)) {
      variants <- paths[[path]]
      top <- df[df$variant_key %in% variants, ]
      top$variant_key <- factor(top$variant_key, levels = variants)
      top$x <- 100 * top$nominal_level
      top$y <- 100 * top$rejection_rate
      top$panel <- panels[1]
      first <- df[df$variant_key == variants[1], ]
      second <- df[df$variant_key == variants[2], ]
      second <- second[match(paste(first$J, first$nominal_level), paste(second$J, second$nominal_level)), ]
      bottom <- first
      bottom$x <- 100 * first$nominal_level
      bottom$y <- 100 * (first$rejection_rate - second$rejection_rate)
      bottom$panel <- panels[2]
      top$panel <- factor(top$panel, levels = panels)
      bottom$panel <- factor(bottom$panel, levels = panels)
      reference <- data.frame(panel = factor(panels, levels = panels), slope = c(1, 0), intercept = 0)
      counts <- paste(sprintf("J=%s: %d", unique(df[c("J", "common_valid")])$J,
                              unique(df[c("J", "common_valid")])$common_valid), collapse = "; ")
      p <- ggplot2::ggplot() +
        ggplot2::geom_abline(data = reference, ggplot2::aes(slope = slope, intercept = intercept),
                             color = "grey55", linetype = "dashed", linewidth = .4) +
        ggplot2::geom_step(data = top, ggplot2::aes(x, y, color = variant_key, linetype = variant_key), linewidth = .7) +
        ggplot2::geom_step(data = bottom, ggplot2::aes(x, y), color = "#444444", linewidth = .65) +
        ggplot2::geom_vline(xintercept = 5, color = "grey70", linewidth = .35) +
        ggplot2::facet_grid(panel ~ J, scales = "free_y", labeller = ggplot2::labeller(J = function(x) paste("J =", x))) +
        ggplot2::scale_color_manual(values = colors, breaks = variants, labels = labels[variants]) +
        ggplot2::scale_linetype_manual(values = linetypes, breaks = variants, labels = labels[variants]) +
        ggplot2::scale_x_continuous(breaks = seq(0, 20, 5), limits = c(0, 20)) +
        ggplot2::labs(title = sprintf("%s: %s, n = %d", test_label_map()[test],
          if (path == "variance_reestimation") "variance re-estimation" else "nonlinear re-estimation", n),
          subtitle = sprintf("Heteroskedastic NLS null | %s | %s multipliers | B = %d",
            toupper(df$variance_estimator[1]), df$multiplier_type[1], df$B[1]),
          x = "Nominal rejection rate (%)", y = NULL, color = NULL, linetype = NULL,
          caption = paste0("Common complete samples: ", counts,
            ". Paired gaps are descriptive, without confidence bands.\n",
            "Dashed references: correct size (top), zero difference (bottom). Vertical line: 5% nominal size.")) +
        ggplot2::theme_bw(base_size = 12) +
        ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                       plot.caption = ggplot2::element_text(hjust = 0, size = 9))
      file <- file.path(figure_dir, sprintf("%s_bootstrap_%s_n%d.png", test, path, n))
      ggplot2::ggsave(file, p, width = 13, height = 6.5, dpi = 150)
    }
  }
}

write_bootstrap_decomposition_output <- function(rows, table_dir, figure_dir, make_plots = TRUE) {
  ensure_dir(table_dir)
  tables <- bootstrap_decomposition_tables(rows)
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(table_dir, paste0("bootstrap_decomposition_", name, ".csv")), row.names = FALSE)
  }
  if (make_plots) {
    ensure_dir(figure_dir)
    plot_bootstrap_decomposition(tables$calibration, figure_dir)
  }
  invisible(tables)
}

if (sys.nframe() == 0) {
  args <- parse_cli_args(list(output_name = "bootstrap_decomposition", make_plots = TRUE))
  table_dir <- file.path(script_dir, "tables", args$output_name)
  rows <- read.csv(file.path(table_dir, "bootstrap_decomposition_replications.csv"))
  write_bootstrap_decomposition_output(rows, table_dir,
    file.path(script_dir, "figures", args$output_name), args$make_plots)
}
