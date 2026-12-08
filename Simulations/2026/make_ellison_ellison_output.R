script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "make_ellison_ellison_output.R"
script_dir <- dirname(normalizePath(script_path))
if (!exists("ee_defaults", mode = "function")) source(file.path(script_dir, "run_ellison_ellison.R"))

ee_tables <- function(rows, progress, alpha = .05) {
  sizes <- paired <- diagnostics <- list()
  groups <- split(rows, interaction(rows[c("n", "J", "test_key")], drop = TRUE))
  safe_mean <- function(x) if (length(x)) mean(x) else NA_real_
  safe_sd <- function(x) if (length(x) > 1L) sd(x) else NA_real_
  safe_quantile <- function(x, p) if (length(x)) unname(quantile(x, p, type = 7)) else NA_real_
  for (df in groups) {
    variants <- ee_admissible_variants(df$test_key[1])
    x <- as.matrix(df[, variants])
    valid <- apply(is.finite(x), 1L, all)
    x <- x[valid, , drop = FALSE]
    total <- progress$replications[progress$n == df$n[1] & progress$J == df$J[1]]
    stopifnot(length(total) == 1L)
    meta <- df[1, c("n", "J", "test_key", "k_n", "h_bw"), drop = FALSE]
    meta$replications <- total
    meta$common_valid <- sum(valid)
    meta$excluded_share <- 1 - sum(valid) / total
    for (variant in variants) {
      values <- x[, variant]
      rate <- safe_mean(values > qnorm(1 - alpha))
      sigma <- safe_sd(values)
      sizes[[length(sizes) + 1L]] <- cbind(meta, data.frame(variant_key = variant,
        variant = unname(ee_variant_labels()[variant]),
        variance_case = if (startsWith(variant, "known")) "Known sigma2" else if (startsWith(variant, "feasible")) "Estimated sigma2 (HC1)" else "Published residual-product scale",
        alpha = alpha, rejection_rate = rate,
        mcse = if (nrow(x)) sqrt(rate * (1 - rate) / nrow(x)) else NA_real_,
        mean = safe_mean(values), variance = sigma^2, sd = sigma,
        q05 = safe_quantile(values, .05), median = safe_quantile(values, .5),
        q95 = safe_quantile(values, .95),
        skewness = if (is.finite(sigma) && sigma > 0) mean((values - mean(values))^3) / sigma^3 else NA_real_))
    }
    contrasts <- list(known_mean_effect = c("known_conv", "known_mean"),
                      known_scale_effect = c("known_mean", "known_full"),
                      feasible_mean_effect = c("feasible_conv", "feasible_mean"),
                      feasible_scale_effect = c("feasible_mean", "feasible_full"),
                      feasible_vs_oracle = c("feasible_full", "known_full"))
    if (df$test_key[1] != "hw") {
      contrasts$published_mean_effect <- c("ee_uncorrected", "ee_trace")
      contrasts$published_vs_homoskedastic <- c("ee_trace", "feasible_full")
      contrasts$published_vs_oracle <- c("ee_trace", "known_full")
    }
    if (df$test_key[1] == "ee_ker") contrasts$rank_vs_trace_fsc <- c("ee_rank", "ee_trace")
    for (name in names(contrasts)) {
      a <- contrasts[[name]][1]; b <- contrasts[[name]][2]
      delta <- x[, a] - x[, b]
      dr <- as.numeric(x[, a] > qnorm(1 - alpha)) - as.numeric(x[, b] > qnorm(1 - alpha))
      grid <- sort(unique(c(x[, a], x[, b])))
      cdf_distance <- if (length(grid)) max(abs(ecdf(x[, a])(grid) - ecdf(x[, b])(grid))) else NA_real_
      paired[[length(paired) + 1L]] <- cbind(meta, data.frame(contrast = name, first = a, second = b,
        mean_difference = safe_mean(delta), rmse = sqrt(safe_mean(delta^2)),
        cdf_sup_distance = cdf_distance,
        q95_difference = safe_quantile(x[, a], .95) - safe_quantile(x[, b], .95),
        rejection_rate_difference = safe_mean(dr), rejection_difference_mcse = safe_sd(dr) / sqrt(nrow(x)),
        rejection_disagreement = safe_mean(dr != 0)))
    }
    dd <- df[valid, ]
    diagnostics[[length(diagnostics) + 1L]] <- cbind(meta, data.frame(
      mean_sigma2_hat = safe_mean(dd$sigma2_hat), mean_trace_PH = safe_mean(dd$trace_PH),
      mean_trace_A = safe_mean(dd$trace_A),
      mean_projected_to_conventional_scale = safe_mean(dd$projected_to_conventional_scale),
      mean_conventional_known_conditional_mean = safe_mean(dd$conventional_known_conditional_mean),
      max_trace_identity_error = if (nrow(dd)) max(abs(dd$trace_identity_error)) else NA_real_))
  }
  list(size = do.call(rbind, sizes), paired = do.call(rbind, paired), diagnostics = do.call(rbind, diagnostics))
}

plot_ee_comparison <- function(rows, alpha, figure_dir) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for plots.")
  for (n in unique(rows$n)) for (test in names(ee_test_labels())) {
    sample <- rows[rows$n == n & rows$test_key == test, ]
    if (!nrow(sample)) next
    paths <- list(known_variance = c("known_conv", "known_mean", "known_full"),
                  estimated_variance = c("feasible_conv", "feasible_mean", "feasible_full"))
    if (test != "hw") {
      paths$published_comparison <- c("ee_trace", "feasible_full")
      paths$oracle_comparison <- c("known_full", "feasible_full", "ee_trace")
    }
    if (test == "ee_ker") paths$published_comparison <- c("ee_rank", "ee_trace", "feasible_full")
    for (path in names(paths)) {
      variants <- paths[[path]]
      reference <- if (path == "oracle_comparison") "known_full" else tail(variants, 1)
      labels <- ee_variant_labels()[variants]
      colors <- setNames(tail(c("#0072B2", "#009E73", "#D55E00"), length(variants)), variants)
      styles <- setNames(tail(c("solid", "longdash", "dotted"), length(variants)), variants)
      if (path == "oracle_comparison") {
        labels <- c(known_full = "Oracle (true variance)", feasible_full = "Feasible mean and scale correction", ee_trace = "E&E trace FSC")
        colors <- c(known_full = "#222222", feasible_full = "#D55E00", ee_trace = "#009E73")
        styles <- c(known_full = "solid", feasible_full = "dotted", ee_trace = "longdash")
      }
      density_rows <- cdf_rows <- list()
      for (J in sort(unique(sample$J))) {
        df <- sample[sample$J == J, ]
        valid <- apply(is.finite(as.matrix(df[, ee_admissible_variants(test)])), 1L, all)
        df <- df[valid, ]
        if (nrow(df) < 2L) next
        bandwidth <- bw.nrd0(df$feasible_full)
        grid <- sort(unique(c(seq(-4, 5, length.out = 1801), qnorm(1 - alpha))))
        for (variant in variants) {
          d <- density(df[[variant]], bw = bandwidth, from = -4, to = 5, n = 1024)
          density_rows[[length(density_rows) + 1L]] <- data.frame(J = J, variant = variant, x = d$x, y = d$y, panel = "Density")
          if (variant != reference) {
            cdf_rows[[length(cdf_rows) + 1L]] <- data.frame(J = J, variant = variant, x = grid,
              y = 100 * (ecdf(df[[variant]])(grid) - ecdf(df[[reference]])(grid)), panel = "CDF gap (pp)")
          }
        }
      }
      if (!length(density_rows)) next
      d <- do.call(rbind, density_rows); c <- do.call(rbind, cdf_rows)
      panels <- c("Density", "CDF gap (pp)")
      for (key in c("d", "c")) {
        obj <- get(key); obj$panel <- factor(obj$panel, levels = panels)
        obj$variant <- factor(obj$variant, levels = variants); assign(key, obj)
      }
      normal <- data.frame(x = seq(-4, 5, length.out = 300), panel = factor("Density", levels = panels))
      normal$y <- dnorm(normal$x)
      title <- switch(path, known_variance = "Known variance: mean vs scale correction",
                      estimated_variance = "Estimated variance: mean vs scale correction",
                      published_comparison = "Published E&E vs homoskedastic correction",
                      oracle_comparison = "Oracle vs feasible correction vs E&E")
      caption <- if (path == "oracle_comparison") {
        "Oracle: exact conditional mean and variance of the residual quadratic form. Its distribution need not be normal."
      } else if (path == "published_comparison") {
        "E&E uses raw residual-product scaling; the proposed homoskedastic statistic uses RSS/(n-J-1)."
      } else if (test == "hw") {
        "The mean-only curve applies the projection mean correction; the published E&E test requires a zero diagonal."
      } else "Mean-only curve: E&E's exact mean correction under a common homoskedastic scaling convention."
      p <- ggplot2::ggplot() +
        ggplot2::geom_line(data = normal, ggplot2::aes(x, y), color = "grey65", linetype = "dashed", linewidth = .5) +
        ggplot2::geom_hline(data = data.frame(panel = factor("CDF gap (pp)", levels = panels)),
                           ggplot2::aes(yintercept = 0), color = "grey60", linewidth = .4) +
        ggplot2::geom_vline(xintercept = qnorm(1 - alpha), color = "grey75", linewidth = .35) +
        ggplot2::geom_line(data = d, ggplot2::aes(x, y, color = variant, linetype = variant), linewidth = .85) +
        ggplot2::geom_step(data = c, ggplot2::aes(x, y, color = variant, linetype = variant), linewidth = .6) +
        ggplot2::facet_grid(panel ~ J, scales = "free_y", labeller = ggplot2::labeller(J = function(x) paste("J =", x))) +
        ggplot2::scale_color_manual(values = colors, breaks = variants, labels = labels[variants]) +
        ggplot2::scale_linetype_manual(values = styles, breaks = variants, labels = labels[variants]) +
        ggplot2::coord_cartesian(xlim = c(-4, 5)) +
        ggplot2::labs(title = paste0(ee_test_labels()[test], ": ", title),
          subtitle = sprintf("OLS | Homoskedastic Gaussian errors | n = %d | Same residual quadratic form within each panel", n),
          x = "Statistic", y = NULL, color = NULL, linetype = NULL,
          caption = paste0(caption, "\nLower panels: CDF differences relative to ",
            if (path == "oracle_comparison") "oracle" else "mean-and-scale correction",
            ". Grey density: N(0,1).")) +
        ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "bottom",
          panel.grid.minor = ggplot2::element_blank(), plot.caption = ggplot2::element_text(hjust = 0, size = 9))
      ggplot2::ggsave(file.path(figure_dir, sprintf("%s_ee_%s_n%d.png", test, path, n)),
                      p, width = 13, height = 6.5, dpi = 150)
    }
  }
}

plot_ee_histograms <- function(rows, alpha, figure_dir, binwidth = .25) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for plots.")
  variants <- c("ee_trace", "feasible_full", "known_full")
  labels <- c(ee_trace = "Published E&E\n(trace FSC)",
              feasible_full = "Feasible\ncorrection", known_full = "Oracle\n(true variance)")
  colors <- c(ee_trace = "#009E73", feasible_full = "#D55E00", known_full = "#343434")
  cutoff <- qnorm(1 - alpha)
  for (test in setdiff(names(ee_test_labels()), "hw")) {
    sample <- rows[rows$test_key == test, ]
    if (!nrow(sample)) next
    valid <- apply(is.finite(as.matrix(sample[, ee_admissible_variants(test)])), 1L, all)
    sample <- sample[valid, ]
    if (!nrow(sample)) next
    values <- unlist(sample[, variants], use.names = FALSE)
    # One set of bins and axis limits across methods, n, and J for this matrix.
    # Cover every observation, including the extreme right tail.
    limits <- c(min(-4, floor(min(values) / binwidth) * binwidth),
                max(5, ceiling(max(values) / binwidth) * binwidth))
    breaks <- seq(limits[1], limits[2], by = binwidth)
    bins <- summaries <- list()
    groups <- split(sample, interaction(sample$n, sample$J, drop = TRUE))
    for (df in groups) for (variant in variants) {
      z <- df[[variant]]
      if (length(z) < 2L) next
      h <- hist(z, breaks = breaks, plot = FALSE, right = FALSE, include.lowest = TRUE)
      stopifnot(sum(h$counts) == length(z), abs(sum(h$density * diff(h$breaks)) - 1) < 1e-10)
      bins[[length(bins) + 1L]] <- data.frame(n = df$n[1], J = df$J[1], variant = variant,
        xmin = head(breaks, -1), xmax = tail(breaks, -1), density = h$density)
      variance <- var(z); standard_deviation <- sd(z)
      skewness <- if (standard_deviation > 0) mean((z - mean(z))^3) / standard_deviation^3 else NA_real_
      summaries[[length(summaries) + 1L]] <- data.frame(n = df$n[1], J = df$J[1], variant = variant,
        replications = length(z), label = sprintf("Var = %.3f   SD = %.3f\nSkew = %.3f   q95 = %.3f\nP(T > %.3f) = %.1f%%",
          variance, standard_deviation, skewness, unname(quantile(z, .95, type = 7)),
          cutoff, 100 * mean(z > cutoff)))
    }
    if (!length(bins)) next
    bins <- do.call(rbind, bins); summaries <- do.call(rbind, summaries)
    bins$variant <- factor(bins$variant, levels = variants)
    summaries$variant <- factor(summaries$variant, levels = variants)
    ymax <- max(bins$density, dnorm(0)) * 1.12
    normal <- data.frame(x = seq(limits[1], limits[2], length.out = 1000))
    normal$y <- dnorm(normal$x)
    draw <- function(b, s, column, detail) {
      counts <- sort(unique(s$replications))
      count_label <- if (length(counts) == 1L) format(counts, big.mark = ",") else paste(range(counts), collapse = "-")
      ggplot2::ggplot() +
        ggplot2::geom_rect(data = b,
          ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = density, fill = variant),
          color = "white", linewidth = .15, alpha = .88) +
        ggplot2::geom_line(data = normal, ggplot2::aes(x, y), color = "#79818C", linetype = "dashed", linewidth = .65) +
        ggplot2::geom_vline(xintercept = cutoff, color = "#52657A", linetype = "longdash", linewidth = .5) +
        ggplot2::geom_label(data = s, ggplot2::aes(label = label),
          x = limits[2] - .12, y = ymax * .97, hjust = 1, vjust = 1,
          size = if (column == "J") 2.75 else 3.15, lineheight = 1.1,
          fill = "white", linewidth = 0, label.padding = grid::unit(.08, "lines"),
          label.r = grid::unit(0, "lines")) +
        ggplot2::facet_grid(stats::as.formula(paste("variant ~", column)),
          labeller = ggplot2::labeller(variant = labels,
            J = function(x) paste("J =", x), n = function(x) paste("n =", x))) +
        ggplot2::scale_fill_manual(values = colors, guide = "none") +
        ggplot2::scale_x_continuous(breaks = seq(ceiling(limits[1] / 2) * 2, limits[2], by = 2)) +
        ggplot2::coord_cartesian(xlim = limits, ylim = c(0, ymax), expand = FALSE) +
        ggplot2::labs(title = paste0(ee_test_labels()[test], ": E&E, feasible correction, and oracle"),
          subtitle = sprintf("OLS | Homoskedastic Gaussian errors | %s | %s paired replications per cell", detail, count_label),
          x = "Statistic", y = "Density",
          caption = sprintf("Common bins (width %.2f) and axes; all observations included. Dashed curve: N(0,1). Vertical line: normal %.0f%% upper-tail cutoff.\nPanel summaries use the original statistics, without additional centering or scaling.", binwidth, 100 * alpha)) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
          panel.grid.major.x = ggplot2::element_blank(), strip.text.y = ggplot2::element_text(angle = 0),
          plot.caption = ggplot2::element_text(hjust = 0, size = 9), panel.spacing = grid::unit(.65, "lines"))
    }
    for (n in sort(unique(bins$n))) {
      p <- draw(bins[bins$n == n, ], summaries[summaries$n == n, ], "J", paste("n =", n))
      ggplot2::ggsave(file.path(figure_dir, sprintf("%s_ee_oracle_histograms_n%d.png", test, n)),
                     p, width = 14, height = 9, dpi = 160)
    }
    # Focused view for the largest J, where the normalization differences
    # are most visible; both sample sizes use exactly the overview's bins.
    J <- max(bins$J)
    p <- draw(bins[bins$J == J, ], summaries[summaries$J == J, ], "n", paste("J =", J))
    ggplot2::ggsave(file.path(figure_dir, sprintf("%s_ee_oracle_histograms_J%d.png", test, J)),
                   p, width = 11, height = 9, dpi = 160)
  }
}

write_ee_output <- function(rows, progress, args, table_dir, figure_dir) {
  tables <- ee_tables(rows, progress, args$alpha)
  ensure_dir(table_dir)
  for (name in names(tables)) write.csv(tables[[name]], file.path(table_dir, paste0("ellison_ellison_", name, ".csv")), row.names = FALSE)
  if (isTRUE(args$make_plots)) {
    ensure_dir(figure_dir)
    plot_ee_comparison(rows, args$alpha, figure_dir)
    plot_ee_histograms(rows, args$alpha, figure_dir)
  }
  invisible(tables)
}

if (sys.nframe() == 0) {
  cli <- parse_cli_args(ee_defaults())
  args <- readRDS(file.path(script_dir, "results", cli$output_name, "manifest.rds"))$args
  args$make_plots <- cli$make_plots
  dir <- file.path(script_dir, "tables", args$output_name)
  write_ee_output(read.csv(file.path(dir, "ellison_ellison_replications.csv")),
                  read.csv(file.path(dir, "ellison_ellison_progress.csv")), args, dir,
                  file.path(script_dir, "figures", args$output_name))
}
