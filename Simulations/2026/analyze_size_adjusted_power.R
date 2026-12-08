# Read-only analysis of saved H0/H1 statistics. No model or bootstrap simulation.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "analyze_size_adjusted_power.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "presets.R"))

# Saved H0 and H1 row i share X. Excluding H0 row i makes each H1 comparison
# independent of its calibration sample. Use r=ceiling((m+1)(1-alpha)), which
# gives rejection probability at most alpha for a fresh continuous null draw.
# With 999 calibration samples and alpha=.05, r=950 and this is exactly .05
# when averaged over calibration samples. Each pair of methods uses identical
# eligible null rows and identical alternative rows.
sa_leave_pair_out_cutoffs <- function(null, eligible, alpha) {
  stopifnot(length(null) == length(eligible), all(is.finite(null[eligible])),
            alpha > 0, alpha < 1, sum(eligible) >= 2)
  ids <- which(eligible)
  sorted_ids <- ids[order(null[ids])]
  sorted <- null[sorted_ids]
  position <- rep(NA_integer_, length(null))
  position[sorted_ids] <- seq_along(sorted_ids)
  m <- length(sorted) - as.integer(eligible)
  rank <- ceiling((m + 1) * (1 - alpha) - 1e-12)
  original_rank <- rank + as.integer(eligible & !is.na(position) & position <= rank)
  cutoff <- rep(Inf, length(null))
  available <- rank <= m
  cutoff[available] <- sorted[original_rank[available]]
  list(cutoff = cutoff, calibration_n = m, order_statistic = rank)
}

sa_checks <- function() {
  set.seed(81006)
  x <- c(rnorm(55), 1, 1, 1, NA_real_, Inf)
  eligible <- is.finite(x); eligible[3] <- FALSE
  for (alpha in c(.01, .05, .1)) {
    fast <- sa_leave_pair_out_cutoffs(x, eligible, alpha)
    brute <- vapply(seq_along(x), function(i) {
      pool <- sort(x[which(eligible)[which(eligible) != i]])
      r <- ceiling((length(pool) + 1) * (1 - alpha) - 1e-12)
      if (r > length(pool)) Inf else pool[r]
    }, numeric(1))
    stopifnot(identical(fast$cutoff, brute))
    transformed <- sa_leave_pair_out_cutoffs(2.7 * x - 4, eligible, alpha)
    stopifnot(isTRUE(all.equal(transformed$cutoff, 2.7 * fast$cutoff - 4)))
  }
  x <- seq_len(1000)
  c <- sa_leave_pair_out_cutoffs(x, rep(TRUE, 1000), .05)
  stopifnot(all(c$calibration_n == 999), all(c$order_statistic == 950),
            mean(x > c$cutoff) == .05)
}

analyze_sa_power <- function(args, base_dir = script_dir) {
  sa_checks()
  table_dir <- file.path(base_dir, "tables", args$output_name)
  figure_dir <- file.path(base_dir, "figures", args$output_name)
  if (dir.exists(table_dir) || dir.exists(figure_dir)) stop("Choose a fresh output_name; existing analyses are preserved.")
  stopifnot(args$alpha > 0, args$alpha < 1,
    grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", args$output_name))
  start <- proc.time()[["elapsed"]]
  summary <- paired <- details <- provenance <- list()
  files <- character()
  for (n in c(100L, 400L)) for (smooth in smoothing_grid_params(n)) for (J in 0:3) {
    scenario <- sprintf("%s_n%d_het_dh0p5_%s", args$source_prefix, n, smooth$tuning_label)
    path <- file.path(base_dir, "results", scenario, sprintf("sim_nls_n%d_J%d_normal_het.rds", n, J))
    z <- readRDS(path); p <- z$params
    stopifnot(p$n == n, p$J == J, p$model_type == "nls", p$heteroskedastic,
      p$delta_het == .5, p$variance_estimator == "hc1", p$gamma_val == .3,
      p$error_type == "normal", p$kernel_type == "gaussian", p$seed == 42,
      p$M_sim == 1000, p$k_n == smooth$k_n, abs(p$h_bw - smooth$h_bw) < 1e-12,
      identical(p$tuning_label, smooth$tuning_label), is.null(p$true_beta),
      nrow(z$test_stats_h0) == p$M_sim, nrow(z$test_stats_h1) == p$M_sim)
    files <- c(files, normalizePath(path))
    provenance[[length(provenance) + 1L]] <- p
    for (test in c("hw", "sl", "ker")) {
      columns <- paste0(test, c("_feas_conv", "_feas_corr"))
      null <- z$test_stats_h0[, columns, drop = FALSE]
      alternative <- z$test_stats_h1[, columns, drop = FALSE]
      null_ok <- apply(is.finite(null), 1, all)
      alt_ok <- apply(is.finite(alternative), 1, all)
      calibration <- lapply(seq_len(2), function(k) sa_leave_pair_out_cutoffs(null[, k], null_ok, args$alpha))
      critical <- do.call(cbind, lapply(calibration, `[[`, "cutoff"))
      adjusted <- alternative > critical
      raw <- alternative > qnorm(1 - args$alpha)
      null_raw <- null > qnorm(1 - args$alpha)
      meta <- data.frame(n = n, J = J, test_key = test, tuning_label = smooth$tuning_label,
        k_n = p$k_n, h_bw = p$h_bw, alpha = args$alpha, M_null = nrow(null), M_alternative = nrow(alternative),
        common_valid_null = sum(null_ok), common_valid_alternative = sum(alt_ok),
        excluded_null = sum(!null_ok), excluded_alternative = sum(!alt_ok))
      for (k in seq_len(2)) {
        method <- c("conventional", "corrected")[k]
        summary[[length(summary) + 1L]] <- cbind(meta, data.frame(method = method,
          normal_critical = qnorm(1 - args$alpha), normal_size = mean(null_raw[null_ok, k]),
          raw_power = mean(raw[alt_ok, k]), adjusted_power = mean(adjusted[alt_ok, k]),
          calibration_n_min = min(calibration[[k]]$calibration_n[alt_ok]),
          calibration_n_max = max(calibration[[k]]$calibration_n[alt_ok]),
          mc_critical_min = min(critical[alt_ok, k]), mc_critical_max = max(critical[alt_ok, k])))
      }
      gap <- adjusted[alt_ok, 2] - adjusted[alt_ok, 1]
      paired[[length(paired) + 1L]] <- cbind(meta, data.frame(
        conventional_normal_size = mean(null_raw[null_ok, 1]), corrected_normal_size = mean(null_raw[null_ok, 2]),
        conventional_raw_power = mean(raw[alt_ok, 1]), corrected_raw_power = mean(raw[alt_ok, 2]),
        conventional_adjusted_power = mean(adjusted[alt_ok, 1]), corrected_adjusted_power = mean(adjusted[alt_ok, 2]),
        raw_power_gap = mean(raw[alt_ok, 2] - raw[alt_ok, 1]), adjusted_power_gap = mean(gap),
        adjusted_rejection_disagreement = mean(gap != 0),
        corrected_only = sum(gap == 1), conventional_only = sum(gap == -1)))
      detail <- data.frame(replication = seq_len(p$M_sim), rep_seed = p$seed + 100000L * (J + 1L) + seq_len(p$M_sim),
        valid_null_pair = null_ok, valid_alternative_pair = alt_ok,
        null_conventional = null[, 1], null_corrected = null[, 2],
        alternative_conventional = alternative[, 1], alternative_corrected = alternative[, 2],
        mc_critical_conventional = critical[, 1], mc_critical_corrected = critical[, 2],
        adjusted_reject_conventional = adjusted[, 1], adjusted_reject_corrected = adjusted[, 2])
      details[[length(details) + 1L]] <- cbind(meta[rep(1L, nrow(detail)), 1:7], detail)
    }
  }
  summary <- do.call(rbind, summary); paired <- do.call(rbind, paired)
  details <- do.call(rbind, details)
  rownames(summary) <- rownames(paired) <- rownames(details) <- NULL
  stopifnot(nrow(paired) == 72L, nrow(summary) == 144L,
    all(summary$calibration_n_min >= 998), all(is.finite(summary$adjusted_power)))
  ensure_dir(table_dir)
  source_table <- data.frame(path = files, md5 = unname(tools::md5sum(files)))
  write.csv(summary, file.path(table_dir, "size_adjusted_power.csv"), row.names = FALSE)
  write.csv(paired, file.path(table_dir, "paired_power_comparison.csv"), row.names = FALSE)
  write.csv(details, file.path(table_dir, "replication_comparisons.csv"), row.names = FALSE)
  write.csv(source_table, file.path(table_dir, "sources.csv"), row.names = FALSE)
  notes <- c(
    "Exploratory appendix diagnostic; no new DGP draws, refits or bootstrap tests.",
    "Baseline constant-mean heteroskedastic NLS; HC1; Gaussian errors; delta=.5; cosine alternative gamma=.3.",
    "Calibration is unconditional over random X at this specific null DGP; it is not uniform over the composite null.",
    "H0/H1 row i shares X. Each alternative row is evaluated against null draws excluding row i.",
    "For m calibration draws, cutoff is order statistic ceiling((m+1)*(1-alpha)); reject strictly above it.",
    "At m=999 and alpha=.05, rank=950. Under continuous iid null draws the average null rejection probability is .05.",
    "The 5% property refers to averaging over calibration samples, not exact size conditional on an estimated cutoff.",
    "Both methods use common finite H0 rows and common finite H1 rows within each test/cell.",
    "Differences are descriptive. Calibration uncertainty and overlap between null banks are not represented by a simple binomial SE.",
    "Do not interpret small differences as statistically established power gains or losses.",
    "Nonconstant-mean saved experiments are H0-only and are not included in this power diagnostic."
  )
  writeLines(notes, file.path(table_dir, "analysis_notes.txt"))
  if (args$make_plot) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is needed for the diagnostic figure.")
    ensure_dir(figure_dir)
    plot_data <- rbind(transform(paired, adjustment = "Normal critical values", gap_pp = 100 * raw_power_gap),
                       transform(paired, adjustment = "Monte Carlo size adjustment", gap_pp = 100 * adjusted_power_gap))
    plot_data$adjustment <- factor(plot_data$adjustment, levels = c("Normal critical values", "Monte Carlo size adjustment"))
    plot_data$test_key <- factor(plot_data$test_key, levels = c("hw", "sl", "ker"), labels = c("Hong–White", "Sun–Li", "Kernel"))
    plot_data$tuning <- factor(plot_data$tuning_label,
      levels = c("tun_klow_hhigh", "tun_base", "tun_khigh_hlow"), labels = c("Low k / high h", "Baseline", "High k / low h"))
    for (n in c(100L, 400L)) {
      d <- plot_data[plot_data$n == n, ]
      p <- ggplot2::ggplot(d, ggplot2::aes(x = J, y = gap_pp, color = tuning, group = tuning)) +
        ggplot2::geom_hline(yintercept = 0, color = "grey55", linewidth = .4) +
        ggplot2::geom_line(linewidth = .65) + ggplot2::geom_point(size = 1.9) +
        ggplot2::facet_grid(adjustment ~ test_key) +
        ggplot2::scale_x_continuous(breaks = 0:3) +
        ggplot2::scale_color_manual(values = c("#009E73", "#0072B2", "#D55E00")) +
        ggplot2::labs(title = sprintf("Corrected minus conventional power: n = %d", n),
          subtitle = "Constant-mean heteroskedastic NLS | HC1 | 1,000 null and 1,000 alternative draws per cell",
          x = "J", y = "Power difference (percentage points)", color = NULL,
          caption = "5% nominal level. Monte Carlo cutoffs exclude the null draw sharing X with the evaluated alternative draw.\nDescriptive comparison; uncertainty from estimating critical values is not shown.") +
        ggplot2::theme_bw(base_size = 12) +
        ggplot2::theme(legend.position = "top", plot.caption = ggplot2::element_text(hjust = 0, size = 9), panel.grid.minor = ggplot2::element_blank())
      ggplot2::ggsave(file.path(figure_dir, sprintf("power_gaps_n%d.png", n)), p, width = 11, height = 6, dpi = 160)
    }
  }
  saveRDS(list(args = args, analysis_notes = notes, sources = source_table, source_params = provenance,
    R_version = R.version.string, created_at = Sys.time(), elapsed_sec = proc.time()[["elapsed"]] - start,
    analysis_source_md5 = tools::md5sum(file.path(script_dir, "analyze_size_adjusted_power.R"))),
    file.path(table_dir, "manifest.rds"))
  print(aggregate(cbind(raw_power_gap, adjusted_power_gap) ~ n, paired,
                  function(x) c(mean = mean(x), min = min(x), max = max(x))))
  cat(sprintf("Saved 72 paired comparisons in %.2f seconds: %s\n", proc.time()[["elapsed"]] - start, table_dir))
  invisible(paired)
}

if (sys.nframe() == 0) {
  args <- parse_cli_args(list(source_prefix = "stage2_final_hc1_h0p1_g0p3", alpha = .05,
    output_name = "size_adjusted_power_nls_het_20261006", make_plot = TRUE))
  analyze_sa_power(args)
}
