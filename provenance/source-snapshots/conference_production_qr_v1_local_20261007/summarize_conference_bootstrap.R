# Base-R tables; usable on the other Mac without installing plotting packages.
conference_mean <- function(x) if (length(x)) mean(x) else NA_real_
conference_se <- function(x) if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_

conference_tables <- function(rows) {
  groups <- split(rows, interaction(rows[c("n", "J", "dgp", "test_key")], drop = TRUE))
  rates <- paired <- calibration <- list()
  for (z in groups) {
    seeds <- sort(unique(z$rep_seed)); methods <- unique(z$method)
    if (anyDuplicated(paste(z$rep_seed, z$method))) stop("Duplicate replication/method.")
    each <- setNames(lapply(methods, function(m) {
      q <- z[z$method == m, ]; q[match(seeds, q$rep_seed), ]
    }), methods)
    valid <- Reduce(`&`, lapply(each, function(q) q$fit_converged & is.finite(q$pvalue) &
      is.finite(q$observed_stat) & is.finite(q$critical_value) &
      (startsWith(q$method, "normal_") | q$valid_draws == q$B)))
    valid[is.na(valid)] <- FALSE
    meta <- z[1, c("n", "J", "dgp", "test_key", "B", "alpha", "variance_estimator", "multiplier_type")]
    meta$attempted <- length(seeds); meta$common_valid <- sum(valid)
    meta$excluded <- sum(!valid)
    for (method in methods) {
      q <- each[[method]]
      r <- q$reject[valid]
      rate <- conference_mean(r)
      rates[[length(rates) + 1L]] <- cbind(meta, data.frame(method = method,
        method_valid = sum(is.finite(q$pvalue)), rejection_rate = rate,
        mcse = if (length(r)) sqrt(rate * (1 - rate) / length(r)) else NA_real_,
        mean_observed = conference_mean(q$observed_stat[valid]),
        mean_pvalue = conference_mean(q$pvalue[valid]),
        mean_critical = conference_mean(q$critical_value[valid]),
        plus1_rejection_rate = if (startsWith(method, "normal_")) NA_real_ else conference_mean(q$pvalue_plus1[valid] <= meta$alpha)))
      levels <- c(.01, .025, .05, .1, .15, .2)
      calibration[[length(calibration) + 1L]] <- cbind(meta[rep(1L, length(levels)), ], data.frame(method = method,
        nominal = levels, rejection_rate = vapply(levels, function(a) conference_mean(q$pvalue[valid] <= a), numeric(1))))
    }
    contrasts <- list(full_correction = c("full_corrected", "full_conventional"),
      fast_vs_full = c("fixed_corrected", "full_corrected"),
      normal_correction = c("normal_corrected", "normal_conventional"))
    if ("partial_corrected" %in% methods) contrasts <- c(contrasts,
      list(variance_reestimation = c("fixed_corrected", "partial_corrected"),
           nonlinear_reestimation = c("partial_corrected", "full_corrected")))
    for (key in names(contrasts)) {
      first <- each[[contrasts[[key]][1]]]; second <- each[[contrasts[[key]][2]]]
      dr <- as.numeric(first$reject[valid]) - as.numeric(second$reject[valid])
      dp <- first$pvalue[valid] - second$pvalue[valid]
      paired[[length(paired) + 1L]] <- cbind(meta, data.frame(contrast = key,
        first = contrasts[[key]][1], second = contrasts[[key]][2],
        rejection_difference = conference_mean(dr), difference_mcse = conference_se(dr),
        rejection_disagreement = conference_mean(dr != 0),
        mean_pvalue_difference = conference_mean(dp), pvalue_rmse = sqrt(conference_mean(dp^2))))
    }
  }
  list(rejection_rates = do.call(rbind, rates), paired_comparisons = do.call(rbind, paired),
       calibration = do.call(rbind, calibration))
}

conference_runtime_tables <- function(runtime) {
  keys <- c("n", "J", "dgp", "B", "machine_label", "n_cores", "session_id")
  groups <- split(runtime, interaction(runtime[keys], drop = TRUE))
  do.call(rbind, lapply(groups, function(z) {
    good <- z[z$fit_converged & z$failed_bootstrap_fits == 0 & is.finite(z$full_corrected_sec), ]
    out <- z[1, keys]
    out$attempted <- nrow(z); out$complete_timing_samples <- nrow(good)
    for (key in c("setup_sec", "fixed_sec", "partial_increment_sec", "full_corrected_sec",
                  "full_both_sec", "conventional_increment_sec", "rep_sec")) {
      out[[paste0("mean_", key)]] <- conference_mean(good[[key]])
    }
    for (key in intersect(c("optimizer_calls", "fits_with_distinct_minima", "rejected_optimizer_starts"), names(z)))
      out[[paste0("mean_", key)]] <- conference_mean(z[[key]])
    out$median_rep_sec <- if (nrow(good)) median(good$rep_sec) else NA_real_
    out$min_rep_sec <- if (nrow(good)) min(good$rep_sec) else NA_real_
    out$max_rep_sec <- if (nrow(good)) max(good$rep_sec) else NA_real_
    out$corrected_full_to_fixed_ratio <- out$mean_full_corrected_sec / out$mean_fixed_sec
    out$including_setup_ratio <- (out$mean_setup_sec + out$mean_full_corrected_sec) /
      (out$mean_setup_sec + out$mean_fixed_sec)
    out$projected_1000_reps_worker_hours <- out$mean_rep_sec * 1000 / 3600
    out
  }))
}

summarize_conference <- function(result_dir, table_dir) {
  manifest <- readRDS(file.path(result_dir, "manifest.rds"))
  files <- sort(list.files(file.path(result_dir, "replications"), pattern = "\\.rds$", full.names = TRUE))
  if (!length(files)) return(invisible(NULL))
  saved <- lapply(files, readRDS)
  rows <- do.call(rbind, lapply(saved, `[[`, "rows"))
  runtime <- do.call(rbind, lapply(saved, `[[`, "runtime"))
  tables <- conference_tables(rows)
  tables$runtime_summary <- conference_runtime_tables(runtime)
  tables$replications <- rows; tables$runtime <- runtime
  # Avoid repeatedly exporting millions of candidate rows. Checkpoints retain
  # per-fit summaries and flagged starts; CSVs aggregate by original sample.
  details <- do.call(rbind, lapply(saved, function(z) {
    d <- z$nls_summary
    if (is.null(d) || !nrow(d)) return(NULL)
    data.frame(key=z$key,model_fits=nrow(d),optimizer_calls=sum(d$starts),
      failed_model_fits=sum(!d$converged),rejected_starts=sum(d$failed_starts),
      fits_with_distinct_minima=sum(d$distinct_minima),
      original_selected_start=d$selected_start[match(0L,d$draw)],
      original_objective=d$objective[match(0L,d$draw)])
  }))
  if (!is.null(details)) tables$nls_summary <- details
  failed_starts <- do.call(rbind, lapply(saved, function(z) {
    d <- z$nls_summary; f <- z$nls_flagged_starts
    if (is.null(d) || is.null(f)) return(NULL)
    f <- f[f$draw %in% d$draw[!d$converged],,drop=FALSE]
    if (!nrow(f)) return(NULL)
    cbind(key=z$key,f)
  }))
  if (!is.null(failed_starts)) tables$nls_failed_starts <- failed_starts
  tables$failures <- do.call(rbind, lapply(saved, function(z) {
    f <- z$bootstrap_failures
    if (!is.na(z$fit_failure)) f <- rbind(data.frame(draw = 0L, message = z$fit_failure), f)
    if (!nrow(f)) return(NULL)
    cbind(key = z$key, f)
  }))
  if (is.null(tables$failures)) tables$failures <- data.frame(key = character(), draw = integer(), message = character())
  if (!dir.exists(table_dir)) dir.create(table_dir, recursive = TRUE)
  for (name in names(tables)) write.csv(tables[[name]], file.path(table_dir, paste0(name, ".csv")), row.names = FALSE)
  expected <- length(manifest$args$n_values) * length(manifest$args$J_values) *
    length(manifest$args$dgp_values) * manifest$args$M_sim
  write.csv(data.frame(saved = length(files), expected = expected, complete = length(files) == expected,
    original_fit_failures = sum(!runtime$fit_converged), failed_bootstrap_fits = sum(runtime$failed_bootstrap_fits)),
    file.path(table_dir, "status.csv"), row.names = FALSE)
  invisible(tables)
}

if (sys.nframe() == 0) {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1]])))
  source(file.path(script_dir, "functions.R"))
  args <- parse_cli_args(list(output_name = "conference_production_20261008"))
  summarize_conference(file.path(script_dir, "results", args$output_name), file.path(script_dir, "tables", args$output_name))
}
