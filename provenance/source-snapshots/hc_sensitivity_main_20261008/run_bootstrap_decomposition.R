# Null-only bootstrap decomposition for heteroskedastic NLS.
# Source the established DGP, fitting, HC, multiplier, and full-bootstrap code.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_bootstrap_decomposition.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "run_bootstrap_unified.R"))

bootstrap_decomposition_labels <- function() {
  c(fixed = "Fixed normalization", variance = "Re-estimated variance",
    full = "Full NLS re-estimation")
}

bootstrap_decomposition_defaults <- function() {
  list(n_values = c(100L, 400L), J_values = 0:3, M_sim = 500L, B = 299L,
       n_cores = 1L, seed = 42L, delta_het = 0.5, alpha = 0.05,
       multiplier_type = "rademacher", variance_estimator = "hc1",
       full_sources = NULL, output_name = "bootstrap_decomposition",
       make_plots = TRUE, save_draws = FALSE, overwrite = FALSE, resume = FALSE)
}

# Each row is one bootstrap sample. Crucially, residuals have already been
# projected: squaring unprojected Rademacher draws would freeze the HC inputs.
bootstrap_HC_variances <- function(residuals, M_proj, variance_estimator) {
  ve <- normalize_variance_estimator(variance_estimator)
  v <- residuals^2
  if (ve == "hc1") v <- v * ncol(v) / sum(diag(M_proj))
  if (ve == "hc2") {
    v <- sweep(v, 2L, pmax(diag(M_proj), .Machine$double.eps), "/")
  }
  if (ve == "hc3") {
    v <- sweep(v, 2L, pmax(diag(M_proj), .Machine$double.eps)^2, "/")
  }
  v
}

fixed_projection_bootstrap <- function(fit, H_list, multipliers, variance_estimator) {
  start <- timer_now()
  U <- sweep(multipliers, 2L, sqrt(fit$Sigma_hat_vec), "*")
  A_list <- lapply(H_list, function(H) fit$M_proj %*% H %*% fit$M_proj)
  q <- vapply(A_list, function(A) rowSums((U %*% A) * U), numeric(nrow(U)))
  mu <- vapply(A_list, function(A) sum(diag(A) * fit$Sigma_hat_vec), numeric(1))
  scale <- vapply(A_list, function(A) {
    weighted <- sweep(A, 2L, fit$Sigma_hat_vec, "*")
    sqrt(2 * sum(weighted * t(weighted)))
  }, numeric(1))
  fixed <- sweep(sweep(q, 2L, mu, "-"), 2L, scale, "/")
  fixed_elapsed <- elapsed_since(start)

  start <- timer_now()
  residuals <- U %*% t(fit$M_proj)
  v <- bootstrap_HC_variances(residuals, fit$M_proj, variance_estimator)
  mu_star <- vapply(A_list, function(A) as.vector(v %*% diag(A)), numeric(nrow(U)))
  scale_star <- vapply(A_list, function(A) {
    # tr((A diag(v_b))^2) = v_b' (A * A') v_b, evaluated for all draws.
    sqrt(2 * rowSums((v %*% (A * t(A))) * v))
  }, numeric(nrow(U)))
  variance <- (q - mu_star) / scale_star
  increment <- elapsed_since(start)
  list(fixed = fixed, variance = variance, quadratic_form = q,
       fixed_center = mu, fixed_scale = scale,
       variance_center = mu_star, variance_scale = scale_star,
       fixed_elapsed_sec = fixed_elapsed,
       variance_increment_sec = increment,
       variance_total_elapsed_sec = fixed_elapsed + increment)
}

bootstrap_complete_summary <- function(t, observed, B, alpha) {
  valid <- is.finite(t)
  complete <- length(t) == B && all(valid) && is.finite(observed)
  if (!complete) {
    return(list(pvalue = NA_real_, critical_value = NA_real_, reject = NA,
                mean = NA_real_, sd = NA_real_, valid_draws = sum(valid)))
  }
  p <- mean(t >= observed)
  list(pvalue = p, critical_value = unname(quantile(t, 1 - alpha, type = 1)),
       reject = p <= alpha, mean = mean(t), sd = sd(t), valid_draws = B)
}

assert_bootstrap_replay <- function(rows, saved, tolerance = 1e-6) {
  fixed <- rows[rows$variant_key == "fixed", ]
  saved <- saved[match(fixed$test_key, saved$test_key), ]
  checks <- c(statistic = max(abs(fixed$observed_stat - saved$stat_corr)),
              pvalue = max(abs(fixed$pvalue - saved$fast_pvalue_corr)),
              critical_value = max(abs(fixed$critical_value - saved$fast_crit_corr)),
              mean = max(abs(fixed$bootstrap_mean - saved$fast_mean_corr)),
              sd = max(abs(fixed$bootstrap_sd - saved$fast_sd_corr)))
  # CSV round trips and linear-algebra implementations can change critical
  # values below 1e-6 in high-J fits (also reproduced by the legacy runner).
  # Tail counts must still
  # match exactly (apart from decimal serialization of the same fraction).
  if (any(!is.finite(checks)) || any(checks > tolerance) || checks["pvalue"] > 1e-12) {
    stop(sprintf("Saved-run replay mismatch at n=%d, J=%d, seed=%d: %s",
                 fixed$n[1], fixed$J[1], fixed$rep_seed[1],
                 paste(names(checks), signif(checks, 4), collapse = "; ")))
  }
  checks
}

run_bootstrap_decomposition_rep <- function(rep_seed, n, J, args, saved = NULL,
                                             model_type = "nls") {
  rep_start <- timer_now()
  set.seed(rep_seed)
  smooth <- baseline_smoothing_params(n)
  X <- runif(n, 0, 2)
  P <- bs(X, df = smooth$k_n, Boundary.knots = c(0, 2))
  H_list <- build_H_list(X, P, smooth$h_bw, "gaussian")
  data <- generate_scenario_data(n, X, "h0", 0, TRUE, args$delta_het, "paper")
  fit <- tryCatch(fit_model_once(data$Y, X, J, model_type, args$variance_estimator),
                  error = function(e) list(converged = FALSE, message = conditionMessage(e)))
  setup_elapsed <- elapsed_since(rep_start)
  fit_ok <- isTRUE(fit$converged)
  labels <- bootstrap_decomposition_labels()
  meta <- data.frame(n = n, J = J, model_type = model_type, dgp = "h0",
                     heteroskedastic = TRUE, delta_het = args$delta_het,
                     k_n = smooth$k_n, h_bw = smooth$h_bw, rep_seed = rep_seed,
                     multiplier_type = args$multiplier_type,
                     variance_estimator = args$variance_estimator, B = args$B,
                     alpha = args$alpha, fit_converged = fit_ok)
  if (!fit_ok) {
    if (!is.null(saved)) stop("Original fit failed while replaying a saved run.")
    grid <- expand.grid(test_key = names(H_list), variant_key = names(labels),
                        stringsAsFactors = FALSE)
    rows <- cbind(meta[rep(1L, nrow(grid)), ], grid)
    rows$variant <- unname(labels[rows$variant_key])
    for (key in c("observed_stat", "pvalue", "critical_value", "bootstrap_mean", "bootstrap_sd")) rows[[key]] <- NA_real_
    rows$reject <- NA
    rows$valid_draws <- 0L
    rows$full_reused <- !is.null(saved)
    return(list(rows = rows, runtime = data.frame(n = n, J = J, rep_seed = rep_seed,
      setup_elapsed_sec = setup_elapsed, fixed_elapsed_sec = NA_real_,
      variance_increment_sec = NA_real_, variance_total_elapsed_sec = NA_real_,
      full_elapsed_sec = NA_real_, full_reused = FALSE,
      replay_max_error = NA_real_, rep_elapsed_sec = elapsed_since(rep_start)),
      failure = if (is.null(fit$message)) "NLS optimizer did not converge" else fit$message))
  }
  multipliers <- draw_bootstrap_multipliers(args$B, n, args$multiplier_type)
  fixed <- fixed_projection_bootstrap(fit, H_list, multipliers, args$variance_estimator)
  full <- NULL
  if (is.null(saved)) {
    start <- timer_now()
    full <- full_corrected_bootstrap_matrix(X, J, model_type, TRUE, H_list,
      fit$fitted, fit$Sigma_hat_vec, multipliers, args$variance_estimator)
    full_elapsed <- elapsed_since(start)
  } else {
    saved <- saved[saved$rep_seed == rep_seed, ]
    stopifnot(nrow(saved) == length(H_list), !anyDuplicated(saved$test_key))
    full_elapsed <- saved$full_boot_elapsed_sec[1]
  }
  rows <- list()
  for (test in names(H_list)) {
    H <- H_list[[test]]
    A <- fit$M_proj %*% H %*% fit$M_proj
    q_obs <- as.numeric(crossprod(fit$residuals, H %*% fit$residuals))
    observed <- compute_test_stat_het(q_obs, A, fit$Sigma_hat_vec)
    for (variant in names(labels)) {
      if (variant == "full" && !is.null(saved)) {
        s <- saved[saved$test_key == test, ]
        complete <- s$full_valid_draws == args$B
        value <- list(pvalue = if (complete) s$full_pvalue_corr else NA_real_,
                      critical_value = if (complete) s$full_crit_corr else NA_real_,
                      reject = if (complete) s$full_pvalue_corr <= args$alpha else NA,
                      mean = NA_real_, sd = NA_real_, valid_draws = s$full_valid_draws)
      } else {
        t <- if (variant == "full") full[, test] else fixed[[variant]][, test]
        value <- bootstrap_complete_summary(t, observed, args$B, args$alpha)
      }
      rows[[length(rows) + 1L]] <- cbind(meta, data.frame(test_key = test,
        variant_key = variant, variant = unname(labels[variant]), observed_stat = observed,
        pvalue = value$pvalue, critical_value = value$critical_value, reject = value$reject,
        bootstrap_mean = value$mean, bootstrap_sd = value$sd,
        valid_draws = value$valid_draws, full_reused = !is.null(saved)))
    }
  }
  rows <- do.call(rbind, rows)
  replay_error <- if (is.null(saved)) NA_real_ else max(assert_bootstrap_replay(rows, saved))
  runtime <- data.frame(n = n, J = J, rep_seed = rep_seed,
    setup_elapsed_sec = setup_elapsed, fixed_elapsed_sec = fixed$fixed_elapsed_sec,
    variance_increment_sec = fixed$variance_increment_sec,
    variance_total_elapsed_sec = fixed$variance_total_elapsed_sec,
    full_elapsed_sec = full_elapsed, full_reused = !is.null(saved),
    replay_max_error = replay_error, rep_elapsed_sec = elapsed_since(rep_start))
  list(rows = rows, runtime = runtime, failure = NA_character_,
       draws = if (isTRUE(args$save_draws)) list(fixed = fixed, full = full) else NULL)
}

read_bootstrap_full_sources <- function(args) {
  if (is.null(args$full_sources) || !nzchar(args$full_sources)) return(NULL)
  if (args$alpha != .05) stop("Legacy critical values were saved at alpha=.05; use a fresh run for another alpha.")
  paths <- strsplit(args$full_sources, ",", fixed = TRUE)[[1L]]
  sources <- lapply(paths, function(path) {
    df <- read.csv(path, stringsAsFactors = FALSE)
    df$source_file <- normalizePath(path)
    df
  })
  data <- do.call(rbind, sources)
  needed <- c("n", "J", "model_type", "dgp", "heteroskedastic", "delta_het",
              "tuning_label", "k_n", "h_bw", "rep_seed", "test_key", "converged",
              "multiplier_type", "variance_estimator", "stat_corr", "fast_pvalue_corr",
              "fast_crit_corr", "fast_mean_corr", "fast_sd_corr", "full_pvalue_corr",
              "full_crit_corr", "full_valid_draws", "full_boot_elapsed_sec")
  if (length(setdiff(needed, names(data)))) stop("Saved full-bootstrap file lacks required columns.")
  keep <- with(data, n %in% args$n_values & J %in% args$J_values & dgp == "h0" &
    model_type == "nls" & heteroskedastic & delta_het == args$delta_het &
    tuning_label == "tun_base" & multiplier_type == args$multiplier_type &
    variance_estimator == args$variance_estimator)
  data <- data[keep, ]
  for (n in args$n_values) for (J in args$J_values) {
    seeds <- make_rep_seeds(args$seed, J, args$M_sim, "h0", "paper")
    cell <- data[data$n == n & data$J == J & data$rep_seed %in% seeds, ]
    expected <- expand.grid(rep_seed = seeds, test_key = names(test_label_map()))
    keys <- paste(cell$rep_seed, cell$test_key)
    smooth <- baseline_smoothing_params(n)
    if (nrow(cell) != nrow(expected) || anyDuplicated(keys) ||
        !setequal(keys, paste(expected$rep_seed, expected$test_key)) ||
        !all(cell$converged) || !all(cell$k_n == smooth$k_n) ||
        !all(abs(cell$h_bw - smooth$h_bw) < 1e-12) ||
        any(!is.finite(cell$full_valid_draws)) || max(cell$full_valid_draws) != args$B) {
      stop(sprintf("Saved results do not match requested complete grid at n=%d, J=%d.", n, J))
    }
  }
  data
}

run_bootstrap_decomposition <- function(args, base_dir = script_dir) {
  for (key in c("n_values", "J_values", "M_sim", "B", "n_cores", "seed")) {
    x <- args[[key]]
    if (!length(x) || any(!is.finite(x)) || any(x != as.integer(x))) stop(paste("Invalid integer argument:", key))
  }
  stopifnot(all(args$n_values >= 10), all(args$J_values >= 0),
            max(args$J_values) + 2 < min(args$n_values), args$M_sim >= 2,
            args$B >= 19, args$n_cores >= 1, args$alpha > 0, args$alpha < 1,
            !anyDuplicated(args$n_values), !anyDuplicated(args$J_values),
            grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", args$output_name))
  args$variance_estimator <- normalize_variance_estimator(args$variance_estimator)
  args$multiplier_type <- normalize_multiplier_types(args$multiplier_type)
  if (length(args$multiplier_type) != 1L) stop("Use one multiplier distribution per decomposition run.")
  dirs <- file.path(base_dir, c("results", "tables", "figures"), args$output_name)
  if (isTRUE(args$overwrite) && isTRUE(args$resume)) stop("Choose either resume or overwrite.")
  if (!isTRUE(args$overwrite) && !isTRUE(args$resume) && any(dir.exists(dirs))) {
    stop("Output already exists; choose a fresh output_name or set overwrite=true.")
  }
  saved <- read_bootstrap_full_sources(args)
  invisible(lapply(dirs, ensure_dir))
  provenance <- if (is.null(saved)) NULL else {
    paths <- unique(saved$source_file)
    data.frame(path = paths, md5 = unname(tools::md5sum(paths)))
  }
  manifest_path <- file.path(dirs[1], "manifest.rds")
  previous_progress <- NULL
  if (isTRUE(args$resume)) {
    if (!file.exists(manifest_path)) stop("No manifest to resume.")
    manifest <- readRDS(manifest_path)
    scientific_args <- c("n_values", "J_values", "M_sim", "B", "seed", "delta_het",
                         "alpha", "multiplier_type", "variance_estimator", "save_draws")
    if (!identical(manifest$args[scientific_args], args[scientific_args]) ||
        !identical(manifest$full_sources, provenance)) stop("Resume parameters or source hashes differ.")
    previous_progress <- read.csv(file.path(dirs[2], "bootstrap_decomposition_progress.csv"))
    manifest$resumed_at <- Sys.time()
  } else {
    manifest <- list(args = args, full_sources = provenance, R_version = R.version.string,
                     RNG_kind = RNGkind(), started_at = Sys.time())
  }
  manifest$replay_numeric_tolerance <- 1e-6
  manifest$replay_pvalue_tolerance <- 1e-12
  saveRDS(manifest, manifest_path)
  all_rows <- runtimes <- cells <- list()
  for (n in args$n_values) for (J in args$J_values) {
    start <- timer_now()
    seeds <- make_rep_seeds(args$seed, J, args$M_sim, "h0", "paper")
    key <- sprintf("n%d_J%d", n, J)
    checkpoint <- file.path(dirs[1], paste0(key, ".rds"))
    if (isTRUE(args$resume) && file.exists(checkpoint)) {
      cached <- readRDS(checkpoint)
      progress <- previous_progress[previous_progress$n == n & previous_progress$J == J, ]
      if (nrow(progress) != 1L || nrow(cached$rows) != args$M_sim * 9L ||
          !setequal(cached$runtime$rep_seed, seeds)) stop("Incomplete cached cell; rerun with overwrite=true.")
      all_rows[[key]] <- cached$rows
      runtimes[[key]] <- cached$runtime
      cells[[key]] <- progress
      cat(sprintf("Using completed checkpoint n=%d J=%d\n", n, J))
      next
    }
    saved_cell <- if (is.null(saved)) NULL else saved[saved$n == n & saved$J == J, ]
    run_one <- function(seed) run_bootstrap_decomposition_rep(seed, n, J, args, saved_cell)
    cat(sprintf("n=%d J=%d: M=%d B=%d, full=%s ...\n", n, J, args$M_sim, args$B,
                if (is.null(saved)) "fresh" else "verified replay"))
    flush.console()
    reps <- if (args$n_cores > 1L && .Platform$OS.type != "windows") {
      parallel::mclapply(seeds, run_one, mc.cores = args$n_cores, mc.preschedule = TRUE)
    } else lapply(seeds, run_one)
    errors <- vapply(reps, inherits, logical(1), "try-error")
    if (any(errors)) stop(paste("Replication failed:", reps[[which(errors)[1L]]]))
    cell_rows <- do.call(rbind, lapply(reps, `[[`, "rows"))
    runtime <- do.call(rbind, lapply(reps, `[[`, "runtime"))
    failures <- vapply(reps, `[[`, character(1), "failure")
    result <- list(rows = cell_rows, runtime = runtime, params = args,
                   failure_log = data.frame(rep_seed = seeds[!is.na(failures)], message = failures[!is.na(failures)]),
                   draws = if (args$save_draws) lapply(reps, `[[`, "draws") else NULL)
    saveRDS(result, checkpoint)
    all_rows[[key]] <- cell_rows
    runtimes[[key]] <- runtime
    cells[[key]] <- data.frame(n = n, J = J, replications = args$M_sim, B = args$B,
                               full_reused = !is.null(saved), wall_elapsed_sec = elapsed_since(start),
                               fit_failures = sum(!is.na(failures)),
                               incomplete_rows = sum(cell_rows$valid_draws != args$B))
    write.csv(do.call(rbind, all_rows), file.path(dirs[2], "bootstrap_decomposition_replications.csv"), row.names = FALSE)
    write.csv(do.call(rbind, runtimes), file.path(dirs[2], "bootstrap_decomposition_runtime.csv"), row.names = FALSE)
    write.csv(do.call(rbind, cells), file.path(dirs[2], "bootstrap_decomposition_progress.csv"), row.names = FALSE)
    cat(sprintf("  saved in %.1f sec; %d incomplete rows\n", elapsed_since(start), sum(cell_rows$valid_draws != args$B)))
    flush.console()
    if (all(!is.na(failures))) stop("All original fits failed; failure log saved.")
  }
  rows <- do.call(rbind, all_rows)
  write_bootstrap_decomposition_output(rows, dirs[2], dirs[3], args$make_plots)
  invisible(list(rows = rows, runtime = do.call(rbind, runtimes), progress = do.call(rbind, cells)))
}

if (sys.nframe() == 0) {
  source(file.path(script_dir, "make_bootstrap_decomposition_output.R"))
  args <- parse_cli_args(bootstrap_decomposition_defaults())
  run_bootstrap_decomposition(args)
}
