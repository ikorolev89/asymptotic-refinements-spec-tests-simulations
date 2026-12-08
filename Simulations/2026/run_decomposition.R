# H0-only five-way decomposition, defaulting to heteroskedastic NLS.
# Run from the repository root; outputs live under this script's directory.

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_decomposition.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "presets.R"))
source(file.path(script_dir, "make_decomposition_output.R"))

decomposition_defaults <- function() {
  list(n_values = c(100L, 400L), J_values = 0:3, model_types = "nls",
       heteroskedastic_values = TRUE, delta_het = 0.5,
       M_sim = 1000L, n_cores = 1L, seed = 42L, variance_estimator = "hc1",
       smoothing_grid = FALSE, make_plots = TRUE, alpha = 0.05,
       true_beta = NULL, null_calibration = "none",
       output_name = "decomposition_qr_v1", overwrite = FALSE)
}

parse_decomposition_args <- function(cli = commandArgs(trailingOnly = TRUE)) {
  defaults <- decomposition_defaults()
  args <- parse_cli_args(defaults, cli)
  # Preserve optional comma-separated grid overrides despite scalar defaults.
  for (key in c("model_types", "heteroskedastic_values")) {
    supplied <- cli[startsWith(cli, paste0(key, "="))]
    if (length(supplied)) {
      args[[key]] <- parse_vector(sub("^[^=]*=", "", tail(supplied, 1L)), defaults[[key]])
    }
  }
  if (!is.null(args$true_beta)) {
    args$true_beta <- as.numeric(strsplit(args$true_beta, ",", fixed = TRUE)[[1L]])
    if (!length(args$true_beta) || any(!is.finite(args$true_beta))) stop("true_beta must be comma-separated finite coefficients.")
  }
  args
}

decomposition_null_spec <- function(beta, calibration = "none") {
  if (!calibration %in% c("none", "mean_one", "variance_one")) stop("Unknown null_calibration.")
  if (is.null(beta)) {
    if (calibration != "none") stop("null_calibration requires true_beta.")
    beta <- 0
  }
  stopifnot(length(beta) > 0, all(is.finite(beta)))
  moments <- function(b) {
    f <- function(x) as.vector(exp(build_W(x, length(b) - 1L) %*% b))
    mu <- integrate(f, 0, 2, rel.tol = 1e-10)$value / 2
    variance <- integrate(function(x) (f(x) - mu)^2, 0, 2, rel.tol = 1e-10)$value / 2
    c(mean = mu, variance = variance)
  }
  requested <- beta
  original <- moments(beta)
  if (calibration == "mean_one") beta[1] <- beta[1] - log(original["mean"])
  if (calibration == "variance_one") {
    if (original["variance"] <= .Machine$double.eps) stop("Cannot variance-calibrate a constant null.")
    beta[1] <- beta[1] - .5 * log(original["variance"])
  }
  calibrated <- moments(beta)
  terms <- format(signif(beta, 6), trim = TRUE, scientific = FALSE)
  if (length(beta) > 1L) terms[-1] <- paste0(terms[-1], "*X", ifelse(seq_len(length(beta) - 1L) == 1L, "", paste0("^", seq_len(length(beta) - 1L))))
  label <- if (all(beta == 0)) "Mean = 1" else paste0("Mean = exp(", paste(terms, collapse = " + "), ")")
  label <- gsub(" + -", " - ", label, fixed = TRUE)
  list(requested_beta = requested, beta = unname(beta), calibration = calibration,
       mean = unname(calibrated["mean"]), variance = unname(calibrated["variance"]),
       error_variance = 1, population_R2 = unname(calibrated["variance"] / (1 + calibrated["variance"])),
       label = label)
}

run_decomposition_config <- function(config, overwrite = FALSE) {
  if (!is.null(config$true_beta)) {
    stopifnot(config$model_type == "nls", length(config$true_beta) > 0, all(is.finite(config$true_beta)))
    degree <- max(c(0L, which(config$true_beta != 0) - 1L))
    if (any(config$J_values < degree)) stop("Every fitted J must contain the true null polynomial.")
  }
  paths <- vapply(config$J_values, function(J) result_file(config, J), character(1))
  if (!overwrite && any(file.exists(paths))) {
    stop("Results already exist. Choose a new output_name or explicitly set overwrite=true.")
  }
  ensure_dir(results_dir(config))
  columns <- stat_column_names(TRUE)
  results <- list()
  for (J in config$J_values) {
    start <- proc.time()[["elapsed"]]
    # Same seed convention as the canonical runner, including its H0 draws.
    seeds <- as.integer(config$seed + 100000L * (J + 1L) + seq_len(config$M_sim))
    run_rep <- function(m) {
      tryCatch({
        set.seed(seeds[m])
        X <- runif(config$n, 0, 2)
        P <- bs(X, df = config$k_n, Boundary.knots = c(0, 2))
        data <- generate_data(config$n, X, "h0", 0, "normal", config$heteroskedastic, config$delta_het)
        true_mean <- NULL
        if (!is.null(config$true_beta)) {
          true_mean <- as.vector(exp(build_W(X, length(config$true_beta) - 1L) %*% config$true_beta))
          data$Y <- true_mean + data$eps
        }
        detail <- compute_all_tests(
          data$Y, X, data$eps, data$sigma2_vec, J, P, config$h_bw,
          config$kernel_type, config$model_type, config$heteroskedastic,
          include_true_M_route = TRUE, variance_estimator = config$variance_estimator,
          return_details = TRUE, true_mean = true_mean
        )
        if (!detail$converged) stop("NLS optimizer did not converge.")
        detail$components$replication <- m
        detail$components$seed <- seeds[m]
        detail$error <- NA_character_
        detail
      }, error = function(e) {
        list(stats = setNames(rep(NA_real_, length(columns)), columns),
             components = NULL, converged = FALSE, error = conditionMessage(e))
      })
    }
    if (config$n_cores > 1L && .Platform$OS.type != "windows") {
      draws <- parallel::mclapply(seq_len(config$M_sim), run_rep, mc.cores = config$n_cores,
                                  mc.preschedule = TRUE)
    } else {
      draws <- lapply(seq_len(config$M_sim), run_rep)
    }
    stats <- do.call(rbind, lapply(draws, `[[`, "stats"))
    components <- do.call(rbind, lapply(draws, `[[`, "components"))
    errors <- vapply(draws, `[[`, character(1), "error")
    failure_log <- data.frame(replication = which(!is.na(errors)), seed = seeds[!is.na(errors)],
                              message = errors[!is.na(errors)])
    result <- list(test_stats_h0 = stats, decomposition_components_h0 = components,
                   replication_seeds = seeds, failure_log = failure_log,
                   params = c(config, list(J = J, null_only = TRUE, decomposition_version = 2L)),
                   summary = list(failures_h0 = nrow(failure_log), nonfinite_share_h0 = mean(!is.finite(stats)),
                                  wall_elapsed_sec = proc.time()[["elapsed"]] - start))
    saveRDS(result, result_file(config, J))
    results[[as.character(J)]] <- result
    cat(sprintf("%s | %s | J=%d: %d draws, %d fit/errors, %.1f sec\n", config$scenario_name,
                config$model_type, J, config$M_sim, nrow(failure_log), proc.time()[["elapsed"]] - start))
    if (nrow(failure_log) == config$M_sim) {
      stop(sprintf("All replications failed; saved failure log in %s", result_file(config, J)))
    }
  }
  results
}

run_decomposition_main <- function() {
  args <- parse_decomposition_args()
  stopifnot(all(args$model_types %in% c("ols", "nls")), length(args$model_types) > 0,
            all(args$n_values >= 10), all(args$n_values == as.integer(args$n_values)),
            all(args$J_values >= 0), all(args$J_values == as.integer(args$J_values)),
            args$M_sim >= 2, args$M_sim == as.integer(args$M_sim),
            args$n_cores >= 1, args$alpha > 0, args$alpha < 1)
  args$variance_estimator <- normalize_variance_estimator(args$variance_estimator)
  if (!is.null(args$true_beta) && !identical(args$model_types, "nls")) stop("true_beta currently supports NLS nulls only.")
  null_spec <- decomposition_null_spec(args$true_beta, args$null_calibration)
  if (!is.null(args$true_beta)) {
    degree <- max(c(0L, which(null_spec$beta != 0) - 1L))
    if (any(args$J_values < degree)) stop("Every fitted J must contain the true null polynomial.")
    cat(sprintf("%s | calibration=%s | E[m]=%.6f, Var(m)=%.6f, Var(error)=1, population R2=%.6f\n",
                null_spec$label, null_spec$calibration, null_spec$mean, null_spec$variance, null_spec$population_R2))
  }
  configs <- list()
  for (n in args$n_values) {
    for (heteroskedastic in args$heteroskedastic_values) {
      for (smooth in stage_smoothing_params(n, args$smoothing_grid)) {
        for (model in args$model_types) {
          cfg <- make_stage_config(model, n, heteroskedastic, args$delta_het, args$J_values,
                                   args$M_sim, args$output_name, args$n_cores, gamma_val = 0, smooth = smooth)
          cfg$base_dir <- script_dir
          cfg$seed <- args$seed
          cfg$variance_estimator <- args$variance_estimator
          if (!is.null(args$true_beta)) cfg$true_beta <- null_spec$beta
          cfg$null_spec <- null_spec
          cfg$null_mean_label <- null_spec$label
          cfg$alpha <- args$alpha
          cfg$make_plots <- args$make_plots && identical(smooth$tuning_label, "tun_base")
          configs[[length(configs) + 1L]] <- cfg
        }
      }
    }
  }
  # Check the complete batch before any output is overwritten.
  paths <- unlist(lapply(configs, function(cfg) vapply(cfg$J_values, function(J) result_file(cfg, J), character(1))))
  if (anyDuplicated(paths)) stop("Duplicate simulation cells in the requested grid.")
  if (!args$overwrite && any(file.exists(paths))) {
    stop("Results already exist. Choose a new output_name or explicitly set overwrite=true.")
  }
  out_dir <- ensure_dir(file.path(script_dir, "tables", paste0(args$output_name, "_combined")))
  if (!args$overwrite && file.exists(file.path(out_dir, "manifest.rds"))) stop("Run manifest already exists; choose a fresh output_name.")
  saveRDS(list(args = args, null_spec = null_spec, started_at = Sys.time(), nls_solver_spec = nls_solver_spec(),
               R_version = R.version.string, RNG_kind = RNGkind()), file.path(out_dir, "manifest.rds"))
  combined <- list()
  runtimes <- list()
  for (cfg in configs) {
    results <- run_decomposition_config(cfg, overwrite = args$overwrite)
    combined[[length(combined) + 1L]] <- write_decomposition_output(results, cfg)
    for (result in results) runtimes[[length(runtimes) + 1L]] <- data.frame(
      model_type = cfg$model_type, n = cfg$n, J = result$params$J, replications = cfg$M_sim,
      fit_errors = result$summary$failures_h0, elapsed_seconds = result$summary$wall_elapsed_sec,
      n_cores = cfg$n_cores)
  }
  write.csv(do.call(rbind, runtimes), file.path(out_dir, "decomposition_runtime.csv"), row.names = FALSE)
  for (name in names(combined[[1L]])) {
    write.csv(do.call(rbind, lapply(combined, `[[`, name)),
              file.path(out_dir, paste0("decomposition_", name, ".csv")), row.names = FALSE)
  }
  cat(sprintf("Combined tables: %s\n", out_dir))
}

if (sys.nframe() == 0) run_decomposition_main()
