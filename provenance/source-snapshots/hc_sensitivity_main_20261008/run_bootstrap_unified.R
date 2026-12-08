# run_bootstrap_unified.R
# Unified normal/fast-bootstrap/full-bootstrap simulation runner.
#
# Main use:
# - compare conventional normal, corrected normal, and fast corrected
#   bootstrap on the same Monte Carlo draws
# - optionally add full corrected bootstrap for the NLS heteroskedastic
#   hard case

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_bootstrap_unified.R"
script_dir <- dirname(normalizePath(script_path))

source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "presets.R"))

timer_now <- function() {
  unname(proc.time()[["elapsed"]])
}

elapsed_since <- function(start_time) {
  timer_now() - start_time
}

bootstrap_unified_defaults <- function() {
  list(
    n_values = c(100L, 400L),
    J_values = 0:3,
    model_types = c("ols", "nls"),
    heteroskedastic_values = c(FALSE, TRUE),
    dgp_values = c("h0", "h1"),
    smoothing_grid = FALSE,
    M_sim = 500L,
    B_fast = 399L,
    B_full = 99L,
    include_full_bootstrap = FALSE,
    alpha = 0.05,
    seed = 42L,
    seed_scheme = "paper",
    n_cores = 1L,
    delta_het = 0.5,
    gamma_val = 0.3,
    kernel_type = "gaussian",
    multiplier_type = "rademacher",
    variance_estimator = "hc0",
    output_name = NULL
  )
}

normalize_variance_estimators <- function(variance_estimator) {
  pieces <- unlist(strsplit(as.character(variance_estimator), ",", fixed = TRUE),
                   use.names = FALSE)
  pieces <- trimws(tolower(pieces))
  pieces <- pieces[nzchar(pieces)]
  pieces <- unique(pieces)
  allowed <- c("hc0", "hc1", "hc2", "hc3")
  bad <- setdiff(pieces, allowed)
  if (length(bad)) {
    stop(sprintf(
      "Unsupported variance_estimator value(s): %s. Use hc0, hc1, hc2, hc3, or a comma-separated combination.",
      paste(bad, collapse = ", ")
    ))
  }
  if (!length(pieces)) {
    stop("At least one variance_estimator must be supplied.")
  }
  pieces
}

adjust_fit_variance <- function(fit, variance_estimator) {
  variance_estimator <- normalize_variance_estimators(variance_estimator)
  if (length(variance_estimator) != 1L) {
    stop("adjust_fit_variance() expects exactly one variance estimator.")
  }

  eps2 <- fit$residuals^2
  if (identical(variance_estimator, "hc0")) {
    sigma2_vec <- eps2
  } else if (identical(variance_estimator, "hc1")) {
    n <- length(fit$residuals)
    residual_df <- sum(diag(fit$M_proj))
    sigma2_vec <- eps2 * n / residual_df
  } else if (identical(variance_estimator, "hc2")) {
    residual_leverage <- pmax(diag(fit$M_proj), .Machine$double.eps)
    sigma2_vec <- eps2 / residual_leverage
  } else if (identical(variance_estimator, "hc3")) {
    residual_leverage <- pmax(diag(fit$M_proj), .Machine$double.eps)
    sigma2_vec <- eps2 / residual_leverage^2
  } else {
    stop(sprintf("Unsupported variance_estimator '%s'.", variance_estimator))
  }

  fit$sigma2_hat <- mean(sigma2_vec)
  fit$Sigma_hat_vec <- sigma2_vec
  fit$variance_estimator <- variance_estimator
  fit
}

fit_model_once <- function(Y, X, J, model_type, variance_estimator = "hc0",
                           nls_basis = NULL, nls_start_phi = NULL) {
  if (identical(model_type, "ols")) {
    fit <- fit_ols(Y, X, J)
    fit$M_proj <- fit$M_W
    fit$fitted <- as.vector(Y - fit$residuals)
    fit$converged <- TRUE
    return(adjust_fit_variance(fit, variance_estimator))
  }

  if (identical(model_type, "nls")) {
    fit <- fit_nls_model(Y, X, J, basis = nls_basis, start_phi = nls_start_phi)
    if (!isTRUE(fit$converged)) return(fit)
    fit$M_proj <- fit$M_F_hat
    return(adjust_fit_variance(fit, variance_estimator))
  }

  stop(sprintf("Unsupported model_type '%s'.", model_type))
}

compute_feasible_stat <- function(q_form, mat, sigma2_hat, sigma2_hat_vec,
                                  heteroskedastic) {
  if (isTRUE(heteroskedastic)) {
    compute_test_stat_het(q_form, mat, sigma2_hat_vec)
  } else {
    compute_test_stat_hom(q_form, sigma2_hat, mat)
  }
}

draw_bootstrap_multipliers <- function(B, n, multiplier_type) {
  if (identical(multiplier_type, "rademacher")) {
    return(matrix(sample(c(-1, 1), n * B, replace = TRUE), nrow = B))
  }
  if (identical(multiplier_type, "gaussian")) {
    return(matrix(rnorm(n * B), nrow = B))
  }
  stop(sprintf(
    "Unsupported multiplier_type '%s'. Use 'rademacher' or 'gaussian'.",
    multiplier_type
  ))
}

normalize_multiplier_types <- function(multiplier_type) {
  pieces <- unlist(strsplit(as.character(multiplier_type), ",", fixed = TRUE),
                   use.names = FALSE)
  pieces <- trimws(pieces)
  pieces <- pieces[nzchar(pieces)]
  pieces <- unique(pieces)
  allowed <- c("rademacher", "gaussian")
  bad <- setdiff(pieces, allowed)
  if (length(bad)) {
    stop(sprintf(
      "Unsupported multiplier_type value(s): %s. Use rademacher, gaussian, or both.",
      paste(bad, collapse = ", ")
    ))
  }
  if (!length(pieces)) {
    stop("At least one multiplier_type must be supplied.")
  }
  pieces
}

fast_corrected_bootstrap <- function(eps_hat, H, M_proj, sigma2_hat,
                                     sigma2_hat_vec, heteroskedastic,
                                     multipliers, alpha) {
  M_corr <- M_proj %*% H %*% M_proj
  q_obs <- as.numeric(crossprod(eps_hat, H %*% eps_hat))
  t_obs <- compute_feasible_stat(
    q_obs, M_corr, sigma2_hat, sigma2_hat_vec, heteroskedastic
  )

  if (isTRUE(heteroskedastic)) {
    eps_star <- sweep(multipliers, 2, sqrt(sigma2_hat_vec), "*")
    q_star <- rowSums((eps_star %*% M_corr) * eps_star)
    center <- sum(diag(M_corr) * sigma2_hat_vec)
    scale_mat <- sweep(M_corr, 2, sigma2_hat_vec, "*")
    scale <- sqrt(2 * sum(scale_mat * t(scale_mat)))
    t_boot <- (q_star - center) / scale
  } else {
    eps_star <- sqrt(sigma2_hat) * multipliers
    q_star <- rowSums((eps_star %*% M_corr) * eps_star)
    center <- sum(diag(M_corr))
    scale <- sqrt(2 * sum(M_corr^2))
    t_boot <- (q_star / sigma2_hat - center) / scale
  }

  boot_pvalue <- mean(t_boot >= t_obs)

  list(
    pvalue = boot_pvalue,
    reject = boot_pvalue <= alpha,
    crit = as.numeric(quantile(t_boot, probs = 1 - alpha, type = 1)),
    mean = mean(t_boot),
    sd = sd(t_boot)
  )
}

full_corrected_bootstrap_matrix <- function(X, J, model_type, heteroskedastic,
                                            H_list, fitted, sigma2_hat_vec,
                                            multipliers, variance_estimator) {
  test_keys <- names(H_list)
  t_mat <- matrix(NA_real_, nrow = nrow(multipliers), ncol = length(test_keys))
  colnames(t_mat) <- test_keys
  nls_basis <- if (model_type == "nls") build_nls_basis(X, J) else NULL
  start_phi <- if (model_type == "nls") nls_bootstrap_start(fitted, nls_basis) else NULL

  for (b in seq_len(nrow(multipliers))) {
    Y_star <- fitted + multipliers[b, ] * sqrt(sigma2_hat_vec)
    fit_star <- tryCatch(
      fit_model_once(Y_star, X, J, model_type, variance_estimator,
                     nls_basis = nls_basis, nls_start_phi = start_phi),
      error = function(e) NULL
    )
    if (is.null(fit_star) || !isTRUE(fit_star$converged)) {
      next
    }

    eps_star_hat <- fit_star$residuals
    for (test_key in test_keys) {
      H <- H_list[[test_key]]
      M_corr_star <- fit_star$M_proj %*% H %*% fit_star$M_proj
      q_star <- as.numeric(crossprod(eps_star_hat, H %*% eps_star_hat))
      t_mat[b, test_key] <- compute_feasible_stat(
        q_star, M_corr_star, fit_star$sigma2_hat, fit_star$Sigma_hat_vec,
        heteroskedastic
      )
    }
  }

  t_mat
}

make_rep_seeds <- function(seed, J, M_sim, dgp, seed_scheme) {
  if (identical(seed_scheme, "paper")) {
    return(as.integer(seed + 100000L * as.integer(J + 1L) + seq_len(M_sim)))
  }
  if (identical(seed_scheme, "cell")) {
    dgp_offset <- ifelse(identical(dgp, "h1"), 50000000L, 0L)
    return(as.integer(seed + dgp_offset + 100000L * as.integer(J + 1L) + seq_len(M_sim)))
  }
  stop(sprintf("Unsupported seed_scheme '%s'.", seed_scheme))
}

generate_scenario_data <- function(n, X, dgp, gamma_val, heteroskedastic,
                                   delta_het, seed_scheme) {
  if (identical(seed_scheme, "paper") && identical(dgp, "h1")) {
    generate_data(
      n, X, "h0", gamma_val, "normal", heteroskedastic, delta_het
    )
  }

  generate_data(
    n, X, dgp, gamma_val, "normal", heteroskedastic, delta_het
  )
}

run_unified_replication <- function(rep_seed, n, J, smooth, model_type,
                                    heteroskedastic, dgp, M_sim, B_fast,
                                    B_full, include_full_bootstrap, alpha,
                                    delta_het, gamma_val, kernel_type,
                                    seed_scheme, multiplier_type,
                                    variance_estimator) {
  rep_start <- timer_now()
  set.seed(rep_seed)

  setup_start <- timer_now()
  X <- runif(n, 0, 2)
  P <- bs(X, df = smooth$k_n, Boundary.knots = c(0, 2))
  H_list <- build_H_list(X, P, smooth$h_bw, kernel_type)
  data <- generate_scenario_data(
    n, X, dgp, gamma_val, heteroskedastic, delta_het, seed_scheme
  )
  setup_elapsed_sec <- elapsed_since(setup_start)

  fit_start <- timer_now()
  fit <- tryCatch(
    fit_model_once(data$Y, X, J, model_type),
    error = function(e) NULL
  )
  fit_elapsed_sec <- elapsed_since(fit_start)

  multiplier_types <- normalize_multiplier_types(multiplier_type)
  variance_estimators <- normalize_variance_estimators(variance_estimator)

  base_row_common <- data.frame(
    dgp = dgp,
    n = n,
    J = J,
    model_type = model_type,
    heteroskedastic = heteroskedastic,
    delta_het = ifelse(heteroskedastic, delta_het, 0),
    tuning_label = smooth$tuning_label,
    k_label = smooth$k_label,
    h_label = smooth$h_label,
    k_n = smooth$k_n,
    h_bw = smooth$h_bw,
    rep_seed = rep_seed,
    stringsAsFactors = FALSE
  )

  if (is.null(fit) || !isTRUE(fit$converged)) {
    out <- do.call(rbind, lapply(multiplier_types, function(mt) {
      do.call(rbind, lapply(variance_estimators, function(ve) {
        base_row <- cbind(
          base_row_common,
          data.frame(
            multiplier_type = mt,
            variance_estimator = ve,
            stringsAsFactors = FALSE
          )
        )
        do.call(rbind, lapply(names(H_list), function(test_key) {
          cbind(base_row, data.frame(
            test_key = test_key,
            converged = FALSE,
            stat_conv = NA_real_,
            stat_corr = NA_real_,
            reject_conv_normal = NA,
            reject_corr_normal = NA,
            fast_pvalue_corr = NA_real_,
            reject_fast_corr = NA,
            fast_crit_corr = NA_real_,
            fast_mean_corr = NA_real_,
            fast_sd_corr = NA_real_,
            full_pvalue_corr = NA_real_,
            reject_full_corr = NA,
            full_crit_corr = NA_real_,
            full_valid_draws = NA_integer_,
            setup_elapsed_sec = setup_elapsed_sec,
            fit_elapsed_sec = fit_elapsed_sec,
            fast_boot_elapsed_sec = NA_real_,
            fast_boot_all_tests_elapsed_sec = NA_real_,
            full_boot_elapsed_sec = NA_real_,
            rep_elapsed_sec = elapsed_since(rep_start),
            stringsAsFactors = FALSE
          ))
        }))
      }))
    }))
    return(out)
  }

  run_full <- isTRUE(include_full_bootstrap) &&
    identical(model_type, "nls") &&
    isTRUE(heteroskedastic)

  rows <- list()
  for (mt in multiplier_types) {
    multipliers_fast <- draw_bootstrap_multipliers(B_fast, n, mt)
    for (ve in variance_estimators) {
      fit_ve <- adjust_fit_variance(fit, ve)
      base_row <- cbind(
        base_row_common,
        data.frame(
          multiplier_type = mt,
          variance_estimator = ve,
          stringsAsFactors = FALSE
        )
      )

      test_cache <- lapply(names(H_list), function(test_key) {
        H <- H_list[[test_key]]
        M_corr <- fit_ve$M_proj %*% H %*% fit_ve$M_proj
        q_obs <- as.numeric(crossprod(fit_ve$residuals, H %*% fit_ve$residuals))
        stat_conv <- compute_feasible_stat(
          q_obs, H, fit_ve$sigma2_hat, fit_ve$Sigma_hat_vec, heteroskedastic
        )
        stat_corr <- compute_feasible_stat(
          q_obs, M_corr, fit_ve$sigma2_hat, fit_ve$Sigma_hat_vec, heteroskedastic
        )
        list(
          test_key = test_key,
          H = H,
          stat_conv = stat_conv,
          stat_corr = stat_corr
        )
      })

      full_t_mat <- NULL
      full_boot_elapsed_sec <- NA_real_
      if (run_full) {
        if (B_full <= B_fast) {
          multipliers_full <- multipliers_fast[seq_len(B_full), , drop = FALSE]
        } else {
          multipliers_full <- draw_bootstrap_multipliers(B_full, n, mt)
        }
        full_boot_start <- timer_now()
        full_t_mat <- full_corrected_bootstrap_matrix(
          X = X,
          J = J,
          model_type = model_type,
          heteroskedastic = heteroskedastic,
          H_list = H_list,
          fitted = fit_ve$fitted,
          sigma2_hat_vec = fit_ve$Sigma_hat_vec,
          multipliers = multipliers_full,
          variance_estimator = ve
        )
        full_boot_elapsed_sec <- elapsed_since(full_boot_start)
      }

      fast_boot_all_tests_elapsed_sec <- 0
      multiplier_rows <- lapply(test_cache, function(test_info) {
        test_key <- test_info$test_key

        fast_boot_start <- timer_now()
        fast <- fast_corrected_bootstrap(
          eps_hat = fit_ve$residuals,
          H = test_info$H,
          M_proj = fit_ve$M_proj,
          sigma2_hat = fit_ve$sigma2_hat,
          sigma2_hat_vec = fit_ve$Sigma_hat_vec,
          heteroskedastic = heteroskedastic,
          multipliers = multipliers_fast,
          alpha = alpha
        )
        fast_boot_elapsed_sec <- elapsed_since(fast_boot_start)
        fast_boot_all_tests_elapsed_sec <<-
          fast_boot_all_tests_elapsed_sec + fast_boot_elapsed_sec

        full_pvalue <- NA_real_
        full_reject <- NA
        full_crit <- NA_real_
        full_valid_draws <- NA_integer_
        if (!is.null(full_t_mat)) {
          full_t <- full_t_mat[, test_key]
          valid <- is.finite(full_t)
          full_valid_draws <- sum(valid)
          if (full_valid_draws > 0L) {
            full_pvalue <- mean(full_t[valid] >= test_info$stat_corr)
            full_reject <- full_pvalue <= alpha
            full_crit <- as.numeric(quantile(full_t[valid], probs = 1 - alpha,
                                             type = 1))
          }
        }

        cbind(base_row, data.frame(
          test_key = test_key,
          converged = TRUE,
          stat_conv = test_info$stat_conv,
          stat_corr = test_info$stat_corr,
          reject_conv_normal = test_info$stat_conv > qnorm(1 - alpha),
          reject_corr_normal = test_info$stat_corr > qnorm(1 - alpha),
          fast_pvalue_corr = fast$pvalue,
          reject_fast_corr = fast$reject,
          fast_crit_corr = fast$crit,
          fast_mean_corr = fast$mean,
          fast_sd_corr = fast$sd,
          fast_boot_elapsed_sec = fast_boot_elapsed_sec,
          fast_boot_all_tests_elapsed_sec = fast_boot_all_tests_elapsed_sec,
          full_pvalue_corr = full_pvalue,
          reject_full_corr = full_reject,
          full_crit_corr = full_crit,
          full_valid_draws = full_valid_draws,
          full_boot_elapsed_sec = full_boot_elapsed_sec,
          stringsAsFactors = FALSE
        ))
      })

      multiplier_out <- do.call(rbind, multiplier_rows)
      multiplier_out$fast_boot_all_tests_elapsed_sec <-
        fast_boot_all_tests_elapsed_sec
      multiplier_out$full_boot_elapsed_sec <- full_boot_elapsed_sec
      rows[[paste(mt, ve, sep = "_")]] <- multiplier_out
    }
  }

  out <- do.call(rbind, rows)
  out$setup_elapsed_sec <- setup_elapsed_sec
  out$fit_elapsed_sec <- fit_elapsed_sec
  out$rep_elapsed_sec <- elapsed_since(rep_start)
  out
}

summarize_unified_results <- function(results, B_fast, B_full) {
  safe_mean <- function(x) {
    if (all(is.na(x))) {
      return(NA_real_)
    }
    mean(x, na.rm = TRUE)
  }

  group_vars <- c(
    "dgp", "n", "J", "model_type", "heteroskedastic", "delta_het",
    "tuning_label", "k_label", "h_label", "k_n", "h_bw", "multiplier_type",
    "variance_estimator", "test_key"
  )
  group_key <- interaction(results[group_vars], drop = TRUE, sep = ":::")
  pieces <- split(results, group_key, drop = TRUE)

  rows <- lapply(pieces, function(df) {
    out <- df[1, group_vars, drop = FALSE]
    out$conv_normal_rejection_rate <- safe_mean(df$reject_conv_normal)
    out$corr_normal_rejection_rate <- safe_mean(df$reject_corr_normal)
    out$fast_boot_rejection_rate <- safe_mean(df$reject_fast_corr)
    out$full_boot_rejection_rate <- safe_mean(df$reject_full_corr)
    out$mean_stat_conv <- safe_mean(df$stat_conv)
    out$mean_stat_corr <- safe_mean(df$stat_corr)
    out$mean_fast_pvalue <- safe_mean(df$fast_pvalue_corr)
    out$mean_fast_crit <- safe_mean(df$fast_crit_corr)
    out$mean_full_pvalue <- safe_mean(df$full_pvalue_corr)
    out$mean_full_crit <- safe_mean(df$full_crit_corr)
    out$mean_full_valid_draw_share <- safe_mean(df$full_valid_draws / B_full)
    out$mean_setup_elapsed_sec <- safe_mean(df$setup_elapsed_sec)
    out$mean_fit_elapsed_sec <- safe_mean(df$fit_elapsed_sec)
    out$mean_fast_boot_elapsed_sec <- safe_mean(df$fast_boot_elapsed_sec)
    out$mean_fast_boot_all_tests_elapsed_sec <-
      safe_mean(df$fast_boot_all_tests_elapsed_sec)
    out$mean_full_boot_elapsed_sec <- safe_mean(df$full_boot_elapsed_sec)
    out$mean_rep_elapsed_sec <- safe_mean(df$rep_elapsed_sec)
    out$mean_fast_boot_per_draw_sec <-
      out$mean_fast_boot_elapsed_sec / B_fast
    out$mean_fast_boot_all_tests_per_draw_sec <-
      out$mean_fast_boot_all_tests_elapsed_sec / B_fast
    out$mean_full_boot_per_draw_sec <- out$mean_full_boot_elapsed_sec / B_full
    out$full_to_fast_all_tests_time_ratio <-
      out$mean_full_boot_elapsed_sec /
      out$mean_fast_boot_all_tests_elapsed_sec
    out$convergence_failure_rate <- mean(!df$converged)
    out
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out$test <- test_label_map()[out$test_key]
  out[order(out$dgp, out$n, out$model_type, out$heteroskedastic,
            out$tuning_label, out$J, out$test_key), ]
}

combine_result_frames <- function(frames) {
  out <- do.call(rbind, frames)
  rownames(out) <- NULL
  out
}

safe_file_stem <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}

make_job_key <- function(job) {
  safe_file_stem(sprintf(
    "%s_n%d_%s_%s_J%d_%s",
    job$dgp, job$n, job$model_type,
    ifelse(job$heteroskedastic, "het", "hom"),
    job$J, job$smooth$tuning_label
  ))
}

write_unified_checkpoints <- function(out_dir, checkpoint_dir, key,
                                      cell_results, all_results,
                                      progress_rows, args) {
  cell_summary <- summarize_unified_results(
    cell_results, args$B_fast, args$B_full
  )
  write.csv(
    cell_results,
    file.path(checkpoint_dir, paste0(key, "_replications.csv")),
    row.names = FALSE
  )
  write.csv(
    cell_summary,
    file.path(checkpoint_dir, paste0(key, "_summary.csv")),
    row.names = FALSE
  )

  partial_results <- combine_result_frames(all_results)
  partial_summary <- summarize_unified_results(
    partial_results, args$B_fast, args$B_full
  )
  write.csv(
    partial_results,
    file.path(out_dir, "bootstrap_unified_replications_partial.csv"),
    row.names = FALSE
  )
  write.csv(
    partial_summary,
    file.path(out_dir, "bootstrap_unified_summary_partial.csv"),
    row.names = FALSE
  )
  write.csv(
    combine_result_frames(progress_rows),
    file.path(out_dir, "bootstrap_unified_progress.csv"),
    row.names = FALSE
  )

  invisible(partial_summary)
}

run_bootstrap_unified_main <- function() {
  args <- parse_cli_args(bootstrap_unified_defaults())
  args$n_values <- as.integer(args$n_values)
  args$J_values <- as.integer(args$J_values)
  args$M_sim <- as.integer(args$M_sim)
  args$B_fast <- as.integer(args$B_fast)
  args$B_full <- as.integer(args$B_full)
  args$n_cores <- as.integer(args$n_cores)
  args$multiplier_type <- normalize_multiplier_types(args$multiplier_type)
  args$variance_estimator <- normalize_variance_estimators(args$variance_estimator)

  output_name <- args$output_name
  if (is.null(output_name) || !nzchar(output_name)) {
    output_name <- sprintf(
      "bootstrap_unified_n%s_J%s_M%d_Bfast%d_%s_%s%s",
      paste(args$n_values, collapse = "-"),
      paste(args$J_values, collapse = "-"),
      args$M_sim,
      args$B_fast,
      paste(args$multiplier_type, collapse = "-"),
      paste(args$variance_estimator, collapse = "-"),
      if (isTRUE(args$include_full_bootstrap)) sprintf("_Bfull%d", args$B_full) else ""
    )
  }
  out_dir <- file.path(script_dir, "tables", output_name)
  ensure_dir(out_dir)
  checkpoint_dir <- file.path(out_dir, "checkpoints")
  ensure_dir(checkpoint_dir)

  cat(sprintf(
    "Unified bootstrap run: n={%s}, J={%s}, models={%s}, hetero={%s}, dgp={%s}, smoothing_grid=%s, M=%d, Bfast=%d, multiplier={%s}, variance={%s}, full=%s, Bfull=%d, cores=%d\n",
    paste(args$n_values, collapse = ","),
    paste(args$J_values, collapse = ","),
    paste(args$model_types, collapse = ","),
    paste(args$heteroskedastic_values, collapse = ","),
    paste(args$dgp_values, collapse = ","),
    args$smoothing_grid,
    args$M_sim,
    args$B_fast,
    paste(args$multiplier_type, collapse = ","),
    paste(args$variance_estimator, collapse = ","),
    args$include_full_bootstrap,
    args$B_full,
    args$n_cores
  ))

  jobs <- list()
  for (dgp in args$dgp_values) {
    for (n in args$n_values) {
      for (smooth in stage_smoothing_params(n, args$smoothing_grid)) {
        for (heteroskedastic in args$heteroskedastic_values) {
          for (model_type in args$model_types) {
            for (J in args$J_values) {
              jobs[[length(jobs) + 1L]] <- list(
                dgp = dgp,
                n = n,
                smooth = smooth,
                heteroskedastic = heteroskedastic,
                model_type = model_type,
                J = J
              )
            }
          }
        }
      }
    }
  }

  all_results <- list()
  progress_rows <- list()
  n_cores <- max(1L, args$n_cores)

  for (job_index in seq_along(jobs)) {
    job <- jobs[[job_index]]
    cell_start <- timer_now()
    cat(sprintf(
      "  [%d/%d] dgp=%s, n=%d, model=%s, hetero=%s, J=%d, tuning=%s, k=%d, h=%.6f ...\n",
      job_index, length(jobs),
      job$dgp, job$n, job$model_type, job$heteroskedastic, job$J,
      job$smooth$tuning_label, job$smooth$k_n, job$smooth$h_bw
    ))
    flush.console()

    rep_seeds <- make_rep_seeds(
      args$seed, job$J, args$M_sim, job$dgp, args$seed_scheme
    )

    if (n_cores > 1L && .Platform$OS.type != "windows") {
      rep_results <- parallel::mclapply(
        rep_seeds,
        run_unified_replication,
        n = job$n,
        J = job$J,
        smooth = job$smooth,
        model_type = job$model_type,
        heteroskedastic = job$heteroskedastic,
        dgp = job$dgp,
        M_sim = args$M_sim,
        B_fast = args$B_fast,
        B_full = args$B_full,
        include_full_bootstrap = args$include_full_bootstrap,
        alpha = args$alpha,
        delta_het = args$delta_het,
        gamma_val = args$gamma_val,
        kernel_type = args$kernel_type,
        seed_scheme = args$seed_scheme,
        multiplier_type = args$multiplier_type,
        variance_estimator = args$variance_estimator,
        mc.cores = n_cores,
        mc.preschedule = TRUE
      )
    } else {
      rep_results <- lapply(
        rep_seeds,
        run_unified_replication,
        n = job$n,
        J = job$J,
        smooth = job$smooth,
        model_type = job$model_type,
        heteroskedastic = job$heteroskedastic,
        dgp = job$dgp,
        M_sim = args$M_sim,
        B_fast = args$B_fast,
        B_full = args$B_full,
        include_full_bootstrap = args$include_full_bootstrap,
        alpha = args$alpha,
        delta_het = args$delta_het,
        gamma_val = args$gamma_val,
        kernel_type = args$kernel_type,
        seed_scheme = args$seed_scheme,
        multiplier_type = args$multiplier_type,
        variance_estimator = args$variance_estimator
      )
    }

    key <- make_job_key(job)
    cell_results <- combine_result_frames(rep_results)
    all_results[[key]] <- cell_results

    progress_rows[[length(progress_rows) + 1L]] <- data.frame(
      cell_index = job_index,
      total_cells = length(jobs),
      dgp = job$dgp,
      n = job$n,
      J = job$J,
      model_type = job$model_type,
      heteroskedastic = job$heteroskedastic,
      tuning_label = job$smooth$tuning_label,
      k_n = job$smooth$k_n,
      h_bw = job$smooth$h_bw,
      replication_rows = nrow(cell_results),
      summary_rows = nrow(summarize_unified_results(
        cell_results, args$B_fast, args$B_full
      )),
      cell_elapsed_sec = elapsed_since(cell_start),
      completed_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
      stringsAsFactors = FALSE
    )

    write_unified_checkpoints(
      out_dir = out_dir,
      checkpoint_dir = checkpoint_dir,
      key = key,
      cell_results = cell_results,
      all_results = all_results,
      progress_rows = progress_rows,
      args = args
    )

    cat(sprintf(
      "    checkpointed %s (%d replication rows) after %.1f sec\n",
      key, nrow(cell_results), elapsed_since(cell_start)
    ))
    flush.console()
  }

  results <- combine_result_frames(all_results)
  summary <- summarize_unified_results(results, args$B_fast, args$B_full)

  write.csv(results, file.path(out_dir, "bootstrap_unified_replications.csv"),
            row.names = FALSE)
  write.csv(summary, file.path(out_dir, "bootstrap_unified_summary.csv"),
            row.names = FALSE)

  cat("\nSummary:\n")
  print(summary[, c(
    "dgp", "n", "J", "model_type", "heteroskedastic", "tuning_label",
    "multiplier_type", "variance_estimator", "test", "conv_normal_rejection_rate",
    "corr_normal_rejection_rate",
    "fast_boot_rejection_rate", "full_boot_rejection_rate",
    "convergence_failure_rate"
  )], row.names = FALSE)
  cat(sprintf("\nWrote unified bootstrap outputs to %s\n", out_dir))

  invisible(summary)
}

if (sys.nframe() == 0) {
  run_bootstrap_unified_main()
}
