# Fresh, paired heteroskedastic NLS bootstrap experiments. Legacy runners stay intact.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "conference_bootstrap_core.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "run_bootstrap_decomposition.R"))

conference_basis <- function(fit) {
  if (!is.null(fit$G_hat)) return(fit$G_hat)
  F <- if (is.null(fit$F_hat)) fit$W else fit$F_hat
  z <- qr(F)
  if (z$rank != ncol(F)) stop("Rank-deficient fitted derivative matrix.")
  qr.Q(z)
}

# R H R, R = I - G G'. Symmetric H and orthonormal G; O(n^2 q), not O(n^3).
conference_project <- function(H, G) {
  HG <- H %*% G
  A <- H - tcrossprod(HG, G) - tcrossprod(G, HG) +
    tcrossprod(G %*% crossprod(G, HG), G)
  (A + t(A)) / 2
}

# Trace variance v' (A * A') v, avoiding two dense weighted-matrix copies.
conference_stat <- function(q, A, v, squared = A * t(A)) {
  (q - sum(diag(A) * v)) / sqrt(2 * as.numeric(crossprod(v, squared %*% v)))
}

conference_fixed <- function(fit, H_list, multipliers, include_partial = TRUE) {
  start <- timer_now()
  G <- conference_basis(fit)
  U <- sweep(multipliers, 2L, sqrt(fit$Sigma_hat_vec), "*")
  A_list <- lapply(H_list, conference_project, G = G)
  q <- vapply(A_list, function(A) rowSums((U %*% A) * U), numeric(nrow(U)))
  norms <- vapply(A_list, quadratic_normalization, numeric(2), sigma2_vec = fit$Sigma_hat_vec)
  fixed <- sweep(sweep(q, 2L, norms[1, ], "-"), 2L, norms[2, ], "/")
  fixed_sec <- elapsed_since(start)
  variance <- NULL
  partial_sec <- 0
  if (include_partial) {
    start <- timer_now()
    residuals <- U - tcrossprod(U %*% G, G)
    v <- bootstrap_HC_variances(residuals, fit$M_proj, fit$variance_estimator)
    mu <- vapply(A_list, function(A) as.vector(v %*% diag(A)), numeric(nrow(U)))
    scale <- vapply(A_list, function(A) sqrt(2 * rowSums((v %*% (A * t(A))) * v)), numeric(nrow(U)))
    variance <- (q - mu) / scale
    partial_sec <- elapsed_since(start)
  }
  list(fixed = fixed, variance = variance, A_list = A_list,
       fixed_sec = fixed_sec, partial_increment_sec = partial_sec)
}

# One set of refits feeds BOTH full-bootstrap statistics. No new random draws
# or optimizer calls are needed for the conventional normalization.
conference_full <- function(X, J, H_list, fit, multipliers, model_type = "nls",
                            fit_function = fit_model_once) {
  keys <- names(H_list)
  corrected <- conventional <- matrix(NA_real_, nrow(multipliers), length(keys),
                                      dimnames = list(NULL, keys))
  failures <- character(nrow(multipliers))
  fit_summaries <- flagged_starts <- list()
  start_all <- timer_now()
  basis <- if (model_type == "nls") fit$nls_basis else NULL
  if (model_type == "nls" && is.null(basis)) basis <- build_nls_basis(X, J)
  start_phi <- if (model_type == "nls") nls_bootstrap_start(fit$fitted, basis) else NULL
  start_conv <- timer_now()
  H_squared <- lapply(H_list, function(H) H * t(H))
  conventional_sec <- elapsed_since(start_conv)
  for (b in seq_len(nrow(multipliers))) {
    Y_star <- fit$fitted + multipliers[b, ] * sqrt(fit$Sigma_hat_vec)
    star <- tryCatch(fit_function(Y_star, X, J, model_type, fit$variance_estimator,
                                  nls_basis = basis, nls_start_phi = start_phi),
                     error = function(e) list(converged = FALSE, message = conditionMessage(e)))
    s <- nls_fit_summary(star, b)
    if (!is.null(s)) {
      fit_summaries[[length(fit_summaries) + 1L]] <- s
      if (!s$converged || s$distinct_minima || s$failed_starts > 0)
        flagged_starts[[length(flagged_starts) + 1L]] <- cbind(draw = b, star$nls_diagnostics)
    }
    if (!isTRUE(star$converged)) {
      failures[b] <- if (is.null(star$message)) "NLS optimizer did not converge" else star$message
      next
    }
    G <- conference_basis(star)
    q <- vapply(H_list, function(H) as.numeric(crossprod(star$residuals, H %*% star$residuals)), numeric(1))
    for (key in keys) {
      A <- conference_project(H_list[[key]], G)
      corrected[b, key] <- conference_stat(q[key], A, star$Sigma_hat_vec)
    }
    start_conv <- timer_now()
    for (key in keys) {
      conventional[b, key] <- conference_stat(q[key], H_list[[key]], star$Sigma_hat_vec, H_squared[[key]])
    }
    conventional_sec <- conventional_sec + elapsed_since(start_conv)
  }
  both_sec <- elapsed_since(start_all)
  list(corrected = corrected, conventional = conventional,
       full_both_sec = both_sec, full_corrected_sec = max(0, both_sec - conventional_sec),
       conventional_increment_sec = conventional_sec,
       nls_summary = do.call(rbind, fit_summaries),
       nls_flagged_starts = do.call(rbind, flagged_starts),
       failures = data.frame(draw = which(nzchar(failures)), message = failures[nzchar(failures)]))
}

conference_methods <- function(include_partial) {
  c("normal_conventional", "normal_corrected", "fixed_corrected",
    if (include_partial) "partial_corrected", "full_corrected", "full_conventional")
}

conference_replication <- function(rep_seed, n, J, dgp, args) {
  rep_start <- timer_now()
  set.seed(rep_seed)
  smooth <- baseline_smoothing_params(n)
  X <- runif(n, 0, 2)
  P <- bs(X, df = smooth$k_n, Boundary.knots = c(0, 2))
  H_list <- build_H_list(X, P, smooth$h_bw, "gaussian")
  data <- generate_scenario_data(n, X, dgp, args$gamma_val, TRUE, args$delta_het, "paper")
  if (!is.null(args$true_beta)) {
    mean0 <- as.vector(exp(build_W(X, length(args$true_beta) - 1L) %*% args$true_beta))
    data$Y <- mean0 + data$eps + if (dgp == "h1") args$gamma_val * cos(2 * pi * X) else 0
  }
  fit <- tryCatch(fit_model_once(data$Y, X, J, "nls", args$variance_estimator),
                  error = function(e) list(converged = FALSE, message = conditionMessage(e)))
  setup_sec <- elapsed_since(rep_start)
  ok <- isTRUE(fit$converged)
  methods <- conference_methods(args$include_partial)
  rows <- expand.grid(test_key = names(H_list), method = methods, stringsAsFactors = FALSE)
  meta <- data.frame(n = n, J = J, dgp = dgp, rep_seed = rep_seed, B = args$B,
    alpha = args$alpha, delta_het = args$delta_het, gamma_val = args$gamma_val,
    k_n = smooth$k_n, h_bw = smooth$h_bw, variance_estimator = args$variance_estimator,
    multiplier_type = args$multiplier_type, fit_converged = ok,
    nls_solver = nls_solver_spec()$version)
  rows <- cbind(meta[rep(1L, nrow(rows)), ], rows)
  rownames(rows) <- NULL
  for (key in c("observed_stat", "pvalue", "pvalue_plus1", "critical_value", "bootstrap_mean", "bootstrap_sd")) rows[[key]] <- NA_real_
  rows$valid_draws <- 0L
  rows$reject <- NA
  draws <- NULL
  boot_failures <- data.frame(draw = integer(), message = character())
  fit_failure <- NA_character_
  nls_summary <- nls_fit_summary(fit)
  nls_flagged_starts <- if (!is.null(fit$nls_diagnostics)) cbind(draw = 0L, fit$nls_diagnostics) else NULL
  fixed_sec <- partial_sec <- full_sec <- both_sec <- conv_sec <- NA_real_
  if (ok) {
    V <- draw_bootstrap_multipliers(args$B, n, args$multiplier_type)
    fixed <- conference_fixed(fit, H_list, V, args$include_partial)
    full <- conference_full(X, J, H_list, fit, V)
    fixed_sec <- fixed$fixed_sec; partial_sec <- fixed$partial_increment_sec
    full_sec <- full$full_corrected_sec; both_sec <- full$full_both_sec
    conv_sec <- full$conventional_increment_sec
    boot_failures <- full$failures
    nls_summary <- rbind(nls_summary, full$nls_summary)
    nls_flagged_starts <- rbind(nls_flagged_starts, full$nls_flagged_starts)
    draws <- list(fixed_corrected = fixed$fixed, partial_corrected = fixed$variance,
                  full_corrected = full$corrected, full_conventional = full$conventional)
    for (test in names(H_list)) {
      q <- as.numeric(crossprod(fit$residuals, H_list[[test]] %*% fit$residuals))
      observed <- c(corrected = compute_test_stat_het(q, fixed$A_list[[test]], fit$Sigma_hat_vec),
                    conventional = compute_test_stat_het(q, H_list[[test]], fit$Sigma_hat_vec))
      for (method in methods) {
        i <- which(rows$test_key == test & rows$method == method)
        t <- observed[if (grepl("conventional$", method)) "conventional" else "corrected"]
        rows$observed_stat[i] <- t
        if (startsWith(method, "normal_")) {
          rows$pvalue[i] <- pnorm(t, lower.tail = FALSE)
          rows$critical_value[i] <- qnorm(1 - args$alpha)
          rows$reject[i] <- t > rows$critical_value[i]
          rows$valid_draws[i] <- NA_integer_ # no bootstrap draws in a normal reference
        } else {
          z <- draws[[method]][, test]
          s <- bootstrap_complete_summary(z, t, args$B, args$alpha)
          rows$pvalue[i] <- s$pvalue
          rows$critical_value[i] <- s$critical_value
          rows$reject[i] <- s$reject
          rows$valid_draws[i] <- s$valid_draws
          rows$bootstrap_mean[i] <- s$mean; rows$bootstrap_sd[i] <- s$sd
          if (is.finite(s$pvalue)) rows$pvalue_plus1[i] <- (1 + sum(z >= t)) / (args$B + 1)
        }
      }
    }
  } else {
    fit_failure <- if (is.null(fit$message)) "NLS optimizer did not converge" else fit$message
  }
  runtime <- data.frame(n = n, J = J, dgp = dgp, rep_seed = rep_seed, B = args$B,
    setup_sec = setup_sec, fixed_sec = fixed_sec, partial_increment_sec = partial_sec,
    full_corrected_sec = full_sec, full_both_sec = both_sec, conventional_increment_sec = conv_sec,
    rep_sec = elapsed_since(rep_start), fit_converged = ok,
    failed_bootstrap_fits = nrow(boot_failures),
    optimizer_calls = if (is.null(nls_summary)) 0L else sum(nls_summary$starts),
    fits_with_distinct_minima = if (is.null(nls_summary)) 0L else sum(nls_summary$distinct_minima),
    rejected_optimizer_starts = if (is.null(nls_summary)) 0L else sum(nls_summary$failed_starts))
  list(rows = rows, runtime = runtime, fit_failure = fit_failure,
       nls_summary = nls_summary, nls_flagged_starts = nls_flagged_starts,
       bootstrap_failures = boot_failures, draws = if (args$save_draws) draws else NULL)
}
