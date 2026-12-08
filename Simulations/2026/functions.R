# functions.R
# Core functions for specification test simulations
# Paper: "Asymptotic Refinements for Consistent Specification Tests"

library(splines)

# ============================================================
# Configuration helpers
# ============================================================

default_run_config <- function() {
  list(
    base_dir = ".",
    n = 100L,
    J_values = 0:3,
    k_n = 10L,
    h_bw = 0.075,
    M_sim = 250L,
    error_type = "normal",
    heteroskedastic = FALSE,
    delta_het = 1,
    kernel_type = "gaussian",
    gamma_val = 0.5,
    model_type = "ols",
    variance_estimator = "hc0",
    seed = 42L,
    n_cores = 1L,
    include_true_M_route = TRUE,
    scenario_name = NULL
  )
}

default_output_config <- function() {
  list(
    base_dir = ".",
    n = 100L,
    J_values = 0:3,
    error_type = "normal",
    heteroskedastic = FALSE,
    delta_het = 1,
    model_type = "ols",
    variance_estimator = "hc0",
    alpha = 0.05,
    include_true_M_route = TRUE,
    make_plots = TRUE,
    scenario_name = NULL
  )
}

default_batch_config <- function() {
  cfg <- default_run_config()
  cfg$n_values <- c(100L, 250L, 500L)
  cfg$model_types <- c("ols", "nls")
  cfg$error_types <- "normal"
  cfg$heteroskedastic_values <- FALSE
  cfg$make_output <- TRUE
  cfg$alpha <- 0.05
  cfg
}

normalize_flag <- function(x) {
  if (is.logical(x)) {
    x
  } else {
    tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
  }
}

parse_vector <- function(raw, prototype) {
  parts <- strsplit(raw, ",", fixed = TRUE)[[1]]
  parts <- parts[nzchar(parts)]
  if (length(prototype) == 0) {
    return(parts)
  }
  if (is.logical(prototype)) {
    return(vapply(parts, normalize_flag, logical(1)))
  }
  if (is.numeric(prototype)) {
    vals <- as.numeric(parts)
    if (all(is.finite(vals)) && all(abs(vals - round(vals)) < 1e-10)) {
      return(as.integer(round(vals)))
    }
    return(vals)
  }
  parts
}

parse_cli_value <- function(raw, prototype) {
  if (length(prototype) > 1) {
    return(parse_vector(raw, prototype))
  }
  if (is.null(prototype)) {
    return(raw)
  }
  if (is.logical(prototype)) {
    return(normalize_flag(raw))
  }
  if (is.numeric(prototype)) {
    val <- as.numeric(raw)
    if (!is.finite(val)) {
      stop(sprintf("Could not parse numeric value '%s'.", raw))
    }
    if (is.integer(prototype) || abs(val - round(val)) < 1e-10) {
      return(as.integer(round(val)))
    }
    return(val)
  }
  raw
}

parse_cli_args <- function(defaults, args = commandArgs(trailingOnly = TRUE)) {
  cfg <- defaults
  if (!length(args)) {
    return(cfg)
  }

  for (arg in args) {
    kv <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (length(kv) != 2) {
      stop(sprintf("Arguments must use key=value format. Problematic argument: %s", arg))
    }
    key <- kv[1]
    raw <- kv[2]
    if (!key %in% names(cfg)) {
      stop(sprintf("Unknown argument '%s'.", key))
    }
    cfg[[key]] <- parse_cli_value(raw, cfg[[key]])
  }
  cfg
}

format_tag <- function(x) {
  out <- format(x, trim = TRUE, scientific = FALSE)
  out <- gsub("-", "m", out, fixed = TRUE)
  gsub(".", "p", out, fixed = TRUE)
}

resolve_scenario_name <- function(config) {
  if (!is.null(config$scenario_name) && nzchar(config$scenario_name)) {
    return(config$scenario_name)
  }
  sprintf(
    "kn%s_h%s_g%s%s_M%s",
    format_tag(config$k_n),
    format_tag(config$h_bw),
    format_tag(config$gamma_val),
    if (isTRUE(config$heteroskedastic)) sprintf("_dh%s", format_tag(config$delta_het)) else "",
    format_tag(config$M_sim)
  )
}

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

results_dir <- function(config) {
  file.path(config$base_dir, "results", resolve_scenario_name(config))
}

tables_dir <- function(config) {
  file.path(config$base_dir, "tables", resolve_scenario_name(config))
}

figures_dir <- function(config) {
  file.path(config$base_dir, "figures", resolve_scenario_name(config))
}

result_file <- function(config, J, legacy_ok = FALSE) {
  het_label <- ifelse(config$heteroskedastic, "het", "hom")
  new_path <- file.path(
    results_dir(config),
    sprintf("sim_%s_n%d_J%d_%s_%s.rds",
            config$model_type, config$n, J, config$error_type, het_label)
  )
  if (legacy_ok || file.exists(new_path)) {
    legacy_path <- file.path(
      config$base_dir,
      "results",
      sprintf("sim_%s_n%d_J%d_%s_%s.rds",
              config$model_type, config$n, J, config$error_type, het_label)
    )
    if (!file.exists(new_path) && file.exists(legacy_path)) {
      return(legacy_path)
    }
  }
  new_path
}

table_file <- function(config, prefix, suffix = "csv") {
  het_label <- ifelse(config$heteroskedastic, "het", "hom")
  file.path(
    tables_dir(config),
    sprintf("%s_%s_n%d_%s_%s.%s",
            prefix, config$model_type, config$n, config$error_type, het_label, suffix)
  )
}

figure_file <- function(config, prefix) {
  het_label <- ifelse(config$heteroskedastic, "het", "hom")
  file.path(
    figures_dir(config),
    sprintf("%s_%s_n%d_%s_%s.pdf",
            prefix, config$model_type, config$n, config$error_type, het_label)
  )
}

variant_label_map <- function() {
  c(
    feas_conv = "Feasible, conventional",
    partinfeas_conv = "Partly infeasible, conventional",
    fullinfeas_conv = "Fully infeasible, conventional",
    feas_corr = "Feasible, corrected",
    knownf_corr = "Known F, estimated variance, corrected",
    partinfeas_corr = "Estimated F, known variance, corrected",
    oraclem_corr = "Oracle normalization, fitted residuals",
    fullinfeas_corr = "Projected oracle"
  )
}

test_label_map <- function() {
  c(hw = "Hong-White", sl = "Sun-Li", ker = "Kernel")
}

pretty_stat_labels <- function(stat_names) {
  test_map <- test_label_map()
  var_map <- variant_label_map()

  vapply(stat_names, function(name) {
    parts <- strsplit(name, "_", fixed = TRUE)[[1]]
    test_key <- parts[1]
    variant_key <- paste(parts[-1], collapse = "_")
    sprintf("%s, %s", test_map[[test_key]], var_map[[variant_key]])
  }, character(1))
}

stat_variant_names <- function(include_true_M_route = TRUE) {
  variants <- c("feas_conv", "partinfeas_conv", "fullinfeas_conv",
                "feas_corr", "partinfeas_corr", "fullinfeas_corr")
  if (isTRUE(include_true_M_route)) {
    variants <- append(variants, c("knownf_corr", "oraclem_corr"), after = 5L)
  }
  variants
}

stat_column_names <- function(include_true_M_route = TRUE) {
  unlist(lapply(names(test_label_map()), function(test) {
    paste0(test, "_", stat_variant_names(include_true_M_route))
  }), use.names = FALSE)
}

count_stat_columns <- function(model_type, include_true_M_route) {
  length(stat_column_names(include_true_M_route))
}

decomposition_variants <- function() {
  c("feas_corr", "knownf_corr", "partinfeas_corr", "oraclem_corr", "fullinfeas_corr")
}

safe_inverse <- function(mat) {
  chol2inv(chol(crossprod(qr.Q(qr(mat)))))
}

safe_proj <- function(A) {
  A %*% qr.solve(crossprod(A), t(A))
}

# ============================================================
# Data Generation
# ============================================================

heteroskedastic_variance_mean <- function(delta_het) {
  if (abs(delta_het) < 1e-12) {
    return(1)
  }
  expm1(2 * delta_het) / (2 * delta_het)
}

generate_data <- function(n, X, dgp = "h0", gamma_val = 2,
                          error_type = "normal", heteroskedastic = FALSE,
                          delta_het = 1) {
  if (heteroskedastic) {
    sigma2_vec <- exp(delta_het * X) / heteroskedastic_variance_mean(delta_het)
  } else {
    sigma2_vec <- rep(1, n)
  }

  if (error_type == "normal") {
    z <- rnorm(n)
  } else if (error_type == "chisq") {
    k <- 4
    z <- (rchisq(n, df = k) - k) / sqrt(2 * k)
  } else {
    stop(sprintf("Unsupported error_type '%s'.", error_type))
  }

  eps <- sqrt(sigma2_vec) * z

  if (dgp == "h0") {
    Y <- 1 + eps
  } else if (dgp == "h1") {
    Y <- 1 + gamma_val * cos(2 * pi * X) + eps
  } else {
    stop(sprintf("Unsupported dgp '%s'.", dgp))
  }

  list(Y = Y, eps = eps, sigma2_vec = sigma2_vec)
}

# ============================================================
# Design Matrix
# ============================================================

build_W <- function(X, J) {
  outer(X, 0:J, "^")
}

# ============================================================
# H Matrix Construction
# ============================================================

build_H_hong_white <- function(P) {
  safe_proj(P)
}

build_H_sun_li <- function(P) {
  H <- build_H_hong_white(P)
  diag(H) <- 0
  H
}

build_H_kernel <- function(X, h, kernel_type = "gaussian") {
  U <- outer(X, X, "-") / h

  if (kernel_type == "gaussian") {
    H <- dnorm(U)
  } else if (kernel_type == "epanechnikov") {
    H <- (3 / 4) * (1 - U^2) * (abs(U) <= 1)
  } else {
    stop(sprintf("Unsupported kernel_type '%s'.", kernel_type))
  }

  diag(H) <- 0
  H
}

build_H_list <- function(X, P, h_bw, kernel_type) {
  list(
    hw = build_H_hong_white(P),
    sl = build_H_sun_li(P),
    ker = build_H_kernel(X, h_bw, kernel_type)
  )
}

# ============================================================
# Model Fitting
# ============================================================

fit_ols <- function(Y, X, J) {
  n <- length(Y)
  W <- build_W(X, J)
  P_W <- safe_proj(W)
  M_W <- diag(n) - P_W

  eps_hat <- as.vector(M_W %*% Y)
  sigma2_hat <- mean(eps_hat^2)

  list(
    residuals = eps_hat,
    W = W,
    M_W = M_W,
    sigma2_hat = sigma2_hat,
    Sigma_hat_vec = eps_hat^2
  )
}

# Retained only for explicit old/new diagnostics. Production uses the fitter below.
fit_nls_model_legacy <- function(Y, X, J) {
  n <- length(Y)
  W <- build_W(X, J)

  obj <- function(theta) {
    lin_pred <- as.vector(W %*% theta)
    if (any(abs(lin_pred) > 500)) {
      return(1e20)
    }
    sum((Y - exp(lin_pred))^2)
  }

  grad_fn <- function(theta) {
    lin_pred <- as.vector(W %*% theta)
    if (any(abs(lin_pred) > 500)) {
      return(rep(0, length(theta)))
    }
    fitted_val <- exp(lin_pred)
    resid <- Y - fitted_val
    -2 * as.vector(t(W) %*% (resid * fitted_val))
  }

  result <- optim(rep(0, J + 1), obj, gr = grad_fn, method = "BFGS",
                  control = list(maxit = 1000))

  theta_hat <- result$par
  fitted_val <- as.vector(exp(W %*% theta_hat))
  eps_hat <- Y - fitted_val
  F_hat <- sweep(W, 1, fitted_val, "*")
  M_F_hat <- diag(n) - safe_proj(F_hat)
  sigma2_hat <- mean(eps_hat^2)

  list(
    residuals = eps_hat,
    sigma2_hat = sigma2_hat,
    Sigma_hat_vec = eps_hat^2,
    F_hat = F_hat,
    M_F_hat = M_F_hat,
    theta_hat = theta_hat,
    converged = (result$convergence == 0)
  )
}

nls_solver_spec <- function() {
  list(version = "qr_multistart_v1", maxit = 10000L, reltol = 1e-12,
       gradient_tolerance = 1e-5, rank_tolerance = 1e-10,
       starts = c("zero", "constant", "log_pilot", "linear_positive", "linear_negative",
                  "bootstrap_original_if_available"),
       linear_tilt_rms = .5,
       log_pilot_floor_fraction = .01, objective_spread_tolerance = 1e-4)
}

# The polynomial space is unchanged: W = Q R and phi = R theta (with pivots).
# Reuse this object throughout all bootstrap draws conditional on the same X.
build_nls_basis <- function(X, J) {
  stopifnot(length(X) > J + 1L, all(is.finite(X)), J >= 0, J == as.integer(J))
  W <- build_W(X, J)
  z <- qr(W, tol = nls_solver_spec()$rank_tolerance)
  if (z$rank != ncol(W)) stop("Rank-deficient polynomial design.")
  list(X = X, J = J, W = W, Q = qr.Q(z), R = qr.R(z), pivot = z$pivot)
}

nls_raw_coefficients <- function(phi, basis) {
  theta <- numeric(length(phi))
  theta[basis$pivot] <- backsolve(basis$R, phi)
  theta
}

nls_bootstrap_start <- function(fitted, basis) {
  if (length(fitted) != nrow(basis$Q) || any(!is.finite(fitted)) || any(fitted < 0))
    stop("Invalid original fitted mean for bootstrap start.")
  as.vector(crossprod(basis$Q, log(pmax(fitted, .Machine$double.xmin))))
}

fit_nls_model <- function(Y, X, J, basis = NULL, start_phi = NULL) {
  spec <- nls_solver_spec()
  if (is.null(basis)) basis <- build_nls_basis(X, J)
  if (!identical(basis$X, X) || basis$J != J) stop("NLS basis does not match X and J.")
  n <- length(Y); p <- J + 1L; Q <- basis$Q
  stopifnot(n == length(X), all(is.finite(Y)))
  # Reject overflow during line search. Unlike the old +/-500 guard, this does
  # not return a flat finite objective with a zero gradient outside the domain.
  eta_limit <- .5 * log(.Machine$double.xmax / n) - 2
  objective <- function(phi) {
    eta <- as.vector(Q %*% phi)
    if (any(!is.finite(eta)) || any(eta > eta_limit)) return(Inf)
    value <- sum((Y - exp(eta))^2)
    if (is.finite(value)) value else Inf
  }
  gradient <- function(phi) {
    eta <- as.vector(Q %*% phi)
    if (any(!is.finite(eta)) || any(eta > eta_limit)) return(rep(NaN, p))
    mu <- exp(eta)
    -2 * as.vector(crossprod(Q, (Y - mu) * mu))
  }
  scale_y <- max(sqrt(mean(Y^2)), .Machine$double.eps)
  floor_y <- max(spec$log_pilot_floor_fraction * scale_y, .Machine$double.xmin)
  starts <- list(zero = rep(0, p),
    constant = as.vector(crossprod(Q, rep(log(max(mean(Y), floor_y)), n))),
    log_pilot = as.vector(crossprod(Q, log(pmax(Y, floor_y)))))
  # Opposite linear tilts explore basins that all three level/pilot starts can
  # miss. Q[, 2] is centered with unit norm, so this fixes the log-mean RMS at
  # 0.5 for every sample size without using the simulation RNG.
  if (J >= 1L) {
    tilt <- numeric(p); tilt[2L] <- spec$linear_tilt_rms * sqrt(n)
    starts$linear_positive <- tilt
    starts$linear_negative <- -tilt
  }
  if (!is.null(start_phi)) {
    stopifnot(length(start_phi) == p, all(is.finite(start_phi)))
    starts$bootstrap_original <- as.vector(start_phi)
  }
  # Deterministic starts only: fitting must not consume the simulation RNG.
  unique_starts <- list()
  for (name in names(starts)) {
    if (!any(vapply(unique_starts, function(x) max(abs(x - starts[[name]])) < 1e-12, logical(1))))
      unique_starts[[name]] <- starts[[name]]
  }
  gradient_scale <- max(1, sqrt(sum(Y^2)))
  candidates <- list(); diagnostics <- list()
  for (name in names(unique_starts)) {
    z <- tryCatch(optim(unique_starts[[name]], objective, gr = gradient, method = "BFGS",
      control = list(maxit = spec$maxit, reltol = spec$reltol)),
      error = function(e) list(convergence = NA_integer_, message = conditionMessage(e)))
    value <- grad <- Inf; rank <- 0L; mu <- G <- NULL
    reason <- if (is.null(z$message)) "" else z$message
    if (!is.null(z$par) && all(is.finite(z$par))) {
      value <- objective(z$par)
      if (is.finite(value)) {
        grad <- max(abs(gradient(z$par))) / gradient_scale
        mu <- exp(as.vector(Q %*% z$par))
        derivative_qr <- qr(Q * mu, tol = spec$rank_tolerance)
        rank <- derivative_qr$rank
        if (rank == p) G <- qr.Q(derivative_qr)
      }
    }
    valid <- isTRUE(z$convergence == 0L) && is.finite(value) &&
      is.finite(grad) && grad <= spec$gradient_tolerance && rank == p
    if (!valid && !nzchar(reason)) reason <- if (!isTRUE(z$convergence == 0L))
      "Optimizer did not converge" else if (!is.finite(value)) "Nonfinite objective" else
      if (!is.finite(grad) || grad > spec$gradient_tolerance) "Scaled gradient exceeds tolerance" else
      "Rank-deficient fitted derivative matrix"
    diagnostics[[name]] <- data.frame(start = name, convergence = z$convergence,
      objective = value, scaled_gradient = grad, derivative_rank = rank,
      valid = valid, message = reason)
    candidates[[name]] <- list(result = z, fitted = mu, G = G)
  }
  diagnostics <- do.call(rbind, diagnostics); rownames(diagnostics) <- NULL
  good <- which(diagnostics$valid)
  if (!length(good)) return(list(converged = FALSE,
    message = paste("No valid NLS start:", paste(diagnostics$start, diagnostics$message, collapse = "; ")),
    nls_diagnostics = diagnostics, nls_solver = spec$version, nls_basis = basis))
  selected <- good[which.min(diagnostics$objective[good])]
  chosen <- candidates[[diagnostics$start[selected]]]
  phi_hat <- chosen$result$par; fitted_val <- chosen$fitted
  eps_hat <- Y - fitted_val; G <- chosen$G
  list(residuals = eps_hat, sigma2_hat = mean(eps_hat^2), Sigma_hat_vec = eps_hat^2,
    F_hat = basis$W * fitted_val, G_hat = G, M_F_hat = diag(n) - tcrossprod(G),
    theta_hat = nls_raw_coefficients(phi_hat, basis), phi_hat = phi_hat,
    fitted = fitted_val, converged = TRUE, objective = diagnostics$objective[selected],
    nls_selected_start = diagnostics$start[selected], nls_diagnostics = diagnostics,
    nls_solver = spec$version, nls_basis = basis)
}

nls_fit_summary <- function(fit, draw = 0L) {
  d <- fit$nls_diagnostics
  if (is.null(d)) return(NULL)
  good <- d$valid
  spread <- if (any(good)) diff(range(d$objective[good])) else NA_real_
  best <- if (any(good)) min(d$objective[good]) else NA_real_
  data.frame(draw = draw, starts = nrow(d), valid_starts = sum(good),
    converged = isTRUE(fit$converged),
    selected_start = if (is.null(fit$nls_selected_start)) NA_character_ else fit$nls_selected_start,
    objective = best, objective_spread = spread,
    distinct_minima = is.finite(spread) && spread > nls_solver_spec()$objective_spread_tolerance * (1 + abs(best)),
    failed_starts = sum(!good))
}

normalize_variance_estimator <- function(variance_estimator) {
  variance_estimator <- tolower(trimws(as.character(variance_estimator)[[1L]]))
  allowed <- c("hc0", "hc1", "hc2", "hc3")
  if (!variance_estimator %in% allowed) {
    stop(sprintf(
      "Unsupported variance_estimator '%s'. Use one of: %s.",
      variance_estimator,
      paste(allowed, collapse = ", ")
    ))
  }
  variance_estimator
}

adjust_fit_variance <- function(fit, variance_estimator = "hc0") {
  variance_estimator <- normalize_variance_estimator(variance_estimator)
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
  }

  fit$sigma2_hat <- mean(sigma2_vec)
  fit$Sigma_hat_vec <- sigma2_vec
  fit$variance_estimator <- variance_estimator
  fit
}

# ============================================================
# Test Statistic Computation
# ============================================================

compute_test_stat_hom <- function(quad_form, sigma2, mat) {
  tr_center <- sum(diag(mat))
  tr_scale <- sum(mat^2)
  (quad_form / sigma2 - tr_center) / sqrt(2 * tr_scale)
}

compute_test_stat_het <- function(quad_form, mat, sigma2_vec) {
  B <- sweep(mat, 2, sigma2_vec, "*")
  tr_center <- sum(diag(mat) * sigma2_vec)
  tr_scale <- sum(B * t(B))
  (quad_form - tr_center) / sqrt(2 * tr_scale)
}

# Center and standard deviation in the units of the unscaled quadratic form.
# Homoskedastic calls supply a constant variance vector. The trace variance is
# exact for conditionally Gaussian errors; no fourth-moment term is added here.
quadratic_normalization <- function(mat, sigma2_vec) {
  B <- sweep(mat, 2, sigma2_vec, "*")
  c(center = sum(diag(mat) * sigma2_vec), scale = sqrt(2 * sum(B * t(B))))
}

compute_all_tests <- function(Y, X, eps_true, sigma2_true_vec, J, P, h_bw,
                              kernel_type, model_type, heteroskedastic,
                              include_true_M_route = TRUE,
                              H_list = NULL,
                              variance_estimator = "hc0",
                              return_details = FALSE,
                              true_mean = NULL) {
  n <- length(Y)
  if (!is.null(true_mean) && (length(true_mean) != n || any(!is.finite(true_mean)) || any(true_mean <= 0))) {
    stop("true_mean must contain n finite, strictly positive exponential-null means.")
  }
  if (return_details && !isTRUE(include_true_M_route)) {
    stop("return_details requires include_true_M_route=TRUE.")
  }

  if (model_type == "ols") {
    fit <- fit_ols(Y, X, J)
    M_proj <- fit$M_W
    M_full_proj <- fit$M_W
    fit$M_proj <- M_proj
  } else if (model_type == "nls") {
    fit <- fit_nls_model(Y, X, J)
    if (!fit$converged) {
      stats <- setNames(rep(NA_real_, count_stat_columns(model_type, include_true_M_route)),
                        stat_column_names(include_true_M_route))
      if (return_details) {
        return(list(stats = stats, components = NULL, converged = FALSE))
      }
      return(stats)
    }
    M_proj <- fit$M_F_hat
    fit$M_proj <- M_proj

    # Legacy constant null: theta_0=0, hence F_0=W. For a nonconstant
    # exponential-polynomial null, the caller supplies exp(W theta_0),
    # giving F_0=diag(true_mean) W. This is the Jacobian of the full fitted
    # model, including columns whose true coefficients are zero.
    # Under H1 the default constant-null route remains an oracle diagnostic.
    W_true <- build_W(X, J)
    if (!is.null(true_mean)) W_true <- sweep(W_true, 1L, true_mean, "*")
    M_full_proj <- diag(n) - safe_proj(W_true)
  } else {
    stop(sprintf("Unsupported model_type '%s'.", model_type))
  }

  fit <- adjust_fit_variance(fit, variance_estimator)

  eps_hat <- fit$residuals
  sigma2_hat <- fit$sigma2_hat
  sigma2_hat_vec <- fit$Sigma_hat_vec
  sigma2_true <- if (heteroskedastic) mean(sigma2_true_vec) else sigma2_true_vec[1]

  if (is.null(H_list)) {
    H_list <- build_H_list(X, P, h_bw, kernel_type)
  }

  add_oracle_route <- isTRUE(include_true_M_route)

  results <- numeric()
  components <- list()

  for (test_name in names(H_list)) {
    H <- H_list[[test_name]]
    M_corr <- M_proj %*% H %*% M_proj
    M_full <- M_full_proj %*% H %*% M_full_proj

    qf_resid_H <- as.numeric(crossprod(eps_hat, H %*% eps_hat))
    qf_true_H <- as.numeric(crossprod(eps_true, H %*% eps_true))
    qf_true_Mfull <- as.numeric(crossprod(eps_true, M_full %*% eps_true))

    if (heteroskedastic) {
      vals <- c(
        compute_test_stat_het(qf_resid_H, H, sigma2_hat_vec),
        compute_test_stat_het(qf_resid_H, H, sigma2_true_vec),
        compute_test_stat_het(qf_true_H, H, sigma2_true_vec),
        compute_test_stat_het(qf_resid_H, M_corr, sigma2_hat_vec),
        compute_test_stat_het(qf_resid_H, M_corr, sigma2_true_vec),
        compute_test_stat_het(qf_true_Mfull, M_full, sigma2_true_vec)
      )
      if (add_oracle_route) {
        vals <- c(vals,
                  compute_test_stat_het(qf_resid_H, M_full, sigma2_hat_vec),
                  compute_test_stat_het(qf_resid_H, M_full, sigma2_true_vec))
      }
    } else {
      vals <- c(
        compute_test_stat_hom(qf_resid_H, sigma2_hat, H),
        compute_test_stat_hom(qf_resid_H, sigma2_true, H),
        compute_test_stat_hom(qf_true_H, sigma2_true, H),
        compute_test_stat_hom(qf_resid_H, sigma2_hat, M_corr),
        compute_test_stat_hom(qf_resid_H, sigma2_true, M_corr),
        compute_test_stat_hom(qf_true_Mfull, sigma2_true, M_full)
      )
      if (add_oracle_route) {
        vals <- c(vals,
                  compute_test_stat_hom(qf_resid_H, sigma2_hat, M_full),
                  compute_test_stat_hom(qf_resid_H, sigma2_true, M_full))
      }
    }

    if (add_oracle_route) {
      vals <- vals[c(1:5, 7, 8, 6)]
    }

    names(vals) <- paste0(test_name, "_", stat_variant_names(include_true_M_route))
    results <- c(results, vals)

    if (return_details) {
      estimated_variances <- if (heteroskedastic) sigma2_hat_vec else rep(sigma2_hat, n)
      true_variances <- if (heteroskedastic) sigma2_true_vec else rep(sigma2_true, n)
      # The variance estimator is held fixed when F is replaced by F_0,
      # including its HC1/HC2 adjustment computed from the original fitted model.
      moments <- list(
        feas_corr = quadratic_normalization(M_corr, estimated_variances),
        knownf_corr = quadratic_normalization(M_full, estimated_variances),
        partinfeas_corr = quadratic_normalization(M_corr, true_variances),
        oraclem_corr = quadratic_normalization(M_full, true_variances),
        fullinfeas_corr = quadratic_normalization(M_full, true_variances)
      )
      components[[test_name]] <- data.frame(
        test_key = test_name,
        variant_key = decomposition_variants(),
        quadratic_form = c(rep(qf_resid_H, 4L), qf_true_Mfull),
        center = vapply(moments, `[[`, numeric(1), "center"),
        scale = vapply(moments, `[[`, numeric(1), "scale"),
        row.names = NULL
      )
    }
  }

  if (return_details) {
    return(list(stats = results, components = do.call(rbind, components), converged = TRUE))
  }
  results
}

# ============================================================
# Simulation runner
# ============================================================

run_simulation_config <- function(config) {
  config$scenario_name <- resolve_scenario_name(config)
  ensure_dir(results_dir(config))
  n_cores <- max(1L, as.integer(config$n_cores))

  cat(sprintf(
    "Simulation: scenario=%s, model=%s, n=%d, errors=%s, %s, delta_het=%.3f, kernel=%s, k_n=%d, h=%.4f, cores=%d\n",
    config$scenario_name,
    config$model_type,
    config$n,
    config$error_type,
    ifelse(config$heteroskedastic, "heteroskedastic", "homoskedastic"),
    config$delta_het,
    config$kernel_type,
    config$k_n,
    config$h_bw,
    n_cores
  ))
  cat(sprintf("MC replications: %d\n\n", config$M_sim))

  total_start <- proc.time()
  summary_rows <- list()

  run_single_replication <- function(rep_seed, J, n_cols) {
    failures_h0 <- 0L
    failures_h1 <- 0L

    set.seed(rep_seed)

    X <- runif(config$n, 0, 2)
    P <- bs(X, df = config$k_n, Boundary.knots = c(0, 2))
    H_list <- build_H_list(X, P, config$h_bw, config$kernel_type)

    data_h0 <- generate_data(
      config$n, X, "h0", config$gamma_val,
      config$error_type, config$heteroskedastic, config$delta_het
    )
    stats_h0 <- tryCatch(
      compute_all_tests(
        data_h0$Y, X, data_h0$eps, data_h0$sigma2_vec, J, P,
        config$h_bw, config$kernel_type, config$model_type,
        config$heteroskedastic, config$include_true_M_route, H_list,
        config$variance_estimator
      ),
      error = function(e) {
        failures_h0 <<- failures_h0 + 1L
        rep(NA_real_, n_cols)
      }
    )

    data_h1 <- generate_data(
      config$n, X, "h1", config$gamma_val,
      config$error_type, config$heteroskedastic, config$delta_het
    )
    stats_h1 <- tryCatch(
      compute_all_tests(
        data_h1$Y, X, data_h1$eps, data_h1$sigma2_vec, J, P,
        config$h_bw, config$kernel_type, config$model_type,
        config$heteroskedastic, config$include_true_M_route, H_list,
        config$variance_estimator
      ),
      error = function(e) {
        failures_h1 <<- failures_h1 + 1L
        rep(NA_real_, n_cols)
      }
    )

    list(
      stats_h0 = stats_h0,
      stats_h1 = stats_h1,
      failures_h0 = failures_h0,
      failures_h1 = failures_h1
    )
  }

  for (J in config$J_values) {
    cat(sprintf("J = %d ...\n", J))
    j_start <- proc.time()

    n_cols <- count_stat_columns(config$model_type, config$include_true_M_route)
    results_h0 <- matrix(NA_real_, nrow = config$M_sim, ncol = n_cols)
    results_h1 <- matrix(NA_real_, nrow = config$M_sim, ncol = n_cols)
    col_names <- stat_column_names(config$include_true_M_route)
    failures_h0 <- 0L
    failures_h1 <- 0L

    rep_seeds <- as.integer(config$seed + 100000L * as.integer(J + 1L) + seq_len(config$M_sim))

    if (n_cores > 1L && .Platform$OS.type != "windows") {
      rep_results <- parallel::mclapply(
        rep_seeds,
        run_single_replication,
        J = J,
        n_cols = n_cols,
        mc.cores = n_cores,
        mc.preschedule = TRUE
      )
    } else {
      rep_results <- vector("list", config$M_sim)
      for (m in seq_len(config$M_sim)) {
        if (m %% 200 == 0 || m == config$M_sim) {
          cat(sprintf("  replication %d/%d\n", m, config$M_sim))
        }
        rep_results[[m]] <- run_single_replication(rep_seeds[[m]], J, n_cols)
      }
    }

    for (m in seq_len(config$M_sim)) {
      rep_result <- rep_results[[m]]
      results_h0[m, ] <- rep_result$stats_h0
      results_h1[m, ] <- rep_result$stats_h1
      failures_h0 <- failures_h0 + rep_result$failures_h0
      failures_h1 <- failures_h1 + rep_result$failures_h1
    }

    colnames(results_h0) <- col_names
    colnames(results_h1) <- col_names

    result <- list(
      test_stats_h0 = results_h0,
      test_stats_h1 = results_h1,
      params = c(config, list(J = J)),
      summary = list(
        failures_h0 = failures_h0,
        failures_h1 = failures_h1,
        na_share_h0 = mean(is.na(results_h0)),
        na_share_h1 = mean(is.na(results_h1))
      )
    )

    filename <- result_file(config, J)
    saveRDS(result, filename)

    elapsed <- (proc.time() - j_start)[3]
    cat(sprintf(
      "  saved %s (%.1f sec, failures h0=%d, h1=%d)\n",
      filename, elapsed, failures_h0, failures_h1
    ))

    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      J = J,
      failures_h0 = failures_h0,
      failures_h1 = failures_h1,
      na_share_h0 = mean(is.na(results_h0)),
      na_share_h1 = mean(is.na(results_h1))
    )
  }

  total_elapsed <- (proc.time() - total_start)[3]
  cat(sprintf("\nDone! Total time: %.1f sec\n", total_elapsed))

  do.call(rbind, summary_rows)
}
