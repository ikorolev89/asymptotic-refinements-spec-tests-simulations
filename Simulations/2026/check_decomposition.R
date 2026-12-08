# Algebraic and reproducibility checks; no Monte Carlo size assertions.
# Rscript Simulations/2026/check_decomposition.R

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1L]])))
source(file.path(script_dir, "run_decomposition.R"))

near <- function(x, y, tolerance = 1e-9) {
  stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = tolerance,
                             check.attributes = FALSE)))
}

set.seed(916)
X <- runif(100, 0, 2)
P <- bs(X, df = 12, Boundary.knots = c(0, 2))
H_list <- build_H_list(X, P, 0.04, "gaussian")
for (model in c("ols", "nls")) {
  for (het in c(FALSE, TRUE)) {
    data <- generate_data(100, X, heteroskedastic = het, delta_het = 0.5)
    for (estimator in c("hc0", "hc1", "hc2")) {
      result <- compute_all_tests(data$Y, X, data$eps, data$sigma2_vec, 3, P, 0.04,
                                  "gaussian", model, het, H_list = H_list,
                                  variance_estimator = estimator, return_details = TRUE)
      stopifnot(result$converged, identical(names(result$stats), stat_column_names(TRUE)))
      fit <- if (model == "ols") fit_ols(data$Y, X, 3) else fit_nls_model(data$Y, X, 3)
      fit$M_proj <- if (model == "ols") fit$M_W else fit$M_F_hat
      fit <- adjust_fit_variance(fit, estimator)
      # An independent QR residual-maker for the known null Jacobian F_0 = W.
      Q0 <- qr.Q(qr(build_W(X, 3)))
      M0 <- diag(100) - tcrossprod(Q0)
      projected_errors <- as.vector(M0 %*% data$eps)
      for (test in names(H_list)) {
        H <- H_list[[test]]
        a <- result$components[result$components$test_key == test, ]
        q_fitted <- as.numeric(crossprod(fit$residuals, H %*% fit$residuals))
        q_projected <- as.numeric(crossprod(projected_errors, H %*% projected_errors))
        near(a$quadratic_form, c(rep(q_fitted, 4), q_projected))
        near(a$center[4], a$center[5])
        near(a$scale[4], a$scale[5])
        expected <- (a$quadratic_form - a$center) / a$scale
        observed <- result$stats[paste0(test, "_", decomposition_variants())]
        near(observed, expected)
        near(observed[4] - observed[5], (q_fitted - q_projected) / a$scale[4])

        # Known F changes only the normalization matrix: even HC2 weights
        # must still use leverage from the fitted model, not leverage from F_0.
        A0 <- M0 %*% H %*% M0
        variance <- if (het) fit$Sigma_hat_vec else rep(fit$sigma2_hat, 100)
        near(a$center[2], sum(diag(A0) * variance))
        near(a$scale[2], sqrt(2 * sum(A0^2 * outer(variance, variance))))
        if (model == "ols") {
          near(observed[1], observed[2])
          near(observed[3], observed[4])
          near(observed[4], observed[5])
        }
      }
      lean <- compute_all_tests(data$Y, X, data$eps, data$sigma2_vec, 3, P, 0.04,
                                "gaussian", model, het, include_true_M_route = FALSE,
                                variance_estimator = estimator)
      stopifnot(identical(names(lean), stat_column_names(FALSE)), length(lean) == 18L)
      near(lean, result$stats[names(lean)])
    }
  }
}

# Nonconstant exponential null: validate population calibration and the full
# fitted-model Jacobian, including the zero cubic coefficient for J=3.
spec <- decomposition_null_spec(c(1, 2, -1), "mean_one")
near(spec$mean, 1)
near(decomposition_null_spec(c(1, 2, -1), "variance_one")$variance, 1)
stopifnot(inherits(try(decomposition_null_spec(0, "variance_one"), silent = TRUE), "try-error"))
parsed <- parse_decomposition_args(c("true_beta=1,2,-1", "null_calibration=mean_one", "J_values=2,3"))
near(parsed$true_beta, c(1, 2, -1))
for (J in 2:3) {
  W <- build_W(X, J)
  beta <- c(spec$beta, rep(0, J + 1L - length(spec$beta)))
  mu <- as.vector(exp(W %*% beta))
  F0 <- sweep(W, 1, mu, "*")
  numerical_F <- sapply(seq_along(beta), function(k) {
    d <- rep(0, length(beta)); d[k] <- 1e-5
    (exp(W %*% (beta+d)) - exp(W %*% (beta-d))) / 2e-5
  })
  near(F0, numerical_F, tolerance = 1e-7)
  G0 <- qr.Q(qr(F0)); M0 <- diag(length(X)) - tcrossprod(G0)
  # Intercept calibration rescales the Jacobian without changing its span.
  near(M0, diag(length(X)) - tcrossprod(qr.Q(qr(3 * F0))))
  stopifnot(max(abs(M0 - (diag(length(X)) - tcrossprod(qr.Q(qr(W)))))) > 1e-4)
  result <- compute_all_tests(mu + data$eps, X, data$eps, data$sigma2_vec, J, P, .04,
    "gaussian", "nls", TRUE, H_list = H_list, variance_estimator = "hc1",
    return_details = TRUE, true_mean = mu)
  stopifnot(result$converged)
  for (test in names(H_list)) {
    A0 <- M0 %*% H_list[[test]] %*% M0
    q <- as.numeric(crossprod(M0 %*% data$eps, H_list[[test]] %*% M0 %*% data$eps))
    center <- sum(diag(A0) * data$sigma2_vec)
    scale <- sqrt(2 * sum(A0^2 * outer(data$sigma2_vec, data$sigma2_vec)))
    a <- result$components[result$components$test_key == test, ]
    near(a$quadratic_form[5], q)
    near(a$center[4:5], rep(center, 2)); near(a$scale[4:5], rep(scale, 2))
    near(result$stats[paste0(test, "_fullinfeas_corr")], (q-center)/scale)
  }
}
# Explicit mean-one oracle must preserve the existing constant-null results.
legacy_args <- list(data$Y, X, data$eps, data$sigma2_vec, 3, P, .04, "gaussian", "nls", TRUE)
near(do.call(compute_all_tests, legacy_args),
     do.call(compute_all_tests, c(legacy_args, list(true_mean = rep(1, length(X))))))

original_fit <- fit_nls_model
fit_nls_model <- function(...) list(converged = FALSE)
failed <- compute_all_tests(data$Y, X, data$eps, data$sigma2_vec, 3, P, 0.04,
                             "gaussian", "nls", TRUE, return_details = TRUE)
stopifnot(!failed$converged, all(is.na(failed$stats)),
          identical(names(failed$stats), stat_column_names(TRUE)))
fit_nls_model <- original_fit

# Use a temporary output tree for serial/parallel and output checks.
cfg <- make_stage_config("nls", 60, TRUE, 0.5, c(0L, 3L), 5L, "serial", 1L)
cfg$base_dir <- tempfile("decomposition-check-")
cfg$variance_estimator <- "hc2"
misspecified <- cfg; misspecified$true_beta <- c(1, 2, -1)
stopifnot(inherits(try(run_decomposition_config(misspecified), silent = TRUE), "try-error"))
serial <- run_decomposition_config(cfg)
cfg$scenario_name <- "parallel"
cfg$n_cores <- 2L
parallel <- run_decomposition_config(cfg)
for (j in names(serial)) {
  stopifnot(identical(serial[[j]]$test_stats_h0, parallel[[j]]$test_stats_h0),
            identical(serial[[j]]$decomposition_components_h0, parallel[[j]]$decomposition_components_h0))
}
tables <- decomposition_tables(serial)
stopifnot(nrow(tables$size) == 2 * 3 * 5, nrow(tables$paired_errors) == 2 * 3 * 8,
          nrow(tables$normalization_errors) == 2 * 3 * 4 * 2)
for (result in serial) {
  for (test in names(test_label_map())) {
    s <- result$test_stats_h0[, paste0(test, "_", decomposition_variants())]
    contrasts <- s %*% t(decomposition_contrasts())
    near(contrasts[, "total_to_projected_oracle"],
         contrasts[, "normalization_total"] + contrasts[, "residual_approximation"])
    near(contrasts[, "interaction"],
         contrasts[, "F_estimated_variance"] - contrasts[, "F_known_variance"])
  }
}
# Missing/nonfinite draws must be excluded for every version on the same basis.
damaged <- serial
damaged[[1]]$test_stats_h0[1, "hw_knownf_corr"] <- NA_real_
damaged[[1]]$test_stats_h0[2, "hw_fullinfeas_corr"] <- Inf
dt <- decomposition_tables(damaged)$size
stopifnot(all(dt$common_valid[dt$J == 0 & dt$test_key == "hw"] == 3))
legacy <- serial
legacy[[1]]$test_stats_h0 <- legacy[[1]]$test_stats_h0[, stat_column_names(FALSE)]
stopifnot(inherits(try(decomposition_tables(legacy), silent = TRUE), "try-error"))
stopifnot(inherits(try(run_decomposition_config(cfg), silent = TRUE), "try-error"))

# The canonical runner/output still accepts both newly generated and legacy
# result layouts. Keep all generated verification files in the temporary tree.
source(file.path(script_dir, "make_output.R"))
cfg$scenario_name <- "canonical"
cfg$n_cores <- 1L
cfg$M_sim <- 3L
cfg$alpha <- 0.05
cfg$make_plots <- FALSE
invisible(capture.output(run_simulation_config(cfg)))
invisible(capture.output(make_output_config_main(cfg)))
stopifnot(file.exists(table_file(cfg, "decomposition_size")))
canonical <- lapply(cfg$J_values, function(J) readRDS(result_file(cfg, J)))
for (result in canonical) {
  cfg$scenario_name <- "legacy"
  ensure_dir(results_dir(cfg))
  for (sample in c("test_stats_h0", "test_stats_h1")) {
    result[[sample]] <- result[[sample]][, !grepl("knownf_corr$", colnames(result[[sample]])), drop = FALSE]
  }
  saveRDS(result, result_file(cfg, result$params$J))
}
invisible(capture.output(make_output_config_main(cfg)))
stopifnot(file.exists(table_file(cfg, "size_all")), !file.exists(table_file(cfg, "decomposition_size")))

# Check only the existing paper-table lookup function, without executing the
# paper builder or rewriting manuscript inputs.
builder <- parse(file.path(script_dir, "build_paper_inputs.R"))
lookup <- Filter(function(expr) is.call(expr) && identical(expr[[1]], as.name("<-")) &&
                   identical(expr[[2]], as.name("no_boot_diag_values")), as.list(builder))
lookup_env <- new.env()
lookup_env$fmt_cell <- function(x) sprintf("%.3f", x)
eval(lookup[[1]], lookup_env)
fixture <- data.frame(n = 100, test = "Hong-White", J = 0,
                       variant_short = "Projected oracle", k_label = c("klow", "k0", "khigh"),
                       rejection_rate = c(.04, .05, .06))
stopifnot(identical(unname(lookup_env$no_boot_diag_values(fixture, 100, "Hong-White", 0,
                                                        "Fully infeasible, corrected")), c("0.040", "0.050", "0.060")))
cat("PASS: formulas, nonconstant-null Jacobian and calibration, OLS identities, fixed HC weights, failure names, contrasts, common draws, serial/parallel reproducibility, overwrite protection, and canonical/legacy output compatibility.\n")
