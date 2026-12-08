# Equivalence to the dense reference, paired conventional refits, and recovery.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1]])))
source(file.path(script_dir, "run_conference_bootstrap.R"))
near <- function(a, b, tolerance = 1e-7) stopifnot(isTRUE(all.equal(unname(a), unname(b), tolerance = tolerance, check.attributes = FALSE)))

set.seed(20261006)
n <- 55L; J <- 3L; B <- 19L
X <- runif(n, 0, 2)
H <- build_H_list(X, bs(X, df = 8, Boundary.knots = c(0, 2)), .05, "gaussian")
for (model in c("ols", "nls")) for (ve in c("hc0", "hc1", "hc2")) {
  Y <- exp(-.75 + 2 * X - X^2) + sqrt(exp(.5 * X) / heteroskedastic_variance_mean(.5)) * rnorm(n)
  fit <- fit_model_once(Y, X, J, model, ve)
  stopifnot(fit$converged)
  G <- conference_basis(fit)
  for (test in names(H)) near(conference_project(H[[test]], G), fit$M_proj %*% H[[test]] %*% fit$M_proj)
  for (mt in c("rademacher", "gaussian")) {
    V <- draw_bootstrap_multipliers(B, n, mt)
    fixed <- conference_fixed(fit, H, V)
    old_fixed <- fixed_projection_bootstrap(fit, H, V, ve)
    near(fixed$fixed, old_fixed$fixed); near(fixed$variance, old_fixed$variance)
    fresh <- conference_full(X, J, H, fit, V, model)
    legacy <- full_corrected_bootstrap_matrix(X, J, model, TRUE, H, fit$fitted, fit$Sigma_hat_vec, V, ve)
    near(fresh$corrected, legacy)
    if (model == "ols") near(fixed$variance, fresh$corrected)
    for (b in seq_len(B)) {
      basis <- if (model == "nls") fit$nls_basis else NULL
      start <- if (model == "nls") nls_bootstrap_start(fit$fitted, basis) else NULL
      star <- fit_model_once(fit$fitted + V[b, ] * sqrt(fit$Sigma_hat_vec), X, J, model, ve,
                            nls_basis = basis, nls_start_phi = start)
      if (!star$converged) next
      for (test in names(H)) {
        q <- as.numeric(crossprod(star$residuals, H[[test]] %*% star$residuals))
        near(fresh$conventional[b, test], compute_test_stat_het(q, H[[test]], star$Sigma_hat_vec))
      }
    }
  }
}
# An unsuccessful refit invalidates the SAME draw in both full methods.
calls <- 0L
fail_once <- function(...) {
  calls <<- calls + 1L
  if (calls == 2L) return(list(converged = FALSE))
  fit_model_once(...)
}
failed <- conference_full(X, J, H, fit, V, fit_function = fail_once)
stopifnot(all(is.na(failed$corrected[2, ])), all(is.na(failed$conventional[2, ])),
          identical(failed$failures$draw, 2L))

root <- tempfile("conference-check-")
a <- conference_defaults("smoke"); a$summary_every <- 1L
a$output_name <- "serial"; a$n_cores <- 1L
serial_dir <- run_conference(a, root)
serial <- read.csv(file.path(root, "tables", "serial", "replications.csv"))
a$output_name <- "parallel"; a$n_cores <- 2L
parallel_dir <- run_conference(a, root)
parallel_rows <- read.csv(file.path(root, "tables", "parallel", "replications.csv"))
stopifnot(identical(serial, parallel_rows))
# Simulate an interrupted run with one completed checkpoint missing, retaining
# other checkpoints byte-for-byte. Resume must recompute only that replication.
paths <- list.files(file.path(parallel_dir, "replications"), full.names = TRUE)
hash_before <- tools::md5sum(paths[-1])
unlink(paths[1])
run_conference(a, root)
stopifnot(identical(hash_before, tools::md5sum(paths[-1])),
          identical(parallel_rows, read.csv(file.path(root, "tables", "parallel", "replications.csv"))))
bad <- a; bad$B <- 29L
stopifnot(inherits(try(run_conference(bad, root), silent = TRUE), "try-error"))
bad <- a; bad$nls_solver <- "legacy_zero_start"
stopifnot(inherits(try(run_conference(bad, root), silent = TRUE), "try-error"))
bad <- a; bad$true_beta <- c(-.75, 2, -1)
stopifnot(inherits(try(run_conference(bad, root), silent = TRUE), "try-error"))
manifest_path <- file.path(parallel_dir, "manifest.rds")
original_manifest <- readRDS(manifest_path)
changed_manifest <- original_manifest; changed_manifest$source_md5[1] <- "changed"
conference_atomic_rds(changed_manifest, manifest_path)
stopifnot(inherits(try(run_conference(a, root), silent = TRUE), "try-error"))
conference_atomic_rds(original_manifest, manifest_path)
dir.create(file.path(parallel_dir, "RUNNING.lock"))
stopifnot(inherits(try(run_conference(a, root), silent = TRUE), "try-error"))
unlink(file.path(parallel_dir, "RUNNING.lock"), recursive = TRUE)
stopifnot(all(conference_tables(serial)$rejection_rates$common_valid == a$M_sim))
broken <- serial
i <- which(broken$n == 60 & broken$J == 0 & broken$dgp == "h0" & broken$test_key == "hw" & broken$method == "full_conventional")[1]
broken$pvalue[i] <- NA_real_; broken$valid_draws[i] <- B - 1L
s <- conference_tables(broken)$rejection_rates
stopifnot(all(s$common_valid[s$n == 60 & s$J == 0 & s$dgp == "h0" & s$test_key == "hw"] == a$M_sim - 1L))
# Reference-runner parity using the same revised fitter and seed/DGP definitions.
seed <- 400043L
old <- run_bootstrap_decomposition_rep(seed, 60L, 3L,
  modifyList(bootstrap_decomposition_defaults(), list(B = 19L)))
new <- conference_replication(seed, 60L, 3L, "h0", conference_defaults("smoke"))
for (v in c(fixed = "fixed_corrected", variance = "partial_corrected", full = "full_corrected")) {
  legacy_key <- names(c(fixed = "fixed_corrected", variance = "partial_corrected", full = "full_corrected"))[match(v, c("fixed_corrected", "partial_corrected", "full_corrected"))]
  x <- old$rows[old$rows$variant_key == legacy_key, ]
  y <- new$rows[new$rows$method == v, ]; y <- y[match(x$test_key, y$test_key), ]
  near(x$observed_stat, y$observed_stat); near(x$pvalue, y$pvalue, 1e-12); near(x$critical_value, y$critical_value)
}
qargs <- conference_defaults("smoke"); qargs$true_beta <- c(-.75, 2, -1); qargs$J_values <- 2:3
stopifnot(all(is.finite(conference_replication(300043L, 60L, 2L, "h0", qargs)$rows$pvalue)))
parsed <- parse_conference_args(c("profile=timing", "n_values=800,1600", "dgp_values=h0,h1", "M_sim=20"))
stopifnot(identical(parsed$n_values, c(800L, 1600L)), identical(parsed$dgp_values, c("h0", "h1")), parsed$M_sim == 20L)
cat("PASS: dense/low-rank parity; conventional draw formulas; OLS identity; HC0/1/2 and both multipliers; shared failures; serial/parallel parity; per-replication recovery; locks; changed-argument rejection; common-sample summaries; reference-runner parity with the revised fitter; quadratic mean; CLI grids.\n")
