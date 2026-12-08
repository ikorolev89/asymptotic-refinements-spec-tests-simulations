script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "run_ellison_ellison.R"))
source(file.path(script_dir, "make_ellison_ellison_output.R"))
near <- function(a, b, tolerance = 1e-8) stopifnot(isTRUE(all.equal(unname(a), unname(b), tolerance = tolerance, check.attributes = FALSE)))

set.seed(517)
n <- 55; J <- 3
X <- runif(n, 0, 2); W <- build_W(X, J); G <- qr.Q(qr(W)); R <- diag(n) - tcrossprod(G)
Y <- 1 + rnorm(n); e <- as.vector(R %*% Y)
P <- bs(X, df = 8, Boundary.knots = c(0, 2))
matrices <- build_H_list(X, P, .08, "gaussian")
raw <- matrices$ker
row_weights <- sweep(raw, 1, rowSums(raw), "/")
near(rowSums(row_weights), rep(1, n))
matrices$ee_ker <- ee_normalized_kernel(raw)
near(matrices$ee_ker, (row_weights + t(row_weights)) / 2)
near(diag(matrices$ee_ker), rep(0, n))
legacy <- fit_ols(Y, X, J)
near(e, legacy$residuals)

for (test in names(matrices)) {
  H <- matrices[[test]]
  A <- R %*% H %*% R
  near(ee_project_matrix(H, G), A)
  s <- ee_statistics(e, H, G, allow_rank_fsc = test == "ee_ker")
  Q <- as.numeric(crossprod(e, H %*% e))
  # Published general FSC equals the sum of the indicated regression
  # coefficients, not the regressor count for arbitrary raw weight matrices.
  coefficients <- qr.solve(W, H %*% W)
  near(sum(diag(coefficients)), s["trace_PH"])
  near(s["trace_A"], sum(diag(H)) - sum(diag(coefficients)))
  near(s["known_full"], compute_test_stat_hom(Q, 1, A))
  near(s["feasible_full"], compute_test_stat_hom(Q, sum(e^2)/(n-J-1), A))
  near(s["known_mean"], (Q - sum(diag(A))) / sqrt(2 * sum(H^2)))
  near(s["known_mean"] / s["known_full"], sqrt(sum(A^2) / sum(H^2)))
  stopifnot(s["scale_A"] <= s["scale_H"] + 1e-10)
  if (test != "hw") {
    D <- diag(e)
    published <- Q / (sqrt(2) * sqrt(sum((D %*% H %*% D)^2))) +
      sum(diag(coefficients)) / (sqrt(2) * sqrt(sum(H^2)))
    near(s["ee_trace"], published)
    if (test == "ee_ker") near(s["ee_rank"] - s["ee_uncorrected"], (J+1) / sqrt(2 * sum(H^2)))
    else stopifnot(is.na(s["ee_rank"]))
  } else stopifnot(all(is.na(s[c("ee_trace", "ee_rank", "ee_uncorrected")])) )
  # Rescaling positive weights cannot alter any eligible test statistic.
  scaled <- ee_statistics(e, 3.7 * H, G)
  keys <- setdiff(ee_admissible_variants(test), "ee_rank")
  near(s[keys], scaled[keys])
  # The constant null is innocuous: all coefficient values in the OLS null
  # space produce the identical residual-based statistics.
  shifted <- as.vector(R %*% (Y + W %*% c(2, -.4, .2, .1)))
  near(s, ee_statistics(shifted, H, G, allow_rank_fsc = test == "ee_ker"))
}

# An independent Gaussian quadratic-form check of the exact known-variance
# centering/variance, conditional on a fixed design.
H <- matrices$ee_ker; A <- ee_project_matrix(H, G)
Z <- matrix(rnorm(30000 * n), ncol = n)
Q <- rowSums((Z %*% A) * Z)
center <- sum(diag(A)); scale <- sqrt(2 * sum(A^2))
stopifnot(abs(mean((Q-center)/scale)) < .025, abs(sd((Q-center)/scale)-1) < .035)

args <- ee_defaults(); args$n_values <- 40L; args$J_values <- c(0L, 3L)
args$M_sim <- 4L; args$make_plots <- FALSE; args$output_name <- "serial"
temp <- tempfile("ee-check-")
serial <- run_ellison_ellison(args, temp)
args$output_name <- "parallel"; args$n_cores <- 2L
parallel <- run_ellison_ellison(args, temp)
stopifnot(identical(serial$rows, parallel$rows))
stopifnot(inherits(try(run_ellison_ellison(args, temp), silent = TRUE), "try-error"))
tables <- ee_tables(serial$rows, serial$progress)
stopifnot(nrow(tables$size) == 62, all(tables$size$common_valid == 4L))
broken <- serial$rows; broken$ee_trace[broken$J == 0 & broken$test_key == "ker"][1] <- NA_real_
tab <- ee_tables(broken, serial$progress)$size
stopifnot(all(tab$common_valid[tab$J == 0 & tab$test_key == "ker"] == 3L))
cat("PASS: published FSC and denominator, kernel normalization, trace identity, projected matrix, canonical homoskedastic statistics, scale and coefficient invariance, Gaussian moments, reproducibility, and common-sample handling.\n")
