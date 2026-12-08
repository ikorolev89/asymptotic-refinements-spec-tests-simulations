script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script); source(file.path(base, "run_additive_dimension.R"))
near <- function(x, y, tolerance = 1e-9)
  stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tolerance)))
a <- ad_defaults(); a$B <- 39L
set.seed(1739); n <- 91L; k <- 19L; d <- 4L
X <- matrix(runif(n*d, -1, 1), n); error <- rnorm(n)
basis <- ad_basis(X, k); U <- basis$U; G <- basis$G
S <- tcrossprod(U); P <- tcrossprod(G); R <- diag(n)-P; D <- diag(diag(S))
sc <- ad_scenarios(a, "evaluation"); Y <- ad_outcomes(X, error, sc)
near(G %*% crossprod(G, Y$mean_null), Y$mean_null)
near(U %*% crossprod(U, Y$signals), Y$signals)
stopifnot(ncol(U) == k, ncol(G) == d+1, sum(basis$counts) == k-1,
  max(basis$counts)-min(basis$counts) <= 1)
E <- matrix(sample(c(-1, 1), n*a$B, TRUE), n)
meta <- data.frame(split = "evaluation", n = n, replication = 1, data_seed = 1739,
  k_exponent = .2, q_exponent = .5, B = a$B)
z <- ad_cell_rows(X, basis, error, E, sc, meta, a)$rows
for (test in c("hw", "sl")) {
  H <- if (test == "hw") S else S-D; A <- R %*% H %*% R
  qboot <- colSums(E*(A %*% E))
  trace_A <- sum(diag(A)); trace_A2 <- sum(A^2)
  for (s in seq_len(nrow(sc))) {
    row <- z[z$test == test & z$alternative == sc$alternative[s] & z$delta == sc$delta[s], ]
    resid <- as.vector(R %*% Y$Y[, s]); Q <- as.numeric(crossprod(resid, H %*% resid))
    sig2 <- sum(resid^2)/(n-d-1)
    near(row$quadratic, Q); near(row$sigma2_hat, sig2)
    near(row$trace_A, trace_A); near(row$trace_A2, trace_A2)
    near(row$known_projected, (Q-trace_A)/sqrt(2*trace_A2))
    near(row$feasible_projected, (Q/sig2-trace_A)/sqrt(2*trace_A2))
    near(row$bootstrap_pvalue, (1+sum(qboot >= Q/sig2))/(a$B+1))
    near(row$overlap_a, sum(diag(S %*% P)))
    near(row$overlap_b, sum(diag(S %*% P %*% S %*% P)))
  }
}

# Product quadrature checks population moments and the explicit Fourier overlap.
t <- -1+(seq_len(300)-.5)*2/300
Xgrid <- as.matrix(expand.grid(t, t)); g <- ad_basis(Xgrid, 13L)
v <- ad_outcomes(Xgrid, rep(0, nrow(Xgrid)), sc)$signals[, c("dense", "sparse")]
near(colMeans(v), c(0, 0)); near(colMeans(v^2), c(1, 1))
near(crossprod(cbind(1, Xgrid), v)/nrow(Xgrid), rep(0, 6), tolerance = 1e-8)
C <- crossprod(g$G, g$U)
near(sum(C^2), g$population_a, tolerance = 2e-4)
near(sum(tcrossprod(C)^2), g$population_b, tolerance = 3e-4)

# Full small-grid comparisons, common-random-number identities, and determinism.
serial <- lapply(1:3, function(i) ad_replication(100L, i, "evaluation", a)$rows)
parallel <- parallel::mclapply(1:3, function(i) ad_replication(100L, i, "evaluation", a)$rows,
  mc.cores = 2L, mc.set.seed = FALSE)
stopifnot(identical(serial, parallel))
for (z in serial) {
  stopifnot(nrow(z) == 60L, all(z$bootstrap_df_pvalue_gap == 0),
    all(z$q == round(z$k^z$q_exponent)), all(z$d == z$q-1),
    !anyDuplicated(z[c("k_exponent", "q_exponent", "test", "alternative", "delta")]))
  single <- z[z$d == 1 & z$alternative != "null", ]
  x <- single[single$alternative == "dense", ]; y <- single[single$alternative == "sparse", ]
  near(x$feasible_projected, y$feasible_projected); near(x$bootstrap_pvalue, y$bootstrap_pvalue)
}
ref <- ad_replication(100L, 1L, "reference", a)$rows
stopifnot(nrow(ref) == 12L, all(ref$alternative == "null"), !any(ref$data_seed %in% serial[[1]]$data_seed))

# Exercise checkpoint creation, source snapshots, export, and exact resume.
a$M <- 2L; a$M_reference <- 2L; a$n_values <- 100L; a$output_name <- "check"
temp <- tempfile("additive-dimension-check-"); dir.create(temp)
sources <- c("run_growing_series.R", "run_nonnested_series.R", "run_additive_dimension.R")
stopifnot(all(file.copy(file.path(base, sources), temp)))
first <- ad_run(a, temp); resumed <- ad_run(a, temp)
stopifnot(identical(first$rows, resumed$rows), identical(first$runtime, resumed$runtime),
  nrow(first$rows) == 144L, !dir.exists(file.path(temp, "results", "check", "RUNNING.lock")))
unlink(temp, recursive = TRUE)
cat("PASS: matched signals, balanced dimensions, population moments/overlap, dense matrix statistics and bootstrap, paired DGPs, independent reference seeds, serial/parallel identity, checkpoint/export/resume.\n")
