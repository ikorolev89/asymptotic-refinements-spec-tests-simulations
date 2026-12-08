script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script); source(file.path(base, "run_controlled_overlap.R"))
near <- function(a, b, tolerance = 1e-9) stopifnot(isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tolerance)))

# An equally spaced integration grid exactly orthogonalizes these frequencies,
# independently checking the two population overlap formulas.
x <- (seq_len(512L)-.5)/512L; k <- 47L; q <- 18L
U <- gs_basis(x, k); low <- co_fourier(x, 2:q); high <- co_fourier(x, k+seq_len(q-1L))
for (rho in c(1, .5, 0)) {
  G <- co_null_basis(low, high, rho); C <- crossprod(G, U)
  near(sum(C^2), 1+rho*(q-1))
  near(sum(tcrossprod(C)^2), 1+rho^2*(q-1))
}
set.seed(1753)
n <- 83L; k <- 17L; q <- 8L; x <- runif(n); y <- 1+rnorm(n)
U <- gs_basis(x, k); S <- tcrossprod(U); D <- diag(diag(S))
low <- co_fourier(x, 2:q); high <- co_fourier(x, k+seq_len(q-1L))
E <- matrix(sample(c(-1, 1), n*99L, TRUE), n); UE <- crossprod(U, E)
for (rho in c(1, .5, 0)) {
  G <- co_null_basis(low, high, rho); R <- diag(n)-tcrossprod(G); P <- diag(n)-R
  cell <- ns_cell(U, G, y); e <- as.vector(R %*% y)
  near(cell$overlap_a, sum(diag(S %*% P)))
  near(cell$overlap_b, sum(diag(S %*% P %*% S %*% P)))
  GE <- crossprod(G, E); DGE <- crossprod(D %*% G, E)
  qb <- ns_bootstrap_quadratics(UE, GE, DGE, cell, k)
  for (test in c("hw", "sl")) {
    H <- if (test == "hw") S else S-D; A <- R %*% H %*% R
    near(cell$Q[test], crossprod(e, H %*% e))
    near(cell$trace_A[test], sum(diag(A))); near(cell$trace_A2[test], sum(A^2))
    near(cell$diag_A2[test], sum(diag(A)^2))
    near(qb[, test], colSums(E*(A %*% E)))
  }
}
a <- co_defaults(); a$B <- 39L
serial <- lapply(1:3, function(i) co_replication(100L, i, a)$rows)
parallel <- parallel::mclapply(1:3, function(i) co_replication(100L, i, a)$rows,
  mc.cores = 2L, mc.set.seed = FALSE)
stopifnot(identical(serial, parallel))
for (i in 1:3) {
  z <- serial[[i]]; old <- gs_replication(100L, i, a)$rows
  stopifnot(nrow(z) == 36L, all(z$bootstrap_df_pvalue_gap == 0), all(z$high_start_index > z$k),
    !anyDuplicated(z[c("rho", "k_exponent", "q_exponent", "test")]))
  nested <- z[z$rho == 1, ]
  for (field in c("quadratic", "sigma2_hat", "known_conventional", "feasible_conventional",
    "bootstrap_pvalue", "trace_A", "trace_A2")) near(nested[[field]], old[[field]])
  near(nested$known_projected, old$known_corrected)
  near(nested$feasible_projected, old$feasible_corrected)
  near(nested$overlap_a, nested$q); near(nested$overlap_b, nested$q)
}
cat("PASS: exact population overlap on an integration grid; dense sample overlaps, quadratic forms, moments and bootstrap draws for all rho; rho=1 reproduces independent nested implementation; common seeds, affine p-values, and parallel reproducibility.\n")
