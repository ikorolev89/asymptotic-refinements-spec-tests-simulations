script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script)
source(file.path(base, "run_nonnested_series.R"))
near <- function(a, b, tolerance = 1e-9) stopifnot(isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tolerance)))
set.seed(1013)
n <- 83L; k <- 17L; x <- runif(n); U <- gs_basis(x, k)
Gmax <- ns_polynomials(x, 8L); y <- 1+rnorm(n)
E <- matrix(sample(c(-1, 1), n*99L, TRUE), n)
S <- tcrossprod(U); D <- diag(diag(S)); UE <- crossprod(U, E)
for (q in c(2L, 4L, 8L)) {
  G <- Gmax[, 1:q, drop = FALSE]; P <- tcrossprod(G); R <- diag(n)-P
  # Independently formed raw polynomial design gives the same space here.
  W <- outer(x, 0:(q-1L), `^`); WQ <- qr.Q(qr(W))
  near(P, tcrossprod(WQ), tolerance = 1e-8)
  e <- as.vector(R %*% y); cell <- ns_cell(U, G, y)
  near(cell$sigma2_hat, sum(e^2)/(n-q))
  near(cell$overlap_a, sum(diag(S %*% P)))
  near(cell$overlap_b, sum(diag(S %*% P %*% S %*% P)))
  near(cell$hw_idempotence_gap, cell$overlap_a-cell$overlap_b)
  GE <- crossprod(G, E); DGE <- crossprod(D %*% G, E)
  qb <- ns_bootstrap_quadratics(UE, GE, DGE, cell, k)
  for (test in c("hw", "sl")) {
    H <- if (test == "hw") S else S-D
    A <- R %*% H %*% R
    near(cell$Q[test], crossprod(e, H %*% e))
    near(cell$trace_H[test], sum(diag(H))); near(cell$trace_H2[test], sum(H^2))
    near(cell$trace_A[test], sum(diag(A))); near(cell$trace_A2[test], sum(A^2))
    near(cell$diag_A2[test], sum(diag(A)^2))
    near(qb[, test], colSums(E*(A %*% E)))
    shifted <- ns_cell(U, G, as.vector(y+G %*% rnorm(q)))
    near(shifted$Q, cell$Q); near(shifted$sigma2_hat, cell$sigma2_hat)
  }
  # The general formulas must recover the separately implemented nested case.
  nested <- ns_cell(U, U[, 1:q, drop = FALSE], y)
  old <- gs_cell(U, y, k, q)
  for (field in c("Q", "sigma2_hat", "trace_H", "trace_H2", "trace_A", "trace_A2", "diag_A2")) near(nested[[field]], old[[field]])
  near(nested$overlap_a, q); near(nested$overlap_b, q)
}
# Independent conditional Gaussian moment check for a non-idempotent matrix.
set.seed(175)
G <- Gmax; R <- diag(n)-tcrossprod(G); cell <- ns_cell(U, G, y)
Z <- matrix(rnorm(n*30000L), n)
for (test in c("hw", "sl")) {
  H <- if (test == "hw") S else S-D
  A <- R %*% H %*% R
  t <- (colSums(Z*(A %*% Z))-cell$trace_A[test])/sqrt(2*cell$trace_A2[test])
  stopifnot(abs(mean(t)) < .03, abs(sd(t)-1) < .03)
}
a <- ns_defaults(); a$B <- 39L
serial <- lapply(1:3, function(i) ns_replication(100L, i, a)$rows)
parallel <- parallel::mclapply(1:3, function(i) ns_replication(100L, i, a)$rows,
  mc.cores = 2L, mc.set.seed = FALSE)
stopifnot(identical(serial, parallel))
for (z in serial) stopifnot(nrow(z) == 12L, all(z$bootstrap_df_pvalue_gap == 0),
  all(z$overlap_b <= z$overlap_a+1e-8), all(z$overlap_a <= z$q+1e-8),
  all(is.finite(z$feasible_df_diagonal)))
cat("PASS: raw-polynomial equivalence; dense overlap, trace, diagonal and bootstrap identities; coefficient invariance; nested-regression equivalence; conditional Gaussian moments; affine bootstrap invariance; serial/parallel reproducibility.\n")
