script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script)
source(file.path(base, "run_growing_series.R"))
near <- function(a, b) stopifnot(isTRUE(all.equal(as.numeric(a), as.numeric(b),
  tolerance = 1e-9, check.attributes = FALSE)))
set.seed(701)
n <- 83L; k <- 17L; U <- gs_basis(runif(n), k)
y <- 1 + rnorm(n); E <- matrix(sample(c(-1, 1), n*79L, TRUE), n)
S <- tcrossprod(U); D <- diag(diag(S)); UE <- crossprod(U, E)
for (q in c(2L, 4L, 8L)) {
  G <- U[, 1:q, drop = FALSE]; R <- diag(n)-tcrossprod(G)
  e <- as.vector(R %*% y); cell <- gs_cell(U, y, k, q)
  near(cell$sigma2_hat, sum(e^2)/(n-q))
  DGE <- crossprod(D %*% G, E)
  boot <- gs_bootstrap(U, E, k, q, cell, UE, DGE)
  for (test in c("hw", "sl")) {
    H <- if (test == "hw") S else S-D
    A <- R %*% H %*% R
    near(cell$Q[test], crossprod(e, H %*% e))
    near(cell$trace_H[test], sum(diag(H)))
    near(cell$trace_H2[test], sum(H^2))
    near(cell$trace_A[test], sum(diag(A)))
    near(cell$trace_A2[test], sum(A^2))
    near(cell$diag_A2[test], sum(diag(A)^2))
    direct <- (colSums(E*(A %*% E))-sum(diag(A)))/sqrt(2*sum(A^2))
    near(boot[, test], direct)
    # Null-coefficient values have no effect on the residual-based statistics.
    shifted <- gs_cell(U, as.vector(y+G %*% rnorm(q)), k, q)
    near(shifted$Q, cell$Q); near(shifted$sigma2_hat, cell$sigma2_hat)
  }
  # Exact beta-tail formula agrees with the standard Gaussian F decomposition.
  qform <- cell$Q["hw"]; rss <- sum(e^2); r <- k-q
  near(pbeta(qform/rss, r/2, (n-k)/2, lower.tail = FALSE),
       pf((qform/r)/((rss-qform)/(n-k)), r, n-k, lower.tail = FALSE))
}
a <- gs_defaults(); a$n_values <- c(100L, 400L); a$B <- 39L
serial <- lapply(1:3, function(i) gs_replication(100L, i, a)$rows)
parallel <- parallel::mclapply(1:3, function(i) gs_replication(100L, i, a)$rows,
  mc.cores = 2L, mc.set.seed = FALSE)
stopifnot(identical(serial, parallel))
for (z in serial) {
  stopifnot(nrow(z) == 12L, !anyDuplicated(z[c("k_exponent", "q_exponent", "test")]),
    all(is.finite(as.matrix(z[c("known_conventional", "known_corrected",
      "feasible_conventional", "feasible_corrected", "bootstrap_pvalue")]))),
    all(z$bootstrap_pvalue >= 1/(a$B+1)), all(z$bootstrap_pvalue <= 1))
  h <- z[z$test == "hw", ]
  near(h$known_conventional, sqrt((h$k-h$q)/h$k)*h$known_corrected-h$q/sqrt(2*h$k))
}
cat("PASS: dense quadratic forms, both trace moments, diagonal moments, every bootstrap draw, null-coefficient invariance, exact Gaussian beta/F benchmark, conventional/corrected identity, and serial/parallel reproducibility.\n")
