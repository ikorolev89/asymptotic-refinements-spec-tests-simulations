# Growing-dimensional, exactly nested linear nulls. Standalone exploratory run.
# Low-rank identities preserve the full Hong--White / Sun--Li quadratic forms.
gs_file <- function() {
  a <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(a)) normalizePath(sub("^--file=", "", a[1])) else
    normalizePath("Simulations/2026/run_growing_series.R")
}
gs_defaults <- function() list(n_values = c(100L, 400L, 800L, 1600L),
  k_exponents = c(.2, .25), q_exponents = c(.25, .5, .75),
  M = 1000L, B = 399L, alpha = .05, seed = 20261013L,
  workers = 2L, batch_size = 20L, output_name = "growing_series_20261013")

gs_dimensions <- function(a = gs_defaults()) {
  z <- expand.grid(n = a$n_values, k_exponent = a$k_exponents,
                   q_exponent = a$q_exponents)
  z$k <- as.integer(round(z$n^z$k_exponent * log(z$n)))
  z$q <- as.integer(round(z$k^z$q_exponent))
  z$r <- z$k - z$q
  z[order(z$n, z$k_exponent, z$q_exponent), ]
}

# Constant, cos(2*pi*x), sin(2*pi*x), cos(4*pi*x), ... on U[0,1].
# Unpivoted QR preserves each prefix space; q includes the intercept.
gs_basis <- function(x, k) {
  F <- matrix(1, length(x), k)
  if (k > 1L) for (j in 2:k) {
    frequency <- ceiling((j - 1L) / 2L)
    F[, j] <- sqrt(2) * if (j %% 2L == 0L) cos(2*pi*frequency*x) else sin(2*pi*frequency*x)
  }
  z <- qr(F, LAPACK = FALSE)
  if (z$rank != k || !identical(z$pivot, seq_len(k))) stop("Fourier basis lost rank or QR reordered columns.")
  qr.Q(z)
}

# Conditional traces and observed Q; no n-by-n matrices are formed.
gs_cell <- function(U, y, k, q) {
  n <- nrow(U); r <- k - q
  G <- U[, seq_len(q), drop = FALSE]
  V <- U[, seq.int(q + 1L, k), drop = FALSE]
  e <- as.vector(y - G %*% crossprod(G, y))
  d <- rowSums(U[, seq_len(k), drop = FALSE]^2)
  ell <- rowSums(G^2); vlev <- rowSums(V^2)
  C <- crossprod(G, d * G)
  hw <- sum(crossprod(V, e)^2)
  sl <- hw - sum(d * e^2)
  trace_A <- c(hw = r, sl = -q + sum(d * ell))
  trace_A2 <- c(hw = r, sl = r - 2*sum(d*vlev) + sum(d^2) -
    2*sum(d^2*ell) + sum(C^2))
  diag_A <- cbind(hw = vlev, sl = -ell + 2*d*ell - rowSums((G %*% C)*G))
  list(Q = c(hw = hw, sl = sl), sigma2_hat = sum(e^2)/(n-q),
    trace_H = c(hw = k, sl = 0), trace_H2 = c(hw = k, sl = k-sum(d^2)),
    trace_A = trace_A, trace_A2 = trace_A2, diag_A2 = colSums(diag_A^2),
    max_series_leverage = max(d), max_null_leverage = max(ell),
    sum_null_leverage2 = sum(ell^2), d = d, C = C)
}

# For a Rademacher multiplier matrix E (n x B):
# E' R(S-D)R E = ||V'E||^2 - [k - 2 (G'E)'G'DE + (G'E)'G'DG(G'E)].
# In the homoskedastic frozen-variance bootstrap sigma_hat cancels exactly.
gs_bootstrap <- function(U, E, k, q, cell, UE, DGE) {
  Gproj <- UE[seq_len(q), , drop = FALSE]
  hw <- colSums(UE[seq.int(q+1L, k), , drop = FALSE]^2)
  diag_quadratic <- k - 2*colSums(Gproj * DGE[seq_len(q), , drop = FALSE]) +
    colSums(Gproj * (cell$C %*% Gproj))
  values <- cbind(hw = hw, sl = hw - diag_quadratic)
  sweep(sweep(values, 2, cell$trace_A, "-"), 2, sqrt(2*cell$trace_A2), "/")
}

gs_replication <- function(n, replication, a) {
  start <- proc.time()[["elapsed"]]
  data_seed <- as.integer(a$seed + 10000L*match(n, a$n_values) + replication)
  set.seed(data_seed)
  ks <- as.integer(round(n^a$k_exponents * log(n)))
  U <- gs_basis(runif(n), max(ks))
  y <- 1 + rnorm(n) # Exactly specified for every q; conditional variance is one.
  E <- UE <- NULL; shared_boot_sec <- 0
  if (a$B > 0L) {
    bstart <- proc.time()[["elapsed"]]
    E <- matrix(sample(c(-1, 1), n*a$B, replace = TRUE), n, a$B)
    UE <- crossprod(U, E)
    shared_boot_sec <- proc.time()[["elapsed"]] - bstart
  }
  rows <- list(); boot_sec <- shared_boot_sec
  for (j in seq_along(ks)) {
    k <- ks[j]; qs <- as.integer(round(k^a$q_exponents))
    DGE <- NULL
    if (a$B > 0L) {
      bstart <- proc.time()[["elapsed"]]
      d <- rowSums(U[, seq_len(k), drop = FALSE]^2)
      DGE <- crossprod(d * U[, seq_len(max(qs)), drop = FALSE], E)
      boot_sec <- boot_sec + proc.time()[["elapsed"]] - bstart
    }
    for (l in seq_along(qs)) {
      q <- qs[l]; cell <- gs_cell(U, y, k, q)
      stopifnot(all(is.finite(cell$Q)), cell$sigma2_hat > 0,
        all(cell$trace_A2 > 0), all(cell$trace_H2 > 0))
      known_conv <- (cell$Q-cell$trace_H)/sqrt(2*cell$trace_H2)
      known_corr <- (cell$Q-cell$trace_A)/sqrt(2*cell$trace_A2)
      feasible_conv <- (cell$Q/cell$sigma2_hat-cell$trace_H)/sqrt(2*cell$trace_H2)
      feasible_corr <- (cell$Q/cell$sigma2_hat-cell$trace_A)/sqrt(2*cell$trace_A2)
      p_boot <- critical <- boot_mean <- boot_sd <- rep(NA_real_, 2L)
      if (a$B > 0L) {
        bstart <- proc.time()[["elapsed"]]
        b <- gs_bootstrap(U, E, k, q, cell, UE, DGE)
        # Plus-one rank p-value, with shared draws across all six dimension cells.
        p_boot <- (1 + colSums(sweep(b, 2, feasible_corr, ">=")))/(a$B+1)
        critical <- apply(b, 2, quantile, probs = 1-a$alpha, type = 1, names = FALSE)
        boot_mean <- colMeans(b); boot_sd <- apply(b, 2, sd)
        boot_sec <- boot_sec + proc.time()[["elapsed"]] - bstart
      }
      r <- k-q; z <- qnorm(1-a$alpha)
      # Independent exact Gaussian benchmarks for HW, including the RSS divisor.
      exact_p_known <- pchisq(cell$Q["hw"], r, lower.tail = FALSE)
      exact_p_feasible <- pbeta(cell$Q["hw"]/(cell$sigma2_hat*(n-q)),
        r/2, (n-k)/2, lower.tail = FALSE)
      exact_sizes <- c(
        known_conventional = pchisq(k+z*sqrt(2*k), r, lower.tail = FALSE),
        known_corrected = pchisq(r+z*sqrt(2*r), r, lower.tail = FALSE),
        feasible_conventional = pbeta((k+z*sqrt(2*k))/(n-q), r/2, (n-k)/2, lower.tail = FALSE),
        feasible_corrected = pbeta((r+z*sqrt(2*r))/(n-q), r/2, (n-k)/2, lower.tail = FALSE))
      for (test in c("hw", "sl")) {
        ti <- match(test, c("hw", "sl"))
        row <- data.frame(n = n, replication = replication, data_seed = data_seed,
          k_exponent = a$k_exponents[j], q_exponent = a$q_exponents[l],
          k = k, q = q, remaining_rank = r, test = test, B = a$B,
          sigma2_hat = cell$sigma2_hat, quadratic = cell$Q[test],
          known_conventional = known_conv[test], known_corrected = known_corr[test],
          feasible_conventional = feasible_conv[test], feasible_corrected = feasible_corr[test],
          bootstrap_pvalue = p_boot[ti], bootstrap_critical = critical[ti],
          bootstrap_mean = boot_mean[ti], bootstrap_sd = boot_sd[ti],
          trace_H = cell$trace_H[test], trace_H2 = cell$trace_H2[test],
          trace_A = cell$trace_A[test], trace_A2 = cell$trace_A2[test],
          diagonal_fraction = cell$diag_A2[test]/cell$trace_A2[test],
          conventional_oracle_mean = (cell$trace_A[test]-cell$trace_H[test])/sqrt(2*cell$trace_H2[test]),
          conventional_oracle_sd = sqrt(cell$trace_A2[test]/cell$trace_H2[test]),
          max_series_leverage = cell$max_series_leverage, max_null_leverage = cell$max_null_leverage,
          sum_null_leverage2 = cell$sum_null_leverage2,
          exact_known_pvalue = if (test == "hw") exact_p_known else NA_real_,
          exact_feasible_pvalue = if (test == "hw") exact_p_feasible else NA_real_)
        for (method in names(exact_sizes)) row[[paste0("exact_size_", method)]] <-
          if (test == "hw") exact_sizes[method] else NA_real_
        rows[[length(rows)+1L]] <- row
      }
    }
  }
  rows <- do.call(rbind, rows); rownames(rows) <- NULL
  list(rows = rows, runtime = data.frame(n = n, replication = replication,
    bootstrap_sec = boot_sec, total_sec = proc.time()[["elapsed"]]-start))
}

gs_run <- function(a = gs_defaults(), base_dir = dirname(gs_file())) {
  stopifnot(a$M >= 1, a$B >= 0, a$workers >= 1, a$alpha > 0, a$alpha < 1,
    !anyDuplicated(a$n_values), grepl("^[A-Za-z0-9_.-]+$", a$output_name))
  dimensions <- gs_dimensions(a)
  stopifnot(all(dimensions$q >= 1), all(dimensions$r > 0), all(dimensions$k < dimensions$n))
  root <- file.path(base_dir, "results", a$output_name)
  out <- file.path(base_dir, "tables", a$output_name)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(root, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run is locked; inspect its owner before resuming.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  scientific <- a[setdiff(names(a), c("workers", "batch_size", "output_name"))]
  source_path <- file.path(base_dir, "run_growing_series.R")
  hash <- unname(tools::md5sum(source_path))
  mf <- file.path(root, "manifest.rds")
  if (file.exists(mf)) {
    manifest <- readRDS(mf)
    stopifnot(identical(manifest$scientific, scientific), identical(manifest$source_md5, hash))
  } else {
    manifest <- list(scientific = scientific, source_md5 = hash, started_at = Sys.time(),
      session = sessionInfo(), RNG_kind = RNGkind(), design = "Uniform X; ordered Fourier prefixes; Y=1+N(0,1)",
      variance = "RSS/(n-q)", multiplier = "Rademacher; common draws; plus-one upper-tail p-value",
      thread_environment = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")))
    file.copy(source_path, file.path(root, "run_growing_series.R"))
    saveRDS(manifest, mf)
  }
  write.csv(dimensions, file.path(out, "dimensions.csv"), row.names = FALSE)
  started <- proc.time()[["elapsed"]]; all_rows <- all_times <- list()
  for (n in a$n_values) {
    paths <- file.path(root, sprintf("n%d_rep%04d.rds", n, seq_len(a$M)))
    pending <- which(!file.exists(paths))
    for (idx in split(pending, ceiling(seq_along(pending)/a$batch_size))) {
      one <- function(i) tryCatch({
        z <- gs_replication(n, i, a)
        z$scientific <- scientific; z$source_md5 <- hash
        temp <- paste0(paths[i], ".tmp")
        saveRDS(z, temp); stopifnot(file.rename(temp, paths[i])); NULL
      }, error = function(e) sprintf("n=%d rep=%d: %s", n, i, conditionMessage(e)))
      errors <- if (a$workers > 1L) parallel::mclapply(idx, one, mc.cores = a$workers,
        mc.preschedule = TRUE, mc.set.seed = FALSE) else lapply(idx, one)
      errors <- Filter(Negate(is.null), errors)
      if (length(errors)) stop(paste(unlist(errors), collapse = "\n"))
      cat(sprintf("n=%d: %d/%d paired samples saved; elapsed %.1fs\n", n,
        sum(file.exists(paths)), a$M, proc.time()[["elapsed"]]-started)); flush.console()
    }
    saved <- lapply(paths, readRDS)
    for (i in seq_along(saved)) stopifnot(identical(saved[[i]]$scientific, scientific),
      identical(saved[[i]]$source_md5, hash), all(saved[[i]]$rows$replication == i), all(saved[[i]]$rows$n == n))
    all_rows[[as.character(n)]] <- do.call(rbind, lapply(saved, `[[`, "rows"))
    all_times[[as.character(n)]] <- do.call(rbind, lapply(saved, `[[`, "runtime"))
  }
  rows <- do.call(rbind, all_rows); runtime <- do.call(rbind, all_times)
  rownames(rows) <- rownames(runtime) <- NULL
  write.csv(rows, file.path(out, "replications.csv"), row.names = FALSE)
  write.csv(runtime, file.path(out, "runtime.csv"), row.names = FALSE)
  manifest$completed_at <- Sys.time(); manifest$last_session_sec <- proc.time()[["elapsed"]]-started
  saveRDS(manifest, mf)
  cat(sprintf("COMPLETE: %d paired samples, %d test/cell observations, %.1fs this session.\n",
    nrow(runtime), nrow(rows), manifest$last_session_sec))
  invisible(list(rows = rows, runtime = runtime))
}

if (sys.nframe() == 0L) {
  a <- gs_defaults()
  for (arg in commandArgs(trailingOnly = TRUE)) {
    p <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (length(p) != 2L || !p[1] %in% names(a)) stop("Unknown argument: ", arg)
    a[[p[1]]] <- if (p[1] == "output_name") p[2] else as.numeric(strsplit(p[2], ",", fixed = TRUE)[[1]])
  }
  gs_run(a)
}
