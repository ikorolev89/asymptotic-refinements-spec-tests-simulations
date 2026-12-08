# Growing covariate dimension; additive Fourier tests and matched GAM signals.
ad_arg <- grep("^--file=", commandArgs(), value = TRUE)
ad_base <- if (length(ad_arg)) dirname(normalizePath(sub("^--file=", "", ad_arg[1]))) else
  normalizePath("Simulations/2026")
source(file.path(ad_base, "run_nonnested_series.R"))

ad_defaults <- function() {
  a <- gs_defaults(); a$M_reference <- 2000L; a$deltas <- c(.1, .2)
  a$output_name <- "additive_dimension_20261013"; a
}

ad_counts <- function(k, d) {
  as.integer((k-1L) %/% d + (seq_len(d) <= (k-1L) %% d))
}

ad_qr <- function(W) {
  z <- qr(W, LAPACK = FALSE)
  if (z$rank != ncol(W) || !identical(z$pivot, seq_len(ncol(W)))) stop("Basis rank loss or column pivoting.")
  qr.Q(z)
}

ad_basis <- function(X, k) {
  n <- nrow(X); d <- ncol(X); counts <- ad_counts(k, d)
  stopifnot(all(counts >= 1L))
  V <- matrix(1, n, k); cursor <- 1L
  for (j in seq_len(d)) for (r in seq_len(counts[j])) {
    ell <- ceiling(r/2)
    cursor <- cursor+1L
    V[, cursor] <- sqrt(2)*if (r %% 2L == 1L) cos(pi*ell*X[, j]) else sin(pi*ell*X[, j])
  }
  stopifnot(cursor == k)
  c_j <- vapply(counts %/% 2L, function(L) if (L == 0) 0 else 6/pi^2*sum(1/seq_len(L)^2), numeric(1))
  list(U = ad_qr(V), G = ad_qr(cbind(1, X)), raw = V, counts = counts,
    population_a = 1+sum(c_j), population_b = 1+sum(c_j^2))
}

ad_scenarios <- function(a, split) {
  null <- data.frame(alternative = "null", delta = 0)
  if (split == "reference") return(null)
  rbind(null, expand.grid(alternative = c("dense", "sparse"), delta = a$deltas, stringsAsFactors = FALSE))
}

ad_outcomes <- function(X, error, scenarios) {
  d <- ncol(X); mean_null <- 1+sqrt(3/d)*rowSums(X)
  signals <- cbind(null = 0, dense = sqrt(2/d)*rowSums(cos(pi*X)), sparse = sqrt(2)*cos(pi*X[, 1]))
  Y <- vapply(seq_len(nrow(scenarios)), function(s)
    mean_null+error+scenarios$delta[s]*signals[, scenarios$alternative[s]], numeric(nrow(X)))
  list(Y = Y, signals = signals, mean_null = mean_null)
}

# All scenarios share the sample matrices and the same frozen bootstrap draws.
# No variance estimator is held fixed across DGPs: RSS is recomputed for each.
ad_cell_rows <- function(X, basis, error, E, scenarios, meta, a) {
  n <- nrow(X); k <- ncol(basis$U); q <- ncol(basis$G)
  outcomes <- ad_outcomes(X, error, scenarios)
  cell <- ns_cell(basis$U, basis$G, outcomes$Y[, 1])
  residuals <- outcomes$Y-basis$G %*% crossprod(basis$G, outcomes$Y)
  score <- crossprod(basis$U, residuals)
  Q <- cbind(hw = colSums(score^2), sl = colSums(score^2)-colSums(rowSums(basis$U^2)*residuals^2))
  sig2 <- colSums(residuals^2)/(n-q)
  stopifnot(all(sig2 > 0), all(cell$trace_A2 > 0), cell$overlap_a >= 1-1e-8,
    cell$overlap_a <= q+1e-8, abs(cell$hw_trace_formula_error) < 1e-8)
  boot_sec <- 0; qb <- NULL
  if (a$B > 0L) {
    t0 <- proc.time()[["elapsed"]]
    qb <- ns_bootstrap_quadratics(crossprod(basis$U, E), crossprod(basis$G, E),
      crossprod(rowSums(basis$U^2)*basis$G, E), cell, k)
    boot_sec <- proc.time()[["elapsed"]]-t0
  }
  rows <- list(); df_mean <- cell$trace_H-q; df_var <- k-q
  df_diag_mean <- c(hw = k-q, sl = k-q-cell$trace_RDR)
  df_diag_var <- c(hw = k-q, sl = k-q-2*cell$cross_AD+cell$trace_RDR2)
  stopifnot(all(df_diag_var > 0))
  for (ti in seq_along(cell$Q)) {
    test <- names(cell$Q)[ti]
    b <- if (a$B > 0) (qb[, ti]-cell$trace_A[ti])/sqrt(2*cell$trace_A2[ti]) else NULL
    for (s in seq_len(nrow(scenarios))) {
      stat <- list()
      for (variance in c("known", "feasible")) {
        value <- Q[s, ti]/if (variance == "known") 1 else sig2[s]
        stat[[paste0(variance, "_conventional")]] <- (value-cell$trace_H[ti])/sqrt(2*cell$trace_H2[ti])
        stat[[paste0(variance, "_df")]] <- (value-df_mean[ti])/sqrt(2*df_var)
        stat[[paste0(variance, "_projected")]] <- (value-cell$trace_A[ti])/sqrt(2*cell$trace_A2[ti])
        stat[[paste0(variance, "_df_diagonal")]] <- (value-df_diag_mean[ti])/sqrt(2*df_diag_var[ti])
      }
      pv <- crit <- bm <- bsd <- NA_real_; affine_gap <- 0
      if (a$B > 0) {
        t0 <- proc.time()[["elapsed"]]
        pv <- (1+sum(b >= stat$feasible_projected))/(a$B+1)
        pvdf <- (1+sum((qb[, ti]-df_mean[ti])/sqrt(2*df_var) >= stat$feasible_df))/(a$B+1)
        affine_gap <- abs(pv-pvdf); stopifnot(affine_gap == 0)
        crit <- quantile(b, 1-a$alpha, type = 1, names = FALSE); bm <- mean(b); bsd <- sd(b)
        boot_sec <- boot_sec+proc.time()[["elapsed"]]-t0
      }
      signal <- scenarios$delta[s]*outcomes$signals[, scenarios$alternative[s]]
      centered_signal <- signal-basis$G %*% crossprod(basis$G, signal)
      row <- cbind(meta, scenarios[s, , drop = FALSE], data.frame(test = test, d = ncol(X),
        k = k, q = q, count_difference = k-q, min_terms = min(basis$counts), max_terms = max(basis$counts),
        term_counts = paste(basis$counts, collapse = ":"), sigma2_hat = sig2[s], quadratic = Q[s, ti],
        bootstrap_pvalue = pv, bootstrap_critical = crit, bootstrap_mean = bm, bootstrap_sd = bsd,
        bootstrap_df_pvalue_gap = affine_gap, overlap_a = cell$overlap_a, overlap_b = cell$overlap_b,
        population_a = basis$population_a, population_b = basis$population_b,
        trace_H = cell$trace_H[ti], trace_H2 = cell$trace_H2[ti], trace_A = cell$trace_A[ti],
        trace_A2 = cell$trace_A2[ti], diagonal_fraction = cell$diag_A2[ti]/cell$trace_A2[ti],
        max_series_leverage = cell$max_series_leverage, max_null_leverage = cell$max_null_leverage,
        sum_null_leverage2 = cell$sum_null_leverage2, hw_trace_formula_error = cell$hw_trace_formula_error,
        sample_signal2 = mean(signal^2), sample_residual_signal2 = mean(centered_signal^2)))
      for (method in names(stat)) row[[method]] <- stat[[method]]
      rows[[length(rows)+1L]] <- row
    }
  }
  list(rows = do.call(rbind, rows), bootstrap_sec = boot_sec)
}

ad_replication <- function(n, replication, split, a) {
  start <- proc.time()[["elapsed"]]
  data_seed <- as.integer(a$seed+10000L*match(n, a$n_values)+replication+if (split == "reference") 1000000L else 0L)
  set.seed(data_seed)
  ks <- as.integer(round(n^a$k_exponents*log(n)))
  dmax <- max(as.integer(round(max(ks)^a$q_exponents)))-1L
  Xall <- matrix(runif(n*dmax, -1, 1), n, dmax); error <- rnorm(n)
  t0 <- proc.time()[["elapsed"]]
  E <- if (a$B > 0L) matrix(sample(c(-1, 1), n*a$B, replace = TRUE), n, a$B) else NULL
  boot_sec <- proc.time()[["elapsed"]]-t0; scenarios <- ad_scenarios(a, split); rows <- list()
  for (j in seq_along(ks)) for (qp in a$q_exponents) {
    k <- ks[j]; q <- as.integer(round(k^qp)); d <- q-1L
    X <- Xall[, seq_len(d), drop = FALSE]; basis <- ad_basis(X, k)
    meta <- data.frame(split = split, n = n, replication = replication, data_seed = data_seed,
      k_exponent = a$k_exponents[j], q_exponent = qp, B = a$B)
    z <- ad_cell_rows(X, basis, error, E, scenarios, meta, a)
    rows[[length(rows)+1L]] <- z$rows; boot_sec <- boot_sec+z$bootstrap_sec
  }
  rows <- do.call(rbind, rows); rownames(rows) <- NULL
  list(rows = rows, runtime = data.frame(split = split, n = n, replication = replication,
    bootstrap_sec = boot_sec, total_sec = proc.time()[["elapsed"]]-start))
}

ad_run <- function(a = ad_defaults(), base_dir = ad_base) {
  stopifnot(a$M >= 1, a$M_reference >= 1, a$B >= 0, a$workers >= 1,
    all(a$deltas > 0), !anyDuplicated(a$deltas), !anyDuplicated(a$n_values),
    grepl("^[A-Za-z0-9_.-]+$", a$output_name))
  dimensions <- gs_dimensions(a); dimensions$d <- dimensions$q-1L
  dimensions$term_counts <- vapply(seq_len(nrow(dimensions)), function(i)
    paste(ad_counts(dimensions$k[i], dimensions$d[i]), collapse = ":"), character(1))
  stopifnot(all(dimensions$q >= 2), all(dimensions$r > 0), all(dimensions$k < dimensions$n))
  root <- file.path(base_dir, "results", a$output_name); out <- file.path(base_dir, "tables", a$output_name)
  dir.create(root, recursive = TRUE, showWarnings = FALSE); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(root, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run is locked; inspect owner before resuming.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  scientific <- a[setdiff(names(a), c("workers", "batch_size", "output_name"))]
  sources <- c("run_growing_series.R", "run_nonnested_series.R", "run_additive_dimension.R")
  hashes <- setNames(unname(tools::md5sum(file.path(base_dir, sources))), sources)
  mf <- file.path(root, "manifest.rds")
  if (file.exists(mf)) {
    manifest <- readRDS(mf)
    stopifnot(identical(manifest$scientific, scientific), identical(manifest$source_md5, hashes))
  } else {
    manifest <- list(scientific = scientific, source_md5 = hashes, started_at = Sys.time(),
      session = sessionInfo(), RNG_kind = RNGkind(),
      design = "Independent X_j~U[-1,1]; null mean 1+sqrt(3/d)*sum(X_j); Gaussian independent unit errors; q=d+1",
      basis = "Additive sqrt(2)cos(pi*l*X_j),sqrt(2)sin(pi*l*X_j); exactly k columns incl intercept, balanced counts with first coordinates getting leftover terms",
      signals = "Dense sqrt(2/d)*sum(cos(pi*X_j)); sparse sqrt(2)*cos(pi*X_1); both unit population variance and exactly in raw test span",
      reference = "Independent null replications for size-adjusted power; never reused in evaluation",
      variance = "RSS/(n-q), recomputed separately for each DGP",
      multiplier = "Rademacher; frozen projected matrix and scalar variance; shared draws and plus-one upper-tail p-values",
      thread_environment = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")))
    stopifnot(all(file.copy(file.path(base_dir, sources), file.path(root, sources))))
    saveRDS(manifest, mf)
  }
  write.csv(dimensions, file.path(out, "dimensions.csv"), row.names = FALSE)
  started <- proc.time()[["elapsed"]]; all_rows <- all_times <- list()
  for (split in c("reference", "evaluation")) for (n in a$n_values) {
    M <- if (split == "reference") a$M_reference else a$M
    paths <- file.path(root, sprintf("%s_n%d_rep%04d.rds", split, n, seq_len(M)))
    pending <- which(!file.exists(paths))
    for (idx in split(pending, ceiling(seq_along(pending)/a$batch_size))) {
      one <- function(i) tryCatch({
        z <- ad_replication(n, i, split, a); z$scientific <- scientific; z$source_md5 <- hashes
        temp <- paste0(paths[i], ".tmp"); saveRDS(z, temp)
        stopifnot(file.rename(temp, paths[i])); NULL
      }, error = function(e) sprintf("%s n=%d rep=%d: %s", split, n, i, conditionMessage(e)))
      errors <- if (a$workers > 1L) parallel::mclapply(idx, one, mc.cores = a$workers,
        mc.preschedule = TRUE, mc.set.seed = FALSE) else lapply(idx, one)
      errors <- Filter(Negate(is.null), errors)
      if (length(errors)) stop(paste(unlist(errors), collapse = "\n"))
      done <- sum(file.exists(paths))
      if (done %% 200L == 0L || done == M)
        cat(sprintf("%s n=%d: %d/%d samples saved; elapsed %.1fs\n", split, n, done, M, proc.time()[["elapsed"]]-started))
      flush.console()
    }
    saved <- lapply(paths, readRDS)
    for (i in seq_along(saved)) stopifnot(identical(saved[[i]]$scientific, scientific),
      identical(saved[[i]]$source_md5, hashes), all(saved[[i]]$rows$replication == i),
      all(saved[[i]]$rows$n == n), all(saved[[i]]$rows$split == split))
    key <- paste(split, n)
    all_rows[[key]] <- do.call(rbind, lapply(saved, `[[`, "rows"))
    all_times[[key]] <- do.call(rbind, lapply(saved, `[[`, "runtime"))
  }
  rows <- do.call(rbind, all_rows); runtime <- do.call(rbind, all_times)
  rownames(rows) <- rownames(runtime) <- NULL
  write.csv(rows, file.path(out, "replications.csv"), row.names = FALSE)
  write.csv(runtime, file.path(out, "runtime.csv"), row.names = FALSE)
  manifest$completed_at <- Sys.time(); manifest$last_session_sec <- proc.time()[["elapsed"]]-started
  saveRDS(manifest, mf)
  cat(sprintf("COMPLETE: %d paired samples, %d test/DGP/cell observations, %.1fs.\n",
    nrow(runtime), nrow(rows), manifest$last_session_sec))
  invisible(list(rows = rows, runtime = runtime))
}

if (sys.nframe() == 0L) {
  a <- ad_defaults()
  for (arg in commandArgs(trailingOnly = TRUE)) {
    p <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (length(p) != 2L || !p[1] %in% names(a)) stop("Unknown argument: ", arg)
    a[[p[1]]] <- if (p[1] == "output_name") p[2] else as.numeric(strsplit(p[2], ",", fixed = TRUE)[[1]])
  }
  ad_run(a)
}
