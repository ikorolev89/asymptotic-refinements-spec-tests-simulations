# One-covariate size experiment with population overlap controlled by rho.
co_arg <- grep("^--file=", commandArgs(), value = TRUE)
co_base <- if (length(co_arg)) dirname(normalizePath(sub("^--file=", "", co_arg[1]))) else
  normalizePath("Simulations/2026")
source(file.path(co_base, "run_nonnested_series.R"))

co_defaults <- function() {
  a <- gs_defaults(); a$rho_values <- c(1, .5, 0)
  a$output_name <- "controlled_overlap_20261013"; a
}

co_fourier <- function(x, indices) {
  vapply(indices, function(j) {
    if (j == 1L) return(rep(1, length(x)))
    frequency <- ceiling((j-1L)/2L)
    sqrt(2)*if (j %% 2L == 0L) cos(2*pi*frequency*x) else sin(2*pi*frequency*x)
  }, numeric(length(x)))
}

# These are functions of each observation's scalar x, not mixtures of fitted
# sample-orthogonalized columns. Thus rho controls population overlap only.
co_null_basis <- function(low, high, rho) {
  W <- cbind(1, sqrt(rho)*low+sqrt(1-rho)*high)
  z <- qr(W, LAPACK = FALSE)
  if (z$rank != ncol(W) || !identical(z$pivot, seq_len(ncol(W)))) stop("Null basis lost rank or QR reordered columns.")
  qr.Q(z)
}

co_cell_rows <- function(cell, n, k, q, rho, kp, qp, replication, data_seed, B, alpha,
                         UE = NULL, GE = NULL, DGE = NULL, high_start_index) {
  mu_df <- cell$trace_H-q; nu_df <- k-q
  stats <- list()
  for (variance in c("known", "feasible")) {
    v <- if (variance == "known") 1 else cell$sigma2_hat
    stats[[paste0(variance, "_conventional")]] <- (cell$Q/v-cell$trace_H)/sqrt(2*cell$trace_H2)
    stats[[paste0(variance, "_df")]] <- (cell$Q/v-mu_df)/sqrt(2*nu_df)
    stats[[paste0(variance, "_projected")]] <- (cell$Q/v-cell$trace_A)/sqrt(2*cell$trace_A2)
  }
  mu_df_diag <- c(hw = nu_df, sl = nu_df-cell$trace_RDR)
  nu_df_diag <- c(hw = nu_df, sl = nu_df-2*cell$cross_AD+cell$trace_RDR2)
  stopifnot(all(nu_df_diag > 0))
  stats$known_df_diagonal <- (cell$Q-mu_df_diag)/sqrt(2*nu_df_diag)
  stats$feasible_df_diagonal <- (cell$Q/cell$sigma2_hat-mu_df_diag)/sqrt(2*nu_df_diag)
  pv <- crit <- boot_mean <- boot_sd <- c(hw = NA_real_, sl = NA_real_)
  affine_gap <- c(hw = 0, sl = 0); boot_sec <- 0
  if (B > 0L) {
    start <- proc.time()[["elapsed"]]
    qb <- ns_bootstrap_quadratics(UE, GE, DGE, cell, k)
    b <- sweep(sweep(qb, 2, cell$trace_A, "-"), 2, sqrt(2*cell$trace_A2), "/")
    pv <- (1+colSums(sweep(b, 2, stats$feasible_projected, ">=")))/(B+1)
    bdf <- sweep(qb, 2, mu_df, "-")/sqrt(2*nu_df)
    pvdf <- (1+colSums(sweep(bdf, 2, stats$feasible_df, ">=")))/(B+1)
    affine_gap <- abs(pv-pvdf); stopifnot(all(affine_gap == 0))
    crit <- apply(b, 2, quantile, probs = 1-alpha, type = 1, names = FALSE)
    boot_mean <- colMeans(b); boot_sd <- apply(b, 2, sd)
    boot_sec <- proc.time()[["elapsed"]]-start
  }
  rows <- lapply(c("hw", "sl"), function(test) {
    ti <- match(test, c("hw", "sl"))
    row <- data.frame(n = n, replication = replication, data_seed = data_seed, rho = rho,
      k_exponent = kp, q_exponent = qp, k = k, q = q, count_difference = k-q, test = test,
      B = B, high_start_index = high_start_index,
      sigma2_hat = cell$sigma2_hat, quadratic = cell$Q[test],
      bootstrap_pvalue = pv[ti], bootstrap_critical = crit[ti], bootstrap_mean = boot_mean[ti],
      bootstrap_sd = boot_sd[ti], bootstrap_df_pvalue_gap = affine_gap[ti],
      overlap_a = cell$overlap_a, overlap_b = cell$overlap_b,
      population_a = 1+rho*(q-1), population_b = 1+rho^2*(q-1),
      trace_H = cell$trace_H[test], trace_H2 = cell$trace_H2[test],
      trace_A = cell$trace_A[test], trace_A2 = cell$trace_A2[test],
      diagonal_fraction = cell$diag_A2[test]/cell$trace_A2[test],
      conventional_oracle_mean = (cell$trace_A[test]-cell$trace_H[test])/sqrt(2*cell$trace_H2[test]),
      df_oracle_mean = (cell$trace_A[test]-mu_df[test])/sqrt(2*nu_df),
      df_oracle_sd = sqrt(cell$trace_A2[test]/nu_df),
      max_series_leverage = cell$max_series_leverage, max_null_leverage = cell$max_null_leverage,
      sum_null_leverage2 = cell$sum_null_leverage2,
      hw_idempotence_gap = cell$hw_idempotence_gap, hw_trace_formula_error = cell$hw_trace_formula_error)
    for (method in names(stats)) row[[method]] <- stats[[method]][test]
    row
  })
  list(rows = do.call(rbind, rows), bootstrap_sec = boot_sec)
}

co_replication <- function(n, replication, a) {
  start <- proc.time()[["elapsed"]]
  data_seed <- as.integer(a$seed+10000L*match(n, a$n_values)+replication)
  set.seed(data_seed)
  ks <- as.integer(round(n^a$k_exponents*log(n)))
  kmax <- max(ks); qmax <- max(as.integer(round(kmax^a$q_exponents)))
  x <- runif(n); Uall <- gs_basis(x, kmax)
  low <- co_fourier(x, 2:qmax)
  high <- co_fourier(x, kmax+seq_len(qmax-1L))
  y <- 1+rnorm(n)
  boot_sec <- 0; E <- UEall <- NULL
  if (a$B > 0L) {
    bs <- proc.time()[["elapsed"]]
    E <- matrix(sample(c(-1, 1), n*a$B, replace = TRUE), n, a$B)
    UEall <- crossprod(Uall, E)
    boot_sec <- proc.time()[["elapsed"]]-bs
  }
  rows <- list()
  for (rho in a$rho_values) {
    Gall <- co_null_basis(low, high, rho); GEall <- NULL
    if (a$B > 0L) {
      bs <- proc.time()[["elapsed"]]; GEall <- crossprod(Gall, E)
      boot_sec <- boot_sec+proc.time()[["elapsed"]]-bs
    }
    for (j in seq_along(ks)) {
      k <- ks[j]; U <- Uall[, seq_len(k), drop = FALSE]
      qs <- as.integer(round(k^a$q_exponents)); DGEall <- NULL
      if (a$B > 0L) {
        bs <- proc.time()[["elapsed"]]
        DGEall <- crossprod(rowSums(U^2)*Gall[, seq_len(max(qs)), drop = FALSE], E)
        boot_sec <- boot_sec+proc.time()[["elapsed"]]-bs
      }
      for (l in seq_along(qs)) {
        q <- qs[l]; G <- Gall[, seq_len(q), drop = FALSE]
        cell <- ns_cell(U, G, y)
        stopifnot(cell$sigma2_hat > 0, all(cell$trace_A2 > 0),
          cell$overlap_a >= 1-1e-8, cell$overlap_a <= q+1e-8,
          cell$overlap_b <= cell$overlap_a+1e-8, abs(cell$hw_trace_formula_error) < 1e-8)
        z <- co_cell_rows(cell, n, k, q, rho, a$k_exponents[j], a$q_exponents[l],
          replication, data_seed, a$B, a$alpha,
          if (a$B > 0L) UEall[seq_len(k), , drop = FALSE],
          if (a$B > 0L) GEall[seq_len(q), , drop = FALSE],
          if (a$B > 0L) DGEall[seq_len(q), , drop = FALSE], high_start_index = kmax+1L)
        rows[[length(rows)+1L]] <- z$rows; boot_sec <- boot_sec+z$bootstrap_sec
      }
    }
  }
  rows <- do.call(rbind, rows); rownames(rows) <- NULL
  list(rows = rows, runtime = data.frame(n = n, replication = replication,
    bootstrap_sec = boot_sec, total_sec = proc.time()[["elapsed"]]-start))
}

co_run <- function(a = co_defaults(), base_dir = co_base) {
  stopifnot(a$M >= 1, a$B >= 0, a$workers >= 1, a$alpha > 0, a$alpha < 1,
    !anyDuplicated(a$n_values), !anyDuplicated(a$rho_values), all(a$rho_values >= 0 & a$rho_values <= 1),
    grepl("^[A-Za-z0-9_.-]+$", a$output_name))
  dimensions <- merge(gs_dimensions(a), data.frame(rho = a$rho_values), all = TRUE)
  dimensions$population_a <- 1+dimensions$rho*(dimensions$q-1)
  dimensions$population_b <- 1+dimensions$rho^2*(dimensions$q-1)
  stopifnot(all(dimensions$q >= 2), all(dimensions$r > 0), all(dimensions$k < dimensions$n))
  root <- file.path(base_dir, "results", a$output_name); out <- file.path(base_dir, "tables", a$output_name)
  dir.create(root, recursive = TRUE, showWarnings = FALSE); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(root, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run is locked; inspect owner before resuming.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  scientific <- a[setdiff(names(a), c("workers", "batch_size", "output_name"))]
  sources <- c("run_growing_series.R", "run_nonnested_series.R", "run_controlled_overlap.R")
  hashes <- setNames(unname(tools::md5sum(file.path(base_dir, sources))), sources)
  mf <- file.path(root, "manifest.rds")
  if (file.exists(mf)) {
    manifest <- readRDS(mf)
    stopifnot(identical(manifest$scientific, scientific), identical(manifest$source_md5, hashes))
  } else {
    manifest <- list(scientific = scientific, source_md5 = hashes, started_at = Sys.time(),
      session = sessionInfo(), RNG_kind = RNGkind(),
      design = "X~U[0,1], Y=1+N(0,1); Fourier test prefix; null intercept plus sqrt(rho)*low+sqrt(1-rho)*high Fourier terms",
      high_frequencies = "High Fourier columns have indices max(k)+1,...,max(k)+qmax-1 in the constant/cos/sin ordering; common across the two k choices",
      variance = "RSS/(n-q)", multiplier = "Rademacher, paired across rho,k,q and previous runs; plus-one upper-tail p-value",
      df_comparator = "HW center k-q; SL center -q; both scale sqrt(2(k-q)); supplementary SL retains diagonal terms",
      thread_environment = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")))
    stopifnot(all(file.copy(file.path(base_dir, sources), file.path(root, sources))))
    saveRDS(manifest, mf)
  }
  write.csv(dimensions, file.path(out, "dimensions.csv"), row.names = FALSE)
  started <- proc.time()[["elapsed"]]; all_rows <- all_times <- list()
  for (n in a$n_values) {
    paths <- file.path(root, sprintf("n%d_rep%04d.rds", n, seq_len(a$M)))
    pending <- which(!file.exists(paths))
    for (idx in split(pending, ceiling(seq_along(pending)/a$batch_size))) {
      one <- function(i) tryCatch({
        z <- co_replication(n, i, a); z$scientific <- scientific; z$source_md5 <- hashes
        temp <- paste0(paths[i], ".tmp"); saveRDS(z, temp)
        stopifnot(file.rename(temp, paths[i])); NULL
      }, error = function(e) sprintf("n=%d rep=%d: %s", n, i, conditionMessage(e)))
      errors <- if (a$workers > 1L) parallel::mclapply(idx, one, mc.cores = a$workers,
        mc.preschedule = TRUE, mc.set.seed = FALSE) else lapply(idx, one)
      errors <- Filter(Negate(is.null), errors)
      if (length(errors)) stop(paste(unlist(errors), collapse = "\n"))
      if (sum(file.exists(paths)) %% 100L == 0L || sum(file.exists(paths)) == a$M)
        cat(sprintf("n=%d: %d/%d paired samples saved; elapsed %.1fs\n", n,
          sum(file.exists(paths)), a$M, proc.time()[["elapsed"]]-started))
      flush.console()
    }
    saved <- lapply(paths, readRDS)
    for (i in seq_along(saved)) stopifnot(identical(saved[[i]]$scientific, scientific),
      identical(saved[[i]]$source_md5, hashes), all(saved[[i]]$rows$replication == i), all(saved[[i]]$rows$n == n))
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
  a <- co_defaults()
  for (arg in commandArgs(trailingOnly = TRUE)) {
    p <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (length(p) != 2L || !p[1] %in% names(a)) stop("Unknown argument: ", arg)
    a[[p[1]]] <- if (p[1] == "output_name") p[2] else as.numeric(strsplit(p[2], ",", fixed = TRUE)[[1]])
  }
  co_run(a)
}
