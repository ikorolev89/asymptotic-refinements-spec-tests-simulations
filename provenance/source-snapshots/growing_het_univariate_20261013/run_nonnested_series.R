# Polynomial null / trigonometric test basis. No nesting identities are assumed.
ns_arg <- grep("^--file=", commandArgs(), value = TRUE)
ns_base <- if (length(ns_arg)) dirname(normalizePath(sub("^--file=", "", ns_arg[1]))) else
  normalizePath("Simulations/2026")
source(file.path(ns_base, "run_growing_series.R"))

ns_defaults <- function() {
  a <- gs_defaults(); a$output_name <- "nonnested_series_20261013"; a
}

# Stable recurrence for the same degree-(q-1) polynomial space as raw powers.
# QR preserves prefix spaces. Reparameterization does not change null leverage.
ns_polynomials <- function(x, q) {
  t <- 2*x-1
  L <- matrix(1, length(x), q)
  if (q >= 2L) L[, 2] <- t
  if (q >= 3L) for (j in 2:(q-1L))
    L[, j+1L] <- ((2*j-1)*t*L[, j]-(j-1)*L[, j-1L])/j
  L <- sweep(L, 2, sqrt(2*(0:(q-1L))+1), "*")
  z <- qr(L, LAPACK = FALSE)
  if (z$rank != q || !identical(z$pivot, seq_len(q))) stop("Polynomial basis lost rank or QR reordered columns.")
  qr.Q(z)
}

ns_cell <- function(U, G, y) {
  n <- nrow(U); k <- ncol(U); q <- ncol(G)
  C <- crossprod(G, U)
  F <- U-G %*% C # R U; not an orthonormal basis in the nonnested case.
  Bmat <- crossprod(F)
  overlap_a <- sum(C^2) # tr(S P_W)
  overlap_b <- sum(tcrossprod(C)^2) # tr(S P_W S P_W)
  d <- rowSums(U^2); ell <- rowSums(G^2); flev <- rowSums(F^2)
  DG <- crossprod(G, d*G)
  diag_RDR <- d-2*d*ell+rowSums((G %*% DG)*G)
  trace_RDR <- k-sum(d*ell)
  trace_RDR2 <- sum(d^2)-2*sum(d^2*ell)+sum(DG^2)
  cross_AD <- sum(d*flev)
  mu_hw <- k-overlap_a
  nu_hw <- sum(Bmat^2)
  trace_A <- c(hw = mu_hw, sl = mu_hw-trace_RDR)
  trace_A2 <- c(hw = nu_hw, sl = nu_hw-2*cross_AD+trace_RDR2)
  diag_A2 <- c(hw = sum(flev^2), sl = sum((flev-diag_RDR)^2))
  e <- as.vector(y-G %*% crossprod(G, y))
  Q_hw <- sum(crossprod(U, e)^2)
  eigenvalues <- eigen(Bmat, symmetric = TRUE, only.values = TRUE)$values
  list(Q = c(hw = Q_hw, sl = Q_hw-sum(d*e^2)), sigma2_hat = sum(e^2)/(n-q),
    trace_H = c(hw = k, sl = 0), trace_H2 = c(hw = k, sl = k-sum(d^2)),
    trace_A = trace_A, trace_A2 = trace_A2, diag_A2 = diag_A2,
    overlap_a = overlap_a, overlap_b = overlap_b, C = C, DG = DG,
    max_series_leverage = max(d), max_null_leverage = max(ell), sum_null_leverage2 = sum(ell^2),
    trace_RDR = trace_RDR, trace_RDR2 = trace_RDR2, cross_AD = cross_AD,
    hw_max_eigenvalue = max(eigenvalues), hw_idempotence_gap = mu_hw-nu_hw,
    hw_trace_formula_error = nu_hw-(k-2*overlap_a+overlap_b))
}

ns_bootstrap_quadratics <- function(UE, GE, DGE, cell, k) {
  F_E <- UE-crossprod(cell$C, GE)
  hw <- colSums(F_E^2)
  diagonal <- k-2*colSums(GE*DGE)+colSums(GE*(cell$DG %*% GE))
  cbind(hw = hw, sl = hw-diagonal)
}

ns_replication <- function(n, replication, a) {
  start <- proc.time()[["elapsed"]]
  # Same design, errors and multipliers as the prior nested run, for pairing.
  data_seed <- as.integer(a$seed+10000L*match(n, a$n_values)+replication)
  set.seed(data_seed)
  ks <- as.integer(round(n^a$k_exponents*log(n)))
  x <- runif(n); Uall <- gs_basis(x, max(ks))
  Gall <- ns_polynomials(x, max(as.integer(round(max(ks)^a$q_exponents))))
  y <- 1+rnorm(n)
  boot_sec <- 0; UEall <- GEall <- E <- NULL
  if (a$B > 0L) {
    bs <- proc.time()[["elapsed"]]
    E <- matrix(sample(c(-1, 1), n*a$B, replace = TRUE), n, a$B)
    UEall <- crossprod(Uall, E); GEall <- crossprod(Gall, E)
    boot_sec <- proc.time()[["elapsed"]]-bs
  }
  rows <- list()
  for (j in seq_along(ks)) {
    k <- ks[j]; U <- Uall[, seq_len(k), drop = FALSE]
    qs <- as.integer(round(k^a$q_exponents)); DGEall <- NULL
    if (a$B > 0L) {
      bs <- proc.time()[["elapsed"]]
      DGEall <- crossprod(rowSums(U^2)*Gall[, seq_len(max(qs)), drop = FALSE], E)
      boot_sec <- boot_sec+proc.time()[["elapsed"]]-bs
    }
    for (l in seq_along(qs)) {
      q <- qs[l]; r <- k-q; G <- Gall[, seq_len(q), drop = FALSE]
      cell <- ns_cell(U, G, y)
      stopifnot(cell$sigma2_hat > 0, all(cell$trace_A2 > 0),
        cell$overlap_a <= q+1e-8, cell$overlap_b <= cell$overlap_a+1e-8,
        abs(cell$hw_trace_formula_error) < 1e-8)
      mu_df <- cell$trace_H-q
      scale_df <- sqrt(2*r)
      stats <- list()
      for (variance in c("known", "feasible")) {
        v <- if (variance == "known") 1 else cell$sigma2_hat
        stats[[paste0(variance, "_conventional")]] <- (cell$Q/v-cell$trace_H)/sqrt(2*cell$trace_H2)
        stats[[paste0(variance, "_df")]] <- (cell$Q/v-mu_df)/scale_df
        stats[[paste0(variance, "_projected")]] <- (cell$Q/v-cell$trace_A)/sqrt(2*cell$trace_A2)
      }
      # Supplement: replace only a and b by q, retaining the Sun--Li diagonal
      # contributions. This separates the overlap error from diagonal deletion.
      mu_df_diag <- c(hw = r, sl = r-cell$trace_RDR)
      nu_df_diag <- c(hw = r, sl = r-2*cell$cross_AD+cell$trace_RDR2)
      stopifnot(all(nu_df_diag > 0))
      stats$known_df_diagonal <- (cell$Q-mu_df_diag)/sqrt(2*nu_df_diag)
      stats$feasible_df_diagonal <- (cell$Q/cell$sigma2_hat-mu_df_diag)/sqrt(2*nu_df_diag)
      pv <- crit <- boot_mean <- boot_sd <- c(hw = NA_real_, sl = NA_real_)
      pvalue_affine_gap <- c(hw = 0, sl = 0)
      if (a$B > 0L) {
        bs <- proc.time()[["elapsed"]]
        qb <- ns_bootstrap_quadratics(UEall[seq_len(k), , drop = FALSE],
          GEall[seq_len(q), , drop = FALSE], DGEall[seq_len(q), , drop = FALSE], cell, k)
        b <- sweep(sweep(qb, 2, cell$trace_A, "-"), 2, sqrt(2*cell$trace_A2), "/")
        pv <- (1+colSums(sweep(b, 2, stats$feasible_projected, ">=")))/(a$B+1)
        # Fixed affine changes of centering/scaling leave bootstrap ranks intact.
        b_df <- sweep(qb, 2, mu_df, "-")/scale_df
        pv_df <- (1+colSums(sweep(b_df, 2, stats$feasible_df, ">=")))/(a$B+1)
        pvalue_affine_gap <- abs(pv-pv_df)
        stopifnot(all(pvalue_affine_gap == 0))
        crit <- apply(b, 2, quantile, probs = 1-a$alpha, type = 1, names = FALSE)
        boot_mean <- colMeans(b); boot_sd <- apply(b, 2, sd)
        boot_sec <- boot_sec+proc.time()[["elapsed"]]-bs
      }
      for (test in c("hw", "sl")) {
        ti <- match(test, c("hw", "sl"))
        row <- data.frame(n = n, replication = replication, data_seed = data_seed,
          k_exponent = a$k_exponents[j], q_exponent = a$q_exponents[l], k = k, q = q,
          count_difference = r, test = test, B = a$B, sigma2_hat = cell$sigma2_hat,
          quadratic = cell$Q[test], bootstrap_pvalue = pv[ti], bootstrap_critical = crit[ti],
          bootstrap_mean = boot_mean[ti], bootstrap_sd = boot_sd[ti],
          bootstrap_df_pvalue_gap = pvalue_affine_gap[ti],
          overlap_a = cell$overlap_a, overlap_b = cell$overlap_b,
          overlap_a_fraction = cell$overlap_a/q, overlap_b_fraction = cell$overlap_b/q,
          trace_H = cell$trace_H[test], trace_H2 = cell$trace_H2[test],
          trace_A = cell$trace_A[test], trace_A2 = cell$trace_A2[test],
          diagonal_fraction = cell$diag_A2[test]/cell$trace_A2[test],
          conventional_oracle_mean = (cell$trace_A[test]-cell$trace_H[test])/sqrt(2*cell$trace_H2[test]),
          df_oracle_mean = (cell$trace_A[test]-mu_df[test])/scale_df,
          df_oracle_sd = sqrt(cell$trace_A2[test]/r),
          max_series_leverage = cell$max_series_leverage, max_null_leverage = cell$max_null_leverage,
          sum_null_leverage2 = cell$sum_null_leverage2,
          hw_max_eigenvalue = cell$hw_max_eigenvalue, hw_idempotence_gap = cell$hw_idempotence_gap,
          hw_trace_formula_error = cell$hw_trace_formula_error)
        for (method in names(stats)) row[[method]] <- stats[[method]][test]
        rows[[length(rows)+1L]] <- row
      }
    }
  }
  rows <- do.call(rbind, rows); rownames(rows) <- NULL
  list(rows = rows, runtime = data.frame(n = n, replication = replication,
    bootstrap_sec = boot_sec, total_sec = proc.time()[["elapsed"]]-start))
}

ns_run <- function(a = ns_defaults(), base_dir = ns_base) {
  stopifnot(a$M >= 1, a$B >= 0, a$workers >= 1, a$alpha > 0, a$alpha < 1,
    !anyDuplicated(a$n_values), grepl("^[A-Za-z0-9_.-]+$", a$output_name))
  dimensions <- gs_dimensions(a)
  stopifnot(all(dimensions$q >= 1), all(dimensions$r > 0), all(dimensions$k < dimensions$n))
  root <- file.path(base_dir, "results", a$output_name); out <- file.path(base_dir, "tables", a$output_name)
  dir.create(root, recursive = TRUE, showWarnings = FALSE); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(root, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run is locked; inspect owner before resuming.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  scientific <- a[setdiff(names(a), c("workers", "batch_size", "output_name"))]
  sources <- c("run_growing_series.R", "run_nonnested_series.R")
  hashes <- setNames(unname(tools::md5sum(file.path(base_dir, sources))), sources)
  mf <- file.path(root, "manifest.rds")
  if (file.exists(mf)) {
    manifest <- readRDS(mf)
    stopifnot(identical(manifest$scientific, scientific), identical(manifest$source_md5, hashes))
  } else {
    manifest <- list(scientific = scientific, source_md5 = hashes, started_at = Sys.time(),
      session = sessionInfo(), RNG_kind = RNGkind(),
      design = "X~Uniform[0,1]; null polynomial degree q-1 via Legendre recurrence+QR; Fourier test basis; Y=1+N(0,1)",
      variance = "RSS/(n-q)", multiplier = "Rademacher; shared with nested run; plus-one upper-tail p-value",
      df_comparator = "HW: center k-q; SL: center -q; both scale sqrt(2(k-q))",
      df_diagonal_comparator = "Replace overlap a,b by q; retain all observed Sun-Li diagonal contributions",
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
        z <- ns_replication(n, i, a); z$scientific <- scientific; z$source_md5 <- hashes
        temp <- paste0(paths[i], ".tmp"); saveRDS(z, temp)
        stopifnot(file.rename(temp, paths[i])); NULL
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
  a <- ns_defaults()
  for (arg in commandArgs(trailingOnly = TRUE)) {
    p <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (length(p) != 2L || !p[1] %in% names(a)) stop("Unknown argument: ", arg)
    a[[p[1]]] <- if (p[1] == "output_name") p[2] else as.numeric(strsplit(p[2], ",", fixed = TRUE)[[1]])
  }
  ns_run(a)
}
