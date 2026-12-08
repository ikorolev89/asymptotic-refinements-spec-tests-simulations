# Paired E&E extensions of the completed larger-k experiments.
# Kernels are used only in the univariate designs; original numerical files stay unchanged.
ek_arg <- grep("^--file=", commandArgs(), value = TRUE)
ek_base <- if (length(ek_arg)) dirname(normalizePath(sub("^--file=", "", ek_arg[1]))) else normalizePath("Simulations/2026")
source(file.path(ek_base, "run_additive_dimension.R"))
source(file.path(ek_base, "run_controlled_overlap.R"))

ek_defaults <- function() {
  a <- ad_defaults(); a$k_exponents <- c(1/3, .4); a$q_exponents <- c(.25, .5)
  a$h_exponents <- c(1/5, 1/6, 1/7); a$h_constant <- .1; a$rho_values <- c(1, .5, 0)
  a$mode <- "univariate"; a$output_name <- "ee_kernel_univariate_20261013"; a
}

# Common statistic definitions; known_projected is the standardized oracle under H0.
ek_statistics <- function(Q, e, trH, trH2, trA, trA2, ee_sq, pvalue, meta, scenarios) {
  stopifnot(trH2 > 0, trA2 > 0, all(is.finite(Q)))
  sig2 <- colSums(e^2)/(meta$n-meta$q)
  ans <- cbind(meta[rep(1, ncol(e)), , drop = FALSE], scenarios)
  ans$quadratic <- Q; ans$sigma2_hat <- sig2
  ans$trace_H <- trH; ans$trace_H2 <- trH2; ans$trace_A <- trA; ans$trace_A2 <- trA2
  ans$trace_PH <- trH-trA; ans$projection_variance_ratio <- trA2/trH2
  ans$known_conventional <- (Q-trH)/sqrt(2*trH2)
  ans$known_mean <- (Q-trA)/sqrt(2*trH2)
  ans$known_projected <- (Q-trA)/sqrt(2*trA2)
  ans$feasible_conventional <- (Q/sig2-trH)/sqrt(2*trH2)
  ans$feasible_mean <- (Q/sig2-trA)/sqrt(2*trH2)
  ans$feasible_projected <- (Q/sig2-trA)/sqrt(2*trA2)
  ans$ee_scale <- sqrt(ee_sq)
  ans$ee_uncorrected <- Q/ans$ee_scale
  ans$ee_trace <- ans$ee_uncorrected+(trH-trA)/sqrt(2*trH2)
  ans$ee_scale_relative_to_homoskedastic <- ans$ee_scale/(sig2*sqrt(2*trH2))
  ans$bootstrap_pvalue <- pvalue
  ans$gaussian_feasible_variance <- (meta$n-meta$q-trA^2/trA2)/(meta$n-meta$q+2)
  rownames(ans) <- NULL; ans
}

ek_check_previous <- function(z, old) {
  fields <- c("quadratic", "sigma2_hat", "known_conventional", "known_projected",
    "feasible_conventional", "feasible_projected", "trace_A", "trace_A2")
  stopifnot(nrow(z) == nrow(old), identical(z$alternative, old$alternative), identical(z$delta, old$delta))
  gaps <- vapply(fields, function(f) max(abs(z[[f]]-old[[f]])), numeric(1))
  stopifnot(max(gaps) < 1e-8, identical(z$bootstrap_pvalue, old$bootstrap_pvalue))
  max(gaps)
}

ek_series <- function(U, G, Y, meta, scenarios, old) {
  n <- nrow(U); k <- ncol(U)
  cell <- ns_cell(U, G, Y[, 1]); e <- Y-G %*% crossprod(G, Y)
  lev <- rowSums(U^2); Qhw <- colSums(crossprod(U, e)^2)
  Q <- cbind(hw = Qhw, sl = Qhw-colSums(lev*e^2))
  # ||U' diag(e^2) U||_F^2 is sum_ij S_ij^2 e_i^2 e_j^2.
  ee_sl_sq <- vapply(seq_len(ncol(e)), function(j) {
    V <- crossprod(U, e[, j]^2*U)
    2*(sum(V^2)-sum(lev^2*e[, j]^4))
  }, numeric(1))
  stopifnot(all(ee_sl_sq > 0))
  out <- list()
  for (test in c("hw", "sl")) {
    previous <- old[old$test == test, , drop = FALSE]
    previous <- previous[match(paste(scenarios$alternative, scenarios$delta), paste(previous$alternative, previous$delta)), ]
    stopifnot(nrow(previous) == nrow(scenarios), !anyNA(previous$replication))
    m <- meta; m$test <- test; m$h_exponent <- NA_real_; m$bandwidth <- NA_real_
    m$diagonal_fraction <- cell$diag_A2[test]/cell$trace_A2[test]
    m$overlap_a <- cell$overlap_a; m$overlap_b <- cell$overlap_b
    m$max_null_leverage <- max(rowSums(G^2)); m$kernel_pair_effective_count <- NA_real_
    m$kernel_max_pair_energy <- NA_real_; m$kernel_max_row_energy <- NA_real_
    m$kernel_operator_bound_ratio <- NA_real_
    z <- ek_statistics(Q[, test], e, cell$trace_H[test], cell$trace_H2[test],
      cell$trace_A[test], cell$trace_A2[test], if (test == "sl") ee_sl_sq else rep(NA_real_, ncol(e)),
      previous$bootstrap_pvalue, m, scenarios)
    z$previous_max_error <- ek_check_previous(z, previous)
    out[[test]] <- z
  }
  do.call(rbind, out)
}

# Kernel calculations use the exact dense Gaussian matrix, with zero diagonal.
# H E is shared across every null regression for a given sample and bandwidth.
ek_kernel_shared <- function(H) {
  H2 <- H*H; trH2 <- sum(H2)
  list(H2 = H2, trH = sum(diag(H)), trH2 = trH2,
    pair_count = trH2^2/sum(H2*H2), max_pair = max(H2)/trH2,
    max_row = max(rowSums(H2))/trH2, operator_bound = max(rowSums(abs(H))))
}
ek_kernel <- function(H, E, HE, G, Y, meta, scenarios, shared = ek_kernel_shared(H)) {
  n <- nrow(H); e <- Y-G %*% crossprod(G, Y)
  HG <- H %*% G; C <- crossprod(G, HG)
  trH <- shared$trH; trH2 <- shared$trH2; trA <- trH-sum(diag(C))
  trA2 <- trH2-2*sum(HG^2)+sum(C^2)
  diagA <- diag(H)-2*rowSums(G*HG)+rowSums((G %*% C)*G)
  Q <- colSums(e*(H %*% e)); e2 <- e^2
  ee_sq <- 2*colSums(e2*(shared$H2 %*% e2))
  GE <- crossprod(G, E)
  qb <- colSums(E*HE)-2*colSums(GE*crossprod(HG, E))+colSums(GE*(C %*% GE))
  sig2 <- colSums(e^2)/(n-ncol(G))
  pvalue <- vapply(Q/sig2, function(q) (1+sum(qb >= q))/(ncol(E)+1), numeric(1))
  meta$diagonal_fraction <- sum(diagA^2)/trA2
  meta$overlap_a <- NA_real_; meta$overlap_b <- NA_real_
  meta$max_null_leverage <- max(rowSums(G^2))
  meta$kernel_pair_effective_count <- shared$pair_count
  meta$kernel_max_pair_energy <- shared$max_pair
  meta$kernel_max_row_energy <- shared$max_row
  meta$kernel_operator_bound_ratio <- shared$operator_bound/sqrt(trA2)
  z <- ek_statistics(Q, e, trH, trH2, trA, trA2, ee_sq, pvalue, meta, scenarios)
  z$previous_max_error <- NA_real_; z
}

ek_old <- function(type, n, replication, split, base_dir) {
  root <- file.path(base_dir, "results", paste0(type, "_larger_k_20261013"))
  name <- if (type == "additive_dimension") sprintf("%s_n%d_rep%04d.rds", split, n, replication) else
    sprintf("n%d_rep%04d.rds", n, replication)
  z <- readRDS(file.path(root, name))$rows
  if (!"alternative" %in% names(z)) { z$alternative <- "null"; z$delta <- 0 }
  z
}

ek_replication <- function(n, replication, split, a, base_dir = ek_base) {
  start <- proc.time()[["elapsed"]]
  data_seed <- as.integer(a$seed+10000L*match(n, a$n_values)+replication+if (split == "reference") 1000000L else 0L)
  set.seed(data_seed); ks <- as.integer(round(n^a$k_exponents*log(n)))
  dims <- gs_dimensions(a); dims <- dims[dims$n == n, ]
  rows <- list(); kernel_sec <- 0
  if (a$mode == "additive") {
    dmax <- max(dims$q)-1L; Xall <- matrix(runif(n*dmax, -1, 1), n, dmax); error <- rnorm(n)
    scenarios <- ad_scenarios(a, split)
    old <- ek_old("additive_dimension", n, replication, split, base_dir)
    for (i in seq_len(nrow(dims))) {
      z <- dims[i, ]; d <- z$q-1L; X <- Xall[, seq_len(d), drop = FALSE]
      basis <- ad_basis(X, z$k); Y <- ad_outcomes(X, error, scenarios)$Y
      meta <- data.frame(split = split, design = "additive", rho = NA_real_, n = n,
        replication = replication, data_seed = data_seed, k_exponent = z$k_exponent,
        q_exponent = z$q_exponent, k = z$k, q = z$q, d = d, B = a$B)
      previous <- old[old$k == z$k & old$q == z$q, ]
      rows[[length(rows)+1L]] <- ek_series(basis$U, basis$G, Y, meta, scenarios, previous)
    }
  } else {
    x <- runif(n); Y <- matrix(1+rnorm(n), ncol = 1)
    E <- matrix(sample(c(-1, 1), n*a$B, replace = TRUE), n, a$B)
    scenarios <- data.frame(alternative = "null", delta = 0)
    Uall <- gs_basis(x, max(ks)); qmax <- max(dims$q)
    Gs <- list(polynomial = ns_polynomials(x, qmax))
    low <- co_fourier(x, 2:qmax); high <- co_fourier(x, max(ks)+seq_len(qmax-1L))
    for (rho in a$rho_values) Gs[[paste0("rho", rho)]] <- co_null_basis(low, high, rho)
    olds <- list(polynomial = ek_old("nonnested_series", n, replication, split, base_dir),
      fourier = ek_old("controlled_overlap", n, replication, split, base_dir))
    cells <- list()
    for (gname in names(Gs)) for (i in seq_len(nrow(dims))) {
      z <- dims[i, ]; rho <- if (gname == "polynomial") NA_real_ else as.numeric(sub("rho", "", gname))
      G <- Gs[[gname]][, seq_len(z$q), drop = FALSE]
      meta <- data.frame(split = split, design = if (gname == "polynomial") "polynomial" else "fourier",
        rho = rho, n = n, replication = replication, data_seed = data_seed,
        k_exponent = z$k_exponent, q_exponent = z$q_exponent, k = z$k, q = z$q, d = 1L, B = a$B)
      old <- if (gname == "polynomial") olds$polynomial else olds$fourier[olds$fourier$rho == rho, ]
      previous <- old[old$k == z$k & old$q == z$q, ]
      rows[[length(rows)+1L]] <- ek_series(Uall[, seq_len(z$k), drop = FALSE], G, Y, meta, scenarios, previous)
      cells[[length(cells)+1L]] <- list(G = G, meta = meta, id = paste(gname, z$q))
    }
    t0 <- proc.time()[["elapsed"]]
    # Map U[0,1] to [-1,1]: support width equals the paper's U[0,2] design.
    distances <- outer(2*x-1, 2*x-1, "-")
    for (hp in a$h_exponents) {
      h <- a$h_constant*n^(-hp); H <- dnorm(distances/h); diag(H) <- 0
      HE <- H %*% E; shared <- ek_kernel_shared(H); cache <- list()
      for (cell in cells) {
        meta <- cell$meta; meta$test <- "kernel"; meta$h_exponent <- hp; meta$bandwidth <- h
        if (is.null(cache[[cell$id]])) {
          zz <- ek_kernel(H, E, HE, cell$G, Y, meta, scenarios, shared); cache[[cell$id]] <- zz
        } else {
          zz <- cache[[cell$id]]
          for (field in c("k_exponent", "q_exponent", "k")) zz[[field]] <- meta[[field]]
        }
        rows[[length(rows)+1L]] <- zz
      }
    }
    kernel_sec <- proc.time()[["elapsed"]]-t0
  }
  rows <- do.call(rbind, rows); rownames(rows) <- NULL
  stopifnot(all(is.finite(rows$feasible_projected)), all(rows$projection_variance_ratio <= 1+1e-9),
    all(rows$projection_variance_ratio > 0), all(is.finite(rows$ee_trace[rows$test != "hw"])))
  list(rows = rows, runtime = data.frame(split = split, n = n, replication = replication,
    kernel_sec = kernel_sec, total_sec = proc.time()[["elapsed"]]-start))
}

ek_run <- function(a = ek_defaults(), base_dir = ek_base) {
  stopifnot(a$mode %in% c("univariate", "additive"), a$M >= 1, a$B == 399L,
    grepl("^[A-Za-z0-9_.-]+$", a$output_name))
  root <- file.path(base_dir, "results", a$output_name); out <- file.path(base_dir, "tables", a$output_name)
  dir.create(root, recursive = TRUE, showWarnings = FALSE); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(root, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run locked; inspect owner before resuming.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE); writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  scientific <- a[setdiff(names(a), c("workers", "batch_size", "output_name"))]
  sources <- c("run_growing_series.R", "run_nonnested_series.R", "run_controlled_overlap.R", "run_additive_dimension.R", "run_ee_growing_kernel.R")
  hashes <- setNames(unname(tools::md5sum(file.path(base_dir, sources))), sources)
  parents <- if (a$mode == "additive") "additive_dimension" else c("nonnested_series", "controlled_overlap")
  for (parent in parents) {
    pm <- readRDS(file.path(base_dir, "results", paste0(parent, "_larger_k_20261013"), "manifest.rds"))
    for (field in c("n_values", "k_exponents", "q_exponents", "seed", "B"))
      stopifnot(isTRUE(all.equal(a[[field]], pm$scientific[[field]])))
    stopifnot(a$M <= pm$scientific$M)
    if (a$mode == "additive") stopifnot(a$M_reference <= pm$scientific$M_reference)
  }
  mf <- file.path(root, "manifest.rds")
  if (file.exists(mf)) {
    manifest <- readRDS(mf)
    stopifnot(identical(manifest$scientific, scientific), identical(manifest$source_md5, hashes))
  } else {
    manifest <- list(scientific = scientific, source_md5 = hashes, started_at = Sys.time(),
      session = sessionInfo(), parents = paste0(parents, "_larger_k_20261013"),
      kernel = "Exact raw Gaussian weights on common [-1,1] covariate scale; zero diagonal; h=.1*n^(-power); univariate only",
      ee = "Published general trace FSC and raw residual-product denominator; eligible zero-diagonal matrices only",
      variance = "Common homoskedastic RSS/(n-q) for scalar-variance methods; true sigma^2=1 for oracle comparisons",
      bootstrap = "399 shared Rademacher draws; series p-values reused from verified prior checkpoints; kernel projected-matrix p-values computed without refitting",
      pairing = "Generated covariates/errors and series statistics verified against previous larger-k draws",
      thread_environment = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")))
    stopifnot(all(file.copy(file.path(base_dir, sources), file.path(root, sources))))
    saveRDS(manifest, mf)
  }
  write.csv(gs_dimensions(a), file.path(out, "dimensions.csv"), row.names = FALSE)
  started <- proc.time()[["elapsed"]]; all_rows <- all_times <- list()
  splits <- if (a$mode == "additive") c("reference", "evaluation") else "evaluation"
  for (split in splits) for (n in a$n_values) {
    M <- if (split == "reference") a$M_reference else a$M
    paths <- file.path(root, sprintf("%s_n%d_rep%04d.rds", split, n, seq_len(M)))
    pending <- which(!file.exists(paths))
    for (idx in split(pending, ceiling(seq_along(pending)/a$batch_size))) {
      one <- function(i) tryCatch({
        z <- ek_replication(n, i, split, a, base_dir); z$scientific <- scientific; z$source_md5 <- hashes
        temp <- paste0(paths[i], ".tmp"); saveRDS(z, temp); stopifnot(file.rename(temp, paths[i])); NULL
      }, error = function(e) sprintf("%s n=%d rep=%d: %s", split, n, i, conditionMessage(e)))
      errors <- if (a$workers > 1) parallel::mclapply(idx, one, mc.cores = a$workers,
        mc.preschedule = TRUE, mc.set.seed = FALSE) else lapply(idx, one)
      errors <- Filter(Negate(is.null), errors); if (length(errors)) stop(paste(unlist(errors), collapse = "\n"))
      done <- sum(file.exists(paths))
      if (done %% 100L == 0L || done == M) cat(sprintf("%s n=%d: %d/%d samples; %.1fs\n", split, n, done, M, proc.time()[["elapsed"]]-started))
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
  rows <- do.call(rbind, all_rows); times <- do.call(rbind, all_times); rownames(rows) <- rownames(times) <- NULL
  write.csv(rows, file.path(out, "replications.csv"), row.names = FALSE)
  write.csv(times, file.path(out, "runtime.csv"), row.names = FALSE)
  manifest$completed_at <- Sys.time(); manifest$last_session_sec <- proc.time()[["elapsed"]]-started
  saveRDS(manifest, mf)
  cat(sprintf("COMPLETE: %d samples, %d observations, %.1fs.\n", nrow(times), nrow(rows), manifest$last_session_sec))
  invisible(list(rows = rows, runtime = times))
}

if (sys.nframe() == 0L) {
  a <- ek_defaults()
  for (arg in commandArgs(trailingOnly = TRUE)) {
    p <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (length(p) != 2L || !p[1] %in% names(a)) stop("Unknown argument: ", arg)
    a[[p[1]]] <- if (p[1] %in% c("mode", "output_name")) p[2] else as.numeric(strsplit(p[2], ",", fixed = TRUE)[[1]])
  }
  ek_run(a)
}
