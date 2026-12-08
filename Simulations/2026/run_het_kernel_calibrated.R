# Table 8 polynomial-null kernel rows, using the bandwidths saved for Table 5.
# Run with single-threaded BLAS: Rscript --vanilla run_het_kernel_calibrated.R [workers]
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
base <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else
  normalizePath("Simulations/2026")
source(file.path(base, "run_growing_heteroskedastic.R"))

old_tag <- "growing_het_univariate_20261013"
bandwidth_tag <- "kernel_calibrated_n400_20261129"
new_tag <- "growing_het_kernel_calibrated_20261201"
old_root <- file.path(base, "results", old_tag)

kernel_sample <- function(n, id, bandwidth, a) {
  previous <- readRDS(file.path(old_root, sprintf("n%d_rep%04d.rds", n, id)))$rows
  previous <- subset(previous, design == "polynomial" & path == "large_k" &
                       test == "kernel" & hc == "hc1" & alternative == "null")
  previous <- previous[order(previous$strength), ]
  seed <- as.integer(a$seed + 10*n + id)
  stopifnot(identical(previous$strength, a$strengths), all(previous$n == n),
            all(previous$replication == id), all(previous$seed == seed), all(previous$B == a$B))

  set.seed(seed)
  u <- runif(n)
  x <- 2*u - 1
  eta <- rnorm(n)
  multipliers <- matrix(sample(c(-1, 1), n*a$B, replace = TRUE), n, a$B)
  G <- ns_polynomials(u, previous$q[1])
  meta_fields <- c("design", "rho", "n", "replication", "seed", "path", "k_exponent",
                   "q_exponent", "k", "q", "d", "strength", "bandwidth", "B")
  evaluate <- function(h) {
    H <- dnorm(outer(x, x, "-")/h)
    diag(H) <- 0
    setup <- gh_kernel_setup(H, G)
    cells <- lapply(seq_len(nrow(previous)), function(i) {
      meta <- previous[i, meta_fields, drop = FALSE]
      meta$bandwidth <- h
      v <- gh_variance(x, meta$strength)
      Y <- matrix(1 + sqrt(v)*eta, ncol = 1)
      z <- gh_rows(setup, Y, v, multipliers, meta, previous[i, c("alternative", "delta")],
                   kernel = TRUE)
      z[z$hc == "hc1", ]
    })
    do.call(rbind, cells)
  }
  # Reproduce the archived test statistics and multiplier ranks at the old bandwidth.
  if (id == 1L) {
    check <- evaluate(previous$bandwidth[1])
    stats <- c("quadratic", "conventional", "projected", "feasible_center", "feasible_half_variance")
    stopifnot(isTRUE(all.equal(unname(as.matrix(check[stats])), unname(as.matrix(previous[stats])),
                               tolerance = 1e-11)),
              identical(check$bootstrap_pvalue, previous$bootstrap_pvalue))
  }
  z <- evaluate(bandwidth)
  # These design and residual diagnostics are invariant to the kernel bandwidth.
  shared <- c("max_null_leverage", "mean_true_variance", "min_true_variance",
              "max_true_variance", "mean_estimated_variance")
  stopifnot(max(abs(as.matrix(z[shared]) - as.matrix(previous[shared]))) < 1e-11,
            all(is.finite(as.matrix(z[c("quadratic", "conventional", "projected", "bootstrap_pvalue")]))),
            all(z$bootstrap_pvalue >= 1/(a$B+1L) & z$bootstrap_pvalue <= 1))
  z
}

run_calibrated <- function(workers) {
  parent <- readRDS(file.path(old_root, "manifest.rds"))
  table5 <- readRDS(file.path(base, "results", bandwidth_tag, "manifest.rds"))
  a <- parent$scientific
  stopifnot(!is.null(parent$completed_at), !is.null(table5$completed_at), a$mode == "univariate",
            a$M == 1000L, a$B == 399L, a$alpha == .05, identical(a$strengths, c(.5, 1.5)))
  dims <- subset(gh_dimensions(a), path == "large_k")
  bands <- table5$settings$dimensions[match(dims$n, table5$settings$dimensions$n), ]
  stopifnot(identical(dims$n, bands$n), all(dims$k == bands$k), all(dims$q == bands$q),
            isTRUE(all.equal(bands$bandwidth, table5$settings$h_constant*dims$n^(-1/5))))
  source_files <- c("run_het_kernel_calibrated.R", names(parent$source_md5))
  hashes <- setNames(unname(tools::md5sum(file.path(base, source_files))), source_files)
  settings <- list(samples = old_tag, bandwidths = bandwidth_tag, dimensions = bands,
                   C = table5$settings$h_constant, design = a, hc = "hc1", RNG = RNGkind(),
                   source_md5 = hashes)
  root <- file.path(base, "results", new_tag)
  out <- file.path(base, "tables", new_tag)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(root, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Another run owns ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  manifest_file <- file.path(root, "manifest.rds")
  if (file.exists(manifest_file)) {
    manifest <- readRDS(manifest_file)
    stopifnot(identical(manifest$settings, settings))
  } else {
    manifest <- list(settings = settings, started_at = Sys.time(), session = sessionInfo())
    stopifnot(all(file.copy(file.path(base, source_files), root, overwrite = TRUE)))
    saveRDS(manifest, manifest_file)
  }
  cat(sprintf("Table 5 C=%.17g; %d samples per cell, %d multiplier draws.\n",
              settings$C, a$M, a$B))
  batches <- split(seq_len(a$M), ceiling(seq_len(a$M)/25))
  blocks <- list()
  for (i in seq_len(nrow(bands))) {
    n <- bands$n[i]
    for (ids in batches) {
      path <- file.path(root, sprintf("n%d_rep%04d-%04d.rds", n, min(ids), max(ids)))
      if (file.exists(path)) {
        block <- readRDS(path)
      } else {
        values <- parallel::mclapply(ids, function(id) kernel_sample(n, id, bands$bandwidth[i], a),
                                     mc.cores = workers, mc.set.seed = FALSE)
        stopifnot(all(vapply(values, is.data.frame, logical(1))))
        block <- do.call(rbind, values)
        saveRDS(block, paste0(path, ".tmp"))
        stopifnot(file.rename(paste0(path, ".tmp"), path))
      }
      stopifnot(identical(block$replication, rep(ids, each = length(a$strengths))),
                identical(block$strength, rep(a$strengths, length(ids))), all(block$n == n),
                all(block$bandwidth == bands$bandwidth[i]), all(block$k == bands$k[i]),
                all(block$q == bands$q[i]))
      blocks[[length(blocks)+1L]] <- block
      if (max(ids) %% 100 == 0) {
        cat(sprintf("n=%d: %d/%d samples, both strengths\n", n, max(ids), a$M))
        flush.console()
      }
    }
  }
  rows <- do.call(rbind, blocks)
  groups <- split(rows, list(rows$n, rows$strength), drop = TRUE)
  stopifnot(length(groups) == 6L, nrow(rows) == 6L*a$M)
  rates <- do.call(rbind, lapply(groups, function(z) {
    stopifnot(identical(z$replication, seq_len(a$M)))
    meta <- z[1, c("design", "path", "n", "k", "q", "strength", "test", "bandwidth",
                   "hc", "alternative", "delta", "B"), drop = FALSE]
    cutoff <- qnorm(1-a$alpha)
    reject <- cbind(conventional = z$conventional > cutoff, projected = z$projected > cutoff,
                    bootstrap = z$bootstrap_pvalue <= a$alpha)
    p <- colMeans(reject)
    cbind(meta[rep(1L, length(p)), ], data.frame(method = names(p), M = a$M,
      rejections = colSums(reject), rejection_rate = p, mcse = sqrt(p*(1-p)/a$M)))
  }))
  for (name in c("replications", "rates")) {
    path <- file.path(out, paste0(name, ".csv"))
    write.csv(if (name == "rates") rates else rows, paste0(path, ".tmp"), row.names = FALSE)
    stopifnot(file.rename(paste0(path, ".tmp"), path))
  }
  manifest$completed_at <- Sys.time()
  manifest$cell_replications <- nrow(rows)
  saveRDS(manifest, paste0(manifest_file, ".tmp"))
  stopifnot(file.rename(paste0(manifest_file, ".tmp"), manifest_file))
  cat(sprintf("Complete: %d cells, %d replications per cell.\n", length(groups), a$M))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 6L
  stopifnot(length(args) <= 1L, is.finite(workers), workers >= 1L)
  run_calibrated(workers)
}
