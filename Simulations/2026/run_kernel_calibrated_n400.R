# Growing polynomial null, with the kernel bandwidth constant calibrated once at n=400.
# Run with single-threaded BLAS: Rscript --vanilla run_kernel_calibrated_n400.R [workers]
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script_path)
source(file.path(base, "run_matched_kernel.R"))

calibrated_run <- function(workers) {
  tag <- "kernel_calibrated_n400_20261129"
  root <- file.path(base, "results", tag)
  out <- file.path(base, "tables", tag)
  parent <- file.path(base, "results", "matched_kernel_20261014")
  parent_manifest <- readRDS(file.path(parent, "manifest.rds"))
  inputs <- file.path(parent, "bandwidths.rds")
  anchor <- subset(readRDS(inputs), n == 400 & k == 66)
  stopifnot(nrow(anchor) == 1L, anchor$status == "matched", !is.null(parent_manifest$completed_at))

  a <- mk_defaults()
  for (field in c("n_values", "seed", "M", "B", "alpha"))
    stopifnot(identical(a[[field]], parent_manifest$scientific[[field]]))
  a$k_exponents <- 0.4
  a$q_exponents <- 0.5
  a$rho_values <- numeric(0)  # Only the polynomial null from Table 5.
  exponent <- 1/5
  constant <- anchor$bandwidth * anchor$n^exponent
  bands <- gs_dimensions(a)
  # The dimensionless ratio gives exactly the saved double at the anchor.
  bands$bandwidth <- anchor$bandwidth * (bands$n / anchor$n)^(-exponent)
  bands$status <- "calibrated_at_n400"
  stopifnot(all.equal(bands$bandwidth, constant * bands$n^(-exponent)))

  source_files <- c(basename(script_path), mk_sources)
  fingerprints <- setNames(unname(tools::md5sum(file.path(base, source_files))), source_files)
  stopifnot(identical(fingerprints[mk_sources], parent_manifest$source_md5))
  settings <- list(anchor = anchor, h_constant = constant, h_exponent = exponent,
    dimensions = bands, design = "polynomial", M = a$M, B = a$B, seed = a$seed,
    alpha = a$alpha, rng = RNGkind(), source_md5 = fingerprints,
    pilot_md5 = unname(tools::md5sum(inputs)))

  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(root, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Another run owns ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  manifest_path <- file.path(root, "manifest.rds")
  if (file.exists(manifest_path)) {
    manifest <- readRDS(manifest_path)
    stopifnot(identical(manifest$settings, settings))
  } else {
    manifest <- list(settings = settings, started_at = Sys.time(), session = sessionInfo(),
      pilot = "matched_kernel_20261014", samples = "ee_kernel_univariate_20261013",
      bootstrap = "Original 399 Rademacher draws for each evaluation seed",
      thread_environment = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")))
    stopifnot(all(file.copy(file.path(base, source_files), root, overwrite = TRUE)))
    saveRDS(manifest, manifest_path)
  }

  cat(sprintf("n=400 calibration: h=%.17g, C=%.17g; %d replications per n, %d multipliers.\n",
              anchor$bandwidth, constant, a$M, a$B))
  # Validate statistics at full precision before reducing the new run to rejection rates.
  stats <- c("quadratic", "sigma2_hat", "known_projected", "feasible_conventional",
             "feasible_mean", "ee_trace", "feasible_projected", "projection_variance_ratio",
             "deff_H", "deff_A", "oracle_skewness")
  compute_one <- function(n, id) {
    z <- mk_replication(n, id, a, bands)$rows
    z$h_exponent <- exponent
    z$h_constant <- constant
    z$bandwidth_rule <- "fixed_constant_calibrated_at_n400"
    stopifnot(nrow(z) == 1L, all(is.finite(as.matrix(z[stats]))),
              z$bootstrap_pvalue >= 1/(a$B+1L), z$bootstrap_pvalue <= 1)
    if (n == anchor$n) {
      old <- readRDS(file.path(parent, sprintf("evaluation_n%d_rep%04d.rds", n, id)))$rows
      old <- old[old$design == "polynomial" & old$k == z$k & old$q == z$q, ]
      stopifnot(nrow(old) == 1L, identical(old$bandwidth, z$bandwidth),
                identical(old$data_seed, z$data_seed), identical(old$bootstrap_pvalue, z$bootstrap_pvalue),
                isTRUE(all.equal(as.numeric(old[1, stats]), as.numeric(z[1, stats]), tolerance = 1e-12)))
    }
    z
  }

  batches <- split(seq_len(a$M), ceiling(seq_len(a$M) / 25L))
  blocks <- list()
  for (n in a$n_values) {
    for (ids in batches) {
      path <- file.path(root, sprintf("n%d_rep%04d-%04d.rds", n, ids[1], max(ids)))
      if (file.exists(path)) {
        block <- readRDS(path)
      } else {
        block <- do.call(rbind, mk_map(ids, function(id) compute_one(n, id), workers))
        saveRDS(block, paste0(path, ".tmp"))
        stopifnot(file.rename(paste0(path, ".tmp"), path))
      }
      stopifnot(all(block$n == n), identical(block$replication, ids),
                all(block$bandwidth == bands$bandwidth[bands$n == n]))
      blocks[[length(blocks) + 1L]] <- block
      if (max(ids) %% 100L == 0L) {
        cat(sprintf("n=%d: %d/%d completed\n", n, max(ids), a$M))
        flush.console()
      }
    }
  }
  rows <- do.call(rbind, blocks)
  stopifnot(nrow(rows) == a$M * length(a$n_values), !anyDuplicated(rows$data_seed))
  path <- file.path(out, "replications.csv")
  write.csv(rows, paste0(path, ".tmp"), row.names = FALSE)
  stopifnot(file.rename(paste0(path, ".tmp"), path))
  manifest$completed_at <- Sys.time()
  manifest$valid_samples <- nrow(rows)
  manifest$anchor_samples_verified <- sum(rows$n == anchor$n)
  saveRDS(manifest, paste0(manifest_path, ".tmp"))
  stopifnot(file.rename(paste0(manifest_path, ".tmp"), manifest_path))
  cat(sprintf("Complete: %d evaluation samples, including %d verified against the anchor.\n",
              nrow(rows), manifest$anchor_samples_verified))
}

args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1]) else 6L
stopifnot(length(args) <= 1L, length(workers) == 1L, is.finite(workers), workers >= 1L)
calibrated_run(workers)
