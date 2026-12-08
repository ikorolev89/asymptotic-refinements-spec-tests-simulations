# Portable conference run. Default is a tiny smoke test, never a production job.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_conference_bootstrap.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "conference_bootstrap_core.R"))
source(file.path(script_dir, "summarize_conference_bootstrap.R"))

conference_defaults <- function(profile = "smoke") {
  if (!profile %in% c("smoke", "pilot", "timing", "production", "large800", "large1600")) stop("Unknown profile.")
  a <- list(profile = profile, n_values = c(100L, 400L), J_values = 0:3,
    dgp_values = c("h0", "h1"), M_sim = 1000L, B = 399L, n_cores = 2L,
    seed = 42L, delta_het = .5, gamma_val = .3, alpha = .05,
    multiplier_type = "rademacher", variance_estimator = "hc1", true_beta = NULL,
    include_partial = TRUE, save_draws = FALSE, resume = TRUE, nls_solver = nls_solver_spec()$version,
    output_name = paste0("conference_", profile, "_qr_v1_20261008"),
    machine_label = unname(Sys.info()["nodename"]), batch_size = 8L, summary_every = 100L)
  if (profile == "smoke") {
    a$n_values <- 60L; a$J_values <- c(0L, 3L); a$M_sim <- 2L; a$B <- 19L
  }
  if (profile == "pilot") a$M_sim <- 5L
  if (profile == "timing") {
    a$n_values <- c(100L, 400L, 800L, 1600L); a$J_values <- c(0L, 3L)
    a$dgp_values <- "h0"; a$M_sim <- 10L; a$n_cores <- 1L; a$batch_size <- 1L
  }
  if (profile == "large800") a$n_values <- 800L
  if (profile == "large1600") a$n_values <- 1600L
  a
}

parse_conference_args <- function(cli = commandArgs(trailingOnly = TRUE)) {
  p <- cli[startsWith(cli, "profile=")]
  defaults <- conference_defaults(if (length(p)) sub("^profile=", "", tail(p, 1L)) else "smoke")
  # parse_cli_args cannot parse a vector override of a scalar prototype.
  vectors <- c("n_values", "J_values", "dgp_values")
  scalar_cli <- cli[!vapply(cli, function(x) any(startsWith(x, paste0(vectors, "="))), logical(1))]
  a <- parse_cli_args(defaults, scalar_cli)
  for (key in vectors) {
    x <- cli[startsWith(cli, paste0(key, "="))]
    if (length(x)) a[[key]] <- parse_vector(sub("^[^=]*=", "", tail(x, 1L)), defaults[[key]])
  }
  if (!is.null(a$true_beta)) a$true_beta <- as.numeric(strsplit(a$true_beta, ",", fixed = TRUE)[[1L]])
  validate_conference_args(a)
}

validate_conference_args <- function(a) {
  if (!identical(a$nls_solver, nls_solver_spec()$version)) stop("NLS solver version does not match this code.")
  for (key in c("n_values", "J_values", "M_sim", "B", "n_cores", "seed", "batch_size", "summary_every")) {
    z <- a[[key]]
    if (!length(z) || any(!is.finite(z)) || any(z != as.integer(z))) stop(paste("Invalid integer argument", key))
  }
  stopifnot(all(a$n_values >= 20), all(a$J_values >= 0), a$M_sim >= 1,
    a$B >= 19, a$n_cores >= 1, a$batch_size >= 1, a$summary_every >= 1, a$seed >= 0,
    max(a$J_values) + 2 < min(a$n_values),
    is.finite(a$alpha), a$alpha > 0, a$alpha < 1,
    is.finite(a$delta_het), is.finite(a$gamma_val),
    length(a$dgp_values) > 0, all(a$dgp_values %in% c("h0", "h1")),
    !anyDuplicated(a$n_values), !anyDuplicated(a$J_values), !anyDuplicated(a$dgp_values),
    length(a$machine_label) == 1, nzchar(a$machine_label),
    grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", a$output_name))
  stopifnot(length(normalize_multiplier_types(a$multiplier_type)) == 1,
            length(normalize_variance_estimators(a$variance_estimator)) == 1)
  if (!is.null(a$true_beta)) {
    stopifnot(length(a$true_beta) > 0, all(is.finite(a$true_beta)))
    if (any(a$J_values < max(c(0, which(a$true_beta != 0) - 1)))) stop("J must contain the true mean polynomial.")
  }
  a
}

conference_source_files <- function() {
  c("functions.R", "presets.R", "run_bootstrap_unified.R", "run_bootstrap_decomposition.R",
    "conference_bootstrap_core.R", "run_conference_bootstrap.R", "summarize_conference_bootstrap.R")
}

conference_atomic_rds <- function(object, path) {
  temp <- tempfile(".pending-", tmpdir = dirname(path))
  on.exit(unlink(temp), add = TRUE)
  saveRDS(object, temp)
  if (!file.rename(temp, path)) stop(paste("Atomic checkpoint rename failed:", path))
}

conference_scientific_args <- function(a) {
  a[c("n_values", "J_values", "dgp_values", "M_sim", "B", "seed", "delta_het", "gamma_val",
    "alpha", "multiplier_type", "variance_estimator", "true_beta", "include_partial", "save_draws", "nls_solver")]
}

conference_jobs <- function(a) {
  cells <- expand.grid(J = a$J_values, dgp = a$dgp_values, n = a$n_values, stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    z <- cells[i, ]
    seeds <- make_rep_seeds(a$seed, z$J, a$M_sim, z$dgp, "paper")
    data.frame(n = z$n, J = z$J, dgp = z$dgp, replication = seq_len(a$M_sim),
      rep_seed = seeds, key = sprintf("n%d_J%d_%s_seed%d", z$n, z$J, z$dgp, seeds))
  }))
}

conference_read_checkpoints <- function(paths, jobs, a) {
  lapply(seq_along(paths), function(i) {
    z <- readRDS(paths[i]); job <- jobs[i, ]
    expected <- expand.grid(test_key = c("hw", "sl", "ker"), method = conference_methods(a$include_partial))
    identity <- function(x) paste(x$test_key, x$method)
    if (!identical(z$key, job$key) || !identical(z$scientific_args, conference_scientific_args(a)) ||
        nrow(z$rows) != nrow(expected) || anyDuplicated(identity(z$rows)) ||
        !setequal(identity(z$rows), identity(expected)) || nrow(z$runtime) != 1L ||
        any(z$rows$n != job$n | z$rows$J != job$J | z$rows$dgp != job$dgp | z$rows$rep_seed != job$rep_seed)) {
      stop(paste("Invalid checkpoint; inspect rather than overwrite:", paths[i]))
    }
    z
  })
}

run_conference <- function(a, base_dir = script_dir) {
  a <- validate_conference_args(a)
  result_dir <- file.path(base_dir, "results", a$output_name)
  table_dir <- file.path(base_dir, "tables", a$output_name)
  if (dir.exists(result_dir) && !a$resume) stop("Output exists and resume=false; choose a new output_name.")
  ensure_dir(result_dir); ensure_dir(table_dir)
  lock <- file.path(result_dir, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop(paste("Run is locked. Check for a live job before removing:", lock))
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(c(paste("PID", Sys.getpid()), paste("machine", a$machine_label), as.character(Sys.time())), file.path(lock, "owner.txt"))
  checkpoint_dir <- ensure_dir(file.path(result_dir, "replications"))
  files <- conference_source_files()
  hashes <- setNames(unname(tools::md5sum(file.path(script_dir, files))), files)
  manifest_file <- file.path(result_dir, "manifest.rds")
  session <- list(machine_label = a$machine_label, n_cores = a$n_cores, started_at = Sys.time(),
    system = Sys.info(), session_info = sessionInfo(), rng_kind = RNGkind(),
    thread_environment = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")))
  if (file.exists(manifest_file)) {
    manifest <- readRDS(manifest_file)
    if (!identical(conference_scientific_args(manifest$args), conference_scientific_args(a)) ||
        !identical(manifest$source_md5, hashes) || !identical(manifest$rng_kind, RNGkind())) {
      stop("Resume refused: scientific arguments, code hashes, or RNG kind changed. Use the saved source snapshot or a fresh output_name.")
    }
  } else {
    if (length(list.files(checkpoint_dir))) stop("Checkpoints exist without their manifest.")
    manifest <- list(args = a, source_md5 = hashes, rng_kind = RNGkind(), sessions = list(),
      nls_solver_spec = nls_solver_spec(),
      pvalue_rule = "mean(t_boot >= t_observed); plus-one also saved; type-1 critical values",
      mean_label = if (is.null(a$true_beta)) "1" else paste0("exp(polynomial with coefficients ", paste(a$true_beta, collapse = ","), ")"))
    snapshot <- ensure_dir(file.path(result_dir, "source"))
    if (!all(file.copy(file.path(script_dir, files), snapshot))) stop("Source snapshot failed.")
  }
  session_id <- length(manifest$sessions) + 1L
  manifest$sessions[[session_id]] <- session
  conference_atomic_rds(manifest, manifest_file)
  jobs <- conference_jobs(a)
  paths <- file.path(checkpoint_dir, paste0(jobs$key, ".rds"))
  extra <- setdiff(list.files(checkpoint_dir, pattern = "\\.rds$", full.names = TRUE), paths)
  if (length(extra)) stop("Unexpected checkpoint files; inspect before continuing.")
  done <- file.exists(paths)
  if (any(done)) conference_read_checkpoints(paths[done], jobs[done, ], a)
  write.csv(jobs, file.path(result_dir, "jobs.csv"), row.names = FALSE)
  cat(sprintf("%s: %d/%d cached replications; B=%d, workers=%d, machine=%s\n", a$output_name, sum(done), nrow(jobs), a$B, a$n_cores, a$machine_label))
  batch_paths <- file.path(result_dir, "batch_progress.rds")
  batches <- if (file.exists(batch_paths)) readRDS(batch_paths) else list()
  pending <- which(!done)
  last_summary <- sum(done)
  batch_groups <- split(pending, ceiling(seq_along(pending) / a$batch_size))
  for (indices in batch_groups) {
    start <- timer_now()
    run_one <- function(i) {
      job <- jobs[i, ]
      tryCatch({
        z <- conference_replication(job$rep_seed, job$n, job$J, job$dgp, a)
        z$key <- job$key; z$scientific_args <- conference_scientific_args(a)
        z$runtime$machine_label <- a$machine_label; z$runtime$n_cores <- a$n_cores
        z$runtime$session_id <- session_id
        conference_atomic_rds(z, paths[i])
        NULL
      }, error = function(e) paste(job$key, conditionMessage(e), sep = ": "))
    }
    result <- if (a$n_cores > 1L && .Platform$OS.type != "windows") {
      parallel::mclapply(indices, run_one, mc.cores = a$n_cores, mc.preschedule = FALSE, mc.set.seed = FALSE)
    } else lapply(indices, run_one)
    errors <- Filter(Negate(is.null), result)
    if (length(errors)) stop(paste("Worker error; completed checkpoints retained:", paste(errors, collapse = "\n")))
    if (!all(file.exists(paths[indices]))) stop("A worker exited without saving its checkpoint; rerun to resume.")
    batches[[length(batches) + 1L]] <- data.frame(session_id = session_id, machine_label = a$machine_label,
      n_cores = a$n_cores, completed = length(indices), wall_sec = elapsed_since(start),
      first_key = jobs$key[min(indices)], last_key = jobs$key[max(indices)])
    conference_atomic_rds(batches, batch_paths)
    done <- file.exists(paths)
    cat(sprintf("  %d/%d saved; last batch %.1f sec (%s)\n", sum(done), nrow(jobs), elapsed_since(start), jobs$key[max(indices)])); flush.console()
    # Rebuild small summaries after each batch; the per-replication RDS files
    # remain authoritative if interrupted during a CSV write.
    if (sum(done) - last_summary >= a$summary_every) {
      summarize_conference(result_dir, table_dir)
      last_summary <- sum(done)
    }
  }
  summarize_conference(result_dir, table_dir)
  if (!all(file.exists(paths))) stop("Run is incomplete; rerun to resume.")
  manifest$completed_at <- Sys.time()
  conference_atomic_rds(manifest, manifest_file)
  cat(sprintf("Complete. Tables: %s\n", table_dir))
  invisible(result_dir)
}

if (sys.nframe() == 0) run_conference(parse_conference_args())
