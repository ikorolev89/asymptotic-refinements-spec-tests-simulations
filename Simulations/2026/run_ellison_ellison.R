# Linear, homoskedastic H0 comparison with Ellison & Ellison (2000), pp. 4-7.
# No bootstrap. Common data/residuals/weights for all normalizations.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_ellison_ellison.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "presets.R"))

ee_defaults <- function() {
  list(n_values = c(100L, 400L), J_values = 0:3, M_sim = 1000L, n_cores = 1L,
       seed = 42L, alpha = .05, output_name = "ellison_ellison",
       make_plots = TRUE, overwrite = FALSE)
}

ee_test_labels <- function() {
  c(hw = "Hong-White", sl = "Sun-Li", ker = "Raw kernel", ee_ker = "E&E normalized kernel")
}

ee_variant_labels <- function() {
  c(known_conv = "Conventional", known_mean = "Mean correction only", known_full = "Mean and scale correction",
    feasible_conv = "Conventional", feasible_mean = "Mean correction only", feasible_full = "Mean and scale correction",
    ee_uncorrected = "E&E without FSC", ee_trace = "E&E trace FSC", ee_rank = "E&E rank FSC")
}

ee_admissible_variants <- function(test) {
  base <- names(ee_variant_labels())[1:6]
  if (test != "hw") base <- c(base, "ee_uncorrected", "ee_trace")
  if (test == "ee_ker") base <- c(base, "ee_rank")
  base
}

# Published kernel construction: leave-one-out row normalization, then
# symmetrization (p. 7). Raw kernel weights themselves are NOT row normalized.
ee_normalized_kernel <- function(raw_kernel) {
  weights <- raw_kernel
  totals <- rowSums(weights)
  positive <- totals > 0
  weights[positive, ] <- weights[positive, , drop = FALSE] / totals[positive]
  weights[!positive, ] <- 0
  (weights + t(weights)) / 2
}

# G is an orthonormal basis for the OLS regressors. This equals R H R,
# R=I-GG', but costs O(n^2 q) instead of two dense O(n^3) products.
ee_project_matrix <- function(H, G) {
  HG <- H %*% G
  A <- H - tcrossprod(HG, G) - tcrossprod(G, HG) +
    tcrossprod(G %*% crossprod(G, HG), G)
  (A + t(A)) / 2
}

ee_statistics <- function(residuals, H, G, sigma2 = 1, allow_rank_fsc = FALSE) {
  n <- length(residuals)
  q <- ncol(G)
  sigma2_hat <- sum(residuals^2) / (n - q) # common HC1 homoskedastic convention
  A <- ee_project_matrix(H, G)
  quadratic <- as.numeric(crossprod(residuals, H %*% residuals))
  trace_H <- sum(diag(H))
  trace_A <- sum(diag(A))
  trace_PH <- sum(G * (H %*% G))
  scale_H <- sqrt(2 * sum(H^2))
  scale_A <- sqrt(2 * sum(A^2))
  zero_diagonal <- max(abs(diag(H))) < 1e-12
  values <- setNames(rep(NA_real_, length(ee_variant_labels())), names(ee_variant_labels()))
  for (name in c("known", "feasible")) {
    variance <- if (name == "known") sigma2 else sigma2_hat
    values[paste0(name, "_conv")] <- (quadratic / variance - trace_H) / scale_H
    values[paste0(name, "_mean")] <- (quadratic / variance - trace_A) / scale_H
    values[paste0(name, "_full")] <- (quadratic / variance - trace_A) / scale_A
  }
  # Published Prop. 1 and general FSC (pp. 4-6): Q / sqrt(2)||D_e H D_e||_F
  # + tr(P H) / (sqrt(2)||H||_F). FSC has a DIFFERENT denominator from Q.
  # Raw residual squares are used here, without imposing our HC1 convention.
  ee_scale <- NA_real_
  if (zero_diagonal) {
    e2 <- residuals^2
    ee_scale <- sqrt(2 * as.numeric(crossprod(e2, (H^2) %*% e2)))
    values["ee_uncorrected"] <- quadratic / ee_scale
    values["ee_trace"] <- quadratic / ee_scale + trace_PH / scale_H
    # Their simpler rank correction requires smoother weights; used only for
    # the normalized kernel, never blindly applied to raw unnormalized weights.
    if (allow_rank_fsc) values["ee_rank"] <- quadratic / ee_scale + q / scale_H
  }
  c(values, quadratic_form = quadratic, sigma2_hat = sigma2_hat,
    trace_H = trace_H, trace_A = trace_A, trace_PH = trace_PH,
    scale_H = scale_H, scale_A = scale_A, ee_scale = ee_scale,
    projected_to_conventional_scale = scale_A / scale_H,
    conventional_known_conditional_mean = (trace_A - trace_H) / scale_H,
    mean_only_known_conditional_sd = scale_A / scale_H,
    trace_identity_error = trace_A - (trace_H - trace_PH))
}

run_ee_replication <- function(rep_seed, n, J) {
  set.seed(rep_seed)
  smooth <- baseline_smoothing_params(n)
  X <- runif(n, 0, 2)
  P <- bs(X, df = smooth$k_n, Boundary.knots = c(0, 2))
  data <- generate_data(n, X, "h0", 0, "normal", FALSE)
  W <- build_W(X, J)
  G <- qr.Q(qr(W))
  residuals <- as.vector(data$Y - G %*% crossprod(G, data$Y))
  H_list <- build_H_list(X, P, smooth$h_bw, "gaussian")
  H_list$ee_ker <- ee_normalized_kernel(H_list$ker)
  do.call(rbind, lapply(names(H_list), function(test) {
    values <- ee_statistics(residuals, H_list[[test]], G, allow_rank_fsc = test == "ee_ker")
    cbind(data.frame(n = n, J = J, rep_seed = rep_seed, test_key = test,
      k_n = smooth$k_n, h_bw = smooth$h_bw), as.data.frame(as.list(values)))
  }))
}

run_ellison_ellison <- function(args, base_dir = script_dir) {
  for (key in c("n_values", "J_values", "M_sim", "n_cores", "seed")) {
    x <- args[[key]]
    if (!length(x) || any(!is.finite(x)) || any(x != as.integer(x))) stop(paste("Invalid integer argument:", key))
  }
  stopifnot(all(args$n_values >= 20), all(args$J_values >= 0), args$M_sim >= 2,
            max(args$J_values) + 2 < min(args$n_values), args$n_cores >= 1,
            args$alpha > 0, args$alpha < 1,
            !anyDuplicated(args$n_values), !anyDuplicated(args$J_values),
            grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", args$output_name))
  dirs <- file.path(base_dir, c("results", "tables", "figures"), args$output_name)
  if (any(dir.exists(dirs)) && !isTRUE(args$overwrite)) stop("Choose a fresh output_name or explicitly set overwrite=true.")
  invisible(lapply(dirs, ensure_dir))
  source_pdf <- normalizePath(file.path(script_dir, "../../../Literature_Spec_Tests/ellison2000.pdf"), mustWork = FALSE)
  saveRDS(list(args = args, started_at = Sys.time(), R_version = R.version.string,
               RNG_kind = RNGkind(), source_pdf = source_pdf,
               source_md5 = if (file.exists(source_pdf)) unname(tools::md5sum(source_pdf)) else NA_character_),
          file.path(dirs[1], "manifest.rds"))
  cells <- progress <- list()
  for (n in args$n_values) for (J in args$J_values) {
    start <- proc.time()[["elapsed"]]
    seeds <- as.integer(args$seed + 100000L * (J + 1L) + seq_len(args$M_sim))
    run_one <- function(seed) tryCatch(list(rows = run_ee_replication(seed, n, J), error = NA_character_),
      error = function(e) list(rows = NULL, error = conditionMessage(e)))
    cat(sprintf("E&E: n=%d J=%d, M=%d ...\n", n, J, args$M_sim)); flush.console()
    reps <- if (args$n_cores > 1L && .Platform$OS.type != "windows") {
      parallel::mclapply(seeds, run_one, mc.cores = args$n_cores, mc.preschedule = TRUE)
    } else lapply(seeds, run_one)
    if (any(vapply(reps, inherits, logical(1), "try-error"))) stop("A simulation worker failed.")
    errors <- vapply(reps, `[[`, character(1), "error")
    failures <- data.frame(rep_seed = seeds[!is.na(errors)], message = errors[!is.na(errors)])
    rows <- do.call(rbind, lapply(reps, `[[`, "rows"))
    key <- sprintf("n%d_J%d", n, J)
    saveRDS(list(rows = rows, failure_log = failures, params = args, n = n, J = J,
                 rep_seeds = seeds), file.path(dirs[1], paste0(key, ".rds")))
    if (is.null(rows)) stop("All replications failed; see saved failure log.")
    cells[[key]] <- rows
    progress[[key]] <- data.frame(n = n, J = J, replications = args$M_sim,
                                  failures = nrow(failures), wall_elapsed_sec = proc.time()[["elapsed"]] - start)
    write.csv(do.call(rbind, cells), file.path(dirs[2], "ellison_ellison_replications.csv"), row.names = FALSE)
    write.csv(do.call(rbind, progress), file.path(dirs[2], "ellison_ellison_progress.csv"), row.names = FALSE)
    cat(sprintf("  saved in %.1f sec; %d failures\n", proc.time()[["elapsed"]] - start, nrow(failures))); flush.console()
  }
  rows <- do.call(rbind, cells)
  write_ee_output(rows, do.call(rbind, progress), args, dirs[2], dirs[3])
  invisible(list(rows = rows, progress = do.call(rbind, progress)))
}

if (sys.nframe() == 0) {
  source(file.path(script_dir, "make_ellison_ellison_output.R"))
  run_ellison_ellison(parse_cli_args(ee_defaults()))
}
