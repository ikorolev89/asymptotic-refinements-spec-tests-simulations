script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[1] else "nonnested_series_20261013"
out <- file.path(base, "tables", tag); root <- file.path(base, "results", tag)
manifest <- readRDS(file.path(root, "manifest.rds")); a <- manifest$scientific
stopifnot(!is.null(manifest$completed_at), identical(unname(manifest$source_md5),
  unname(tools::md5sum(file.path(root, names(manifest$source_md5))))))
rows <- read.csv(file.path(out, "replications.csv")); times <- read.csv(file.path(out, "runtime.csv"))
stopifnot(!anyDuplicated(rows[c("n", "replication", "k_exponent", "q_exponent", "test")]),
  nrow(rows) == length(a$n_values)*a$M*length(a$k_exponents)*length(a$q_exponents)*2,
  nrow(times) == length(a$n_values)*a$M, all(rows$bootstrap_df_pvalue_gap == 0),
  max(abs(rows$hw_trace_formula_error)) < 1e-8)
methods <- c("known_conventional", "known_df", "known_projected", "feasible_conventional",
  "feasible_df", "feasible_projected", "known_df_diagonal", "feasible_df_diagonal")
if (a$B > 0) methods <- c(methods, "fixed_bootstrap")
groups <- split(rows, interaction(rows[c("n", "k_exponent", "q_exponent", "test")], drop = TRUE))
rates <- paired <- diagnostics <- overlaps <- list()
for (z in groups) {
  stopifnot(nrow(z) == a$M, all(is.finite(as.matrix(z[, setdiff(methods, "fixed_bootstrap")]))))
  meta <- z[1, c("n", "k_exponent", "q_exponent", "k", "q", "count_difference", "test")]
  decisions <- setNames(lapply(methods, function(m) if (m == "fixed_bootstrap")
    z$bootstrap_pvalue <= a$alpha else z[[m]] > qnorm(1-a$alpha)), methods)
  for (m in methods) {
    stopifnot(!anyNA(decisions[[m]])); rate <- mean(decisions[[m]]); N <- nrow(z); zz <- qnorm(.975)
    center <- (rate+zz^2/(2*N))/(1+zz^2/N)
    half <- zz*sqrt(rate*(1-rate)/N+zz^2/(4*N^2))/(1+zz^2/N)
    values <- if (m == "fixed_bootstrap") z$feasible_projected else z[[m]]
    rates[[length(rates)+1L]] <- cbind(meta, data.frame(method = m, M = N,
      rejection_rate = rate, mcse = sqrt(rate*(1-rate)/N), ci_low = center-half, ci_high = center+half,
      mean_stat = mean(values), sd_stat = sd(values),
      mean_critical = if (m == "fixed_bootstrap") mean(z$bootstrap_critical) else qnorm(1-a$alpha)))
  }
  contrasts <- list(c("feasible_projected", "feasible_conventional"), c("feasible_df", "feasible_projected"),
    c("known_df", "known_projected"), c("feasible_df_diagonal", "feasible_projected"))
  if (a$B > 0) contrasts <- c(contrasts, list(c("fixed_bootstrap", "feasible_projected")))
  for (pair in contrasts) {
    diff <- as.numeric(decisions[[pair[1]]])-as.numeric(decisions[[pair[2]]])
    paired[[length(paired)+1L]] <- cbind(meta, data.frame(first = pair[1], second = pair[2],
      rejection_difference = mean(diff), paired_mcse = sd(diff)/sqrt(length(diff))))
  }
  dz <- meta
  for (field in c("sigma2_hat", "trace_A", "trace_A2", "diagonal_fraction", "conventional_oracle_mean",
    "df_oracle_mean", "df_oracle_sd", "max_series_leverage", "max_null_leverage", "sum_null_leverage2"))
    dz[[paste0("mean_", field)]] <- mean(z[[field]])
  dz$largest_null_leverage <- max(z$max_null_leverage)
  dz$largest_series_leverage <- max(z$max_series_leverage)
  dz$known_projected_mean_z <- mean(z$known_projected)*sqrt(N)
  dz$known_projected_sd <- sd(z$known_projected)
  # Gaussian spherical symmetry yields the conditional feasible variance even
  # when A is non-idempotent: [m - tr(A)^2/tr(A^2)]/(m+2), m=n-q.
  target_var <- (z$n-z$q-z$trace_A^2/z$trace_A2)/(z$n-z$q+2)
  dz$feasible_projected_mean_z <- mean(z$feasible_projected)/sqrt(mean(target_var)/N)
  dz$feasible_projected_target_sd <- sqrt(mean(target_var))
  dz$feasible_projected_sd <- sd(z$feasible_projected)
  diagnostics[[length(diagnostics)+1L]] <- dz
  if (z$test[1] == "hw") {
    oz <- meta[, setdiff(names(meta), "test")]
    for (field in c("overlap_a", "overlap_b", "overlap_a_fraction", "overlap_b_fraction",
      "trace_A", "trace_A2", "df_oracle_mean", "df_oracle_sd", "hw_idempotence_gap")) {
      oz[[paste0("mean_", field)]] <- mean(z[[field]])
      oz[[paste0("sd_", field)]] <- sd(z[[field]])
    }
    oz$mean_overlap_deficit <- mean(z$q-z$overlap_a)
    oz$min_overlap_a <- min(z$overlap_a); oz$max_overlap_a <- max(z$overlap_a)
    oz$min_overlap_b <- min(z$overlap_b); oz$max_overlap_b <- max(z$overlap_b)
    overlaps[[length(overlaps)+1L]] <- oz
  }
}
rates <- do.call(rbind, rates); paired <- do.call(rbind, paired)
diagnostics <- do.call(rbind, diagnostics); overlaps <- do.call(rbind, overlaps)
rates <- rates[order(rates$test, rates$k_exponent, rates$q_exponent, rates$n, rates$method), ]
overlaps <- overlaps[order(overlaps$k_exponent, overlaps$q_exponent, overlaps$n), ]
runtime <- aggregate(cbind(bootstrap_sec, total_sec)~n, times, mean)
for (obj in c("rates", "paired", "diagnostics", "overlaps", "runtime"))
  write.csv(get(obj), file.path(out, paste0(if (obj == "runtime") "runtime_summary" else obj, ".csv")), row.names = FALSE)

# Pair with the completed nested experiment using identical sample seeds.
previous_file <- file.path(base, "tables", "growing_series_20261013", "replications.csv")
if (file.exists(previous_file)) {
  old <- read.csv(previous_file)
  keys <- c("n", "replication", "data_seed", "k_exponent", "q_exponent", "k", "q", "test")
  joined <- merge(rows, old, by = keys, suffixes = c("_new", "_old"))
  stopifnot(nrow(joined) == nrow(rows))
  comps <- list()
  for (z in split(joined, interaction(joined[c("n", "k_exponent", "q_exponent", "test")], drop = TRUE))) {
    for (m in c("feasible_conventional", "feasible_projected", "fixed_bootstrap")) {
      # A renamed projected field has no suffix when absent from the old data.
      d <- if (m == "fixed_bootstrap") as.numeric(z$bootstrap_pvalue_new <= a$alpha)-as.numeric(z$bootstrap_pvalue_old <= a$alpha) else
        if (m == "feasible_projected") as.numeric(z$feasible_projected > qnorm(1-a$alpha))-
          as.numeric(z$feasible_corrected > qnorm(1-a$alpha)) else
        as.numeric(z$feasible_conventional_new > qnorm(1-a$alpha))-
          as.numeric(z$feasible_conventional_old > qnorm(1-a$alpha))
      comps[[length(comps)+1L]] <- cbind(z[1, c("n", "k_exponent", "q_exponent", "k", "q", "test")],
        data.frame(method = m, nonnested_minus_nested = mean(d), paired_mcse = sd(d)/sqrt(nrow(z))))
    }
  }
  write.csv(do.call(rbind, comps), file.path(out, "nested_comparison.csv"), row.names = FALSE)
}

colors <- c(conventional = "#0072B2", df = "#A35DA8", projected = "#D55E00", fixed_bootstrap = "#009E73")
for (test in c("hw", "sl")) for (variance in c("feasible", "known")) {
  selected <- paste0(variance, c("_conventional", "_df", "_projected"))
  if (variance == "feasible" && a$B > 0) selected <- c(selected, "fixed_bootstrap")
  png(file.path(out, paste0(test, "_", variance, ".png")), width = 1800, height = 1100, res = 160)
  layout(matrix(c(1:6, 7, 7, 7), nrow = 3, byrow = TRUE), heights = c(1, 1, .12))
  par(mar = c(3.6, 3.7, 2.8, .8), oma = c(.5, 0, 3, 0), mgp = c(2.2, .7, 0))
  ymax <- max(.10, rates$rejection_rate[rates$test == test & rates$method %in% selected]+.012)
  for (kp in a$k_exponents) for (qp in a$q_exponents) {
    plot(range(a$n_values), c(0, 100*ymax), type = "n", log = "x", xaxt = "n", xlab = "Sample size n",
      ylab = "Null rejection rate (%)", main = sprintf("k = round(n^%.2f log n); q = round(k^%.2f)", kp, qp), cex.main = .78)
    axis(1, at = a$n_values, labels = a$n_values, cex.axis = .9)
    abline(h = 100*a$alpha, lty = 3, col = "#555555")
    for (j in seq_along(selected)) {
      d <- rates[rates$test == test & rates$k_exponent == kp & rates$q_exponent == qp & rates$method == selected[j], ]
      d <- d[order(d$n), ]
      lines(d$n, 100*d$rejection_rate, type = "b", col = colors[j], lwd = 2, pch = 16, cex = .7)
    }
  }
  mtext(paste(if (test == "hw") "Hong–White" else "Sun–Li", "— polynomial null / trigonometric basis —",
    if (variance == "feasible") "estimated variance" else "known variance"), outer = TRUE, line = 1.1, cex = 1.08)
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = c("Conventional", "Simple k−q correction", "Projected correction",
    if (length(selected) == 4) "Fast bootstrap"), col = colors[seq_along(selected)],
    lty = 1, lwd = 2, pch = 16, horiz = TRUE, bty = "n", cex = .9)
  dev.off()
}

png(file.path(out, "overlaps.png"), width = 1800, height = 1050, res = 160)
layout(matrix(c(1:6, 7, 7, 7), nrow = 3, byrow = TRUE), heights = c(1, 1, .12))
par(mar = c(3.6, 3.7, 2.8, .8), oma = c(.5, 0, 3, 0), mgp = c(2.2, .7, 0))
overlap_lower <- max(0, floor(min(overlaps$mean_overlap_a_fraction, overlaps$mean_overlap_b_fraction)*10)/10-.05)
for (kp in a$k_exponents) for (qp in a$q_exponents) {
  d <- overlaps[overlaps$k_exponent == kp & overlaps$q_exponent == qp, ]; d <- d[order(d$n), ]
  plot(range(a$n_values), c(overlap_lower, 1.01), type = "n", log = "x", xaxt = "n", xlab = "Sample size n",
    ylab = "Mean overlap / q", main = sprintf("k exponent %.2f; q exponent %.2f", kp, qp), cex.main = .9)
  axis(1, at = a$n_values, labels = a$n_values); abline(h = 1, lty = 3, col = "#555555")
  lines(d$n, d$mean_overlap_a_fraction, type = "b", col = "#0072B2", pch = 16, lwd = 2)
  lines(d$n, d$mean_overlap_b_fraction, type = "b", col = "#D55E00", pch = 17, lwd = 2)
}
mtext("Overlap of polynomial and trigonometric spaces (nesting would give both ratios equal to 1)",
  outer = TRUE, line = 1.1, cex = 1.05)
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", legend = c("a/q = tr(S P_W)/q", "b/q = tr(S P_W S P_W)/q"),
  col = c("#0072B2", "#D55E00"), lty = 1, pch = c(16, 17), lwd = 2, horiz = TRUE, bty = "n")
dev.off()

html_table <- function(d) paste0("<table><thead><tr>", paste0("<th>", names(d), "</th>", collapse = ""),
  "</tr></thead><tbody>", paste(apply(d, 1, function(row) paste0("<tr>", paste0("<td>", row, "</td>", collapse = ""), "</tr>")), collapse = "\n"), "</tbody></table>")
rate_table <- function(test, subset_n = a$n_values, subset_qp = a$q_exponents, variance = "feasible") {
  d <- unique(rows[rows$test == test & rows$n %in% subset_n & rows$q_exponent %in% subset_qp,
    c("n", "k_exponent", "q_exponent", "k", "q")])
  d <- d[order(d$k_exponent, d$q_exponent, d$n), ]
  mm <- paste0(variance, c("_conventional", "_df", "_projected"))
  if (variance == "feasible" && a$B > 0) mm <- c(mm, "fixed_bootstrap")
  key <- function(x) paste(x$n, x$k_exponent, x$q_exponent)
  for (m in mm) {
    rr <- rates[rates$test == test & rates$method == m, ]
    d[[m]] <- sprintf("%.1f", 100*rr$rejection_rate[match(key(d), key(rr))])
  }
  names(d) <- c("n", "k exponent", "q exponent", "k", "q", "Conventional (%)", "Simple k−q (%)",
    "Projected (%)", if (length(mm) == 4) "Fast bootstrap (%)")
  html_table(d)
}
overlap_table <- overlaps[, c("n", "k_exponent", "q_exponent", "k", "q", "count_difference",
  "mean_overlap_a", "mean_overlap_b", "mean_trace_A", "mean_trace_A2", "mean_df_oracle_mean")]
for (j in 7:ncol(overlap_table)) overlap_table[[j]] <- sprintf("%.3f", overlap_table[[j]])
names(overlap_table) <- c("n", "k exponent", "q exponent", "k", "q", "k−q", "Mean a", "Mean b",
  "Mean tr(A_HW)", "Mean tr(A_HW²)", "Mean simple-stat. shift")
sd_diag <- rates[rates$test == "sl" & rates$method == "feasible_df_diagonal",
  c("n", "k_exponent", "q_exponent", "k", "q", "rejection_rate")]
sd_diag$rejection_rate <- sprintf("%.1f", 100*sd_diag$rejection_rate)
names(sd_diag)[ncol(sd_diag)] <- "Diagonal-aware simple correction (%)"
level_mcse <- 100*sqrt(a$alpha*(1-a$alpha)/a$M)
leverage_cell <- diagnostics[which.max(diagnostics$largest_null_leverage), ]
text <- c('<!doctype html><html><head><meta charset="utf-8"><title>Polynomial null / trigonometric test basis</title>',
  '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1200px;margin:40px auto;padding:0 22px;color:#182333}h1{font-size:30px}h2{margin-top:40px}p{max-width:1050px}img{width:100%;height:auto}table{border-collapse:collapse;font-size:13px;width:100%;margin:18px 0}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf2f6}a{color:#0768a8}.note{background:#f0f5f7;padding:16px;border-left:4px solid #789}code{font-size:14px}summary{cursor:pointer;font-weight:600}</style></head><body>',
  '<h1>Polynomial null / trigonometric test basis</h1>',
  sprintf('<p>Completed %s. The same 24-cell grid as the nested experiment: n = 100, 400, 800, 1600; k = round(n<sup>0.2</sup> log n) or round(n<sup>0.25</sup> log n); q = round(k<sup>1/4</sup>), round(k<sup>1/2</sup>), or round(k<sup>3/4</sup>). Each cell has %d replications and %d fast-bootstrap draws.</p>',
    format(manifest$completed_at, tz = "America/New_York", usetz = TRUE), a$M, a$B),
  '<p>X is uniform on [0,1], Y = 1 + ε, and ε is independent standard normal. The null includes polynomials of degrees 0 through q−1, represented through a Legendre recurrence and QR. The test basis uses the same k ordered Fourier terms as the preceding experiment. The intercept is counted in both dimensions. The design, errors, and bootstrap multipliers are paired across all dimension choices and with the preceding nested run.</p>',
  '<p>All feasible statistics use σ̂² = RSS/(n−q). The fixed-matrix bootstrap uses Rademacher multipliers, freezes σ̂² and A = (I−P_W)H(I−P_W), and rejects when its upper-tail plus-one p-value is at most 0.05. The same Q is used for every normalization of a given test.</p>',
  '<h2>Precisely what is being compared</h2>',
  '<p>Hong–White: H = S. The simple statistic is [Q/σ̂² − (k−q)] / √[2(k−q)]. Sun–Li: H = S−diag(S). Its simple counterpart is [Q/σ̂² + q] / √[2(k−q)]. The latter is a leading degrees-of-freedom approximation; it omits finite-sample diagonal terms even under exact nesting. A supplementary Sun–Li comparison retains those diagonal terms and replaces only the overlap quantities a and b by q.</p>',
  '<p>The projected statistic uses the actual tr(A) and √[2 tr(A²)]. With a = tr(SP_W) and b = tr(SP_WSP_W), Hong–White has tr(A) = k−a and tr(A²) = k−2a+b. Nesting gives a = b = q. The simple Hong–White statistic has conditional mean (q−a)/√[2(k−q)] under the null, so incomplete overlap produces a rightward shift.</p>',
  '<p class="note">With the same projected bootstrap draws, changing centering and scaling by a fixed positive affine transformation leaves bootstrap p-values unchanged. Simple and projected bootstrap p-values agreed in every replication; one shared bootstrap column is reported. These results are null rejection probabilities for a linear homoskedastic model, not power results or a growing-dimensional NLS theorem.</p>',
  sprintf('<p>Monte Carlo standard error near 5%% is %.2f percentage points. Full confidence intervals and paired comparison errors are included in the CSV files.</p>', level_mcse),
  '<h2>Largest sample, fastest-growing null</h2><h3>Hong–White</h3>', rate_table("hw", max(a$n_values), .75),
  '<h3>Sun–Li</h3>', rate_table("sl", max(a$n_values), .75),
  '<h2>Rejection rates with estimated variance</h2><img src="hw_feasible.png" alt="Hong–White rejection probabilities"><img src="sl_feasible.png" alt="Sun–Li rejection probabilities">',
  '<details><summary>All estimated-variance rates</summary><h3>Hong–White</h3>', rate_table("hw"),
  '<h3>Sun–Li</h3>', rate_table("sl"), '</details>',
  '<h2>Overlap and projected moments</h2><img src="overlaps.png" alt="Both overlap terms as fractions of q">',
  '<p>The entries below are averages over random covariate draws. The two overlaps depend on the spaces, so they are common to Hong–White and Sun–Li; the moment identities shown in this table are for Hong–White. Sun–Li moments, overlap standard deviations and ranges, and leverage diagnostics are in the CSV files.</p>', html_table(overlap_table),
  sprintf('<p>Polynomial endpoint leverage is substantial in the smallest sample with the largest null: at n = %d, k = %d, q = %d, the average maximum null leverage is %.3f and the largest observed value is %.3f. Orthogonalizing the polynomial basis improves numerical conditioning but does not change its leverage. The reported matrix diagnostics therefore matter when assessing a growing-dimensional asymptotic interpretation.</p>',
    leverage_cell$n, leverage_cell$k, leverage_cell$q, leverage_cell$mean_max_null_leverage, leverage_cell$largest_null_leverage),
  '<h2>Known-variance diagnostic</h2><p>These statistics use the true scalar variance while still estimating the polynomial null.</p><img src="hw_known.png" alt="Hong–White with known variance"><img src="sl_known.png" alt="Sun–Li with known variance">',
  '<details><summary>Known-variance rates</summary>', rate_table("hw", variance = "known"), rate_table("sl", variance = "known"), '</details>',
  '<details><summary>Sun–Li: retain diagonal terms and replace only overlaps by q</summary><p>This diagnostic substitutes k−q for both Hong–White projected trace terms, retaining the exact −tr(RDR) centering and −2 tr(A_HW D)+tr((RDR)²) variance contributions. It is a diagnostic to isolate overlap error, not an additional proposed procedure.</p>', html_table(sd_diag), '</details>',
  '<h2>Validation and computation</h2><p>The numerical implementation was checked against direct dense matrices for both overlap terms, both test matrices, all projected moments, and every bootstrap draw in the validation samples. It recovers the independently implemented nested formulas. A conditional Gaussian simulation checks moments for a non-idempotent projected matrix. Serial and parallel results agree exactly. The nested χ² and Beta distribution shortcuts are not used for this experiment.</p>',
  sprintf('<p>All %d paired samples and %d test/cell observations completed with no exclusions, in %.1f seconds using two workers. Across production, the largest absolute disagreement in the Hong–White trace identity was %.2g. Bootstrap p-value differences between the simple and projected normalizations were identically zero.</p>', nrow(times), nrow(rows), manifest$last_session_sec, max(abs(rows$hw_trace_formula_error))),
  '<p>Mean seconds per paired sample below cover both tests and all six dimension choices together.</p>',
  html_table(transform(runtime, bootstrap_sec = round(bootstrap_sec, 4), total_sec = round(total_sec, 4))),
  '<p><a href="rates.csv">Rates and uncertainty</a> · <a href="paired.csv">Paired normalization comparisons</a> · <a href="overlaps.csv">Overlap terms and projected moments</a> · <a href="diagnostics.csv">Matrix and leverage diagnostics</a> · <a href="nested_comparison.csv">Paired comparison with the nested run</a> · <a href="replications.csv">All replication results</a></p>',
  '<details><summary>Reproduce or resume</summary><p>From the repository root:</p><pre>env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/check_nonnested_series.R\nenv OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/run_nonnested_series.R\nRscript --vanilla Simulations/2026/make_nonnested_series_output.R</pre><p>The runner checks source hashes and scientific settings before using existing checkpoints. To run fresh replications in another output folder, specify a new output_name. The numerical sources and run settings are preserved with the results.</p></details>',
  '</body></html>')
writeLines(text, file.path(out, "report.html"))
file.copy(c(script, file.path(base, "check_nonnested_series.R")), root, overwrite = TRUE)
cat(sprintf("Verified all %d observations; %d rate estimates; bootstrap affine p-value identity holds throughout.\n", nrow(rows), nrow(rates)))
print(runtime, row.names = FALSE)
print(rates[rates$n == max(a$n_values) & rates$q_exponent == .75 &
  rates$method %in% c("feasible_conventional", "feasible_df", "feasible_projected", "fixed_bootstrap"),
  c("test", "k", "q", "method", "rejection_rate", "mcse")], row.names = FALSE)
print(overlaps[overlaps$n == max(a$n_values), c("k", "q", "mean_overlap_a", "mean_overlap_b",
  "mean_trace_A", "mean_trace_A2", "mean_df_oracle_mean")], row.names = FALSE)
cat("Report:", normalizePath(file.path(out, "report.html")), "\n")
