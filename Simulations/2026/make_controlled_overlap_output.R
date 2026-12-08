script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[1] else "controlled_overlap_20261013"
out <- file.path(base, "tables", tag); root <- file.path(base, "results", tag)
manifest <- readRDS(file.path(root, "manifest.rds")); a <- manifest$scientific
stopifnot(!is.null(manifest$completed_at), identical(unname(manifest$source_md5),
  unname(tools::md5sum(file.path(root, names(manifest$source_md5))))))
rows <- read.csv(file.path(out, "replications.csv")); times <- read.csv(file.path(out, "runtime.csv"))
keys <- c("n", "rho", "k_exponent", "q_exponent", "test")
stopifnot(!anyDuplicated(rows[c(keys, "replication")]),
  nrow(rows) == length(a$n_values)*a$M*length(a$k_exponents)*length(a$q_exponents)*length(a$rho_values)*2,
  nrow(times) == length(a$n_values)*a$M, all(rows$bootstrap_df_pvalue_gap == 0),
  max(abs(rows$hw_trace_formula_error)) < 1e-8)
methods <- c("known_conventional", "known_df", "known_projected", "feasible_conventional",
  "feasible_df", "feasible_projected", "known_df_diagonal", "feasible_df_diagonal")
if (a$B > 0) methods <- c(methods, "fixed_bootstrap")
groups <- split(rows, interaction(rows[keys], drop = TRUE))
rates <- paired <- diagnostics <- overlaps <- list()
for (z in groups) {
  stopifnot(nrow(z) == a$M, all(is.finite(as.matrix(z[, setdiff(methods, "fixed_bootstrap")]))))
  meta <- z[1, c("n", "rho", "k_exponent", "q_exponent", "k", "q", "count_difference", "test")]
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
  # Conditional feasible variance under Gaussian errors and RSS/(n-q).
  target_var <- (z$n-z$q-z$trace_A^2/z$trace_A2)/(z$n-z$q+2)
  stopifnot(all(target_var > 0))
  dz$feasible_projected_mean_z <- mean(z$feasible_projected)/sqrt(mean(target_var)/N)
  dz$feasible_projected_target_sd <- sqrt(mean(target_var))
  dz$feasible_projected_sd <- sd(z$feasible_projected)
  diagnostics[[length(diagnostics)+1L]] <- dz
  if (z$test[1] == "hw") {
    oz <- meta[, setdiff(names(meta), "test")]
    oz$population_a <- z$population_a[1]; oz$population_b <- z$population_b[1]
    for (field in c("overlap_a", "overlap_b", "trace_A", "trace_A2", "df_oracle_mean",
      "df_oracle_sd", "hw_idempotence_gap")) {
      oz[[paste0("mean_", field)]] <- mean(z[[field]])
      oz[[paste0("sd_", field)]] <- sd(z[[field]])
    }
    oz$mean_a_minus_population <- mean(z$overlap_a-z$population_a)
    oz$mean_b_minus_population <- mean(z$overlap_b-z$population_b)
    oz$mean_overlap_deficit <- mean(z$q-z$overlap_a)
    oz$min_overlap_a <- min(z$overlap_a); oz$max_overlap_a <- max(z$overlap_a)
    oz$min_overlap_b <- min(z$overlap_b); oz$max_overlap_b <- max(z$overlap_b)
    overlaps[[length(overlaps)+1L]] <- oz
  }
}
rates <- do.call(rbind, rates); paired <- do.call(rbind, paired)
diagnostics <- do.call(rbind, diagnostics); overlaps <- do.call(rbind, overlaps)
rates <- rates[order(rates$test, rates$k_exponent, rates$q_exponent, -rates$rho, rates$n, rates$method), ]
overlaps <- overlaps[order(overlaps$k_exponent, overlaps$q_exponent, -overlaps$rho, overlaps$n), ]
runtime <- aggregate(cbind(bootstrap_sec, total_sec)~n, times, mean)
for (obj in c("rates", "paired", "diagnostics", "overlaps", "runtime"))
  write.csv(get(obj), file.path(out, paste0(if (obj == "runtime") "runtime_summary" else obj, ".csv")), row.names = FALSE)

# Compare every nested production replication against the independent earlier run.
old <- read.csv(file.path(base, "tables", "growing_series_20261013", "replications.csv"))
join_keys <- c("n", "replication", "data_seed", "k_exponent", "q_exponent", "k", "q", "test")
joined <- merge(rows[rows$rho == 1, ], old, by = join_keys, suffixes = c("_new", "_old"))
stopifnot(nrow(joined) == nrow(old), nrow(joined) == sum(rows$rho == 1))
old_names <- c(known_conventional = "known_conventional", known_projected = "known_corrected",
  feasible_conventional = "feasible_conventional", feasible_projected = "feasible_corrected",
  quadratic = "quadratic", sigma2_hat = "sigma2_hat", trace_A = "trace_A", trace_A2 = "trace_A2",
  bootstrap_pvalue = "bootstrap_pvalue")
nested_validation <- do.call(rbind, lapply(names(old_names), function(new_name) {
  old_name <- old_names[[new_name]]
  x <- joined[[if (new_name %in% names(old)) paste0(new_name, "_new") else new_name]]
  y <- joined[[if (old_name %in% names(rows)) paste0(old_name, "_old") else old_name]]
  stopifnot(length(x) == nrow(joined), length(y) == nrow(joined), max(abs(x-y)) < 1e-9)
  decisions_differ <- if (grepl("known|feasible", new_name)) sum((x > qnorm(1-a$alpha)) != (y > qnorm(1-a$alpha))) else
    if (new_name == "bootstrap_pvalue") sum((x <= a$alpha) != (y <= a$alpha)) else NA_integer_
  if (!is.na(decisions_differ)) stopifnot(decisions_differ == 0)
  data.frame(field = new_name, max_absolute_difference = max(abs(x-y)), differing_rejections = decisions_differ)
}))
write.csv(nested_validation, file.path(out, "nested_validation.csv"), row.names = FALSE)

colors <- c("#0072B2", "#A35DA8", "#D55E00", "#009E73")
plot_files <- list()
for (test in c("hw", "sl")) for (kp in a$k_exponents) for (variance in c("feasible", "known")) {
  selected <- paste0(variance, c("_conventional", "_df", "_projected"))
  if (variance == "feasible" && a$B > 0) selected <- c(selected, "fixed_bootstrap")
  filename <- sprintf("%s_k%02d_%s.png", test, round(100*kp), variance)
  plot_files[[paste(test, kp, variance)]] <- filename
  png(file.path(out, filename), width = 1800, height = 1500, res = 160)
  layout(matrix(c(1:9, 10, 10, 10), nrow = 4, byrow = TRUE), heights = c(1, 1, 1, .16))
  par(mar = c(3.6, 3.7, 2.6, .8), oma = c(.5, 0, 3, 0), mgp = c(2.2, .7, 0))
  # Shared scale within each q regime preserves comparisons across rho, while
  # allowing the small-q panels to show the differences around nominal size.
  for (rho in a$rho_values) for (qp in a$q_exponents) {
    s <- rates[rates$test == test & rates$k_exponent == kp & rates$q_exponent == qp & rates$method %in% selected, ]
    ymax <- max(.10, s$rejection_rate+.012)
    plot(range(a$n_values), c(0, 100*ymax), type = "n", log = "x", xaxt = "n", xlab = "Sample size n",
      ylab = "Null rejection rate (%)", main = sprintf("rho = %.1f; q = round(k^%.2f)", rho, qp), cex.main = .85)
    axis(1, at = a$n_values, labels = a$n_values, cex.axis = .9)
    abline(h = 100*a$alpha, lty = 3, col = "#555555")
    for (j in seq_along(selected)) {
      d <- s[s$rho == rho & s$method == selected[j], ]; d <- d[order(d$n), ]
      lines(d$n, 100*d$rejection_rate, type = "b", col = colors[j], lwd = 2, pch = 16, cex = .7)
    }
  }
  mtext(sprintf("%s — k = round(n^%.2f log n) — %s variance",
    if (test == "hw") "Hong–White" else "Sun–Li", kp, if (variance == "feasible") "estimated" else "known"),
    outer = TRUE, line = 1.1, cex = 1.1)
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = c("Conventional", "Simple k−q", "Projected", if (length(selected) == 4) "Fast bootstrap"),
    col = colors[seq_along(selected)], lty = 1, lwd = 2, pch = 16, horiz = TRUE, bty = "n", cex = 1)
  dev.off()
}

# Plot the two overlap quantities after removing their shared intercept.
png(file.path(out, "overlaps.png"), width = 1800, height = 1100, res = 160)
layout(matrix(c(1:6, 7, 7, 7), nrow = 3, byrow = TRUE), heights = c(1, 1, .16))
par(mar = c(3.6, 3.7, 2.6, .8), oma = c(.5, 0, 3, 0), mgp = c(2.2, .7, 0))
rho_colors <- c("#666666", "#A35DA8", "#0072B2")
for (kp in a$k_exponents) for (qp in a$q_exponents) {
  plot(range(a$n_values), c(0, 1.02), type = "n", log = "x", xaxt = "n", xlab = "Sample size n",
    ylab = "Overlap excluding intercept / (q−1)", main = sprintf("k exponent %.2f; q exponent %.2f", kp, qp), cex.main = .9)
  axis(1, at = a$n_values, labels = a$n_values)
  abline(h = c(0, .25, .5, 1), lty = 3, col = "#cccccc")
  for (j in seq_along(a$rho_values)) {
    d <- overlaps[overlaps$k_exponent == kp & overlaps$q_exponent == qp & overlaps$rho == a$rho_values[j], ]
    d <- d[order(d$n), ]
    lines(d$n, (d$mean_overlap_a-1)/(d$q-1), type = "b", col = rho_colors[j], pch = 16, lwd = 2)
    lines(d$n, (d$mean_overlap_b-1)/(d$q-1), type = "b", col = rho_colors[j], pch = 2, lty = 2, lwd = 2)
  }
}
mtext("Realized overlap: population targets are rho for a and rho² for b", outer = TRUE, line = 1.1, cex = 1.08)
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", legend = c("rho = 1", "rho = 0.5", "rho = 0", "a (solid)", "b (dashed)"),
  col = c(rho_colors, "#333333", "#333333"), lty = c(1, 1, 1, 1, 2), pch = c(NA, NA, NA, 16, 2), lwd = 2, horiz = TRUE, bty = "n")
dev.off()

html_table <- function(d) paste0('<div class="scroll"><table><thead><tr>', paste0("<th>", names(d), "</th>", collapse = ""),
  "</tr></thead><tbody>", paste(apply(d, 1, function(row) paste0("<tr>", paste0("<td>", row, "</td>", collapse = ""), "</tr>")), collapse = "\n"), "</tbody></table></div>")
rate_table <- function(test, subset_n = a$n_values, subset_kp = a$k_exponents, variance = "feasible") {
  d <- unique(rows[rows$test == test & rows$n %in% subset_n & rows$k_exponent %in% subset_kp,
    c("n", "rho", "k_exponent", "q_exponent", "k", "q")])
  d <- d[order(d$k_exponent, d$q_exponent, -d$rho, d$n), ]
  mm <- paste0(variance, c("_conventional", "_df", "_projected"))
  if (variance == "feasible" && a$B > 0) mm <- c(mm, "fixed_bootstrap")
  key <- function(x) paste(x$n, x$rho, x$k_exponent, x$q_exponent)
  for (m in mm) {
    rr <- rates[rates$test == test & rates$method == m, ]
    d[[m]] <- sprintf("%.1f", 100*rr$rejection_rate[match(key(d), key(rr))])
  }
  names(d) <- c("n", "ρ", "k exponent", "q exponent", "k", "q", "Conventional (%)", "Simple k−q (%)",
    "Projected (%)", if (length(mm) == 4) "Fast bootstrap (%)")
  html_table(d)
}
overlap_table <- function(d) {
  d <- d[, c("n", "rho", "k", "q", "count_difference", "population_a", "population_b",
    "mean_overlap_a", "mean_overlap_b", "mean_trace_A", "mean_trace_A2")]
  for (j in 6:ncol(d)) d[[j]] <- sprintf("%.3f", d[[j]])
  names(d) <- c("n", "ρ", "k", "q", "k−q", "Population a", "Population b", "Mean sample a", "Mean sample b",
    "Mean tr(A_HW)", "Mean tr(A_HW²)")
  html_table(d)
}
images <- function(variance) unlist(lapply(c("hw", "sl"), function(test) {
  vapply(a$k_exponents, function(kp) sprintf('<img src="%s" alt="%s rejection rates, k exponent %.2f, %s variance">',
    plot_files[[paste(test, kp, variance)]], test, kp, variance), character(1))
}))
sl_diag <- rates[rates$test == "sl" & rates$method == "feasible_df_diagonal",
  c("n", "rho", "k_exponent", "q_exponent", "k", "q", "rejection_rate")]
sl_diag$rejection_rate <- sprintf("%.1f", 100*sl_diag$rejection_rate)
names(sl_diag)[ncol(sl_diag)] <- "Diagonal-aware simple correction (%)"
range_table <- do.call(rbind, lapply(c("hw", "sl"), function(test) do.call(rbind,
  lapply(a$rho_values, function(rho) {
    d <- rates[rates$test == test & rates$rho == rho, ]
    data.frame(Test = if (test == "hw") "Hong–White" else "Sun–Li", rho = rho,
      Conventional = paste(sprintf("%.1f", 100*range(d$rejection_rate[d$method == "feasible_conventional"])), collapse = "–"),
      Simple = paste(sprintf("%.1f", 100*range(d$rejection_rate[d$method == "feasible_df"])), collapse = "–"),
      Projected = paste(sprintf("%.1f", 100*range(d$rejection_rate[d$method == "feasible_projected"])), collapse = "–"),
      Bootstrap = paste(sprintf("%.1f", 100*range(d$rejection_rate[d$method == "fixed_bootstrap"])), collapse = "–"))
  }))))
leverage_cell <- diagnostics[which.max(diagnostics$largest_null_leverage), ]
text <- c('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Controlled overlap with one scalar regressor</title>',
  '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1200px;margin:40px auto;padding:0 22px;color:#182333}h1{font-size:30px}h2{margin-top:40px}p{max-width:1050px}img{width:100%;height:auto}table{border-collapse:collapse;font-size:13px;width:100%;margin:18px 0}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf2f6}.scroll{overflow-x:auto}a{color:#0768a8}.note{background:#f0f5f7;padding:16px;border-left:4px solid #789}code{font-size:14px}summary{cursor:pointer;font-weight:600}details{margin:16px 0}pre{overflow-x:auto;font-size:13px}</style></head><body>',
  '<h1>Controlled overlap with one scalar regressor</h1>',
  sprintf('<p>Completed %s. There are 72 dimension/overlap cells: n = 100, 400, 800, 1600; k = round(n<sup>0.2</sup> log n) or round(n<sup>0.25</sup> log n); q = round(k<sup>1/4</sup>), round(k<sup>1/2</sup>), or round(k<sup>3/4</sup>); and ρ = 1, 0.5, 0. Each cell has %d replications and %d fast-bootstrap draws. Both Hong–White and Sun–Li are evaluated on every draw.</p>',
    format(manifest$completed_at, tz = "America/New_York", usetz = TRUE), a$M, a$B),
  '<p class="note"><strong>Main finding.</strong> Reducing overlap substantially changes the estimation effect without changing q. The simple k−q correction increasingly over-rejects as overlap falls, especially for q = round(k<sup>3/4</sup>). The projected correction is much more stable across overlap choices. Conventional statistics improve as overlap falls, and the fast bootstrap still under-rejects in some cells; the experiment does not show uniform finite-sample dominance.</p>',
  '<h2>Design</h2>',
  '<p>X is uniform on [0,1], Y = 1 + ε, and ε is independent standard normal. The test space contains the intercept and the first k−1 ordered nonconstant Fourier functions φ<sub>j</sub>. The null contains the intercept and w<sub>j</sub> = √ρ φ<sub>j</sub> + √(1−ρ) ψ<sub>j</sub>, j = 1,…,q−1. The ψ functions are distinct Fourier functions beyond the largest test basis at that n, common across the two k choices. The intercept counts toward both k and q.</p>',
  '<p>The functions are orthonormal in the population. Each sample matrix is orthogonalized by QR to compute its projection. We mix raw functions of X before that orthogonalization, so population orthogonality at ρ = 0 does not force sample orthogonality. Population benchmarks are a = 1 + ρ(q−1) and b = 1 + ρ²(q−1). At ρ = 1 the spaces are nested; at ρ = 0 only the intercept is shared in the population.</p>',
  '<p class="note">This is an n-dependent, exactly specified linear homoskedastic null design: its high-frequency functions move with n. It isolates overlap geometry within one regressor. It does not establish power, a growing-dimensional nonlinear theorem, or superiority over a full re-estimation bootstrap. The manuscript has not been changed.</p>',
  '<p>Covariates, errors and bootstrap multipliers are paired across all 18 dimension/overlap settings at each n, and with the earlier experiments. Every feasible statistic uses σ̂² = RSS/(n−q). The fixed-matrix bootstrap draws Rademacher errors times σ̂, freezes the projected matrix and variance estimate, and uses an upper-tail plus-one p-value at level 0.05.</p>',
  '<h2>Normalizations and overlap terms</h2>',
  '<p>Let S be the sample test-space projection, P the sample null-space projection, R = I−P, and A = RHR. All normalizations use the same fitted-residual quadratic form Q. The projected statistic is [Q/σ̂² − tr(A)] / √[2 tr(A²)]. The conventional statistic instead uses tr(H) and tr(H²).</p>',
  '<p>For Hong–White, H = S. Write a = tr(SP), b = tr(SPSP). Then tr(A) = k−a and tr(A²) = k−2a+b. The simple correction uses k−q for both traces. Its known-variance conditional mean is (q−a)/√[2(k−q)]: reducing overlap shifts that statistic to the right even though q is unchanged.</p>',
  '<p>If q = o(k) and sample overlap follows the population benchmark closely enough, this missed centering is approximately (1−ρ)q/√(2k). For fixed ρ &lt; 1 this suggests a vanishing shift for q proportional to k<sup>1/4</sup>, a nonvanishing shift for k<sup>1/2</sup>, and an increasing shift for k<sup>3/4</sup>. This is a heuristic for the simple correction’s centering error, not a general validity theorem for any of the tests.</p>',
  '<p>For Sun–Li, H = S−diag(S). The simple comparison uses centering −q and scale √[2(k−q)]. This also omits diagonal terms even when the spaces are nested. A supplementary comparison retains the exact diagonal contributions and replaces only the Hong–White components of the projected traces by k−q.</p>',
  '<p>With the same frozen projected bootstrap draws, simple and projected normalizations are fixed positive affine transformations, so they produce identical bootstrap p-values. This equality was checked in every production replication; the tables report one bootstrap column.</p>',
  sprintf('<p>Monte Carlo standard error at a true rejection rate of 5%% is %.2f percentage points. Wilson intervals and standard errors of paired differences are in the downloadable files. Differences of about one percentage point should be interpreted cautiously.</p>', 100*sqrt(a$alpha*(1-a$alpha)/a$M)),
  '<h2>Rejection-rate ranges across all sample sizes and dimensions</h2><p>Entries are minimum–maximum percentages across the 24 cells for each ρ and test. They summarize the grid; the individual cells below retain the dimension information.</p>', html_table(range_table),
  '<h2>n = 1600, k = 47: all three null dimensions</h2><h3>Hong–White</h3>', rate_table("hw", max(a$n_values), max(a$k_exponents)),
  '<h3>Sun–Li</h3>', rate_table("sl", max(a$n_values), max(a$k_exponents)),
  '<h2>Rejection rates with estimated variance</h2><p>Columns correspond to the three q growth rates; rows to ρ = 1, 0.5, 0. The vertical scale is shared within each column. The dotted line marks 5%.</p>', images("feasible"),
  '<details><summary>All estimated-variance rejection rates</summary><h3>Hong–White</h3>', rate_table("hw"),
  '<h3>Sun–Li</h3>', rate_table("sl"), '</details>',
  '<h2>Population and realized sample overlap</h2><img src="overlaps.png" alt="Mean sample overlap excluding the common intercept">',
  '<p>The plot removes the common intercept from both a and b. Population targets are ρ and ρ² after division by q−1. The tables report unadjusted a and b and the corresponding Hong–White trace terms. The simple correction substitutes k−q for both traces.</p>',
  overlap_table(overlaps[overlaps$n == max(a$n_values) & overlaps$k_exponent == max(a$k_exponents), ]),
  '<details><summary>All overlap terms and Hong–White moments</summary>', overlap_table(overlaps), '</details>',
  '<details><summary>Known-variance diagnostic</summary><p>These statistics use the true scalar error variance while still estimating the null model.</p>', images("known"),
  '<h3>Hong–White</h3>', rate_table("hw", variance = "known"), '<h3>Sun–Li</h3>', rate_table("sl", variance = "known"), '</details>',
  '<details><summary>Sun–Li with diagonal terms retained in the simple correction</summary><p>This diagnostic retains −tr(RDR) in the mean and −2 tr(A_HW D)+tr((RDR)²) in the variance, with D = diag(S). Only the remaining Hong–White trace terms are replaced by k−q. It separates overlap errors from omitted diagonal contributions.</p>', html_table(sl_diag), '</details>',
  '<h2>Validation and computation</h2>',
  '<p>Checks cover population overlap on an integration grid; dense sample overlap matrices, quadratic forms, moments and bootstrap draws for all three ρ values; common seeds; bootstrap affine invariance; and exact serial/parallel reproducibility. The entire ρ = 1 production run was also compared with the earlier independent nested implementation: all normal and bootstrap rejection decisions agree.</p>',
  '<details><summary>Agreement with the independent nested run</summary>', html_table(nested_validation), '</details>',
  sprintf('<p>All %d paired samples and %d test/cell observations completed without exclusions in %.1f seconds on two workers with one BLAS thread each. The largest absolute Hong–White trace-identity error was %.2g. The largest observed null leverage was %.3f (n = %d, k = %d, q = %d, ρ = %.1f); its cell-average maximum was %.3f.</p>',
    nrow(times), nrow(rows), manifest$last_session_sec, max(abs(rows$hw_trace_formula_error)),
    leverage_cell$largest_null_leverage, leverage_cell$n, leverage_cell$k, leverage_cell$q,
    leverage_cell$rho, leverage_cell$mean_max_null_leverage),
  '<p>Mean seconds per paired sample below cover all three ρ values, both tests, and all six dimension choices together. Bootstrap time includes shared multiplier generation and matrix products as well as per-cell bootstrap calculations.</p>',
  html_table(transform(runtime, bootstrap_sec = round(bootstrap_sec, 4), total_sec = round(total_sec, 4))),
  '<p><a href="rates.csv">Rates and uncertainty</a> · <a href="paired.csv">Paired comparisons</a> · <a href="overlaps.csv">Overlap terms and moments</a> · <a href="diagnostics.csv">Matrix and leverage diagnostics</a> · <a href="nested_validation.csv">Nested validation</a> · <a href="runtime_summary.csv">Timing</a> · <a href="dimensions.csv">Dimension grid</a> · <a href="replications.csv">All replication results</a></p>',
  '<details><summary>Reproduce or resume</summary><p>From the repository root:</p><pre>env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/check_controlled_overlap.R\nenv OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/run_controlled_overlap.R\nRscript --vanilla Simulations/2026/make_controlled_overlap_output.R</pre><p>The runner checks source hashes and scientific settings before using existing checkpoints. Numerical sources and run settings are preserved with the results. Use a new output_name to run in a fresh output folder.</p></details>',
  '</body></html>')
writeLines(text, file.path(out, "report.html"))
stopifnot(all(file.copy(c(script, file.path(base, "check_controlled_overlap.R")), root, overwrite = TRUE)))
cat(sprintf("Verified %d observations, %d rate estimates, %d overlap summaries. Nested and affine-bootstrap checks passed.\n",
  nrow(rows), nrow(rates), nrow(overlaps)))
print(range_table, row.names = FALSE)
print(runtime, row.names = FALSE)
print(rates[rates$n == max(a$n_values) & rates$k_exponent == max(a$k_exponents) & rates$q_exponent == .75 &
  rates$method %in% c("feasible_conventional", "feasible_df", "feasible_projected", "fixed_bootstrap"),
  c("test", "rho", "k", "q", "method", "rejection_rate", "mcse")], row.names = FALSE)
print(overlaps[overlaps$n == max(a$n_values) & overlaps$k_exponent == max(a$k_exponents),
  c("rho", "k", "q", "population_a", "population_b", "mean_overlap_a", "mean_overlap_b", "mean_trace_A", "mean_trace_A2")], row.names = FALSE)
cat("Report:", normalizePath(file.path(out, "report.html")), "\n")
