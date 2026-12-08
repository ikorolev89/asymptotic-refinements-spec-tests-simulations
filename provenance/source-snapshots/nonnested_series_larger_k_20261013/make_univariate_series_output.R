# Grid-independent reporting for the polynomial/Fourier and controlled-overlap runs.
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script); args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L); tag <- args[1]
out <- file.path(base, "tables", tag); root <- file.path(base, "results", tag)
manifest <- readRDS(file.path(root, "manifest.rds")); a <- manifest$scientific
stopifnot(!is.null(manifest$completed_at), identical(unname(manifest$source_md5),
  unname(tools::md5sum(file.path(root, names(manifest$source_md5))))))
rows <- read.csv(file.path(out, "replications.csv")); times <- read.csv(file.path(out, "runtime.csv"))
rows$k_exponent <- a$k_exponents[match(round(rows$k_exponent, 12), round(a$k_exponents, 12))]
stopifnot(!anyNA(rows$k_exponent))
controlled <- "rho" %in% names(rows)
title <- if (controlled) "Controlled-overlap Fourier design" else "Polynomial null / trigonometric test"
keys <- c("n", if (controlled) "rho", "k_exponent", "q_exponent", "test")
meta_fields <- c(keys, "k", "q", "count_difference")
stopifnot(!anyDuplicated(rows[c(keys, "replication")]),
  nrow(rows) == length(a$n_values)*a$M*length(a$k_exponents)*length(a$q_exponents)*
    (if (controlled) length(a$rho_values) else 1L)*2,
  nrow(times) == length(a$n_values)*a$M, all(rows$bootstrap_df_pvalue_gap == 0),
  all(rows$q == round(rows$k^rows$q_exponent)), max(abs(rows$hw_trace_formula_error)) < 1e-8,
  all(is.finite(rows$bootstrap_pvalue)), all(rows$bootstrap_pvalue > 0 & rows$bootstrap_pvalue <= 1))
methods <- c("known_conventional", "known_df", "known_projected", "known_df_diagonal",
  "feasible_conventional", "feasible_df", "feasible_projected", "feasible_df_diagonal", "fixed_bootstrap")
rates <- paired <- diagnostics <- overlaps <- list()
for (z in split(rows, interaction(rows[keys], drop = TRUE))) {
  stopifnot(nrow(z) == a$M, all(is.finite(as.matrix(z[, setdiff(methods, "fixed_bootstrap")]))))
  meta <- z[1, meta_fields]; N <- nrow(z)
  decisions <- setNames(lapply(methods, function(m) if (m == "fixed_bootstrap")
    z$bootstrap_pvalue <= a$alpha else z[[m]] > qnorm(1-a$alpha)), methods)
  for (m in methods) {
    rate <- mean(decisions[[m]]); zz <- qnorm(.975)
    center <- (rate+zz^2/(2*N))/(1+zz^2/N)
    half <- zz*sqrt(rate*(1-rate)/N+zz^2/(4*N^2))/(1+zz^2/N)
    values <- if (m == "fixed_bootstrap") z$feasible_projected else z[[m]]
    rates[[length(rates)+1L]] <- cbind(meta, data.frame(method = m, M = N,
      rejection_rate = rate, mcse = sqrt(rate*(1-rate)/N), ci_low = center-half, ci_high = center+half,
      mean_stat = mean(values), sd_stat = sd(values),
      mean_critical = if (m == "fixed_bootstrap") mean(z$bootstrap_critical) else qnorm(1-a$alpha)))
  }
  for (pair in list(c("feasible_projected", "feasible_conventional"), c("feasible_df", "feasible_projected"),
    c("feasible_df_diagonal", "feasible_projected"), c("fixed_bootstrap", "feasible_projected"))) {
    diff <- as.numeric(decisions[[pair[1]]])-as.numeric(decisions[[pair[2]]])
    paired[[length(paired)+1L]] <- cbind(meta, data.frame(first = pair[1], second = pair[2],
      rejection_difference = mean(diff), paired_mcse = sd(diff)/sqrt(N)))
  }
  dz <- meta
  for (field in c("sigma2_hat", "trace_A", "trace_A2", "diagonal_fraction", "conventional_oracle_mean",
    "df_oracle_mean", "df_oracle_sd", "max_series_leverage", "max_null_leverage", "sum_null_leverage2"))
    dz[[paste0("mean_", field)]] <- mean(z[[field]])
  dz$largest_null_leverage <- max(z$max_null_leverage)
  dz$largest_series_leverage <- max(z$max_series_leverage)
  dz$known_projected_mean_z <- mean(z$known_projected)*sqrt(N)
  dz$known_projected_sd <- sd(z$known_projected)
  target_var <- (z$n-z$q-z$trace_A^2/z$trace_A2)/(z$n-z$q+2)
  stopifnot(all(target_var > 0))
  dz$feasible_projected_mean_z <- mean(z$feasible_projected)/sqrt(mean(target_var)/N)
  dz$feasible_projected_target_sd <- sqrt(mean(target_var))
  dz$feasible_projected_sd <- sd(z$feasible_projected)
  diagnostics[[length(diagnostics)+1L]] <- dz
  if (z$test[1] == "hw") {
    oz <- meta[, setdiff(names(meta), "test")]
    if (controlled) { oz$population_a <- z$population_a[1]; oz$population_b <- z$population_b[1] }
    for (field in c("overlap_a", "overlap_b", "trace_A", "trace_A2", "df_oracle_mean", "df_oracle_sd")) {
      oz[[paste0("mean_", field)]] <- mean(z[[field]])
      oz[[paste0("sd_", field)]] <- sd(z[[field]])
    }
    oz$mean_overlap_deficit <- mean(z$q-z$overlap_a)
    overlaps[[length(overlaps)+1L]] <- oz
  }
}
rates <- do.call(rbind, rates); paired <- do.call(rbind, paired)
diagnostics <- do.call(rbind, diagnostics); overlaps <- do.call(rbind, overlaps)
runtime <- aggregate(cbind(bootstrap_sec, total_sec)~n, times, mean)
for (obj in c("rates", "paired", "diagnostics", "overlaps", "runtime"))
  write.csv(get(obj), file.path(out, paste0(if (obj == "runtime") "runtime_summary" else obj, ".csv")), row.names = FALSE)

# At rho=1, nesting requires the two HW trace terms to equal k-q in every sample.
if (controlled) {
  nested <- rows[rows$rho == 1 & rows$test == "hw", ]
  stopifnot(max(abs(nested$overlap_a-nested$q)) < 1e-8,
    max(abs(nested$overlap_b-nested$q)) < 1e-8,
    max(abs(nested$trace_A-(nested$k-nested$q))) < 1e-8,
    max(abs(nested$trace_A2-(nested$k-nested$q))) < 1e-8,
    max(abs(nested$feasible_df-nested$feasible_projected)) < 1e-8)
}
main_methods <- c("feasible_conventional", "feasible_df", "feasible_projected", "fixed_bootstrap")
colors <- c("#0072B2", "#A35DA8", "#D55E00", "#009E73")
labels <- c("Conventional", "Simple k-q", "Projected", "Fast bootstrap")
rho_values <- if (controlled) a$rho_values else NA_real_
plots <- character()
for (test in c("hw", "sl")) for (variance in c("feasible", "known")) for (rho in rho_values) {
  selected <- paste0(variance, c("_conventional", "_df", "_projected"))
  if (variance == "feasible") selected <- c(selected, "fixed_bootstrap")
  suffix <- if (controlled) paste0("_rho", round(100*rho)) else ""
  file <- paste0(test, "_", variance, suffix, ".png"); plots <- c(plots, file)
  png(file.path(out, file), width = 1500, height = 1100, res = 150)
  nr <- length(a$k_exponents); nc <- length(a$q_exponents)
  layout(rbind(matrix(seq_len(nr*nc), nrow = nr, byrow = TRUE), rep(nr*nc+1L, nc)),
    heights = c(rep(1, nr), .16))
  par(mar = c(3.6, 3.7, 2.6, .8), oma = c(.5, 0, 3, 0), mgp = c(2.2, .7, 0))
  rr <- rates[rates$test == test & rates$method %in% selected, ]
  if (controlled) rr <- rr[rr$rho == rho, ]
  for (kp in a$k_exponents) for (qp in a$q_exponents) {
    z <- rr[rr$k_exponent == kp & rr$q_exponent == qp, ]
    stopifnot(nrow(z) == length(a$n_values)*length(selected))
    ymax <- max(.1, z$rejection_rate+.015)
    plot(range(a$n_values), c(0, 100*ymax), type = "n", log = "x", xaxt = "n",
      xlab = "Sample size n", ylab = "Null rejection rate (%)",
      main = sprintf("k exponent %.3f; q exponent %.2f", kp, qp), cex.main = .9)
    axis(1, at = a$n_values, labels = a$n_values); abline(h = 100*a$alpha, lty = 3, col = "#555555")
    for (j in seq_along(selected)) {
      d <- z[z$method == selected[j], ]; d <- d[order(d$n), ]
      lines(d$n, 100*d$rejection_rate, type = "b", col = colors[j], lwd = 2, pch = 16)
    }
  }
  mtext(sprintf("%s: %s variance%s", if (test == "hw") "Hong-White" else "Sun-Li",
    if (variance == "feasible") "estimated" else "known", if (controlled) sprintf("; rho = %.1f", rho) else ""),
    outer = TRUE, line = 1.1, cex = 1.1)
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = labels[seq_along(selected)], col = colors[seq_along(selected)],
    lty = 1, lwd = 2, pch = 16, horiz = TRUE, bty = "n")
  dev.off()
}
html_table <- function(d) paste0('<div class="scroll"><table><thead><tr>', paste0("<th>", names(d), "</th>", collapse = ""),
  "</tr></thead><tbody>", paste(apply(d, 1, function(r) paste0("<tr>", paste0("<td>", r, "</td>", collapse = ""), "</tr>")), collapse = "\n"), "</tbody></table></div>")
rate_table <- function(test, ns = a$n_values) {
  z <- rates[rates$test == test & rates$n %in% ns & rates$method %in% main_methods, ]
  fields <- c("n", if (controlled) "rho", "k_exponent", "q_exponent", "k", "q")
  d <- unique(z[fields]); d <- d[order(d$n, d$k, d$q), ]
  key <- function(x) do.call(paste, c(x[fields], sep = "|"))
  for (j in seq_along(main_methods)) {
    zz <- z[z$method == main_methods[j], ]
    d[[paste0(labels[j], " (%)")]] <- sprintf("%.1f", 100*zz$rejection_rate[match(key(d), key(zz))])
  }
  d$k_exponent <- signif(d$k_exponent, 4); html_table(d)
}
ot <- overlaps[c("n", if (controlled) "rho", "k", "q", if (controlled) c("population_a", "population_b"),
  "mean_overlap_a", "mean_overlap_b", "mean_trace_A", "mean_trace_A2")]
for (field in setdiff(names(ot), c("n", "rho", "k", "q"))) ot[[field]] <- sprintf("%.3f", ot[[field]])
description <- if (controlled)
  '<p>X is uniform on [0,1]. The test contains the first k Fourier terms, including an intercept. Each nonconstant null function combines a low-frequency test term with a term beyond the largest test span: √ρ φ_j(X) + √(1−ρ) ψ_j(X). The population overlap targets are a = 1+ρ(q−1) and b = 1+ρ²(q−1). Sample overlaps can differ. The case ρ=1 is exactly nested; ρ=0 has only the intercept in common in population.</p>' else
  '<p>X is uniform on [0,1]. The null contains polynomials of degree zero through q−1, constructed through Legendre polynomials and QR. The test uses the first k Fourier terms including an intercept. These spaces are not exactly nested, although their overlap can be close to q.</p>'
runner <- if (controlled) "run_controlled_overlap.R" else "run_nonnested_series.R"
text <- c('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
  paste0('<title>', title, '</title>'),
  '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1200px;margin:40px auto;padding:0 22px;color:#182333}h2{margin-top:36px}img{width:100%;height:auto}table{border-collapse:collapse;font-size:13px;width:100%;margin:18px 0}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf2f6}.scroll{overflow-x:auto}a{color:#0768a8}summary{cursor:pointer;font-weight:600}details{margin:18px 0}pre{overflow-x:auto}</style></head><body>',
  paste0('<h1>', title, '</h1>'),
  sprintf('<p>n = %s; k = round(n<sup>α</sup> log n), α in {%s}; q = round(k<sup>γ</sup>), γ in {%s}. There are %d Monte Carlo replications per cell and %d fast bootstrap draws, at the 5%% level.</p>',
    paste(a$n_values, collapse = ", "), paste(signif(a$k_exponents, 6), collapse = ", "), paste(a$q_exponents, collapse = ", "), a$M, a$B),
  description,
  '<p>The DGP is Y = 1+ε with independent standard normal errors. These univariate runs evaluate size only. Feasible statistics use σ̂² = RSS/(n−q). Hong–White uses H=S; Sun–Li uses H=S−diag(S), where S projects onto the test space. The projected matrix is A=(I−P)H(I−P), with P the null projection. The same fitted-residual quadratic form is used by all normalizations.</p>',
  '<p>The simple correction centers Hong–White at k−q and Sun–Li at −q, using scale √[2(k−q)] for both. The fast bootstrap uses a frozen projected matrix, Rademacher multipliers, and plus-one upper-tail p-values. Simple and projected bootstrap p-values agree exactly under their fixed affine transformations. Covariates, errors, and multipliers are shared across choices within each run. A supplementary Sun–Li correction retaining diagonal terms is included in rates.csv.</p>',
  '<h2>Null rejection rates at the largest sample size</h2><h3>Hong–White</h3>', rate_table("hw", max(a$n_values)),
  '<h3>Sun–Li</h3>', rate_table("sl", max(a$n_values)),
  '<h2>Estimated-variance statistics</h2>', paste0('<img src="', plots[grepl("feasible", plots)], '" alt="Null rejection rates with estimated variance">'),
  '<details><summary>Known-variance statistics</summary>', paste0('<img src="', plots[grepl("known", plots)], '" alt="Null rejection rates with known variance">'), '</details>',
  '<details><summary>All numerical null rejection rates</summary><h3>Hong–White</h3>', rate_table("hw"), '<h3>Sun–Li</h3>', rate_table("sl"), '</details>',
  '<h2>Overlap terms</h2><p>a=tr(SP), b=tr(SPSP). For Hong–White, tr(A)=k−a and tr(A²)=k−2a+b. Exact nesting gives a=b=q; the simple correction substitutes that relation even when nesting fails.</p>', html_table(ot),
  '<h2>Validation and timing</h2>',
  sprintf('<p>All %d samples and %d test/cell observations completed without exclusions in %.1f seconds. Source hashes, row counts, finite statistics, affine bootstrap equivalence and projected-matrix trace identities were checked. The largest absolute trace-identity error is %.2g. The mean-zero diagnostic uses the exact Gaussian feasible variance [n−q−tr(A)²/tr(A²)]/(n−q+2). Diagnostics include known and estimated variance, leverage, and the contribution of diagonal entries.</p>',
    nrow(times), nrow(rows), manifest$last_session_sec, max(abs(rows$hw_trace_formula_error))),
  if (controlled) '<p>Every ρ=1 Hong–White replication additionally satisfies a=b=q, both trace terms equal k−q, and the simple and projected statistics coincide to numerical precision.</p>',
  sprintf('<p>Monte Carlo standard error at a 5%% rejection probability is %.2f percentage points. Rates include Wilson confidence intervals; paired comparisons use paired Monte Carlo errors.</p>', 100*sqrt(.05*.95/a$M)),
  '<p>Mean seconds per sample cover both tests, all dimension choices, and all overlap settings in this run:</p>',
  html_table(transform(runtime, bootstrap_sec = round(bootstrap_sec, 4), total_sec = round(total_sec, 4))),
  '<p><a href="rates.csv">All rates and uncertainty</a> · <a href="paired.csv">Paired comparisons</a> · <a href="overlaps.csv">Overlap terms</a> · <a href="diagnostics.csv">Diagnostics</a> · <a href="runtime_summary.csv">Timing</a> · <a href="replications.csv">Replication results</a></p>',
  sprintf('<details><summary>Reproduce or resume</summary><pre>env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/%s %s output_name=%s\nRscript --vanilla Simulations/2026/make_univariate_series_output.R %s</pre></details>',
    runner, paste(vapply(names(a), function(nm) paste0(nm, '=', paste(sprintf('%.17g', a[[nm]]), collapse = ',')), character(1)), collapse = ' '), tag, tag),
  '</body></html>')
writeLines(text, file.path(out, "report.html")); stopifnot(file.copy(script, root, overwrite = TRUE))
cat(sprintf("Verified %d observations; %d rates. Report: %s\n", nrow(rows), nrow(rates), normalizePath(file.path(out, "report.html"))))
print(rates[rates$n == max(a$n_values) & rates$method %in% main_methods,
  c("test", if (controlled) "rho", "k", "q", "method", "rejection_rate")], row.names = FALSE)
