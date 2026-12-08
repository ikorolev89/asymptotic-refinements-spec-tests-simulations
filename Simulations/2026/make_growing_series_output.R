script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[1] else "growing_series_20261013"
out <- file.path(base, "tables", tag)
root <- file.path(base, "results", tag)
manifest <- readRDS(file.path(root, "manifest.rds")); a <- manifest$scientific
stopifnot(!is.null(manifest$completed_at),
  identical(manifest$source_md5, unname(tools::md5sum(file.path(root, "run_growing_series.R")))))
rows <- read.csv(file.path(out, "replications.csv"))
times <- read.csv(file.path(out, "runtime.csv"))
stopifnot(!anyDuplicated(rows[c("n", "replication", "k_exponent", "q_exponent", "test")]),
  nrow(rows) == length(a$n_values)*a$M*length(a$k_exponents)*length(a$q_exponents)*2,
  nrow(times) == length(a$n_values)*a$M)
methods <- c("known_conventional", "known_corrected", "feasible_conventional", "feasible_corrected")
if (a$B > 0) methods <- c(methods, "fixed_bootstrap")
labels <- c(known_conventional = "Known variance: conventional", known_corrected = "Known variance: corrected",
  feasible_conventional = "Estimated variance: conventional", feasible_corrected = "Estimated variance: corrected",
  fixed_bootstrap = "Estimated variance: fast bootstrap")
groups <- split(rows, interaction(rows[c("n", "k_exponent", "q_exponent", "test")], drop = TRUE))
rates <- paired <- diagnostics <- exact <- list()
zcrit <- qnorm(1-a$alpha)
for (z in groups) {
  stopifnot(nrow(z) == a$M, all(is.finite(as.matrix(z[, setdiff(methods, "fixed_bootstrap")]))))
  meta <- z[1, c("n", "k_exponent", "q_exponent", "k", "q", "remaining_rank", "test")]
  decisions <- lapply(methods, function(m) if (m == "fixed_bootstrap") z$bootstrap_pvalue <= a$alpha else z[[m]] > zcrit)
  names(decisions) <- methods
  for (m in methods) {
    rejected <- decisions[[m]]; stopifnot(!anyNA(rejected))
    rate <- mean(rejected); N <- length(rejected); zz <- qnorm(.975)
    center <- (rate+zz^2/(2*N))/(1+zz^2/N)
    half <- zz*sqrt(rate*(1-rate)/N+zz^2/(4*N^2))/(1+zz^2/N)
    values <- if (m == "fixed_bootstrap") z$feasible_corrected else z[[m]]
    rates[[length(rates)+1]] <- cbind(meta, data.frame(method = m, M = N,
      rejection_rate = rate, mcse = sqrt(rate*(1-rate)/N), ci_low = center-half, ci_high = center+half,
      mean_stat = mean(values), sd_stat = sd(values),
      mean_critical = if (m == "fixed_bootstrap") mean(z$bootstrap_critical) else zcrit))
    if (z$test[1] == "hw" && m != "fixed_bootstrap") {
      target <- z[[paste0("exact_size_", m)]][1]
      exact[[length(exact)+1]] <- cbind(meta, data.frame(method = m,
        empirical_size = rate, exact_size = target, difference = rate-target,
        standardized_difference = (rate-target)/sqrt(target*(1-target)/N)))
    }
  }
  contrasts <- list(c("feasible_corrected", "feasible_conventional"), c("known_corrected", "known_conventional"))
  if (a$B > 0) contrasts <- c(contrasts, list(c("fixed_bootstrap", "feasible_corrected")))
  for (pair in contrasts) {
    diff <- as.numeric(decisions[[pair[1]]])-as.numeric(decisions[[pair[2]]])
    paired[[length(paired)+1]] <- cbind(meta, data.frame(first = pair[1], second = pair[2],
      rejection_difference = mean(diff), paired_mcse = sd(diff)/sqrt(length(diff))))
  }
  diag_names <- c("sigma2_hat", "conventional_oracle_mean", "conventional_oracle_sd",
    "diagonal_fraction", "max_series_leverage", "max_null_leverage", "sum_null_leverage2")
  dz <- meta
  for (field in diag_names) dz[[paste0("mean_", field)]] <- mean(z[[field]])
  dz$largest_series_leverage <- max(z$max_series_leverage)
  dz$largest_null_leverage <- max(z$max_null_leverage)
  dz$exact_known_rejection <- if (z$test[1] == "hw") mean(z$exact_known_pvalue <= a$alpha) else NA_real_
  dz$exact_feasible_rejection <- if (z$test[1] == "hw") mean(z$exact_feasible_pvalue <= a$alpha) else NA_real_
  diagnostics[[length(diagnostics)+1]] <- dz
}
rates <- do.call(rbind, rates); paired <- do.call(rbind, paired)
diagnostics <- do.call(rbind, diagnostics); exact <- do.call(rbind, exact)
rates <- rates[order(rates$test, rates$k_exponent, rates$q_exponent, rates$n, rates$method), ]
runtime <- aggregate(cbind(bootstrap_sec, total_sec)~n, times, mean)
for (obj in c("rates", "paired", "diagnostics", "exact", "runtime"))
  write.csv(get(obj), file.path(out, paste0(if (obj == "runtime") "runtime_summary" else obj, ".csv")), row.names = FALSE)

colors <- c(feasible_conventional = "#0072B2", feasible_corrected = "#D55E00", fixed_bootstrap = "#009E73",
            known_conventional = "#0072B2", known_corrected = "#D55E00")
for (test in c("hw", "sl")) for (variance in c("feasible", "known")) {
  selected <- if (variance == "feasible") c("feasible_conventional", "feasible_corrected",
    if (a$B > 0) "fixed_bootstrap") else c("known_conventional", "known_corrected")
  png(file.path(out, paste0(test, "_", variance, ".png")), width = 1800, height = 1100, res = 160)
  layout(matrix(c(1:6, 7, 7, 7), nrow = 3, byrow = TRUE), heights = c(1, 1, .12))
  par(mar = c(3.6, 3.7, 2.8, .8), oma = c(.5, 0, 3, 0), mgp = c(2.2, .7, 0))
  ymax <- max(.10, rates$rejection_rate[rates$test == test & rates$method %in% selected]+.012)
  for (kp in a$k_exponents) for (qp in a$q_exponents) {
    plot(range(a$n_values), c(0, 100*ymax), type = "n", log = "x", xaxt = "n", xlab = "Sample size n",
      ylab = "Null rejection rate (%)", main = sprintf("k = round(n^%.2f log n); q = round(k^%.2f)", kp, qp), cex.main = .78)
    axis(1, at = a$n_values, labels = a$n_values, cex.axis = .9)
    abline(h = 100*a$alpha, lty = 3, col = "#555555")
    for (m in selected) {
      d <- rates[rates$test == test & rates$k_exponent == kp & rates$q_exponent == qp & rates$method == m, ]
      d <- d[order(d$n), ]
      lines(d$n, 100*d$rejection_rate, type = "b", col = colors[m], lwd = 2, pch = 16, cex = .7)
    }
  }
  mtext(paste(if (test == "hw") "Hong–White" else "Sun–Li", "—",
    if (variance == "feasible") "estimated variance RSS/(n−q)" else "known variance"), outer = TRUE, line = 1.1, cex = 1.15)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center",
    legend = c("Conventional normal", "Corrected normal", if (length(selected) == 3) "Fast bootstrap"),
    col = colors[selected], lty = 1, lwd = 2, pch = 16, horiz = TRUE, bty = "n", cex = .9)
  dev.off()
}

html_table <- function(d) paste0("<table><thead><tr>", paste0("<th>", names(d), "</th>", collapse = ""),
  "</tr></thead><tbody>", paste(apply(d, 1, function(row) paste0("<tr>", paste0("<td>", row, "</td>", collapse = ""), "</tr>")), collapse = "\n"), "</tbody></table>")
wide_table <- function(test) {
  d <- unique(rows[rows$test == test, c("n", "k_exponent", "q_exponent", "k", "q")])
  d <- d[order(d$k_exponent, d$q_exponent, d$n), ]; d$remaining <- d$k-d$q
  for (m in methods) {
    rr <- rates[rates$test == test & rates$method == m, ]
    key <- function(x) paste(x$n, x$k_exponent, x$q_exponent)
    d[[m]] <- sprintf("%.1f", 100*rr$rejection_rate[match(key(d), key(rr))])
  }
  names(d) <- c("n", "k exponent", "q exponent", "k", "q", "k−q", "Known: conv.", "Known: corr.",
    "Estimated: conv.", "Estimated: corr.", if (a$B > 0) "Fast bootstrap")
  html_table(d)
}
max_z <- max(abs(exact$standardized_difference), na.rm = TRUE)
text <- c('<!doctype html><html><head><meta charset="utf-8"><title>Growing-dimensional series experiment</title>',
  '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1200px;margin:40px auto;padding:0 22px;color:#182333}h1{font-size:30px}h2{margin-top:40px}p{max-width:1000px}img{width:100%;height:auto}table{border-collapse:collapse;font-size:13px;width:100%;margin:18px 0}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf2f6}a{color:#0768a8}.note{background:#f0f5f7;padding:16px;border-left:4px solid #789}</style></head><body>',
  '<h1>Growing-dimensional series specification tests</h1>',
  sprintf('<p>Exploratory null experiment completed %s. Each of 24 dimension cells has %d replications; nominal rejection probability is 5%%. Hong–White and Sun–Li use identical data within each cell.</p>', manifest$completed_at, a$M),
  '<p>X is uniform on [0,1], Y = 1 + ε, and ε is independent standard normal. The alternative series basis is ordered Fourier terms (intercept, cosine, sine, …); the fitted linear null uses its first q terms. The intercept is included in q. Both k and q are rounded to the nearest integer. The same data and bootstrap draws are used across all six (k,q) choices at each n.</p>',
  sprintf('<p>The feasible variance estimate is RSS/(n−q). The fast bootstrap freezes this estimate and the projected matrix and uses %d Rademacher draws, without refitting. Rejection uses the upper-tail plus-one bootstrap p-value. Low-rank calculations are algebraically identical to the dense projected-matrix formulas; validation checks each trace and bootstrap draw.</p>', a$B),
  '<p class="note">These are size results for exactly specified, nested linear homoskedastic models. They do not establish validity for growing-dimensional NLS or nonnested nulls. The q = round(k<sup>1/4</sup>) sequence is nearly constant over these sample sizes. A Monte Carlo standard error near a 5% rejection rate is about 0.69 percentage points with 1,000 replications; full Wilson intervals and paired comparison errors are in the CSV files.</p>',
  '<h2>Estimated variance</h2><img src="hw_feasible.png" alt="Hong–White rejection rates across sample sizes and dimension regimes"><img src="sl_feasible.png" alt="Sun–Li rejection rates across sample sizes and dimension regimes">',
  '<h2>Rejection rates (%)</h2><h3>Hong–White</h3>', wide_table("hw"), '<h3>Sun–Li</h3>', wide_table("sl"),
  '<h2>Known-variance diagnostic</h2><p>These statistics use the true scalar variance, while still estimating the null regression. They separate residual-projection effects from variance-estimation effects.</p><img src="hw_known.png" alt="Known-variance Hong–White rejection rates"><img src="sl_known.png" alt="Known-variance Sun–Li rejection rates">',
  '<h2>Validation and timing</h2>',
  sprintf('<p>For Hong–White, the known-variance quadratic form is χ² with k−q degrees of freedom. With estimated variance, Q/[σ̂²(n−q)] has a Beta((k−q)/2,(n−k)/2) distribution. Across all 96 normal-reference comparisons, the largest difference between simulated and exact rejection probabilities is %.2f Monte Carlo standard errors. Exact benchmark comparisons are saved separately.</p>', max_z),
  '<p>Mean elapsed seconds per paired sample below cover both tests and all six dimension choices together. Bootstrap time includes shared multiplier generation and projections. Production used two workers; timings can differ from the serial pilot.</p>',
  html_table(transform(runtime, bootstrap_sec = round(bootstrap_sec, 4), total_sec = round(total_sec, 4))),
  sprintf('<p>Production elapsed time: %.1f seconds. All %d paired samples and %d test/cell observations completed; no failed replications were dropped.</p>', manifest$last_session_sec, nrow(times), nrow(rows)),
  '<p><a href="rates.csv">Rates, Monte Carlo errors and confidence intervals</a> · <a href="paired.csv">Paired comparisons</a> · <a href="exact.csv">Exact Gaussian checks</a> · <a href="diagnostics.csv">Leverage and matrix diagnostics</a> · <a href="dimensions.csv">Dimension grid</a> · <a href="replications.csv">All replication results</a></p>',
  '</body></html>')
writeLines(text, file.path(out, "report.html"))
cat(sprintf("Verified %d replications per cell; %d rates; maximum exact-size discrepancy %.2f MC SE.\n", a$M, nrow(rates), max_z))
print(runtime, row.names = FALSE)
print(rates[rates$n == max(a$n_values) & rates$q_exponent == .75,
  c("test", "k", "q", "method", "rejection_rate", "mcse")], row.names = FALSE)
cat("Report:", normalizePath(file.path(out, "report.html")), "\n")
