script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script); args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[1] else "additive_dimension_20261013"
out <- file.path(base, "tables", tag); root <- file.path(base, "results", tag)
manifest <- readRDS(file.path(root, "manifest.rds")); a <- manifest$scientific
stopifnot(!is.null(manifest$completed_at), identical(unname(manifest$source_md5),
  unname(tools::md5sum(file.path(root, names(manifest$source_md5))))))
rows <- read.csv(file.path(out, "replications.csv")); times <- read.csv(file.path(out, "runtime.csv"))
dimensions <- read.csv(file.path(out, "dimensions.csv"))
# CSV decimal round-trips can perturb 1/3; match to the manifest's grid.
rows$k_exponent <- a$k_exponents[match(round(rows$k_exponent, 12), round(a$k_exponents, 12))]
dimensions$k_exponent <- a$k_exponents[match(round(dimensions$k_exponent, 12), round(a$k_exponents, 12))]
stopifnot(!anyNA(rows$k_exponent), !anyNA(dimensions$k_exponent))
keys <- c("n", "k_exponent", "q_exponent", "test")
stopifnot(!anyDuplicated(rows[c("split", keys, "replication", "alternative", "delta")]),
  nrow(rows) == nrow(dimensions)*2*(a$M_reference+a$M*(1+2*length(a$deltas))),
  nrow(times) == length(a$n_values)*(a$M+a$M_reference),
  all(rows$bootstrap_df_pvalue_gap == 0), max(abs(rows$hw_trace_formula_error)) < 1e-8,
  all(rows$q == round(rows$k^rows$q_exponent)), all(rows$d == rows$q-1))
methods <- c("known_conventional", "known_df", "known_projected", "known_df_diagonal",
  "feasible_conventional", "feasible_df", "feasible_projected", "feasible_df_diagonal", "fixed_bootstrap")
stopifnot(all(is.finite(as.matrix(rows[, setdiff(methods, "fixed_bootstrap")]))),
  all(is.finite(rows$bootstrap_pvalue)), a$B > 0)
key <- function(z) do.call(paste, c(z[keys], sep = "|"))
reference <- rows[rows$split == "reference", ]; evaluation <- rows[rows$split == "evaluation", ]
stopifnot(!any(unique(reference$data_seed) %in% unique(evaluation$data_seed)))
ref_groups <- split(reference, key(reference)); eval_groups <- split(evaluation, key(evaluation))
cutoffs <- rates <- paired <- diagnostics <- overlaps <- list()
score <- function(z, method) if (method == "fixed_bootstrap") 1-z$bootstrap_pvalue else z[[method]]
for (id in names(ref_groups)) {
  ref <- ref_groups[[id]]; ev <- eval_groups[[id]]
  stopifnot(nrow(ref) == a$M_reference, all(ref$alternative == "null"),
    nrow(ev) == a$M*(1+2*length(a$deltas)))
  meta <- ref[1, c(keys, "k", "q", "d", "min_terms", "max_terms", "term_counts")]
  rules <- list()
  for (method in methods) {
    sc <- score(ref, method); cutoff <- as.numeric(quantile(sc, 1-a$alpha, type = 1))
    above <- mean(sc > cutoff); at <- mean(sc == cutoff)
    boundary_weight <- (a$alpha-above)/at
    stopifnot(at > 0, boundary_weight >= -1e-10, boundary_weight <= 1+1e-10)
    boundary_weight <- min(1, max(0, boundary_weight))
    reference_rate <- mean((sc > cutoff)+boundary_weight*(sc == cutoff))
    stopifnot(abs(reference_rate-a$alpha) < 1e-10)
    rules[[method]] <- c(cutoff = cutoff, boundary_weight = boundary_weight)
    cutoffs[[length(cutoffs)+1L]] <- cbind(meta, data.frame(method = method,
      M_reference = nrow(ref), score_cutoff = cutoff, boundary_weight = boundary_weight,
      reference_adjusted_rate = reference_rate))
  }
  for (z in split(ev, interaction(ev[c("alternative", "delta")], drop = TRUE))) {
    stopifnot(nrow(z) == a$M)
    smeta <- cbind(meta, z[1, c("alternative", "delta")])
    decisions <- list()
    for (method in methods) {
      sc <- score(z, method); rule <- rules[[method]]
      raw <- if (method == "fixed_bootstrap") z$bootstrap_pvalue <= a$alpha else sc > qnorm(1-a$alpha)
      adjusted <- as.numeric(sc > rule["cutoff"])+rule["boundary_weight"]*(sc == rule["cutoff"])
      decisions[[method]] <- list(nominal = as.numeric(raw), size_adjusted = adjusted)
      for (kind in c("nominal", "size_adjusted")) {
        value <- decisions[[method]][[kind]]; rate <- mean(value); N <- length(value)
        se <- sd(value)/sqrt(N)
        if (kind == "nominal") {
          zz <- qnorm(.975); center <- (rate+zz^2/(2*N))/(1+zz^2/N)
          half <- zz*sqrt(rate*(1-rate)/N+zz^2/(4*N^2))/(1+zz^2/N)
          low <- center-half; high <- center+half
        } else { low <- max(0, rate-1.96*se); high <- min(1, rate+1.96*se) }
        rates[[length(rates)+1L]] <- cbind(smeta, data.frame(method = method, rule = kind, M = N,
          rejection_rate = rate, evaluation_mcse = se, ci_low = low, ci_high = high,
          mean_score = mean(sc), sd_score = sd(sc)))
      }
    }
    contrasts <- list(c("feasible_projected", "feasible_conventional"), c("feasible_df", "feasible_projected"),
      c("fixed_bootstrap", "feasible_projected"), c("feasible_df_diagonal", "feasible_projected"))
    for (pair in contrasts) for (kind in c("nominal", "size_adjusted")) {
      difference <- decisions[[pair[1]]][[kind]]-decisions[[pair[2]]][[kind]]
      paired[[length(paired)+1L]] <- cbind(smeta, data.frame(rule = kind, first = pair[1], second = pair[2],
        rejection_difference = mean(difference), evaluation_paired_mcse = sd(difference)/sqrt(length(difference))))
    }
    dz <- smeta
    for (field in c("sigma2_hat", "sample_signal2", "sample_residual_signal2", "trace_A", "trace_A2",
      "diagonal_fraction", "max_series_leverage", "max_null_leverage")) dz[[paste0("mean_", field)]] <- mean(z[[field]])
    dz$largest_null_leverage <- max(z$max_null_leverage); dz$largest_series_leverage <- max(z$max_series_leverage)
    dz$known_projected_mean <- mean(z$known_projected); dz$known_projected_sd <- sd(z$known_projected)
    dz$feasible_projected_mean <- mean(z$feasible_projected); dz$feasible_projected_sd <- sd(z$feasible_projected)
    dz$known_null_mean_z <- dz$feasible_null_mean_z <- dz$feasible_null_target_sd <- NA_real_
    if (z$alternative[1] == "null") {
      target_var <- (z$n-z$q-z$trace_A^2/z$trace_A2)/(z$n-z$q+2)
      stopifnot(all(target_var > 0))
      dz$known_null_mean_z <- mean(z$known_projected)*sqrt(nrow(z))
      dz$feasible_null_target_sd <- sqrt(mean(target_var))
      dz$feasible_null_mean_z <- mean(z$feasible_projected)/sqrt(mean(target_var)/nrow(z))
    }
    diagnostics[[length(diagnostics)+1L]] <- dz
    if (z$test[1] == "hw" && z$alternative[1] == "null") {
      oz <- meta[, setdiff(names(meta), "test")]
      oz$population_a <- z$population_a[1]; oz$population_b <- z$population_b[1]
      for (field in c("overlap_a", "overlap_b", "trace_A", "trace_A2")) {
        oz[[paste0("mean_", field)]] <- mean(z[[field]])
        oz[[paste0("sd_", field)]] <- sd(z[[field]])
      }
      overlaps[[length(overlaps)+1L]] <- oz
    }
  }
}
rates <- do.call(rbind, rates); paired <- do.call(rbind, paired); cutoffs <- do.call(rbind, cutoffs)
diagnostics <- do.call(rbind, diagnostics); overlaps <- do.call(rbind, overlaps)
runtime <- aggregate(cbind(bootstrap_sec, total_sec)~split+n, times, mean)
for (obj in c("rates", "paired", "cutoffs", "diagnostics", "overlaps", "runtime"))
  write.csv(get(obj), file.path(out, paste0(if (obj == "runtime") "runtime_summary" else obj, ".csv")), row.names = FALSE)

# At d=1 the dense and sparse DGPs are exactly identical, with paired errors.
single <- evaluation[evaluation$d == 1 & evaluation$alternative != "null", ]
join <- merge(single[single$alternative == "dense", ], single[single$alternative == "sparse", ],
  by = c(keys, "replication", "delta"), suffixes = c("_dense", "_sparse"))
if (nrow(join)) for (field in c(setdiff(methods, "fixed_bootstrap"), "bootstrap_pvalue"))
  stopifnot(max(abs(join[[paste0(field, "_dense")]]-join[[paste0(field, "_sparse")]])) < 1e-12)

main_methods <- c("feasible_conventional", "feasible_df", "feasible_projected", "fixed_bootstrap")
colors <- c("#0072B2", "#A35DA8", "#D55E00", "#009E73")
labels <- c("Conventional", "Simple k−q", "Projected", "Fast bootstrap")
start_plot <- function(filename) {
  png(file.path(out, filename), width = 1800, height = 1100, res = 160)
  nr <- length(a$k_exponents); nc <- length(a$q_exponents)
  layout(rbind(matrix(seq_len(nr*nc), nrow = nr, byrow = TRUE), rep(nr*nc+1L, nc)),
    heights = c(rep(1, nr), .15))
  par(mar = c(3.6, 3.7, 2.7, .8), oma = c(.5, 0, 3, 0), mgp = c(2.2, .7, 0))
}
finish_plot <- function(title) {
  mtext(title, outer = TRUE, line = 1.1, cex = 1.05)
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = labels, col = colors, lty = 1, lwd = 2, pch = 16, horiz = TRUE, bty = "n", cex = .95)
  dev.off()
}
for (test in c("hw", "sl")) {
  start_plot(paste0(test, "_size.png"))
  for (kp in a$k_exponents) for (qp in a$q_exponents) {
    z <- rates[rates$test == test & rates$k_exponent == kp & rates$q_exponent == qp &
      rates$alternative == "null" & rates$rule == "nominal" & rates$method %in% main_methods, ]
    stopifnot(nrow(z) == length(a$n_values)*length(main_methods))
    plot(range(a$n_values), c(0, 100*max(.10, z$rejection_rate+.015)), type = "n", log = "x", xaxt = "n",
      xlab = "Sample size n", ylab = "Null rejection rate (%)", main = sprintf("k exponent %.2f; q exponent %.2f", kp, qp), cex.main = .9)
    axis(1, at = a$n_values, labels = a$n_values); abline(h = 5, col = "#555555", lty = 3)
    for (j in seq_along(main_methods)) {
      zz <- z[z$method == main_methods[j], ]; zz <- zz[order(zz$n), ]
      lines(zz$n, 100*zz$rejection_rate, type = "b", col = colors[j], pch = 16, lwd = 2)
    }
  }
  finish_plot(paste(if (test == "hw") "Hong–White" else "Sun–Li", "— growing covariate dimension — null rejection rates"))
}

# Full power plots keep n on the horizontal axis and show both signal strengths.
power_images <- list()
for (test in c("hw", "sl")) for (alternative in c("dense", "sparse")) for (delta in a$deltas) for (rule in c("nominal", "size_adjusted")) {
  filename <- sprintf("%s_%s_delta%02d_%s.png", test, alternative, round(100*delta), rule)
  power_images[[paste(test, alternative, delta, rule)]] <- filename
  start_plot(filename)
  for (kp in a$k_exponents) for (qp in a$q_exponents) {
    z <- rates[rates$test == test & rates$k_exponent == kp & rates$q_exponent == qp &
      rates$alternative == alternative & rates$delta == delta & rates$rule == rule & rates$method %in% main_methods, ]
    stopifnot(nrow(z) == length(a$n_values)*length(main_methods))
    plot(range(a$n_values), c(0, 100), type = "n", log = "x", xaxt = "n", xlab = "Sample size n",
      ylab = "Rejection probability (%)", main = sprintf("k exponent %.2f; q exponent %.2f", kp, qp), cex.main = .9)
    axis(1, at = a$n_values, labels = a$n_values); abline(h = 5, col = "#aaaaaa", lty = 3)
    for (j in seq_along(main_methods)) {
      zz <- z[z$method == main_methods[j], ]; zz <- zz[order(zz$n), ]
      lines(zz$n, 100*zz$rejection_rate, type = "b", col = colors[j], pch = 16, lwd = 2)
    }
  }
  finish_plot(sprintf("%s — %s GAM, delta = %.1f — %s power", if (test == "hw") "Hong–White" else "Sun–Li",
    alternative, delta, if (rule == "nominal") "nominal-level" else "size-adjusted"))
}

html_table <- function(d) paste0('<div class="scroll"><table><thead><tr>', paste0("<th>", names(d), "</th>", collapse = ""),
  "</tr></thead><tbody>", paste(apply(d, 1, function(row) paste0("<tr>", paste0("<td>", row, "</td>", collapse = ""), "</tr>")), collapse = "\n"), "</tbody></table></div>")
rate_table <- function(test, alternative = "null", rule = "nominal", ns = a$n_values, kps = a$k_exponents) {
  z <- rates[rates$test == test & rates$alternative == alternative & rates$rule == rule &
    rates$n %in% ns & rates$k_exponent %in% kps, ]
  fields <- c("n", "k_exponent", "q_exponent", "k", "q", "d", "delta")
  d <- unique(z[, fields]); d <- d[order(d$k_exponent, d$q_exponent, d$delta, d$n), ]
  mk <- function(x) do.call(paste, c(x[fields], sep = "|"))
  for (j in seq_along(main_methods)) {
    rr <- z[z$method == main_methods[j], ]
    d[[paste0(labels[j], " (%)")]] <- sprintf("%.1f", 100*rr$rejection_rate[match(mk(d), mk(rr))])
  }
  if (alternative == "null") d$delta <- NULL
  html_table(d)
}
overlap_table <- overlaps[, c("n", "k", "q", "d", "min_terms", "max_terms", "population_a", "population_b",
  "mean_overlap_a", "mean_overlap_b", "mean_trace_A", "mean_trace_A2")]
for (j in 7:ncol(overlap_table)) overlap_table[[j]] <- sprintf("%.3f", overlap_table[[j]])
names(overlap_table) <- c("n", "k", "q", "d", "Min terms/X", "Max terms/X", "Population a", "Population b",
  "Mean sample a", "Mean sample b", "Mean tr(A_HW)", "Mean tr(A_HW²)")
range_table <- do.call(rbind, lapply(c("hw", "sl"), function(test) do.call(rbind,
  lapply(a$q_exponents, function(qp) {
    z <- rates[rates$test == test & rates$q_exponent == qp & rates$alternative == "null" & rates$rule == "nominal", ]
    d <- data.frame(Test = if (test == "hw") "Hong–White" else "Sun–Li", q_exponent = qp)
    for (j in seq_along(main_methods)) d[[labels[j]]] <- paste(sprintf("%.1f", 100*range(z$rejection_rate[z$method == main_methods[j]])), collapse = "–")
    d
  }))))
gallery <- function(rule) unlist(lapply(c("hw", "sl"), function(test) lapply(c("dense", "sparse"), function(alt)
  vapply(a$deltas, function(delta) sprintf('<img src="%s" alt="%s %s GAM power, delta %.1f, %s">',
    power_images[[paste(test, alt, delta, rule)]], test, alt, delta, rule), character(1)))))
largest <- diagnostics[diagnostics$alternative == "null", ]
largest <- largest[which.max(largest$largest_series_leverage), ]
stress <- rates[rates$n == max(a$n_values) & rates$k_exponent == max(a$k_exponents) &
  rates$q_exponent == max(a$q_exponents), ]
stress_rate <- function(test, alternative, delta, method, rule = "nominal") {
  z <- stress[stress$test == test & stress$alternative == alternative & stress$delta == delta &
    stress$method == method & stress$rule == rule, ]
  stopifnot(nrow(z) == 1); 100*z$rejection_rate
}
takeaway <- sprintf('<p class="note"><strong>Main finding.</strong> At n = %d, k = %d, q = %d (d = %d covariates), the simple correction rejects %.1f%% under the Hong–White null, compared with %.1f%% for the projected statistic and %.1f%% for the fast bootstrap. Under the dense GAM with δ = %.1f, their nominal-level powers are %.1f%%, %.1f%% and %.1f%%; after independent size adjustment they are %.1f%%, %.1f%% and %.1f%%. Interpret nominal-level power alongside null rejection rates; the independent size adjustment provides a common-size comparison.</p>',
  stress$n[1], stress$k[1], stress$q[1], stress$d[1],
  stress_rate("hw", "null", 0, "feasible_df"), stress_rate("hw", "null", 0, "feasible_projected"), stress_rate("hw", "null", 0, "fixed_bootstrap"), min(a$deltas),
  stress_rate("hw", "dense", min(a$deltas), "feasible_df"), stress_rate("hw", "dense", min(a$deltas), "feasible_projected"), stress_rate("hw", "dense", min(a$deltas), "fixed_bootstrap"),
  stress_rate("hw", "dense", min(a$deltas), "feasible_df", "size_adjusted"), stress_rate("hw", "dense", min(a$deltas), "feasible_projected", "size_adjusted"), stress_rate("hw", "dense", min(a$deltas), "fixed_bootstrap", "size_adjusted"))
text <- c('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Growing covariate dimension: additive GAM alternatives</title>',
  '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1200px;margin:40px auto;padding:0 22px;color:#182333}h1{font-size:30px}h2{margin-top:36px}img{width:100%;height:auto}table{border-collapse:collapse;font-size:13px;width:100%;margin:18px 0}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf2f6}.scroll{overflow-x:auto}a{color:#0768a8}.note{background:#f0f5f7;padding:16px;border-left:4px solid #789}summary{cursor:pointer;font-weight:600}details{margin:18px 0}pre{overflow-x:auto;font-size:13px}</style></head><body>',
  '<h1>Growing covariate dimension: additive GAM alternatives</h1>',
  sprintf('<p>Completed %s. The design uses n = %s; k = round(n<sup>α</sup> log n), with α in {%s}; q = round(k<sup>γ</sup>), with γ in {%s}; and d = q−1 covariates. Each of the %d dimension cells has %d evaluation replications and %d independent null reference replications, with %d bootstrap draws.</p>',
    format(manifest$completed_at, tz = "America/New_York", usetz = TRUE), paste(a$n_values, collapse = ", "),
    paste(signif(a$k_exponents, 6), collapse = ", "), paste(a$q_exponents, collapse = ", "), nrow(dimensions), a$M, a$M_reference, a$B),
  takeaway,
  '<h2>Matched DGP and test space</h2>',
  '<p>Coordinates X_j are independent uniform variables on [−1,1]. The response is Y = 1 + √(3/d) Σ_j X_j + δ h(X) + ε, with independent standard normal ε. The fitted null includes an intercept and all d linear covariates. Its true linear component has variance one at every dimension.</p>',
  '<p>The test uses the intercept and exactly k−1 element-wise Fourier terms. Terms are allocated as evenly as possible across coordinates; any remainder goes to the first coordinates. Within each coordinate the ordering is √2 cos(πx), √2 sin(πx), √2 cos(2πx), √2 sin(2πx), and so on. There are no interactions. Every matrix is constructed from those functions and orthogonalized by QR; k denotes the actual rank, not a target budget.</p>',
  '<p>The dense alternative is h(X) = √(2/d) Σ_j cos(πX_j). The sparse alternative is h(X) = √2 cos(πX_1). Both have population mean zero, variance one, and zero projection onto the linear null, and both belong exactly to the raw test space in every cell. We use δ = 0, 0.1, 0.2; the null is evaluated once per cell. Dense and sparse alternatives coincide when d = 1.</p>',
  '<p class="note">The exact covariate dimensions and terms per coordinate are shown below. These are linear homoskedastic size and matched additive-power experiments. The manuscript has not been changed.</p>',
  '<details><summary>Exact dimensions and term allocation</summary>', html_table(dimensions), '</details>',
  '<h2>Statistics and bootstrap</h2>',
  '<p>All feasible statistics use σ̂² = RSS/(n−q), recomputed under each DGP. The original fitted-residual quadratic form Q is common to all normalizations. With S the test projection, P the null projection, R = I−P, and A = RHR, Hong–White uses H = S and Sun–Li uses H = S−diag(S). Projected statistics use [Q/σ̂² − tr(A)]/√[2 tr(A²)]; conventional statistics use the corresponding traces of H.</p>',
  '<p>The simple correction uses centering k−q for Hong–White and −q for Sun–Li, and scale √[2(k−q)] for both. The Sun–Li version also omits diagonal contributions. A supplementary diagnostic retains those diagonal terms while replacing only the Hong–White trace components by k−q; its results are in rates.csv.</p>',
  '<p>The fast bootstrap freezes A and σ̂², generates Rademacher errors times σ̂, and rejects using an upper-tail plus-one p-value at level 0.05. Covariates, errors and multipliers are paired across dimension choices and across DGPs. Bootstrap quadratic draws are reusable across DGPs because the scalar σ̂² cancels from the bootstrap statistic; observed RSS estimates are still different. Simple and projected bootstrap p-values agree under their fixed affine transformations, as checked in every replication.</p>',
  '<h2>Null rejection rates</h2><p>Ranges below are percentages across the eight n/k cells for each q path.</p>', html_table(range_table),
  sprintf('<h3>n = %d, k = %d</h3><p>Hong–White:</p>', max(a$n_values), max(dimensions$k)), rate_table("hw", ns = max(a$n_values), kps = max(a$k_exponents)),
  '<p>Sun–Li:</p>', rate_table("sl", ns = max(a$n_values), kps = max(a$k_exponents)),
  '<img src="hw_size.png" alt="Hong–White null rejection rates"><img src="sl_size.png" alt="Sun–Li null rejection rates">',
  '<details><summary>All null rejection rates</summary><h3>Hong–White</h3>', rate_table("hw"), '<h3>Sun–Li</h3>', rate_table("sl"), '</details>',
  sprintf('<h2>Power at n = %d, k = %d</h2>', max(a$n_values), max(dimensions$k)), '<p>These first tables use each procedure’s nominal 5% rejection rule. Compare them with the null rates above and the size-adjusted tables below.</p>',
  '<h3>Dense GAM: Hong–White</h3>', rate_table("hw", "dense", ns = max(a$n_values), kps = max(a$k_exponents)),
  '<h3>Dense GAM: Sun–Li</h3>', rate_table("sl", "dense", ns = max(a$n_values), kps = max(a$k_exponents)),
  '<h3>Sparse GAM: Hong–White</h3>', rate_table("hw", "sparse", ns = max(a$n_values), kps = max(a$k_exponents)),
  '<h3>Sparse GAM: Sun–Li</h3>', rate_table("sl", "sparse", ns = max(a$n_values), kps = max(a$k_exponents)),
  '<details><summary>Nominal-level power plots: all sample sizes, both GAM alternatives</summary>', gallery("nominal"), '</details>',
  '<h2>Size-adjusted power</h2>',
  '<p>For each cell and method, the independent reference null sample supplies a 95th-percentile cutoff for the statistic, or for 1−p in the bootstrap case. Evaluation observations never enter this calculation. When there are ties at the cutoff, a fractional boundary rejection weight makes reference rejection exactly 5%; reported evaluation rates integrate over that boundary randomization. This avoids an arbitrary conservative step caused by discrete bootstrap p-values.</p>',
  '<p>Confidence intervals and Monte Carlo errors for adjusted rates condition on the estimated reference rule; they do not include uncertainty from estimating its cutoff with the independent reference sample. The adjusted rejection rates under the evaluation null are included as a check. These empirical adjustments are diagnostics, not proposed implementable test procedures.</p>',
  sprintf('<details open><summary>Size-adjusted power at n = %d, k = %d</summary><h3>Dense GAM: Hong–White</h3>', max(a$n_values), max(dimensions$k)), rate_table("hw", "dense", "size_adjusted", max(a$n_values), max(a$k_exponents)),
  '<h3>Dense GAM: Sun–Li</h3>', rate_table("sl", "dense", "size_adjusted", max(a$n_values), max(a$k_exponents)),
  '<h3>Sparse GAM: Hong–White</h3>', rate_table("hw", "sparse", "size_adjusted", max(a$n_values), max(a$k_exponents)),
  '<h3>Sparse GAM: Sun–Li</h3>', rate_table("sl", "sparse", "size_adjusted", max(a$n_values), max(a$k_exponents)), '</details>',
  '<details><summary>Size-adjusted power plots: all sample sizes</summary>', gallery("size_adjusted"), '</details>',
  '<details><summary>Independent evaluation-null rejection rates after size adjustment</summary>', rate_table("hw", rule = "size_adjusted"), rate_table("sl", rule = "size_adjusted"), '</details>',
  '<h2>Overlap</h2><p>For coordinate j with L_j sine terms, set c_j = (6/π²) Σ_{ℓ=1}^{L_j} ℓ<sup>−2</sup>. Population overlap benchmarks are a = 1+Σ_j c_j and b = 1+Σ_j c_j². The reported sample overlaps need not equal these values. Hong–White has tr(A) = k−a and tr(A²) = k−2a+b, whereas the simple correction substitutes k−q for both.</p>',
  html_table(overlap_table),
  '<h2>Validation and timing</h2>',
  '<p>Checks compare statistics and bootstrap draws with direct dense matrices, verify exact inclusion of both GAM signals and the null mean in their respective spaces, check population moments and overlap by product quadrature, verify serial/parallel reproducibility, and exercise checkpoint/export/resume. All d = 1 production results agree exactly between the dense and sparse alternatives. Reference and evaluation seeds are disjoint.</p>',
  sprintf('<p>All %d paired samples and %d test/DGP/cell observations completed without exclusions in %.1f seconds using two workers. The largest absolute Hong–White trace-identity error was %.2g. The largest test-space leverage was %.3f, at n = %d, k = %d, q = %d (cell-average maximum %.3f).</p>',
    nrow(times), nrow(rows), manifest$last_session_sec, max(abs(rows$hw_trace_formula_error)),
    largest$largest_series_leverage, largest$n, largest$k, largest$q, largest$mean_max_series_leverage),
  sprintf('<p>At 5%%, evaluation Monte Carlo standard error is about %.2f percentage points; at 50%% it is %.2f points. These figures concern %d evaluation draws. Pairing improves precision for comparisons; paired errors are provided separately.</p>',
    100*sqrt(.05*.95/a$M), 100*sqrt(.25/a$M), a$M),
  '<p>Mean seconds per paired sample cover both tests and all dimension choices within each sample size. Reference samples have one DGP; evaluation samples have five DGPs with shared bootstrap draws.</p>',
  html_table(transform(runtime, bootstrap_sec = round(bootstrap_sec, 4), total_sec = round(total_sec, 4))),
  '<p><a href="rates.csv">All rates and uncertainty</a> · <a href="paired.csv">Paired comparisons</a> · <a href="cutoffs.csv">Independent reference cutoffs</a> · <a href="overlaps.csv">Overlap terms</a> · <a href="diagnostics.csv">Signal and matrix diagnostics</a> · <a href="runtime_summary.csv">Timing</a> · <a href="dimensions.csv">Dimensions</a> · <a href="replications.csv">All replication results</a></p>',
  sprintf('<details><summary>Reproduce or resume</summary><pre>env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/run_additive_dimension.R %s output_name=%s\nRscript --vanilla Simulations/2026/make_additive_dimension_output.R %s</pre><p>The runner verifies numerical source hashes and scientific settings before resuming saved checkpoints. Source snapshots and settings are preserved with the results.</p></details>',
    paste(vapply(names(a), function(nm) paste0(nm, '=', paste(sprintf('%.17g', a[[nm]]), collapse = ',')), character(1)), collapse = ' '), tag, tag),
  '</body></html>')
writeLines(text, file.path(out, "report.html"))
stopifnot(all(file.copy(c(script, file.path(base, "check_additive_dimension.R")), root, overwrite = TRUE)))
cat(sprintf("Verified %d observations; %d rates; %d reference cutoffs; all affine, seed, and single-covariate identities passed.\n",
  nrow(rows), nrow(rates), nrow(cutoffs)))
print(range_table, row.names = FALSE); print(runtime, row.names = FALSE)
print(rates[rates$n == max(a$n_values) & rates$k == max(dimensions$k) & rates$method %in% main_methods &
  rates$rule == "nominal" & (rates$alternative == "null" | rates$q_exponent == max(a$q_exponents)),
  c("test", "q", "d", "alternative", "delta", "method", "rejection_rate")], row.names = FALSE)
cat("Report:", normalizePath(file.path(out, "report.html")), "\n")
