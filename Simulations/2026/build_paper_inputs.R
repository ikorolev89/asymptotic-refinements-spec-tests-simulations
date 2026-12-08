# build_paper_inputs.R
# Create LaTeX input files for the stage2 final h0p1 simulation figures and tables.

out_dir <- "Simulations/2026/paper_inputs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tex <- function(cmd) paste0("\\", cmd)
fmt_num <- function(x) sprintf("%.3f", as.numeric(x))
baseline_k <- function(n) as.integer(round(n^0.2 * log(n)))
baseline_h <- function(n) 0.1 * n^(-1 / 5)

# ============================================================
# Distribution figures
# ============================================================

fig_root <- "Simulations/2026/figures"
sim_prefix <- "stage2_final_hc1_h0p1_g0p3"
models <- c(ols = "OLS", nls = "NLS")
errors <- list(
  hom = list(label = "Homoskedastic Errors", tag = "hom"),
  het = list(label = "Heteroskedastic Errors", tag = "het_dh0p5")
)
tests <- list(hw = "Hong-White", sl = "Sun-Li", ker = "Kernel")

fig_lines <- c(
  "% Auto-generated from the stage2_final_hc1_h0p1_g0p3 simulation outputs.",
  "% Main-text conventional-vs-corrected distribution figures."
)
supp_fig_lines <- c(
  "% Auto-generated from the stage2_final_hc1_h0p1_g0p3 simulation outputs.",
  "% Supplemental conventional-vs-corrected distribution figures."
)
# Separate inputs keep the current NLS heteroskedastic presentation reproducible
# while preserving the complete inputs used by the JoE backup.
nls_het_fig_lines <- fig_lines
nls_het_supp_fig_lines <- supp_fig_lines

for (model in names(models)) {
  for (n in c(100, 400)) {
    for (err in names(errors)) {
      scenario <- sprintf("%s_n%d_%s_tun_base", sim_prefix, n, errors[[err]]$tag)
      for (test in names(tests)) {
        file <- file.path(
          fig_root,
          scenario,
          sprintf(
            "%s_feas_conv_corr_panel_%s_n%d_normal_%s.pdf",
            test, model, n, ifelse(err == "hom", "hom", "het")
          )
        )
        label <- sprintf("fig_sim_dist_%s_%s_n%d_%s", model, test, n, err)
        caption <- sprintf(
          "Distribution of %s Test Statistics, %s, %s, $n=%d$",
          tests[[test]], models[[model]], errors[[err]]$label, n
        )
        k0 <- baseline_k(n)
        h0 <- fmt_num(baseline_h(n))
        note <- if (test %in% c("hw", "sl")) {
          sprintf("The number of series terms is $k_{0n}=%d$.", k0)
        } else {
          sprintf("The bandwidth is $h_{0n}=%s$.", h0)
        }

        figure_block <- c(
          "",
          tex("begin{figure}[H]"),
          sprintf("%s{%s}%s{%s}", tex("caption"), caption, tex("label"), label),
          "{\\centering",
          sprintf("%s[width=0.95%s]{%s}", tex("includegraphics"), tex("textwidth"), file),
          "\\par}",
          tex("medskip"),
          sprintf(
            "%s%s %s The feasible conventional statistic is plotted in blue and the feasible corrected statistic is plotted in red. The results are based on $M=1{,}000$ simulations.",
            tex("footnotesize"),
            tex("singlespacing"),
            note
          ),
          tex("end{figure}")
        )

        keep_in_main <- (model == "ols" && n == 100 && err == "hom") ||
          (model == "nls" && n == 400 && err == "het")

        if (keep_in_main) {
          fig_lines <- c(fig_lines, figure_block)
        } else {
          supp_fig_lines <- c(supp_fig_lines, figure_block)
        }
        if (model == "nls" && err == "het") {
          compact_block <- figure_block
          compact_block <- sub(", Heteroskedastic Errors", "", compact_block, fixed=TRUE)
          compact_block <- sub("feas_conv_corr_panel", "feas_conv_corr_compact_panel", compact_block, fixed=TRUE)
          compact_block <- sub("\\begin{figure}[H]", "\\begin{figure}[H]\\singlespacing", compact_block, fixed=TRUE)
          short_tuning <- if(test %in% c("hw","sl")) sprintf("$k_{0n}=%d$.", k0) else sprintf("$h_{0n}=%s$.", h0)
          compact_block[startsWith(compact_block, "\\footnotesize")] <- paste0(
            "\\footnotesize\\singlespacing Constant mean $m_0(x)=1$, heteroskedastic errors, HC1; ",
            short_tuning, " Blue: feasible conventional statistic; red: feasible corrected statistic; dashed: standard-normal density. $M=1{,}000$; design details in Supplementary Section~\\ref{sim_design}.")
          compact_block <- sub("The results are based", "The dashed curve is the standard-normal density. The results are based", compact_block, fixed=TRUE)
          if (n == 400) {
            if(test %in% c("hw","ker")) compact_block <- c("\\clearpage",compact_block)
            nls_het_fig_lines <- c(nls_het_fig_lines, compact_block)
          } else {
            nls_het_supp_fig_lines <- c(nls_het_supp_fig_lines, compact_block)
          }
        }
      }
    }
  }
}

if(!("--nls-figures-only" %in% commandArgs(trailingOnly=TRUE))) {
  writeLines(fig_lines, file.path(out_dir, "stage2_final_g0p3_distribution_figures.tex"))
  writeLines(supp_fig_lines, file.path(out_dir, "stage2_final_g0p3_distribution_figures_supplement.tex"))
}
writeLines(nls_het_fig_lines, file.path(out_dir, "stage2_final_g0p3_distribution_figures_nls_het.tex"))
writeLines(nls_het_supp_fig_lines, file.path(out_dir, "stage2_final_g0p3_distribution_figures_nls_het_supplement.tex"))
if("--nls-figures-only" %in% commandArgs(trailingOnly=TRUE)) quit(save="no")

# ============================================================
# Tuning-grid tables
# ============================================================

model_lab <- c(ols = "OLS", nls = "NLS")
error_caption_lab <- c(hom = "Homoskedastic Errors", het_dh0p5 = "Heteroskedastic Errors")
error_suffix <- c(hom = "hom", het_dh0p5 = "het")
variant_lab <- c(
  "Feasible, conventional" = "Conv.",
  "Feasible, corrected" = "Corr."
)
test_lab <- c(
  "Hong-White" = "Hong-White",
  "Sun-Li" = "Sun-Li",
  "Kernel" = "Kernel"
)

order_df <- function(d) {
  d$model_order <- match(d$model_type, c("ols", "nls"))
  d$n_order <- match(d$n, c(100, 400))
  d$error_order <- match(d$error_design, c("hom", "het_dh0p5"))
  d$test_order <- match(d$test, c("Hong-White", "Sun-Li", "Kernel"))
  d$variant_order <- match(d$variant, c("Feasible, conventional", "Feasible, corrected"))
  d[order(d$model_order, d$n_order, d$error_order, d$test_order, d$variant_order, d$J), ]
}

make_wide_table <- function(d, caption, label, cols, col_heads, family_note) {
  d <- order_df(d)
  rows <- unique(d[, c("n", "test", "J")])
  rows$n_order <- match(rows$n, c(100, 400))
  rows$test_order <- match(rows$test, c("Hong-White", "Sun-Li", "Kernel"))
  rows <- rows[order(rows$n_order, rows$test_order, rows$J), c("n", "test", "J")]
  n_cols <- 3 + 2 * length(cols)

  get_vals <- function(row, variant) {
    dd <- d[
      d$n == row$n &
        d$test == row$test &
        d$J == row$J &
        d$variant == variant,
    ]
    if (nrow(dd) != 1) {
      return(rep("--", length(cols)))
    }
    vapply(cols, function(cc) fmt_num(dd[[cc]]), character(1))
  }

  out <- c(
    tex("begin{table}[H]"),
    tex("centering"),
    tex("footnotesize"),
    sprintf("%s{%s}%s{%s}", tex("caption"), caption, tex("label"), label),
    sprintf("%s{%s}{%s}", tex("begin{tabular*}"), tex("textwidth"), "@{\\extracolsep{\\fill}}clccccccc@{}"),
    tex("hline"),
    sprintf("$n$ & Test & $J$ & %s{3}{c}{Conventional} & %s{3}{c}{Corrected} \\\\",
            tex("multicolumn"), tex("multicolumn")),
    tex("cline{4-6}"),
    tex("cline{7-9}"),
    paste(c("", "", "", col_heads, col_heads), collapse = " & ") |> paste0(" \\\\"),
    tex("hline"),
    tex("hline")
  )

  for (i in seq_len(nrow(rows))) {
    conv_vals <- get_vals(rows[i, ], "Feasible, conventional")
    corr_vals <- get_vals(rows[i, ], "Feasible, corrected")
    row <- c(
      rows$n[i],
      test_lab[rows$test[i]],
      rows$J[i],
      conv_vals,
      corr_vals
    )
    out <- c(out, paste0(paste(row, collapse = " & "), " \\\\"))
  }

  c(
    out,
    tex("hline"),
    tex("end{tabular*}"),
    tex("vspace{0.1cm}"),
    sprintf("%s{0.95%s}", tex("begin{minipage}"), tex("textwidth")),
    sprintf("%s%s %s The results are based on $M=1{,}000$ simulations.",
            tex("footnotesize"), tex("singlespacing"), family_note),
    tex("end{minipage}"),
    tex("normalsize"),
    tex("end{table}")
  )
}

make_split_longtables <- function(d, caption_prefix, label_prefix, cols, col_heads, family_note) {
  out <- character()

  for (model_type in names(model_lab)) {
    for (error_design in names(error_caption_lab)) {
      dd <- d[d$model_type == model_type & d$error_design == error_design, ]
      if (!nrow(dd)) next

      out <- c(
        out,
        make_wide_table(
          dd,
          sprintf("%s, %s, %s", caption_prefix, model_lab[model_type], error_caption_lab[error_design]),
          sprintf("%s_%s_%s", label_prefix, model_type, error_suffix[error_design]),
          cols,
          col_heads,
          family_note
        )
      )
    }
  }

  out
}

k_note <- "$k_L=[0.75k_{0n}]$, $k_0=k_{0n}$, and $k_H=[1.25k_{0n}]$, where $[a]$ denotes the integer closest to $a$ and $k_{0n}=[n^{0.2}\\log(n)]$."
h_note <- "$h_L=0.75h_{0n}$, $h_0=h_{0n}$, and $h_H=1.25h_{0n}$, where $h_{0n}=0.1n^{-1/5}$."

# ============================================================
# Tuning-grid tables with fast bootstrap
# ============================================================

bootstrap_fast_dirs <- c(
  "Simulations/2026/tables/bootstrap_unified_fast_hc1_ols_hom_n100_n400_h0h1_tuning_M1000_B399",
  "Simulations/2026/tables/bootstrap_unified_fast_hc1_ols_het_n100_n400_h0h1_tuning_M1000_B399",
  "Simulations/2026/tables/bootstrap_unified_fast_hc1_nls_hom_n100_n400_h0h1_tuning_M1000_B399",
  "Simulations/2026/tables/bootstrap_unified_fast_n100_n400_nls_het_h0h1_tuning_M1000_B399_hc1_hc2_noplus1"
)

read_summary <- function(dir) {
  read.csv(file.path(dir, "bootstrap_unified_summary.csv"), check.names = FALSE)
}

bind_by_name <- function(dfs) {
  all_names <- unique(unlist(lapply(dfs, names)))
  aligned <- lapply(dfs, function(d) {
    missing <- setdiff(all_names, names(d))
    for (name in missing) {
      d[[name]] <- NA
    }
    d[, all_names, drop = FALSE]
  })
  do.call(rbind, aligned)
}

main_bootstrap_multiplier <- "rademacher"
main_variance_estimator <- "hc1"

select_bootstrap_multiplier <- function(d, multiplier_type = main_bootstrap_multiplier) {
  if (!"multiplier_type" %in% names(d)) {
    return(d)
  }
  d[
    is.na(d$multiplier_type) |
      !nzchar(d$multiplier_type) |
      d$multiplier_type == multiplier_type,
  ]
}

select_variance_estimator <- function(d, variance_estimator = main_variance_estimator) {
  if (!"variance_estimator" %in% names(d)) {
    return(d)
  }
  d[
    is.na(d$variance_estimator) |
      !nzchar(d$variance_estimator) |
      d$variance_estimator == variance_estimator,
  ]
}

bootstrap_fast <- bind_by_name(lapply(bootstrap_fast_dirs, read_summary))
bootstrap_fast <- select_bootstrap_multiplier(bootstrap_fast)
bootstrap_fast <- select_variance_estimator(bootstrap_fast)
bootstrap_fast$error_design <- ifelse(bootstrap_fast$heteroskedastic, "het_dh0p5", "hom")

panel_letters <- LETTERS[seq_along(c(100, 400))]
test_order <- c("Hong-White", "Sun-Li", "Kernel")
smoothing_panel_note <- paste(
  "Columns $O$, Base, and $U$ correspond to oversmoothing, baseline smoothing, and undersmoothing, respectively.",
  "For the series tests, $O$, Base, and $U$ are $k_L$, $k_0$, and $k_H$.",
  "For the kernel test, $O$, Base, and $U$ are $h_H$, $h_0$, and $h_L$.",
  k_note,
  h_note
)
tuning_panel_note <- paste(
  smoothing_panel_note,
  "Feasible variance estimates use the HC1 degrees-of-freedom correction.",
  "The fast-bootstrap columns use p-values based on $B=399$ Rademacher bootstrap draws.",
  "The results are based on $M=1{,}000$ simulations."
)

fmt_cell <- function(x) {
  if (length(x) != 1 || is.na(x)) {
    return("--")
  }
  fmt_num(x)
}

bootstrap_tuning_values <- function(d, n_val, test_name, J_val, method_col) {
  is_series <- test_name %in% c("Hong-White", "Sun-Li")
  key_col <- if (is_series) "k_label" else "h_label"
  key_vals <- if (is_series) c("klow", "k0", "khigh") else c("hhigh", "h0", "hlow")

  vapply(key_vals, function(key_val) {
    dd <- d[
      d$n == n_val &
        d$test == test_name &
        d$J == J_val &
        d[[key_col]] == key_val,
    ]
    fmt_cell(dd[[method_col]])
  }, character(1))
}

make_tuning_panel_table <- function(d, dgp_name, model_type, error_design,
                                    caption, label) {
  dd <- d[
    d$dgp == dgp_name &
      d$model_type == model_type &
      d$error_design == error_design,
  ]
  dd$test_order <- match(dd$test, test_order)
  dd <- dd[order(dd$n, dd$test_order, dd$J), ]

  method_cols <- c(
    "conv_normal_rejection_rate",
    "corr_normal_rejection_rate",
    "fast_boot_rejection_rate"
  )

  header <- c(
    tex("hline"),
    sprintf(" & %s{3}{c}{Conv. normal} & %s{3}{c}{Corr. normal} & %s{3}{c}{Fast boot.} \\\\",
            tex("multicolumn"), tex("multicolumn"), tex("multicolumn")),
    tex("cline{2-4}"),
    tex("cline{5-7}"),
    tex("cline{8-10}"),
    "$J$ & $O$ & Base & $U$ & $O$ & Base & $U$ & $O$ & Base & $U$ \\\\",
    tex("hline")
  )

  out <- c(
    tex("begin{table}[H]"),
    tex("centering"),
    tex("scriptsize"),
    tex("singlespacing"),
    sprintf("%s{%s}%s{%s}", tex("caption"), caption, tex("label"), label),
    sprintf("%s{%s}{%s}", tex("begin{tabular*}"), tex("textwidth"), "@{\\extracolsep{\\fill}}lccccccccc@{}")
  )

  for (panel_idx in seq_along(c(100, 400))) {
    n_val <- c(100, 400)[panel_idx]
    if (panel_idx > 1) {
      out <- c(out, tex("hline"))
    }
    out <- c(
      out,
      sprintf("%s{10}{l}{%s{Panel %s: $n=%d$}} \\\\",
              tex("multicolumn"), tex("textbf"), panel_letters[panel_idx], n_val),
      header
    )

    for (test_name in test_order) {
      out <- c(out, sprintf("%s{10}{c}{%s{%s}} \\\\",
                            tex("multicolumn"), tex("emph"), test_name))
      for (J_val in 0:3) {
        vals <- unlist(lapply(method_cols, function(method_col) {
          bootstrap_tuning_values(dd, n_val, test_name, J_val, method_col)
        }), use.names = FALSE)
        out <- c(out, paste0(paste(c(J_val, vals), collapse = " & "), " \\\\"))
      }
      out <- c(out, tex("hline"))
    }
  }

  c(
    out,
    tex("end{tabular*}"),
    tex("vspace{0.1cm}"),
    sprintf("%s{0.95%s}", tex("begin{minipage}"), tex("textwidth")),
    sprintf("%s%s %s", tex("footnotesize"), tex("singlespacing"), tuning_panel_note),
    tex("end{minipage}"),
    tex("normalsize"),
    tex("end{table}")
  )
}

main_tuning_specs <- list(
  list(model = "ols", err = "hom"),
  list(model = "nls", err = "het_dh0p5")
)

appendix_tuning_specs <- list(
  list(model = "ols", err = "het_dh0p5"),
  list(model = "nls", err = "hom")
)

make_tuning_table_set <- function(specs, label_scope) {
  out <- character()
  for (spec in specs) {
    for (dgp_name in c("h0", "h1")) {
      outcome <- if (dgp_name == "h0") "Size" else "Power"
      out <- c(
        out,
        make_tuning_panel_table(
          bootstrap_fast,
          dgp_name,
          spec$model,
          spec$err,
          sprintf(
            "Simulated %s, %s, %s",
            outcome,
            model_lab[spec$model],
            error_caption_lab[spec$err]
          ),
          sprintf(
            "tbl_sim_tuning_%s_%s_%s_%s",
            label_scope,
            tolower(outcome),
            spec$model,
            error_suffix[spec$err]
          )
        ),
        tex("clearpage")
      )
    }
  }
  out[-length(out)]
}

main_tuning_lines <- c(
  "% Auto-generated from the fast-bootstrap tuning simulation outputs.",
  make_tuning_table_set(main_tuning_specs, "main")
)

appendix_tuning_lines <- c(
  "% Auto-generated from the fast-bootstrap tuning simulation outputs.",
  make_tuning_table_set(appendix_tuning_specs, "appendix")
)

writeLines(main_tuning_lines, file.path(out_dir, "stage2_final_g0p3_tuning_tables.tex"))
writeLines(appendix_tuning_lines, file.path(out_dir, "stage2_final_g0p3_tuning_tables_appendix.tex"))
writeLines(
  c(
    "% Auto-generated from the fast-bootstrap tuning simulation outputs.",
    make_tuning_table_set(list(list(model = "nls", err = "het_dh0p5")), "main")
  ),
  file.path(out_dir, "stage2_final_g0p3_tuning_tables_nls_het.tex")
)

# ============================================================
# Fourth-moment diagonal diagnostic tables
# ============================================================

fourth_diag_dir <- "Simulations/2026/tables/fourth_diagonal_diagnostic_ols_h0_n100_n400_M1000_chisq4_exp_hc1"
fourth_diag <- read.csv(
  file.path(fourth_diag_dir, "fourth_diagonal_summary.csv"),
  check.names = FALSE
)

make_fourth_diag_table <- function(d, error_type, heteroskedastic, caption, label) {
  dd <- d[d$error_type == error_type & d$heteroskedastic == heteroskedastic, ]
  dd$test_order <- match(dd$test, test_order)
  dd <- dd[order(dd$n, dd$test_order, dd$J), ]

  panel_specs <- data.frame(
    panel = LETTERS[1:2],
    n = c(100, 400),
    design = c(
      "$n=100$",
      "$n=400$"
    ),
    stringsAsFactors = FALSE
  )

  header <- c(
    tex("hline"),
    sprintf(" & %s{2}{c}{%s Feasible corr.} & %s{2}{c}{%s Infeasible corr.} &  \\\\",
            tex("multicolumn"), tex("normalsize"),
            tex("multicolumn"), tex("normalsize")),
    tex("cline{2-3}"),
    tex("cline{4-5}"),
    "{\\normalsize $J$} & {\\normalsize Short} & {\\normalsize Full} & {\\normalsize Short} & {\\normalsize Full} & {\\normalsize Diag./short} \\\\",
    tex("hline")
  )

  out <- c(
    tex("begin{center}"),
    tex("singlespacing"),
    "\\setlength{\\LTcapwidth}{\\textwidth}",
    sprintf(
      "%s{@{}>{\\footnotesize}l>{\\footnotesize}c>{\\footnotesize}c>{\\footnotesize}c>{\\footnotesize}c>{\\footnotesize}c@{}}",
      tex("begin{longtable}")
    ),
    sprintf("%s{%s}%s{%s}\\\\", tex("caption"), caption, tex("label"), label),
    header,
    tex("endfirsthead"),
    tex("hline"),
    sprintf("%s{6}{l}{%s %s}\\\\", tex("multicolumn"), tex("normalsize"), tex("emph{continued}")),
    header,
    tex("endhead")
  )

  for (panel_idx in seq_len(nrow(panel_specs))) {
    panel <- panel_specs[panel_idx, ]
    out <- c(
      out,
      sprintf("%s{6}{l}{%s%s{Panel %s: %s}} \\\\",
              tex("multicolumn"), tex("footnotesize"), tex("textbf"),
              panel$panel, panel$design),
      tex("hline")
    )

    for (test_name in test_order) {
      out <- c(out, sprintf("%s{6}{c}{%s%s{%s}} \\\\",
                            tex("multicolumn"), tex("footnotesize"),
                            tex("emph"), test_name))
      for (J_val in 0:3) {
        row <- dd[
          dd$n == panel$n &
            dd$test == test_name &
            dd$J == J_val,
        ]
        vals <- c(
          J_val,
          fmt_cell(row$feas_short_rejection_rate),
          fmt_cell(row$feas_full_rejection_rate),
          fmt_cell(row$infeas_short_rejection_rate),
          fmt_cell(row$infeas_full_rejection_rate),
          fmt_cell(row$mean_infeas_fourth_to_short)
        )
        out <- c(out, paste0(paste(vals, collapse = " & "), " \\\\"))
      }
      out <- c(out, tex("hline"))
    }
  }

  note <- paste(
    sprintf(
      "The table reports null rejection probabilities for OLS with baseline smoothing in the %s design under asymmetric non-Gaussian errors.",
      ifelse(heteroskedastic, "heteroskedastic", "homoskedastic")
    ),
    "The feasible statistics use residuals and the HC1 variance convention; the infeasible statistics use the true errors and variances.",
    "The short denominator uses the Gaussian quadratic-form variance.",
    "The full denominator adds the excess-kurtosis diagonal correction.",
    "The last column reports the average ratio of the infeasible excess-kurtosis term to the short variance.",
    "The results are based on $M=1{,}000$ simulations."
  )

  c(
    out,
    tex("end{longtable}"),
    sprintf("%s{0.95%s}", tex("begin{minipage}"), tex("textwidth")),
    sprintf("%s%s %s", tex("footnotesize"), tex("singlespacing"), note),
    tex("end{minipage}"),
    tex("normalsize"),
    tex("end{center}")
  )
}

fourth_diag_specs <- list(
  list(
    error_type = "chisq4",
    heteroskedastic = FALSE,
    caption = "Simulated Size: Short vs. Full Variance, Centered Chi-Squared Errors, Homoskedastic Design",
    label = "tbl_sim_fourth_diag_chisq4_hom"
  ),
  list(
    error_type = "chisq4",
    heteroskedastic = TRUE,
    caption = "Simulated Size: Short vs. Full Variance, Centered Chi-Squared Errors, Heteroskedastic Design",
    label = "tbl_sim_fourth_diag_chisq4_het"
  ),
  list(
    error_type = "exp",
    heteroskedastic = FALSE,
    caption = "Simulated Size: Short vs. Full Variance, Centered Exponential Errors, Homoskedastic Design",
    label = "tbl_sim_fourth_diag_exp_hom"
  ),
  list(
    error_type = "exp",
    heteroskedastic = TRUE,
    caption = "Simulated Size: Short vs. Full Variance, Centered Exponential Errors, Heteroskedastic Design",
    label = "tbl_sim_fourth_diag_exp_het"
  )
)

fourth_diag_lines <- c(
  "% Auto-generated from the fourth-moment diagonal diagnostic outputs.",
  unlist(lapply(seq_along(fourth_diag_specs), function(idx) {
    spec <- fourth_diag_specs[[idx]]
    lines <- make_fourth_diag_table(
      fourth_diag,
      spec$error_type,
      spec$heteroskedastic,
      spec$caption,
      spec$label
    )
    if (idx < length(fourth_diag_specs)) {
      lines <- c(lines, tex("clearpage"))
    }
    lines
  }), use.names = FALSE)
)

writeLines(
  fourth_diag_lines,
  file.path(out_dir, "stage2_final_g0p3_fourth_diagonal_tables_appendix.tex")
)

# ============================================================
# Feasible-vs-infeasible corrected diagnostic table
# ============================================================

no_boot_tuning_dirs <- function(n_val) {
  no_boot_sim_prefix <- "stage2_final_hc1_h0p1_g0p3"
  c(
    base = sprintf("Simulations/2026/tables/%s_n%d_het_dh0p5_tun_base", no_boot_sim_prefix, n_val),
    klow_hhigh = sprintf("Simulations/2026/tables/%s_n%d_het_dh0p5_tun_klow_hhigh", no_boot_sim_prefix, n_val),
    khigh_hlow = sprintf("Simulations/2026/tables/%s_n%d_het_dh0p5_tun_khigh_hlow", no_boot_sim_prefix, n_val)
  )
}

no_boot_tuning_meta <- data.frame(
  dir_key = c("base", "klow_hhigh", "khigh_hlow"),
  tuning_label = c("tun_base", "tun_klow_hhigh", "tun_khigh_hlow"),
  k_label = c("k0", "klow", "khigh"),
  h_label = c("h0", "hhigh", "hlow"),
  stringsAsFactors = FALSE
)

read_no_boot_size_all <- function(n_val) {
  dirs <- no_boot_tuning_dirs(n_val)
  pieces <- lapply(names(dirs), function(dir_key) {
    file <- file.path(
      dirs[[dir_key]],
      sprintf("size_all_nls_n%d_normal_het.csv", n_val)
    )
    d <- read.csv(file, check.names = FALSE)
    names(d)[1] <- "variant"
    meta <- no_boot_tuning_meta[no_boot_tuning_meta$dir_key == dir_key, ]

    do.call(rbind, lapply(0:3, function(J_val) {
      out <- d[, c("variant", sprintf("J=%d", J_val))]
      names(out)[2] <- "rejection_rate"
      out$n <- n_val
      out$J <- J_val
      out$tuning_label <- meta$tuning_label
      out$k_label <- meta$k_label
      out$h_label <- meta$h_label
      out
    }))
  })
  d <- do.call(rbind, pieces)
  d$test <- sub(",.*$", "", d$variant)
  d$variant_short <- sub("^[^,]+, ", "", d$variant)
  d
}

no_boot_size <- do.call(rbind, lapply(c(100, 400), read_no_boot_size_all))

no_boot_diag_values <- function(d, n_val, test_name, J_val, variant_name) {
  # Accept both historical output and the clarified decomposition label.
  if (identical(variant_name, "Fully infeasible, corrected")) {
    variant_name <- c(variant_name, "Projected oracle")
  }
  is_series <- test_name %in% c("Hong-White", "Sun-Li")
  key_col <- if (is_series) "k_label" else "h_label"
  key_vals <- if (is_series) c("klow", "k0", "khigh") else c("hhigh", "h0", "hlow")

  vapply(key_vals, function(key_val) {
    dd <- d[
      d$n == n_val &
        d$test == test_name &
        d$J == J_val &
        d$variant_short %in% variant_name &
        d[[key_col]] == key_val,
    ]
    fmt_cell(dd$rejection_rate)
  }, character(1))
}

make_infeasible_corrected_table <- function(d) {
  header <- c(
    tex("hline"),
    sprintf(" & %s{3}{c}{Feasible corr.} & %s{3}{c}{Fully infeasible corr.} \\\\",
            tex("multicolumn"), tex("multicolumn")),
    tex("cline{2-4}"),
    tex("cline{5-7}"),
    "$J$ & $O$ & Base & $U$ & $O$ & Base & $U$ \\\\",
    tex("hline")
  )

  out <- c(
    tex("begin{table}[H]"),
    tex("centering"),
    tex("scriptsize"),
    tex("singlespacing"),
    sprintf(
      "%s{%s}%s{%s}",
      tex("caption"),
      "Simulated Size: Feasible vs. Infeasible Corrected Statistics",
      tex("label"),
      "tbl_sim_infeasible_corrected_nls_het"
    ),
    sprintf("%s{%s}{%s}", tex("begin{tabular*}"), tex("textwidth"), "@{\\extracolsep{\\fill}}lcccccc@{}")
  )

  for (panel_idx in seq_along(c(100, 400))) {
    n_val <- c(100, 400)[panel_idx]
    if (panel_idx > 1) {
      out <- c(out, tex("hline"))
    }
    out <- c(
      out,
      sprintf("%s{7}{l}{%s{Panel %s: $n=%d$}} \\\\",
              tex("multicolumn"), tex("textbf"), panel_letters[panel_idx], n_val),
      header
    )

    for (test_name in test_order) {
      out <- c(out, sprintf("%s{7}{c}{%s{%s}} \\\\",
                            tex("multicolumn"), tex("emph"), test_name))
      for (J_val in 0:3) {
        feas_vals <- no_boot_diag_values(
          d, n_val, test_name, J_val, "Feasible, corrected"
        )
        infeas_vals <- no_boot_diag_values(
          d, n_val, test_name, J_val, "Fully infeasible, corrected"
        )
        out <- c(
          out,
          paste0(paste(c(J_val, feas_vals, infeas_vals), collapse = " & "), " \\\\")
        )
      }
      out <- c(out, tex("hline"))
    }
  }

  c(
    out,
    tex("end{tabular*}"),
    tex("vspace{0.1cm}"),
    sprintf("%s{0.95%s}", tex("begin{minipage}"), tex("textwidth")),
    sprintf(
      "%s%s %s The table reports null rejection probabilities for the nonlinear heteroskedastic design. The feasible corrected statistic uses fitted residuals and the HC1 variance estimate. The fully infeasible corrected statistic uses the true simulation errors, true variance, and the oracle projected quadratic form. The results are based on $M=1{,}000$ simulations.",
      tex("footnotesize"),
      tex("singlespacing"),
      smoothing_panel_note
    ),
    tex("end{minipage}"),
    tex("normalsize"),
    tex("end{table}")
  )
}

infeasible_corrected_lines <- c(
  "% Auto-generated from the no-bootstrap NLS heteroskedastic simulation outputs.",
  make_infeasible_corrected_table(no_boot_size)
)

writeLines(
  infeasible_corrected_lines,
  file.path(out_dir, "stage2_final_g0p3_infeasible_corrected_table.tex")
)

# ============================================================
# Fast-vs-full bootstrap comparison tables
# ============================================================

bootstrap_full_dirs <- c(
  "Simulations/2026/tables/bootstrap_unified_full_hc1_n100_nls_het_h0h1_base_M500_B299_checkpointed",
  "Simulations/2026/tables/bootstrap_unified_full_hc1_n400_nls_het_h0h1_base_M500_B299_checkpointed"
)

bootstrap_full <- bind_by_name(lapply(bootstrap_full_dirs, read_summary))
bootstrap_full <- select_bootstrap_multiplier(bootstrap_full)
bootstrap_full <- select_variance_estimator(bootstrap_full)

order_bootstrap_df <- function(d) {
  d$n_order <- match(d$n, c(100, 400))
  d$test_order <- match(d$test, c("Hong-White", "Sun-Li", "Kernel"))
  d[order(d$n_order, d$test_order, d$J), ]
}

make_bootstrap_comparison_table <- function(d, dgp_name, caption, label) {
  dd <- d[
    d$dgp == dgp_name &
      d$model_type == "nls" &
      d$heteroskedastic == TRUE &
      d$tuning_label == "tun_base",
  ]
  dd <- order_bootstrap_df(dd)

  get_full_vals <- function(n_val, test_name, J_val) {
    row <- dd[
      dd$n == n_val &
        dd$test == test_name &
        dd$J == J_val,
    ]
    c(
      fmt_cell(row$conv_normal_rejection_rate),
      fmt_cell(row$corr_normal_rejection_rate),
      fmt_cell(row$fast_boot_rejection_rate),
      fmt_cell(row$full_boot_rejection_rate)
    )
  }

  header <- c(
    tex("hline"),
    "$J$ & Conv. normal & Corr. normal & Fast boot. & Full boot. \\\\",
    tex("hline")
  )

  out <- c(
    tex("begin{table}[H]"),
    tex("centering"),
    tex("footnotesize"),
    tex("singlespacing"),
    sprintf("%s{%s}%s{%s}", tex("caption"), caption, tex("label"), label),
    sprintf("%s{%s}{%s}", tex("begin{tabular*}"), tex("textwidth"), "@{\\extracolsep{\\fill}}lcccc@{}")
  )

  for (panel_idx in seq_along(c(100, 400))) {
    n_val <- c(100, 400)[panel_idx]
    if (panel_idx > 1) {
      out <- c(out, tex("hline"))
    }
    out <- c(
      out,
      sprintf("%s{5}{l}{%s{Panel %s: $n=%d$}} \\\\",
              tex("multicolumn"), tex("textbf"), panel_letters[panel_idx], n_val),
      header
    )

    for (test_name in test_order) {
      out <- c(out, sprintf("%s{5}{c}{%s{%s}} \\\\",
                            tex("multicolumn"), tex("emph"), test_name))
      for (J_val in 0:3) {
        vals <- get_full_vals(n_val, test_name, J_val)
        out <- c(out, paste0(paste(c(J_val, vals), collapse = " & "), " \\\\"))
      }
      out <- c(out, tex("hline"))
    }
  }

  c(
    out,
    tex("hline"),
    tex("end{tabular*}"),
    tex("vspace{0.1cm}"),
    sprintf("%s{0.95%s}", tex("begin{minipage}"), tex("textwidth")),
    sprintf(
      "%s%s The table reports rejection probabilities for the nonlinear heteroskedastic design with baseline smoothing, $k_n=k_{0n}$ and $h_n=h_{0n}$. Feasible variance estimates use the HC1 degrees-of-freedom correction. The bootstrap columns use p-values based on $B=299$ Rademacher bootstrap draws; the full bootstrap re-estimates the nonlinear model in each bootstrap draw, while the fast bootstrap keeps the projected quadratic-form matrix fixed. The results are based on $M=500$ simulations.",
      tex("footnotesize"), tex("singlespacing")
    ),
    tex("end{minipage}"),
    tex("normalsize"),
    tex("end{table}")
  )
}

bootstrap_comparison_lines <- c(
  "% Auto-generated from the full-vs-fast bootstrap simulation outputs.",
  make_bootstrap_comparison_table(
    bootstrap_full,
    "h0",
    "Simulated Size: Fast vs. Full Bootstrap Comparison",
    "tbl_sim_bootstrap_full_fast_size_nls_het"
  ),
  tex("clearpage"),
  make_bootstrap_comparison_table(
    bootstrap_full,
    "h1",
    "Simulated Power: Fast vs. Full Bootstrap Comparison",
    "tbl_sim_bootstrap_full_fast_power_nls_het"
  )
)

writeLines(
  bootstrap_comparison_lines,
  file.path(out_dir, "stage2_final_g0p3_bootstrap_full_fast_tables.tex")
)

# ============================================================
# Rademacher-vs-Gaussian fast bootstrap comparison tables
# ============================================================

bootstrap_multiplier_dirs <- c(
  "Simulations/2026/tables/bootstrap_multiplier_dual_hc1_ols_hom_n100_n400_h0h1_M1000_B399",
  "Simulations/2026/tables/bootstrap_multiplier_dual_hc1_nls_het_n100_n400_h0h1_M1000_B399"
)

bootstrap_multiplier <- bind_by_name(lapply(bootstrap_multiplier_dirs, read_summary))
bootstrap_multiplier <- select_variance_estimator(bootstrap_multiplier)

get_multiplier_vals <- function(d, n_val, test_name, J_val) {
  dd <- d[
    d$n == n_val &
      d$test == test_name &
      d$J == J_val,
  ]
  rad <- dd[dd$multiplier_type == "rademacher", ]
  gau <- dd[dd$multiplier_type == "gaussian", ]

  c(
    sprintf("%.1f", 100 * rad$corr_normal_rejection_rate),
    sprintf("%.1f", 100 * rad$fast_boot_rejection_rate),
    sprintf("%.1f", 100 * gau$fast_boot_rejection_rate)
  )
}

make_multiplier_comparison_table <- function(d, dgp_name, model_type,
                                             heteroskedastic, caption, label) {
  dd <- d[
    d$dgp == dgp_name &
      d$model_type == model_type &
      d$heteroskedastic == heteroskedastic &
      d$tuning_label == "tun_base",
  ]
  dd <- order_bootstrap_df(dd)

  header <- c(
    tex("hline"),
    "$J$ & Corr. normal & Fixed Rad. boot. & Fixed Gauss. boot. \\\\",
    tex("hline")
  )

  out <- c(
    tex("begin{table}[H]"),
    tex("centering"),
    tex("footnotesize"),
    tex("singlespacing"),
    sprintf("%s{%s}%s{%s}", tex("caption"), caption, tex("label"), label),
    sprintf("%s{%s}{%s}", tex("begin{tabular*}"), tex("textwidth"), "@{\\extracolsep{\\fill}}lccc@{}")
  )

  for (panel_idx in seq_along(c(100, 400))) {
    n_val <- c(100, 400)[panel_idx]
    if (panel_idx > 1) {
      out <- c(out, tex("hline"))
    }
    out <- c(
      out,
      sprintf("%s{4}{l}{%s{Panel %s: $n=%d$}} \\\\",
              tex("multicolumn"), tex("textbf"), panel_letters[panel_idx], n_val),
      header
    )

    for (test_name in test_order) {
      out <- c(out, sprintf("%s{4}{c}{%s{%s}} \\\\",
                            tex("multicolumn"), tex("emph"), test_name))
      for (J_val in 0:3) {
        vals <- get_multiplier_vals(dd, n_val, test_name, J_val)
        out <- c(out, paste0(paste(c(J_val, vals), collapse = " & "), " \\\\"))
      }
      out <- c(out, tex("hline"))
    }
  }

  c(
    out,
    tex("hline"),
    tex("end{tabular*}"),
    tex("vspace{0.1cm}"),
    sprintf("%s{0.95%s}", tex("begin{minipage}"), tex("textwidth")),
    sprintf(
      "%s%s Rejection rates are in percent, at the nominal 5\\%% level, for the baseline smoothing choices $k_n=k_{0n}$ and $h_n=h_{0n}$. The designs are described in Section~\\ref{supp_bootstrap_multipliers}. Feasible variance estimates use the HC1 degrees-of-freedom correction. The corrected normal column uses the standard-normal critical value. The fixed-bootstrap columns use p-values based on $B=399$ multiplier draws. The results are based on $M=1{,}000$ simulations.",
      tex("footnotesize"), tex("singlespacing")
    ),
    tex("end{minipage}"),
    tex("normalsize"),
    tex("end{table}")
  )
}

multiplier_specs <- list(
  list(
    dgp = "h0",
    model = "ols",
    hetero = FALSE,
    caption = "Simulated Size: Bootstrap Multiplier Comparison, OLS, Homoskedastic Errors",
    label = "tbl_sim_bootstrap_multiplier_size_ols_hom"
  ),
  list(
    dgp = "h1",
    model = "ols",
    hetero = FALSE,
    caption = "Simulated Power: Bootstrap Multiplier Comparison, OLS, Homoskedastic Errors",
    label = "tbl_sim_bootstrap_multiplier_power_ols_hom"
  ),
  list(
    dgp = "h0",
    model = "nls",
    hetero = TRUE,
    caption = "Simulated Size: Bootstrap Multiplier Comparison, NLS, Heteroskedastic Errors",
    label = "tbl_sim_bootstrap_multiplier_size_nls_het"
  ),
  list(
    dgp = "h1",
    model = "nls",
    hetero = TRUE,
    caption = "Simulated Power: Bootstrap Multiplier Comparison, NLS, Heteroskedastic Errors",
    label = "tbl_sim_bootstrap_multiplier_power_nls_het"
  )
)

bootstrap_multiplier_lines <- c(
  "% Auto-generated from the Rademacher-vs-Gaussian fast-bootstrap outputs.",
  unlist(lapply(seq_along(multiplier_specs), function(idx) {
    spec <- multiplier_specs[[idx]]
    lines <- make_multiplier_comparison_table(
      bootstrap_multiplier,
      spec$dgp,
      spec$model,
      spec$hetero,
      spec$caption,
      spec$label
    )
    if (idx < length(multiplier_specs)) {
      lines <- c(lines, tex("clearpage"))
    }
    lines
  }), use.names = FALSE)
)

writeLines(
  bootstrap_multiplier_lines,
  file.path(out_dir, "stage2_final_g0p3_bootstrap_multiplier_tables_appendix.tex")
)

cat(sprintf("Wrote paper inputs to %s\n", out_dir))
