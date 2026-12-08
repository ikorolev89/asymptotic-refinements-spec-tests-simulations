# Re-export main-text and supplementary NLS comparisons at the same compact size.
# Reads saved results only; no simulations or model fits are performed.
arg <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(normalizePath(sub("^--file=", "", arg[[1L]])))
source(file.path(base, "make_output.R"))
for (n in c(100L, 400L)) {
  config <- default_output_config()
  config$base_dir <- base
  config$model_type <- "nls"
  config$n <- n
  config$J_values <- 0:3
  config$error_type <- "normal"
  config$heteroskedastic <- TRUE
  config$scenario_name <- sprintf("stage2_final_hc1_h0p1_g0p3_n%d_het_dh0p5_tun_base", n)
  ensure_dir(file.path(base, "figures", config$scenario_name))
  results <- load_results_list(config)
  for (test in c("hw", "sl", "ker")) {
    figure_pdf <- plot_pair_panel(results, config, test, "feas_conv", "feas_corr",
      title_suffix = "feasible conventional vs corrected",
      prefix = "feas_conv_corr_compact", left_label = "Feasible conventional",
      right_label = "Feasible corrected",
      fill_values = c("Feasible conventional" = "blue", "Feasible corrected" = "red"),
      compact = TRUE)
    grDevices::embedFonts(figure_pdf, options = c("-dPDFSETTINGS=/prepress", "-dEmbedSubstituteFonts=true"))
  }
}
cat("Re-exported six compact main-text and supplementary NLS figures from saved results.\n")
