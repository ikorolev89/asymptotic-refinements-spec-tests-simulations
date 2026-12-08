# run_stage2_final.R
# Stage 2 final:
# - model_type: ols, nls
# - n: 100, 400
# - J: 0:3
# - M_sim: 1000 by default
# - homoskedastic and heteroskedastic (delta_het = 0.5)
# - tuning scenarios: (k0, h0), (klow, hhigh), (khigh, hlow)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_stage2_final.R"
script_dir <- dirname(normalizePath(script_path))

source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "make_output.R"))
source(file.path(script_dir, "presets.R"))

run_stage2_final_main <- function() {
  args <- parse_cli_args(list(
    n_cores = 1L,
    make_output = TRUE,
    alpha = 0.05,
    M_sim = 1000L,
    gamma_val = 0.3,
    n_values = c(100L, 400L),
    smoothing_grid = TRUE,
    delta_het_values = c(0.5)
  ))
  configs <- stage2_configs(
    M_sim = args$M_sim,
    n_cores = args$n_cores,
    scenario_prefix = "stage2_final_h0p1",
    gamma_val = args$gamma_val,
    n_values = args$n_values,
    smoothing_grid = args$smoothing_grid,
    delta_het_values = args$delta_het_values
  )
  run_named_configs(configs, base_dir = script_dir, make_output = args$make_output, alpha = args$alpha)
  if (isTRUE(args$make_output) && isTRUE(args$smoothing_grid)) {
    make_tuning_combined_tables(
      configs = configs,
      base_dir = script_dir,
      alpha = args$alpha,
      output_name = sprintf("stage2_final_h0p1_g%s_tuning_combined", format_tag(args$gamma_val))
    )
  }
}

if (sys.nframe() == 0) {
  run_stage2_final_main()
}
