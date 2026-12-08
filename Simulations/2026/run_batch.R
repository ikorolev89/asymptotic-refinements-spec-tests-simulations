# run_batch.R
# Run a grid of simulation scenarios and optionally build tables/figures
#
# Example:
# Rscript run_batch.R n_values=100,500 model_types=ols,nls M_sim=1000 \
#   k_n=9 h_bw=0.035 scenario_name=paper_baseline n_cores=4

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_batch.R"
script_dir <- dirname(normalizePath(script_path))

source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "make_output.R"))

run_batch_main <- function() {
  config <- parse_cli_args(default_batch_config())
  config$base_dir <- script_dir

  for (model_type in config$model_types) {
    for (n in config$n_values) {
      for (error_type in config$error_types) {
        for (heteroskedastic in config$heteroskedastic_values) {
          run_cfg <- default_run_config()
          run_cfg[names(config)[names(config) %in% names(run_cfg)]] <-
            config[names(config)[names(config) %in% names(run_cfg)]]
          run_cfg$base_dir <- script_dir
          run_cfg$model_type <- model_type
          run_cfg$n <- as.integer(n)
          run_cfg$error_type <- error_type
          run_cfg$heteroskedastic <- heteroskedastic

          cat("\n========================================\n")
          cat(sprintf(
            "Batch scenario: model=%s, n=%d, error=%s, heteroskedastic=%s\n",
            model_type, n, error_type, heteroskedastic
          ))
          cat("========================================\n")

          run_simulation_config(run_cfg)

          if (isTRUE(config$make_output)) {
            out_cfg <- default_output_config()
            out_cfg[names(run_cfg)[names(run_cfg) %in% names(out_cfg)]] <-
              run_cfg[names(run_cfg)[names(run_cfg) %in% names(out_cfg)]]
            out_cfg$base_dir <- script_dir
            out_cfg$alpha <- config$alpha
            make_output_config_main(out_cfg)
          }
        }
      }
    }
  }
}

if (sys.nframe() == 0) {
  run_batch_main()
}
