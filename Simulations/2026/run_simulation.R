# run_simulation.R
# Canonical Monte Carlo runner for specification tests
#
# Example:
# Rscript run_simulation.R model_type=nls n=100 M_sim=1000 k_n=9 h_bw=0.035 scenario_name=paper_n100 n_cores=4

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_simulation.R"
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "functions.R"))

run_simulation_main <- function() {
  config <- parse_cli_args(default_run_config())
  config$base_dir <- script_dir
  run_simulation_config(config)
}

if (sys.nframe() == 0) {
  run_simulation_main()
}
