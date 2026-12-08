# make_tuning_tables.R
# Combine paired tuning scenarios into series-by-k and kernel-by-h tables.
#
# Example:
# Rscript make_tuning_tables.R scenario_prefix=stage2_intermediate n_values=100,250,500

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "make_tuning_tables.R"
script_dir <- dirname(normalizePath(script_path))

source(file.path(script_dir, "functions.R"))
source(file.path(script_dir, "make_output.R"))
source(file.path(script_dir, "presets.R"))

make_tuning_tables_main <- function() {
  args <- parse_cli_args(list(
    scenario_prefix = "stage2_intermediate",
    gamma_val = 0.3,
    n_values = c(100L, 250L, 500L),
    model_types = c("ols", "nls"),
    heteroskedastic_values = c(FALSE, TRUE),
    delta_het_values = c(0.5),
    alpha = 0.05,
    output_name = NULL
  ))

  configs <- stage2_configs(
    M_sim = 1L,
    n_cores = 1L,
    scenario_prefix = args$scenario_prefix,
    gamma_val = args$gamma_val,
    n_values = args$n_values,
    smoothing_grid = TRUE,
    delta_het_values = args$delta_het_values
  )

  configs <- Filter(function(config) {
    config$model_type %in% args$model_types &&
      config$heteroskedastic %in% args$heteroskedastic_values
  }, configs)

  if (is.null(args$output_name)) {
    args$output_name <- sprintf(
      "%s_g%s_tuning_combined",
      args$scenario_prefix,
      format_tag(args$gamma_val)
    )
  }

  make_tuning_combined_tables(
    configs = configs,
    base_dir = script_dir,
    alpha = args$alpha,
    output_name = args$output_name
  )
}

if (sys.nframe() == 0) {
  make_tuning_tables_main()
}
