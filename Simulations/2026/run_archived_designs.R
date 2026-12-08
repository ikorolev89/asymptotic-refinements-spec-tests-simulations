# Re-run the historical NLS design grid using the released current fitter.
# The frozen inputs supply parameters only; saved statistics are not reused.
arg <- grep('^--file=', commandArgs(), value=TRUE)
base <- dirname(normalizePath(sub('^--file=', '', arg[[1]])))
source(file.path(base, 'functions.R'))
workers <- as.integer(commandArgs(trailingOnly=TRUE)[1])
stopifnot(length(workers)==1L, is.finite(workers), workers>=1L)
files <- list.files('design-inputs', pattern='\\.rds$', full.names=TRUE, recursive=TRUE)
stopifnot(length(files)==24L)
for (f in files) {
  cfg <- readRDS(f)$params
  cfg$base_dir <- base
  cfg$n_cores <- workers
  cfg$J_values <- cfg$J
  cfg$J <- NULL
  run_simulation_config(cfg)
}
