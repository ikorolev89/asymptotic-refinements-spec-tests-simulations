# Rebuild the bandwidth pilot and evaluation in order, with an explicit worker count.
arg <- grep('^--file=', commandArgs(), value=TRUE)
base <- dirname(normalizePath(sub('^--file=', '', arg[[1]])))
source(file.path(base, 'run_matched_kernel.R'))
a <- mk_defaults()
a$workers <- as.integer(commandArgs(trailingOnly=TRUE)[1])
stopifnot(length(a$workers)==1L, is.finite(a$workers), a$workers>=1L)
mk_pilot(a)
mk_run(a)
