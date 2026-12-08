# Verify saved HC comparisons, including exact decisions against the earlier HC1 run.
script_arg <- grep("^--file=",commandArgs(),value=TRUE)
script_dir <- dirname(normalizePath(sub("^--file=","",script_arg[[1]])))
source(file.path(script_dir,"functions.R"))
a <- parse_cli_args(list(output_name="hc_sensitivity_main_20261008",
  baseline_name="baseline_fast_qr_v1_local_20261007"))
root <- file.path(script_dir,"results",a$output_name);out <- file.path(script_dir,"tables",a$output_name)
manifest <- readRDS(file.path(root,"manifest.rds"))
status <- read.csv(file.path(out,"status.csv"));x <- read.csv(file.path(out,"rejection_rates.csv"))
stopifnot(status$complete,all(x$common_valid==manifest$args$M_sim),all(x$excluded==0L),
  all(x$B==manifest$args$B),all(is.finite(x$rejection_rate)),
  nrow(read.csv(file.path(out,"fit_failures.csv")))==0L)
for(folder in c(script_dir,file.path(root,"source")))
  stopifnot(identical(unname(tools::md5sum(file.path(folder,names(manifest$source_md5)))),unname(manifest$source_md5)))
paths <- list.files(root,pattern="^seed.*\\.rds$",recursive=TRUE,full.names=TRUE)
stopifnot(length(paths)==status$expected)
matched <- 0L;max_stat <- max_critical <- 0
for(path in paths) {
  z <- readRDS(path)
  old_path <- file.path(script_dir,"results",a$baseline_name,basename(dirname(path)),basename(path))
  old <- readRDS(old_path)$rows
  hc <- z$rows[z$rows$variance_estimator=="hc1",]
  old <- old[old$tuning=="tun_base" & old$method%in%hc$method,]
  id <- function(d)paste(d$test_key,d$method)
  old <- old[match(id(hc),id(old)),]
  stopifnot(nrow(hc)==9L,!anyNA(old$rep_seed),all(hc$rep_seed==old$rep_seed),
    all(hc$B==old$B),all(hc$reject==old$reject),all(hc$pvalue==old$pvalue),
    all(z$rows$fit_converged),all(is.finite(z$rows$observed_stat)),all(is.finite(z$rows$pvalue)),
    all(z$rows$valid_draws[z$rows$method!="normal_corrected"]==manifest$args$B))
  max_stat <- max(max_stat,abs(hc$observed_stat-old$observed_stat))
  max_critical <- max(max_critical,abs(hc$critical_value-old$critical_value))
  matched <- matched+nrow(hc)
}
stopifnot(max_stat<1e-8,max_critical<1e-8)
rate_keys <- c("design","n","J","dgp","test_key","method")
if(manifest$args$M_sim==1000L) {
  old <- read.csv(file.path(script_dir,"tables",a$baseline_name,"rejection_rates.csv"))
  old <- old[old$tuning=="tun_base",]
  cmp <- merge(x[x$variance_estimator=="hc1",],old,by=rate_keys,suffixes=c("_hc","_baseline"))
  stopifnot(nrow(cmp)==216L,all(cmp$rejection_rate_hc==cmp$rejection_rate_baseline))
  write.csv(cmp,file.path(out,"hc1_baseline_consistency.csv"),row.names=FALSE)
}
lines <- c(paste("PASS: complete samples:",length(paths)),paste("Saved/current computational source hashes match."),
  "All HC methods use common valid samples with no exclusions or incomplete bootstrap draws.",
  paste("HC1 individual decisions and p-values matched to the existing baseline:",matched),
  paste("Maximum observed-statistic difference:",format(max_stat,digits=5)),
  paste("Maximum critical-value difference:",format(max_critical,digits=5)),
  paste("Run elapsed seconds:",status$session_elapsed_sec))
writeLines(lines,file.path(out,"verification.txt"));cat(paste(lines,collapse="\n"),"\n")
