# Numerical checks for HC conventions, paired resampling and durable execution.
script_arg <- grep("^--file=",commandArgs(),value=TRUE)
script_dir <- dirname(normalizePath(sub("^--file=","",script_arg[[1]])))
source(file.path(script_dir,"run_hc_sensitivity.R"))
near <- function(x,y,tol=1e-8)stopifnot(isTRUE(all.equal(unname(x),unname(y),tolerance=tol,check.attributes=FALSE)))
conference_full <- function(...)stop("Full bootstrap must never run here.")
a <- hc_sensitivity_defaults();a$B <- 39L
for(design in c("constant","quadratic"))for(dgp in c("h0","h1")) {
  seed <- 400043L;n <- 100L;J <- 3L;calls <- 0L
  counted <- function(...){calls<<-calls+1L;fit_model_once(...)}
  actual <- hc_sensitivity_rep(seed,n,J,dgp,design,a,fit_fun=counted)
  stopifnot(calls==1L,nrow(actual$rows)==36L,all(is.finite(actual$rows$pvalue)))
  set.seed(seed);X <- runif(n,0,2)
  dat <- generate_scenario_data(n,X,dgp,a$gamma_val,TRUE,a$delta_het,"paper")
  if(design=="quadratic")dat$Y <- exp(-.75+2*X-X^2)+dat$eps+
    if(dgp=="h1")a$gamma_val*cos(2*pi*X) else 0
  fit <- fit_model_once(dat$Y,X,J,"nls","hc0")
  V <- draw_bootstrap_multipliers(a$B,n,"rademacher")
  smooth <- Filter(function(s)s$tuning_label=="tun_base",smoothing_grid_params(n))[[1L]]
  H <- build_H_list(X,bs(X,df=smooth$k_n,Boundary.knots=c(0,2)),smooth$h_bw,"gaussian")
  M <- fit$M_proj;A <- lapply(H,function(h)M%*%h%*%M)
  cache <- hc_bootstrap_cache(fit,H)
  for(hc in a$hc_types) {
    multiplier <- switch(hc,hc0=rep(1,n),hc1=rep(n/(n-J-1),n),hc2=1/diag(M),hc3=1/diag(M)^2)
    v <- fit$residuals^2*multiplier
    changed <- adjust_fit_variance(fit,hc);near(v,changed$Sigma_hat_vec)
    U <- sweep(V,2,sqrt(v),"*");E <- U%*%M
    vs <- sweep(E^2,2,multiplier,"*")
    near(vs,bootstrap_HC_variances(E,M,hc))
    fast <- hc_bootstrap_draws(changed,V,cache)
    for(test in names(H)) {
      stat <- function(q,v)(q-sum(diag(A[[test]])*v))/sqrt(2*sum(A[[test]]^2*outer(v,v)))
      obs <- stat(as.numeric(crossprod(fit$residuals,H[[test]]%*%fit$residuals)),v)
      quad <- vapply(seq_len(a$B),function(b)as.numeric(crossprod(E[b,],H[[test]]%*%E[b,])),numeric(1))
      fixed <- vapply(seq_len(a$B),function(b)stat(quad[b],v),numeric(1))
      partial <- vapply(seq_len(a$B),function(b)stat(quad[b],vs[b,]),numeric(1))
      near(fixed,fast$fixed[,test]);near(partial,fast$partial[,test])
      z <- actual$rows[actual$rows$test_key==test & actual$rows$variance_estimator==hc,]
      near(z$observed_stat,rep(obs,3))
      for(method in c("fixed_corrected","partial_corrected")) {
        draw <- if(method=="fixed_corrected")fixed else partial
        row <- z[z$method==method,]
        near(row$pvalue,mean(draw>=obs),1e-12)
        near(row$bootstrap_mean,mean(draw));near(row$bootstrap_sd,sd(draw))
      }
    }
  }
  # Scalar HC1 inflation cancels from fixed bootstrap draws, but not the observed statistic.
  near(hc_bootstrap_draws(adjust_fit_variance(fit,"hc0"),V,cache)$fixed,
       hc_bootstrap_draws(adjust_fit_variance(fit,"hc1"),V,cache)$fixed)
}
bad <- hc_sensitivity_rep(400043L,100L,3L,"h0","constant",a,
  fit_fun=function(...)list(converged=FALSE,message="controlled failure"))
tabs <- hc_sensitivity_tables(bad$rows)
stopifnot(all(tabs$rejection_rates$common_valid==0L),all(is.na(tabs$rejection_rates$rejection_rate)))
# A single failed HC draw must exclude that sample from every comparison in that test.
z <- actual$rows;z$pvalue[z$test_key=="hw" & z$variance_estimator=="hc3" & z$method=="partial_corrected"] <- NA_real_
t <- hc_sensitivity_tables(z)$rejection_rates
stopifnot(all(t$common_valid[t$test_key=="hw"]==0L),all(t$common_valid[t$test_key!="hw"]==1L))
root <- tempfile("hc-sensitivity-check-");a <- hc_sensitivity_defaults()
a$n_values <- 100L;a$designs <- "constant";a$M_sim <- 2L;a$n_cores <- 1L;a$output_name <- "serial"
serial <- run_hc_sensitivity(a,root)
a$n_cores <- 2L;a$output_name <- "parallel"
parallel <- run_hc_sensitivity(a,root)
near(do.call(rbind,lapply(serial,`[[`,"rejection_rates")),do.call(rbind,lapply(parallel,`[[`,"rejection_rates")),1e-12)
paths <- list.files(file.path(root,"results","parallel"),pattern="seed.*\\.rds$",recursive=TRUE,full.names=TRUE)
hashes <- tools::md5sum(paths[-1]);unlink(paths[1])
resumed <- run_hc_sensitivity(a,root)
stopifnot(identical(hashes,tools::md5sum(paths[-1])))
near(do.call(rbind,lapply(parallel,`[[`,"rejection_rates")),do.call(rbind,lapply(resumed,`[[`,"rejection_rates")),1e-12)
changed <- a;changed$B <- 39L
stopifnot(inherits(try(run_hc_sensitivity(changed,root),silent=TRUE),"try-error"))
cat("PASS: HC0--HC3 independent dense parity; both means/H0/H1; one original fit; no full bootstrap; shared exclusions; serial/parallel reproducibility; checkpoint recovery; changed-argument rejection.\n")
