script_arg<-grep("^--file=",commandArgs(),value=TRUE)
script_dir<-dirname(normalizePath(sub("^--file=","",script_arg[[1]])))
source(file.path(script_dir,"run_baseline_fast.R"))
near<-function(x,y,tol=1e-7)stopifnot(isTRUE(all.equal(unname(x),unname(y),tolerance=tol,check.attributes=FALSE)))
# Any accidental invocation of a full bootstrap is an immediate test failure.
conference_full<-function(...)stop("Full bootstrap must never run here.")
a<-baseline_fast_defaults();a$B<-39L
for(design in c("constant","quadratic"))for(dgp in c("h0","h1")) {
  seed<-400043L;n<-100L;J<-3L
  fit_calls<-0L
  counted_fit<-function(...){fit_calls<<-fit_calls+1L;fit_model_once(...)}
  actual<-baseline_fast_rep(seed,n,J,dgp,design,a,fit_fun=counted_fit)
  stopifnot(fit_calls==1L,nrow(actual$rows)==36L,all(is.finite(actual$rows$pvalue)))
  set.seed(seed);X<-runif(n,0,2)
  data<-generate_scenario_data(n,X,dgp,a$gamma_val,TRUE,a$delta_het,"paper")
  if(design=="quadratic")data$Y<-exp(-.75+2*X-X^2)+data$eps+if(dgp=="h1")a$gamma_val*cos(2*pi*X) else 0
  fit<-fit_model_once(data$Y,X,J,"nls","hc1")
  V<-draw_bootstrap_multipliers(a$B,n,"rademacher")
  for(smooth in smoothing_grid_params(n)) {
    H<-build_H_list(X,bs(X,df=smooth$k_n,Boundary.knots=c(0,2)),smooth$h_bw,"gaussian")
    reference<-fixed_projection_bootstrap(fit,H,V,"hc1")
    for(test in names(H)) {
      q<-as.numeric(crossprod(fit$residuals,H[[test]]%*%fit$residuals))
      A<-fit$M_proj%*%H[[test]]%*%fit$M_proj
      obs<-compute_test_stat_het(q,A,fit$Sigma_hat_vec)
      z<-actual$rows[actual$rows$tuning==smooth$tuning_label & actual$rows$test_key==test,]
      near(z$observed_stat[z$method=="normal_corrected"],obs)
      near(z$observed_stat[z$method=="normal_conventional"],compute_test_stat_het(q,H[[test]],fit$Sigma_hat_vec))
      for(m in c("fixed_corrected","partial_corrected")) {
        b<-if(m=="fixed_corrected")reference$fixed[,test] else reference$variance[,test]
        s<-bootstrap_complete_summary(b,obs,a$B,a$alpha);row<-z[z$method==m,]
        near(row$pvalue,s$pvalue,1e-12);near(row$critical_value,s$critical_value)
        near(row$bootstrap_mean,s$mean);near(row$bootstrap_sd,s$sd)
      }
    }
  }
}
badfit<-baseline_fast_rep(400043L,100L,3L,"h0","constant",a,
  fit_fun=function(...)list(converged=FALSE,message="controlled failure"))
bad<-baseline_fast_tables(badfit$rows)
stopifnot(all(bad$rejection_rates$common_valid==0L),all(is.na(bad$rejection_rates$rejection_rate)))
root<-tempfile("baseline-fast-check-");a<-baseline_fast_defaults();a$n_values<-100L
a$designs<-"constant";a$M_sim<-2L;a$n_cores<-1L;a$output_name<-"serial"
serial<-run_baseline_fast(a,root)
a$n_cores<-2L;a$output_name<-"parallel"
parallel<-run_baseline_fast(a,root)
near(do.call(rbind,lapply(serial,`[[`,"rejection_rates")),do.call(rbind,lapply(parallel,`[[`,"rejection_rates")),1e-12)
paths<-list.files(file.path(root,"results","parallel"),pattern="seed.*\\.rds$",recursive=TRUE,full.names=TRUE)
hashes<-tools::md5sum(paths[-1]);unlink(paths[1])
resumed<-run_baseline_fast(a,root)
stopifnot(identical(hashes,tools::md5sum(paths[-1])))
near(do.call(rbind,lapply(parallel,`[[`,"rejection_rates")),do.call(rbind,lapply(resumed,`[[`,"rejection_rates")),1e-12)
changed<-a;changed$B<-39L
stopifnot(inherits(try(run_baseline_fast(changed,root),silent=TRUE),"try-error"))
cat("PASS: three-tuning dense/fast parity for both means and H0/H1; one original fit; no full bootstrap; common failures; serial/parallel parity; checkpoint recovery; changed-argument rejection.\n")
