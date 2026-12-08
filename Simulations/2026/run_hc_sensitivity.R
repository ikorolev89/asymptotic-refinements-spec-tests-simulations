# Paired HC0--HC3 comparison at baseline smoothing; one NLS fit per sample.
# Only corrected normal, fixed and intermediate bootstrap are evaluated.
script_arg <- grep("^--file=",commandArgs(),value=TRUE)
script_dir <- dirname(normalizePath(sub("^--file=","",script_arg[[1]])))
source(file.path(script_dir,"run_conference_bootstrap.R"))

hc_sensitivity_defaults <- function() list(n_values=c(100L,400L),designs=c("constant","quadratic"),
  hc_types=c("hc0","hc1","hc2","hc3"),M_sim=2L,B=19L,n_cores=4L,batch_size=40L,
  seed=42L,alpha=.05,delta_het=.5,gamma_val=.3,multiplier_type="rademacher",
  nls_solver=nls_solver_spec()$version,output_name="hc_sensitivity_smoke",resume=TRUE)
hc_sensitivity_methods <- c("normal_corrected","fixed_corrected","partial_corrected")

# Cache the original derivative projection and matrices across HC conventions.
hc_bootstrap_cache <- function(fit,H) {
  G <- conference_basis(fit)
  A <- lapply(H,conference_project,G=G)
  list(G=G,A=A,squared=lapply(A,function(x)x*t(x)),
       observed_q=vapply(H,function(x)as.numeric(crossprod(fit$residuals,x%*%fit$residuals)),numeric(1)))
}

hc_bootstrap_draws <- function(fit,V,cache) {
  start <- timer_now()
  U <- sweep(V,2L,sqrt(fit$Sigma_hat_vec),"*")
  q <- vapply(cache$A,function(A)rowSums((U%*%A)*U),numeric(nrow(V)))
  norms <- vapply(cache$A,quadratic_normalization,numeric(2),sigma2_vec=fit$Sigma_hat_vec)
  fixed <- sweep(sweep(q,2L,norms[1,],"-"),2L,norms[2,],"/")
  fixed_sec <- elapsed_since(start)
  start <- timer_now()
  projected <- U-tcrossprod(U%*%cache$G,cache$G)
  v <- bootstrap_HC_variances(projected,fit$M_proj,fit$variance_estimator)
  mu <- vapply(cache$A,function(A)as.vector(v%*%diag(A)),numeric(nrow(V)))
  scales <- vapply(cache$squared,function(A2)sqrt(2*rowSums((v%*%A2)*v)),numeric(nrow(V)))
  list(fixed=fixed,partial=(q-mu)/scales,fixed_sec=fixed_sec,
       partial_increment_sec=elapsed_since(start))
}

hc_sensitivity_rep <- function(seed,n,J,dgp,design,a,fit_fun=fit_model_once) {
  start <- timer_now();set.seed(seed)
  X <- runif(n,0,2)
  data <- generate_scenario_data(n,X,dgp,a$gamma_val,TRUE,a$delta_het,"paper")
  if(design=="quadratic")data$Y <- exp(-.75+2*X-X^2)+data$eps+
    if(dgp=="h1")a$gamma_val*cos(2*pi*X) else 0
  fit <- tryCatch(fit_fun(data$Y,X,J,"nls","hc0"),
    error=function(e)list(converged=FALSE,message=conditionMessage(e)))
  ok <- isTRUE(fit$converged)
  V <- if(ok)draw_bootstrap_multipliers(a$B,n,a$multiplier_type) else NULL
  smooth <- Filter(function(s)s$tuning_label=="tun_base",smoothing_grid_params(n))[[1L]]
  if(ok) {
    H <- build_H_list(X,bs(X,df=smooth$k_n,Boundary.knots=c(0,2)),smooth$h_bw,"gaussian")
    cache <- hc_bootstrap_cache(fit,H)
  }
  setup <- elapsed_since(start);rows <- times <- list()
  for(hc in a$hc_types) {
    start_hc <- timer_now()
    z <- expand.grid(test_key=c("hw","sl","ker"),method=hc_sensitivity_methods,stringsAsFactors=FALSE)
    z <- cbind(data.frame(design=design,n=n,J=J,dgp=dgp,rep_seed=seed,
      variance_estimator=hc,tuning="tun_base",k_n=smooth$k_n,h_bw=smooth$h_bw,B=a$B,
      alpha=a$alpha,fit_converged=ok,nls_solver=nls_solver_spec()$version),z)
    for(k in c("observed_stat","pvalue","pvalue_plus1","critical_value","bootstrap_mean","bootstrap_sd"))z[[k]] <- NA_real_
    z$valid_draws <- NA_integer_;z$reject <- NA
    fixed_sec <- partial_sec <- max_leverage <- max_hc_multiplier <- NA_real_
    if(ok) {
      fit_hc <- adjust_fit_variance(fit,hc)
      boot <- hc_bootstrap_draws(fit_hc,V,cache)
      fixed_sec <- boot$fixed_sec;partial_sec <- boot$partial_increment_sec
      mdiag <- diag(fit$M_proj);max_leverage <- max(1-mdiag)
      max_hc_multiplier <- switch(hc,hc0=1,hc1=n/sum(mdiag),
        hc2=max(1/pmax(mdiag,.Machine$double.eps)),hc3=max(1/pmax(mdiag,.Machine$double.eps)^2))
      for(test in names(cache$A)) {
        observed <- conference_stat(cache$observed_q[[test]],cache$A[[test]],
          fit_hc$Sigma_hat_vec,cache$squared[[test]])
        for(method in hc_sensitivity_methods) {
          i <- which(z$test_key==test & z$method==method)
          z$observed_stat[i] <- observed
          if(method=="normal_corrected") {
            z$pvalue[i] <- pnorm(observed,lower.tail=FALSE)
            z$critical_value[i] <- qnorm(1-a$alpha);z$reject[i] <- observed>z$critical_value[i]
          } else {
            b <- if(method=="fixed_corrected")boot$fixed[,test] else boot$partial[,test]
            s <- bootstrap_complete_summary(b,observed,a$B,a$alpha)
            z$pvalue[i] <- s$pvalue;z$critical_value[i] <- s$critical_value
            z$reject[i] <- s$reject;z$valid_draws[i] <- s$valid_draws
            z$bootstrap_mean[i] <- s$mean;z$bootstrap_sd[i] <- s$sd
            if(is.finite(s$pvalue))z$pvalue_plus1[i] <- (1+sum(b>=observed))/(a$B+1)
          }
        }
      }
    }
    rows[[hc]] <- z
    times[[hc]] <- data.frame(design=design,n=n,J=J,dgp=dgp,rep_seed=seed,
      variance_estimator=hc,fixed_sec=fixed_sec,partial_increment_sec=partial_sec,
      hc_sec=elapsed_since(start_hc),fit_converged=ok,max_leverage=max_leverage,
      max_hc_multiplier=max_hc_multiplier)
  }
  list(rows=do.call(rbind,rows),runtime=do.call(rbind,times),setup_sec=setup,
    nls_diagnostics=fit$nls_diagnostics,total_sec=elapsed_since(start),
    fit_failure=if(ok)NA_character_ else if(is.null(fit$message))"NLS optimizer did not converge" else fit$message)
}

hc_sensitivity_tables <- function(rows) {
  groups <- split(rows,interaction(rows[c("design","n","J","dgp","test_key")],drop=TRUE))
  rates <- paired <- list()
  for(z in groups) {
    stopifnot(!anyDuplicated(z[c("rep_seed","variance_estimator","method")]))
    seeds <- sort(unique(z$rep_seed));hcs <- sort(unique(z$variance_estimator))
    ids <- as.vector(outer(hcs,hc_sensitivity_methods,paste,sep="/"))
    each <- setNames(lapply(ids,function(id){d<-z[paste(z$variance_estimator,z$method,sep="/")==id,];d[match(seeds,d$rep_seed),]}),ids)
    valid <- Reduce(`&`,lapply(each,function(d)d$fit_converged & is.finite(d$observed_stat) &
      is.finite(d$pvalue) & is.finite(d$critical_value) &
      (d$method=="normal_corrected" | d$valid_draws==d$B)))
    valid[is.na(valid)] <- FALSE
    meta <- z[1,c("design","n","J","dgp","test_key","tuning","k_n","h_bw","B","alpha")]
    meta$attempted <- length(seeds);meta$common_valid <- sum(valid);meta$excluded <- sum(!valid)
    for(id in ids) {
      d <- each[[id]];r <- d$reject[valid];p <- if(length(r))mean(r) else NA_real_
      rates[[length(rates)+1L]] <- cbind(meta,data.frame(variance_estimator=d$variance_estimator[1],
        method=d$method[1],rejection_rate=p,mcse=if(length(r))sqrt(p*(1-p)/length(r)) else NA_real_,
        mean_stat=mean(d$observed_stat[valid]),sd_stat=sd(d$observed_stat[valid]),
        mean_critical=mean(d$critical_value[valid])))
    }
    contrasts <- lapply(hcs,function(hc)c(paste(hc,"partial_corrected",sep="/"),paste(hc,"fixed_corrected",sep="/")))
    for(m in hc_sensitivity_methods)for(hc in setdiff(hcs,"hc1"))
      contrasts[[length(contrasts)+1L]] <- c(paste(hc,m,sep="/"),paste("hc1",m,sep="/"))
    for(cc in contrasts) {
      d <- as.numeric(each[[cc[1]]]$reject[valid])-as.numeric(each[[cc[2]]]$reject[valid])
      paired[[length(paired)+1L]] <- cbind(meta,data.frame(first=cc[1],second=cc[2],
        rejection_difference=mean(d),difference_mcse=sd(d)/sqrt(length(d)),disagreement=mean(d!=0)))
    }
  }
  list(rejection_rates=do.call(rbind,rates),paired_comparisons=do.call(rbind,paired))
}

hc_sensitivity_signature <- function(a)a[setdiff(names(a),c("n_cores","batch_size","output_name","resume"))]
hc_sensitivity_sources <- function()c(conference_source_files(),"run_hc_sensitivity.R")
hc_sensitivity_summarize_cell <- function(paths,table_dir,key) {
  saved <- lapply(paths,readRDS);rows <- do.call(rbind,lapply(saved,`[[`,"rows"))
  tabs <- hc_sensitivity_tables(rows)
  tabs$runtime <- do.call(rbind,lapply(saved,`[[`,"runtime"))
  tabs$fit_failures <- data.frame(seed=vapply(saved,function(z)z$rows$rep_seed[1],integer(1)),
    message=vapply(saved,`[[`,character(1),"fit_failure"))
  tabs$fit_failures <- tabs$fit_failures[!is.na(tabs$fit_failures$message),]
  tabs$replication_runtime <- data.frame(seed=vapply(saved,function(z)z$rows$rep_seed[1],integer(1)),
    setup_sec=vapply(saved,`[[`,numeric(1),"setup_sec"),total_sec=vapply(saved,`[[`,numeric(1),"total_sec"))
  conference_atomic_rds(tabs,file.path(table_dir,paste0(key,".rds")))
  tabs
}

run_hc_sensitivity <- function(a,base_dir=script_dir) {
  stopifnot(identical(a$nls_solver,nls_solver_spec()$version),
    setequal(a$hc_types,c("hc0","hc1","hc2","hc3")),!anyDuplicated(a$hc_types),
    all(a$n_values%in%c(100L,400L)),all(a$designs%in%c("constant","quadratic")),
    length(a$n_values)>0,length(a$designs)>0,!anyDuplicated(a$n_values),!anyDuplicated(a$designs),
    a$M_sim>=1,a$B>=19,a$n_cores>=1,a$batch_size>=1,
    all(c(a$M_sim,a$B,a$n_cores,a$batch_size)==as.integer(c(a$M_sim,a$B,a$n_cores,a$batch_size))),
    a$multiplier_type=="rademacher",is.finite(a$alpha),a$alpha>0,a$alpha<1,
    is.finite(a$delta_het),is.finite(a$gamma_val),grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$",a$output_name))
  root <- file.path(base_dir,"results",a$output_name);out <- file.path(base_dir,"tables",a$output_name)
  if(dir.exists(root) && !a$resume)stop("Output exists; choose a new name.")
  ensure_dir(root);ensure_dir(out)
  lock <- file.path(root,"RUNNING.lock")
  if(!dir.create(lock,showWarnings=FALSE))stop("Run locked; check the active process before resuming.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  writeLines(c(paste("PID",Sys.getpid()),as.character(Sys.time())),file.path(lock,"owner.txt"))
  hashes <- tools::md5sum(file.path(script_dir,hc_sensitivity_sources()));names(hashes) <- hc_sensitivity_sources()
  mf <- file.path(root,"manifest.rds")
  if(file.exists(mf)) {
    manifest <- readRDS(mf)
    stopifnot(identical(manifest$scientific_args,hc_sensitivity_signature(a)),identical(manifest$source_md5,hashes))
  } else {
    manifest <- list(args=a,scientific_args=hc_sensitivity_signature(a),source_md5=hashes,
      nls_solver_spec=nls_solver_spec(),started_at=Sys.time(),RNG_kind=RNGkind(),
      session_info=sessionInfo(),system=Sys.info(),
      pvalue_rule="mean(bootstrap >= observed) <= alpha; plus-one also saved",sessions=list())
    ensure_dir(file.path(root,"source"))
    stopifnot(all(file.copy(file.path(script_dir,hc_sensitivity_sources()),file.path(root,"source"))))
  }
  stopifnot(identical(manifest$RNG_kind,RNGkind()))
  manifest$sessions[[length(manifest$sessions)+1L]] <- list(started_at=Sys.time(),n_cores=a$n_cores,
    thread_environment=Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS")))
  conference_atomic_rds(manifest,mf)
  total <- length(a$n_values)*sum(ifelse(a$designs=="constant",4,2))*2*a$M_sim
  cat(sprintf("%s: %d original samples, baseline smoothing, HC0--HC3, B=%d, %d workers. No full bootstrap.\n",a$output_name,total,a$B,a$n_cores))
  completed <- 0L;cell_tables <- list();start <- timer_now()
  for(n in a$n_values)for(design in a$designs)for(J in if(design=="constant")0:3 else 2:3)for(dgp in c("h0","h1")) {
    key <- sprintf("%s_n%d_J%d_%s",design,n,J,dgp);dir <- ensure_dir(file.path(root,key))
    seeds <- make_rep_seeds(a$seed,J,a$M_sim,dgp,"paper")
    paths <- file.path(dir,paste0("seed",seeds,".rds"))
    if(length(setdiff(list.files(dir,pattern="\\.rds$",full.names=TRUE),paths)))stop("Unexpected checkpoint files.")
    done <- file.exists(paths)
    for(i in which(done)) {
      z <- readRDS(paths[i])
      stopifnot(identical(z$scientific_args,hc_sensitivity_signature(a)),identical(z$key,key),
        all(z$rows$rep_seed==seeds[i]),nrow(z$rows)==36L,
        !anyDuplicated(z$rows[c("variance_estimator","test_key","method")]),
        setequal(z$rows$variance_estimator,a$hc_types),setequal(z$rows$method,hc_sensitivity_methods))
    }
    pending <- which(!done);cell_start <- timer_now()
    for(idx in split(pending,ceiling(seq_along(pending)/a$batch_size))) {
      one <- function(i)tryCatch({
        z <- hc_sensitivity_rep(seeds[i],n,J,dgp,design,a)
        z$key <- key;z$scientific_args <- hc_sensitivity_signature(a)
        conference_atomic_rds(z,paths[i]);NULL
      },error=function(e)paste(key,seeds[i],conditionMessage(e)))
      errors <- if(a$n_cores>1)parallel::mclapply(idx,one,mc.cores=a$n_cores,mc.preschedule=TRUE,mc.set.seed=FALSE) else lapply(idx,one)
      errors <- Filter(Negate(is.null),errors)
      if(length(errors))stop(paste(unlist(errors),collapse="\n"))
      if(!all(file.exists(paths[idx])))stop("Worker missing a checkpoint.")
      cat(sprintf("  %s: %d/%d saved; %.1f sec\n",key,sum(file.exists(paths)),a$M_sim,elapsed_since(cell_start)));flush.console()
    }
    cell_tables[[key]] <- hc_sensitivity_summarize_cell(paths,out,key)
    completed <- completed+a$M_sim
    for(kind in c("rejection_rates","paired_comparisons","runtime","fit_failures"))
      write.csv(do.call(rbind,lapply(cell_tables,`[[`,kind)),file.path(out,paste0(kind,".csv")),row.names=FALSE)
    write.csv(data.frame(completed=completed,expected=total,complete=completed==total,
      current_cell=key,session_elapsed_sec=elapsed_since(start)),file.path(out,"status.csv"),row.names=FALSE)
    cat(sprintf("CELL COMPLETE %s; %d/%d original samples; session %.1f sec\n",key,completed,total,elapsed_since(start)));flush.console()
  }
  manifest$completed_at <- Sys.time();manifest$last_session_wall_sec <- elapsed_since(start)
  conference_atomic_rds(manifest,mf)
  cat(sprintf("COMPLETE in %.1f seconds. Tables: %s\n",elapsed_since(start),out))
  invisible(cell_tables)
}

if(sys.nframe()==0)run_hc_sensitivity(parse_cli_args(hc_sensitivity_defaults()))
