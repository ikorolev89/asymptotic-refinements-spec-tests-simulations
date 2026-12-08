# Covariate-only bandwidth matching, followed by a paired kernel size experiment.
# Existing simulations and manuscript inputs are never overwritten.
mk_arg <- grep("^--file=", commandArgs(), value=TRUE)
mk_base <- if(length(mk_arg)) dirname(normalizePath(sub("^--file=", "", mk_arg[1]))) else normalizePath("Simulations/2026")
source(file.path(mk_base,"run_ee_growing_kernel.R"))

mk_defaults <- function() {
  a <- ek_defaults()
  a$output_name <- "matched_kernel_20261014"
  a$workers <- 4L; a$batch_size <- 20L
  a$pilot_train <- 32L; a$pilot_validation <- 64L
  a$pilot_seed <- 14261014L; a$validation_seed <- 15261014L
  a$pilot_grid <- 16L
  a
}
mk_sources <- c("run_matched_kernel.R","run_ee_growing_kernel.R","run_additive_dimension.R",
                "run_controlled_overlap.R","run_nonnested_series.R","run_growing_series.R")
mk_map <- function(xs,fun,workers) {
  ans <- if(workers>1L) parallel::mclapply(xs,fun,mc.cores=workers,mc.set.seed=FALSE) else lapply(xs,fun)
  if(any(vapply(ans,inherits,logical(1),"try-error"))) stop("A parallel calculation failed.")
  ans
}
mk_h <- function(x,h) {
  H <- dnorm(outer(2*x-1,2*x-1,"-")/h); diag(H) <- 0
  H
}
mk_shared <- function(H) {
  s <- ek_kernel_shared(H)
  s$matrix_H2 <- crossprod(H)
  s$trH3 <- sum(s$matrix_H2*H); s$trH4 <- sum(s$matrix_H2^2)
  s$deff_H <- s$trH2^2/s$trH4
  stopifnot(is.finite(s$deff_H),s$deff_H>0)
  s
}
mk_spectrum <- function(H,G,s=mk_shared(H)) {
  HG <- H%*%G; H2G <- s$matrix_H2%*%G
  C1 <- crossprod(G,HG); C2 <- crossprod(HG); C3 <- crossprod(HG,H2G)
  C1sq <- C1%*%C1
  a2 <- s$trH2-2*sum(HG^2)+sum(C1^2)
  # Expansion of tr{[H(I-GG')]^4}; all expensive H^2 work is shared.
  a4 <- s$trH4-4*sum(H2G^2)+4*sum(C1*t(C3))+2*sum(C2^2)-
    4*sum(C1sq*t(C2))+sum(C1sq^2)
  a3 <- s$trH3-3*sum(diag(C3))+3*sum(C1*t(C2))-sum(C1sq*t(C1))
  stopifnot(a2>0,a4>0)
  c(trace_A4=a4,deff_A=a2^2/a4,oracle_skewness=sqrt(8)*a3/a2^1.5)
}
mk_hw_spectrum <- function(U,G) {
  C <- crossprod(G,U); B <- diag(ncol(U))-crossprod(C)
  a2 <- sum(B^2); a4 <- sum((B%*%B)^2)
  c(deff_HW_H=ncol(U),deff_HW_A=a2^2/a4,
    overlap_HW_a=sum(C^2),overlap_HW_b=sum(tcrossprod(C)^2))
}
mk_kernel <- function(H,E,HE,G,Y,meta,scenarios,s=mk_shared(H)) {
  z <- ek_kernel(H,E,HE,G,Y,meta,scenarios,s)
  sp <- mk_spectrum(H,G,s)
  z$trace_H4 <- s$trH4; z$deff_H <- s$deff_H
  for(f in names(sp)) z[[f]] <- sp[[f]]
  z$standardized_centering_loss <- z$trace_PH/sqrt(2*z$trace_H2)
  z
}
mk_pilot <- function(a=mk_defaults()) {
  root <- file.path(mk_base,"results",a$output_name); out <- file.path(mk_base,"tables",a$output_name)
  dir.create(root,recursive=TRUE,showWarnings=FALSE); dir.create(out,recursive=TRUE,showWarnings=FALSE)
  mf <- file.path(root,"pilot_manifest.rds")
  scientific <- a[setdiff(names(a),c("workers","batch_size","output_name"))]
  hashes <- setNames(unname(tools::md5sum(file.path(mk_base,mk_sources))),mk_sources)
  if(file.exists(mf)) {
    m <- readRDS(mf)
    stopifnot(identical(m$scientific,scientific),identical(m$source_md5,hashes))
  } else {
    m <- list(scientific=scientific,source_md5=hashes,started_at=Sys.time(),
      target="Mean exact d_eff(H) across independent training covariates equals the Hong-White rank k; choose the larger-bandwidth root. If unattainable, maximize the pilot mean. No outcomes or bootstrap draws enter bandwidth selection.",
      validation="Independent covariates, never used to retune bandwidths.",session=sessionInfo())
    saveRDS(m,mf)
  }
  selected <- validation <- curves <- list()
  for(ni in seq_along(a$n_values)) {
    n <- a$n_values[ni]; ks <- round(n^a$k_exponents*log(n))
    path <- file.path(root,sprintf("pilot_n%d.rds",n))
    if(file.exists(path)) {
      z <- readRDS(path); stopifnot(identical(z$scientific,scientific),identical(z$source_md5,hashes))
      selected[[ni]]<-z$selected; validation[[ni]]<-z$validation; curves[[ni]]<-z$curves
      cat(sprintf("Pilot n=%d: reused verified checkpoint.\n",n)); next
    }
    seeds <- as.integer(a$pilot_seed+10000L*ni+seq_len(a$pilot_train))
    cache <- new.env(parent=emptyenv())
    evaluate <- function(h) {
      key <- sprintf("%.17g",h)
      if(!exists(key,envir=cache,inherits=FALSE)) {
        values <- unlist(mk_map(seeds,function(seed) {
          set.seed(seed); H<-mk_h(runif(n),h); sum(H^2)^2/sum(crossprod(H)^2)
        },a$workers))
        stopifnot(length(values)==a$pilot_train,all(is.finite(values)))
        assign(key,values,envir=cache)
      }
      get(key,envir=cache,inherits=FALSE)
    }
    grid <- exp(seq(log(.25/n),log(2/min(ks)),length.out=a$pilot_grid))
    means <- vapply(grid,function(h)mean(evaluate(h)),numeric(1))
    rows <- list()
    for(ki in seq_along(ks)) {
      k <- ks[ki]; peak <- which.max(means)
      # Refine the peak only if the coarse grid does not attain this target.
      peak_h <- grid[peak]; peak_mean <- means[peak]
      if(peak_mean<k) {
        stopifnot(peak>1L,peak<length(grid))
        opt <- optimize(function(lh) -mean(evaluate(exp(lh))),
          interval=log(grid[c(peak-1L,peak+1L)]),tol=1e-4)
        peak_h <- exp(opt$minimum); peak_mean <- -opt$objective
      }
      if(peak_mean<k) {
        h<-peak_h; status<-"closest_attainable"
      } else {
        above <- which(means>=k)
        lo <- if(length(above))grid[max(above)] else peak_h
        hi <- min(grid[grid>lo]); stopifnot(is.finite(hi),mean(evaluate(hi))<k)
        h <- exp(uniroot(function(lh)mean(evaluate(exp(lh)))-k,log(c(lo,hi)),tol=1e-5)$root)
        status <- "matched"
      }
      v<-evaluate(h)
      rows[[ki]]<-data.frame(n=n,k_exponent=a$k_exponents[ki],k=k,bandwidth=h,
        h_times_k=h*k,baseline_bandwidth=.1*n^(-.2),status=status,
        train_M=length(v),train_mean_deff=mean(v),train_mcse=sd(v)/sqrt(length(v)),
        train_relative_gap=mean(v)/k-1)
      cat(sprintf("Pilot n=%d, k=%d: h=%.8f; mean d_eff=%.3f (%s).\n",n,k,h,mean(v),status));flush.console()
    }
    sel<-do.call(rbind,rows)
    val_seeds<-as.integer(a$validation_seed+10000L*ni+seq_len(a$pilot_validation))
    hs<-c(baseline=.1*n^(-.2),setNames(sel$bandwidth,paste0("matched_k",sel$k)))
    vals<-mk_map(val_seeds,function(seed) {
      set.seed(seed);x<-runif(n)
      do.call(rbind,lapply(seq_along(hs),function(j) {
        H<-mk_h(x,hs[j]); d<-sum(H^2)^2/sum(crossprod(H)^2)
        data.frame(n=n,seed=seed,bandwidth_rule=names(hs)[j],k=if(j==1)NA_integer_ else sel$k[j-1L],
          bandwidth=unname(hs[j]),deff_H=d)
      }))
    },a$workers)
    val<-do.call(rbind,vals)
    cr<-do.call(rbind,lapply(ls(cache),function(key) {
      v<-get(key,envir=cache);data.frame(n=n,bandwidth=as.numeric(key),seed=seeds,deff_H=v)
    }))
    z<-list(selected=sel,validation=val,curves=cr,scientific=scientific,source_md5=hashes)
    saveRDS(z,path); selected[[ni]]<-sel;validation[[ni]]<-val;curves[[ni]]<-cr
  }
  selected<-do.call(rbind,selected);validation<-do.call(rbind,validation);curves<-do.call(rbind,curves)
  for(obj in c("selected","validation","curves"))write.csv(get(obj),file.path(out,paste0("pilot_",obj,".csv")),row.names=FALSE)
  saveRDS(selected,file.path(root,"bandwidths.rds"))
  m$completed_at<-Sys.time();m$bandwidths<-selected;saveRDS(m,mf)
  cat("PILOT COMPLETE: frozen bandwidths saved; independent validation retained separately.\n")
  invisible(selected)
}

mk_replication <- function(n,replication,a,bandwidths) {
  start<-proc.time()[["elapsed"]]
  data_seed<-as.integer(a$seed+10000L*match(n,a$n_values)+replication)
  set.seed(data_seed);x<-runif(n);Y<-matrix(1+rnorm(n),ncol=1)
  E<-matrix(sample(c(-1,1),n*a$B,replace=TRUE),n,a$B)
  old<-readRDS(file.path(mk_base,"results","ee_kernel_univariate_20261013",
    sprintf("evaluation_n%d_rep%04d.rds",n,replication)))$rows
  stopifnot(all(old$data_seed==data_seed),all(old$B==a$B))
  dims<-gs_dimensions(a);dims<-dims[dims$n==n,];ks<-round(n^a$k_exponents*log(n));qmax<-max(dims$q)
  Uall<-gs_basis(x,max(ks));Gs<-list(polynomial=ns_polynomials(x,qmax))
  low<-co_fourier(x,2:qmax);high<-co_fourier(x,max(ks)+seq_len(qmax-1L))
  for(rho in a$rho_values)Gs[[paste0("rho",rho)]]<-co_null_basis(low,high,rho)
  rows<-list();kernel_time<-0;spectral_time<-0;sc<-data.frame(alternative="null",delta=0)
  for(k in ks) {
    bw<-bandwidths[bandwidths$n==n & bandwidths$k==k,];stopifnot(nrow(bw)==1L)
    t0<-proc.time()[["elapsed"]];H<-mk_h(x,bw$bandwidth);HE<-H%*%E
    ts<-proc.time()[["elapsed"]];shared<-mk_shared(H);spectral_time<-spectral_time+proc.time()[["elapsed"]]-ts
    for(gname in names(Gs))for(i in which(dims$k==k)) {
      d<-dims[i,];rho<-if(gname=="polynomial")NA_real_ else as.numeric(sub("rho","",gname))
      G<-Gs[[gname]][,seq_len(d$q),drop=FALSE]
      meta<-data.frame(split="evaluation",design=if(gname=="polynomial")"polynomial" else "fourier",
        rho=rho,n=n,replication=replication,data_seed=data_seed,k_exponent=d$k_exponent,
        q_exponent=d$q_exponent,k=d$k,q=d$q,d=1L,B=a$B,test="kernel",h_exponent=NA_real_,
        bandwidth=bw$bandwidth,bandwidth_rule="matched_effective_dimension",pilot_status=bw$status)
      z<-mk_kernel(H,E,HE,G,Y,meta,sc,shared)
      hw<-mk_hw_spectrum(Uall[,seq_len(k),drop=FALSE],G)
      for(f in names(hw))z[[f]]<-hw[[f]]
      keep<-old$design==meta$design & old$k==k & old$q==d$q & old$test=="hw"
      if(!is.na(rho))keep<-keep & !is.na(old$rho) & old$rho==rho
      ref<-old[which(keep),];stopifnot(nrow(ref)==1L)
      z$pairing_sigma_error<-abs(z$sigma2_hat-ref$sigma2_hat)
      z$pairing_hw_q_error<-abs(sum(crossprod(Uall[,seq_len(k),drop=FALSE],Y-G%*%crossprod(G,Y))^2)-ref$quadratic)
      z$pairing_overlap_error<-max(abs(hw[c("overlap_HW_a","overlap_HW_b")]-c(ref$overlap_a,ref$overlap_b)))
      stopifnot(z$pairing_sigma_error<1e-10,z$pairing_hw_q_error<1e-8,z$pairing_overlap_error<1e-8)
      rows[[length(rows)+1L]]<-z
    }
    kernel_time<-kernel_time+proc.time()[["elapsed"]]-t0
  }
  rows<-do.call(rbind,rows);rownames(rows)<-NULL
  stopifnot(nrow(rows)==length(ks)*length(a$q_exponents)*(1+length(a$rho_values)),
    all(is.finite(rows$feasible_projected)),all(is.finite(rows$ee_trace)),
    all(rows$projection_variance_ratio>0),all(rows$projection_variance_ratio<=1+1e-9))
  list(rows=rows,runtime=data.frame(n=n,replication=replication,kernel_sec=kernel_time,
    shared_spectral_sec=spectral_time,total_sec=proc.time()[["elapsed"]]-start))
}
mk_run <- function(a=mk_defaults()) {
  root<-file.path(mk_base,"results",a$output_name);out<-file.path(mk_base,"tables",a$output_name)
  pilot<-readRDS(file.path(root,"pilot_manifest.rds"));stopifnot(!is.null(pilot$completed_at))
  scientific<-a[setdiff(names(a),c("workers","batch_size","output_name"))]
  hashes<-setNames(unname(tools::md5sum(file.path(mk_base,mk_sources))),mk_sources)
  stopifnot(identical(pilot$scientific,scientific),identical(pilot$source_md5,hashes))
  bandwidths<-readRDS(file.path(root,"bandwidths.rds"))
  parent<-readRDS(file.path(mk_base,"results","ee_kernel_univariate_20261013","manifest.rds"))
  for(f in c("n_values","k_exponents","q_exponents","rho_values","M","B","seed"))
    stopifnot(isTRUE(all.equal(a[[f]],parent$scientific[[f]])))
  lock<-file.path(root,"RUNNING.lock")
  if(!dir.create(lock,showWarnings=FALSE))stop("Run locked; inspect before resuming.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE);writeLines(as.character(Sys.getpid()),file.path(lock,"pid"))
  mf<-file.path(root,"manifest.rds")
  if(file.exists(mf)) {
    manifest<-readRDS(mf);stopifnot(identical(manifest$scientific,scientific),identical(manifest$source_md5,hashes))
  } else {
    manifest<-list(scientific=scientific,source_md5=hashes,bandwidths=bandwidths,
      started_at=Sys.time(),session=sessionInfo(),parent="ee_kernel_univariate_20261013",
      variance="RSS/(n-q); homoskedastic standard normal errors",
      bootstrap="Same 399 Rademacher draws and original data seeds as the parent; exact projected quadratic forms; no refitting",
      kernel="Exact raw Gaussian, zero diagonal, distances on [-1,1], one frozen pilot bandwidth per (n,k)",
      diagnostics="Exact trace(H^4) and trace((MHM)^4); no spectral approximation or kernel truncation")
    stopifnot(all(file.copy(file.path(mk_base,mk_sources),file.path(root,mk_sources))))
    saveRDS(manifest,mf)
  }
  started<-proc.time()[["elapsed"]];all_rows<-all_times<-list()
  for(n in a$n_values) {
    paths<-file.path(root,sprintf("evaluation_n%d_rep%04d.rds",n,seq_len(a$M)))
    pending<-which(!file.exists(paths))
    for(idx in split(pending,ceiling(seq_along(pending)/a$batch_size))) {
      one<-function(i)tryCatch({
        z<-mk_replication(n,i,a,bandwidths);z$scientific<-scientific;z$source_md5<-hashes
        temp<-paste0(paths[i],".tmp");saveRDS(z,temp);stopifnot(file.rename(temp,paths[i]));NULL
      },error=function(e)sprintf("n=%d rep=%d: %s",n,i,conditionMessage(e)))
      errors<-Filter(Negate(is.null),mk_map(idx,one,a$workers))
      if(length(errors))stop(paste(unlist(errors),collapse="\n"))
      done<-sum(file.exists(paths))
      if(done%%100L==0L || done==a$M)cat(sprintf("n=%d: %d/%d samples; %.1fs\n",n,done,a$M,proc.time()[["elapsed"]]-started))
      flush.console()
    }
    saved<-lapply(paths,readRDS)
    for(i in seq_along(saved))stopifnot(identical(saved[[i]]$scientific,scientific),
      identical(saved[[i]]$source_md5,hashes),all(saved[[i]]$rows$replication==i),all(saved[[i]]$rows$n==n))
    all_rows[[as.character(n)]]<-do.call(rbind,lapply(saved,`[[`,"rows"))
    all_times[[as.character(n)]]<-do.call(rbind,lapply(saved,`[[`,"runtime"))
  }
  rows<-do.call(rbind,all_rows);times<-do.call(rbind,all_times);rownames(rows)<-rownames(times)<-NULL
  write.csv(rows,file.path(out,"replications.csv"),row.names=FALSE)
  write.csv(times,file.path(out,"runtime.csv"),row.names=FALSE)
  write.csv(gs_dimensions(a),file.path(out,"dimensions.csv"),row.names=FALSE)
  manifest$completed_at<-Sys.time();manifest$last_session_sec<-proc.time()[["elapsed"]]-started;saveRDS(manifest,mf)
  cat(sprintf("COMPLETE: %d original samples, %d kernel cells, %.1fs.\n",nrow(times),nrow(rows),manifest$last_session_sec))
  invisible(rows)
}
if(sys.nframe()==0L) {
  args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L,args%in%c("pilot","run"))
  if(args=="pilot")mk_pilot() else mk_run()
}
