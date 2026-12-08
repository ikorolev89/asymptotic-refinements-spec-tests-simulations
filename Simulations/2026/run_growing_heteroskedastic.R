# Focused heteroskedastic extension. Earlier simulation sources are read only.
gh_arg <- grep("^--file=", commandArgs(), value = TRUE)
gh_base <- if (length(gh_arg)) dirname(normalizePath(sub("^--file=", "", gh_arg[1]))) else normalizePath("Simulations/2026")
source(file.path(gh_base, "run_additive_dimension.R"))
source(file.path(gh_base, "run_controlled_overlap.R"))

gh_defaults <- function() list(n_values=c(100L,400L,1600L), strengths=c(.5,1.5),
  M=1000L,B=399L,alpha=.05,seed=20261014L,workers=6L,batch_size=24L,
  deltas=c(.1,.2),mode="univariate",output_name="growing_het_univariate_20261013")

gh_dimensions <- function(a) {
  paths <- data.frame(path=c("baseline","large_k","small_q"),
    k_exponent=c(1/3,.4,.4),q_exponent=c(.5,.5,.25))
  z <- merge(data.frame(n=a$n_values),paths,by=NULL)
  z$k <- as.integer(round(z$n^z$k_exponent*log(z$n)))
  z$q <- as.integer(round(z$k^z$q_exponent));z$d<-z$q-1L
  z[order(z$n,match(z$path,paths$path)),]
}

# Population mean of exp(strength * clip(sum(X) / sqrt(d), -1, 1)).
gh_variance_normalizer <- function(d, strength) {
  if (strength == 0) return(1)
  if (d == 1L) return(sinh(strength) / strength)

  # The sum of d independent U[0,1] variables has the cardinal B-spline
  # density of order d supported on [0,d]. Symmetry gives E[cosh(strength * |Z|)]
  # with |Z| capped at one. Only |Z| < 1 changes the baseline cosh(strength).
  knots <- seq.int(1L - d, 2L * d - 1L)
  correction <- function(z) {
    uniform_sum <- (d + sqrt(d) * z) / 2
    density <- splines::splineDesign(knots, uniform_sum, ord=d)[,d]
    (cosh(strength * z) - cosh(strength)) * sqrt(d) * density
  }
  cosh(strength) + integrate(correction, 0, 1, rel.tol=1e-11)$value
}

gh_variance <- function(X, strength) {
  X <- as.matrix(X)
  d <- ncol(X)
  index <- pmax(-1, pmin(1, rowSums(X) / sqrt(d)))
  exp(strength * index - log(gh_variance_normalizer(d, strength)))
}

# Symmetric diagonal-plus-low-rank representation: A=diag(diagonal)+L C L'.
# This also supplies an independent formula for checking cached dense moments.
gh_repr <- function(L,C,diagonal) {
  LC<-L%*%C
  list(L=L,C=C,diagonal=diagonal,diag=diagonal+rowSums(LC*L))
}
gh_moments <- function(rep,v) {
  if(!is.null(rep$square))return(c(center=sum(rep$diag*v),
    half_variance=as.numeric(crossprod(v,rep$square%*%v)),diag_energy=sum(rep$diag^2*v^2)))
  S<-crossprod(rep$L,v*rep$L); CS<-rep$C%*%S
  b<-sum(CS*t(CS))+sum(rep$diagonal^2*v^2)+
    2*sum(rep$diagonal*v^2*(rep$diag-rep$diagonal))
  c(center=sum(rep$diag*v),half_variance=b,diag_energy=sum(rep$diag^2*v^2))
}
gh_series_setup <- function(U,G) {
  n<-nrow(U); k<-ncol(U); q<-ncol(G); D<-rowSums(U^2)
  F<-U-G%*%crossprod(G,U); DG<-D*G; C_D<-crossprod(G,DG)
  L<-cbind(F,DG,G); C<-matrix(0,k+2*q,k+2*q)
  C[seq_len(k),seq_len(k)]<-diag(k)
  i<-k+seq_len(q);j<-k+q+seq_len(q)
  C[i,j]<-C[j,i]<-diag(q);C[j,j]<- -C_D
  ans<-list(U=U,G=G,F=F,D=D,tests=list(
    hw=list(H=gh_repr(U,diag(k),rep(0,n)),A=gh_repr(F,diag(k),rep(0,n))),
    sl=list(H=gh_repr(U,diag(k),-D),A=gh_repr(L,C,-D))))
  # Reuse exact entrywise squares across the many HC/DGP variance vectors.
  # Bootstrap quadratics still use the low-rank series formula.
  H<-tcrossprod(U);A<-tcrossprod(F)
  ans$tests$hw$H$square<-H^2;ans$tests$hw$A$square<-A^2
  diag(H)<-0;ans$tests$sl$H$square<-H^2
  A<-A+DG%*%t(G)+G%*%t(DG)-(G%*%C_D)%*%t(G);diag(A)<-diag(A)-D
  ans$tests$sl$A$square<-A^2
  ans
}
gh_series_q <- function(setup,Z,project=TRUE) {
  e<-if(project)Z-setup$G%*%crossprod(setup$G,Z) else Z
  hw<-colSums(crossprod(setup$U,e)^2)
  cbind(hw=hw,sl=hw-colSums(setup$D*e^2))
}
gh_kernel_setup <- function(H,G) {
  HG<-H%*%G; C<-crossprod(G,HG)
  A<-H-HG%*%t(G)-G%*%t(HG)+(G%*%C)%*%t(G)
  list(H=H,A=A,H2=H^2,A2=A^2,diagH=diag(H),diagA=diag(A),G=G)
}
gh_dense_moments <- function(A,A2,v) c(center=sum(diag(A)*v),
  half_variance=as.numeric(crossprod(v,A2%*%v)),diag_energy=sum(diag(A)^2*v^2))

# Published E&E's FSC is kept unchanged, including its homoskedastic motivation.
# A separate heteroskedastic mean-only comparison uses weighted projected traces.
gh_rows <- function(setup,Y,true_v,E,meta,scenarios,kernel=FALSE) {
  n<-nrow(Y);G<-setup$G;q<-ncol(G);ell<-rowSums(G^2)
  stopifnot(max(ell)<1,all(true_v>0))
  e<-Y-G%*%crossprod(G,Y);V0<-e^2;V2<-V0/(1-ell);c1<-n/(n-q)
  if(kernel) {
    tests<-'kernel'; Q<-matrix(colSums(e*(setup$H%*%e)),ncol=1,dimnames=list(NULL,tests))
    moment<-function(test,v,project)gh_dense_moments(if(project)setup$A else setup$H,
      if(project)setup$A2 else setup$H2,v)
    boot<-function(v)matrix(colSums((sqrt(v)*E)*(setup$A%*%(sqrt(v)*E))),ncol=1,dimnames=list(NULL,tests))
    diags<-list(kernel=setup$diagA)
    unweighted<-c(center=sum(setup$diagH)-sum(setup$diagA),scale=sqrt(2*sum(setup$H2)))
  } else {
    tests<-c('hw','sl');Q<-gh_series_q(setup,Y)
    moment<-function(test,v,project)gh_moments(setup$tests[[test]][[if(project)'A' else 'H']],v)
    boot<-function(v)gh_series_q(setup,sqrt(v)*E)
    diags<-lapply(setup$tests,function(z)z$A$diag)
  }
  trueH<-lapply(tests,function(t)moment(t,true_v,FALSE));names(trueH)<-tests
  trueA<-lapply(tests,function(t)moment(t,true_v,TRUE));names(trueA)<-tests
  # E[e_i^2|X,H0] exactly; HC2 need not remove heteroskedastic mixing.
  C_v<-crossprod(G,true_v*G)
  expected_e2<-true_v*(1-2*ell)+rowSums((G%*%C_v)*G)
  rows<-list()
  for(s in seq_len(ncol(Y))) {
    vlist<-list(hc0=V0[,s],hc1=c1*V0[,s],hc2=V2[,s])
    qb0<-boot(vlist$hc0);qb2<-boot(vlist$hc2)
    for(test in tests) {
      mh<-trueH[[test]];ma<-trueA[[test]];oracle<-(Q[s,test]-ma['center'])/sqrt(2*ma['half_variance'])
      zero_diagonal<-test!='hw'
      if(!kernel) {
        mh1<-moment(test,rep(1,n),FALSE);ma1<-moment(test,rep(1,n),TRUE)
        unweighted<-c(center=unname(mh1['center']-ma1['center']),scale=sqrt(2*unname(mh1['half_variance'])))
      }
      mh0<-moment(test,vlist$hc0,FALSE);ma0<-moment(test,vlist$hc0,TRUE)
      ee<-if(zero_diagonal)unname(Q[s,test]/sqrt(2*mh0['half_variance'])+unweighted['center']/unweighted['scale']) else NA_real_
      for(hc in names(vlist)) {
        v<-vlist[[hc]]
        if(hc=='hc0') { mH<-mh0;mA<-ma0 }
        else if(hc=='hc1') { mH<-mh0*c(center=c1,half_variance=c1^2,diag_energy=c1^2);mA<-ma0*c(center=c1,half_variance=c1^2,diag_energy=c1^2) }
        else {mH<-moment(test,v,FALSE);mA<-moment(test,v,TRUE)}
        stopifnot(mH['half_variance']>0,mA['half_variance']>0)
        qb<-if(hc=='hc2')qb2[,test] else qb0[,test]*if(hc=='hc1')c1 else 1
        # Both frozen centering and scale cancel in the bootstrap rank.
        pv<-(1+sum(qb>=Q[s,test]))/(ncol(E)+1)
        target_v<-switch(hc,hc0=expected_e2,hc1=c1*expected_e2,hc2=expected_e2/(1-ell))
        m<-meta;m$test<-test;m$hc<-hc
        rows[[length(rows)+1L]]<-cbind(m,scenarios[s,,drop=FALSE],data.frame(
          quadratic=unname(Q[s,test]),oracle=unname(oracle),
          oracle_conventional=unname((Q[s,test]-mh['center'])/sqrt(2*mh['half_variance'])),
          oracle_mean_only=unname((Q[s,test]-ma['center'])/sqrt(2*mh['half_variance'])),
          conventional=unname((Q[s,test]-mH['center'])/sqrt(2*mH['half_variance'])),
          mean_only=unname((Q[s,test]-mA['center'])/sqrt(2*mH['half_variance'])),
          projected=unname((Q[s,test]-mA['center'])/sqrt(2*mA['half_variance'])),
          ee_published=ee,bootstrap_pvalue=pv,
          oracle_center=unname(ma['center']),feasible_center=unname(mA['center']),
          oracle_half_variance=unname(ma['half_variance']),feasible_half_variance=unname(mA['half_variance']),
          standardized_center_error=unname((mA['center']-ma['center'])/sqrt(2*ma['half_variance'])),
          variance_ratio=unname(mA['half_variance']/ma['half_variance']),
          projection_variance_ratio=unname(ma['half_variance']/mh['half_variance']),
          oracle_diagonal_fraction=unname(ma['diag_energy']/ma['half_variance']),
          feasible_diagonal_fraction=unname(mA['diag_energy']/mA['half_variance']),
          expected_center_error=unname(sum(diags[[test]]*(target_v-true_v))/sqrt(2*ma['half_variance'])),
          max_null_leverage=max(ell),mean_null_leverage=mean(ell),max_hc2_factor=max(1/(1-ell)),
          mean_true_variance=mean(true_v),max_true_variance=max(true_v),min_true_variance=min(true_v),
          mean_estimated_variance=mean(v),ee_center_mismatch=if(zero_diagonal)
            unname(ma['center']/sqrt(2*mh['half_variance'])+unweighted['center']/unweighted['scale']) else NA_real_))
      }
    }
  }
  z<-do.call(rbind,rows);rownames(z)<-NULL;z
}

gh_replication <- function(n,replication,a) {
  start<-proc.time()[['elapsed']];seed<-as.integer(a$seed+10*n+replication+if(a$mode=='additive')1000000L else 0L)
  set.seed(seed);dims<-gh_dimensions(a);dims<-dims[dims$n==n,];rows<-list()
  if(a$mode=='additive') {
    Xall<-matrix(runif(n*max(dims$d),-1,1),n);eta<-rnorm(n)
    E<-matrix(sample(c(-1,1),n*a$B,TRUE),n)
    scenarios<-rbind(data.frame(alternative='null',delta=0),expand.grid(alternative=c('dense','sparse'),delta=a$deltas,stringsAsFactors=FALSE))
    for(i in seq_len(nrow(dims))) {
      z<-dims[i,];X<-Xall[,seq_len(z$d),drop=FALSE];basis<-ad_basis(X,z$k)
      setup<-gh_series_setup(basis$U,basis$G)
      for(strength in a$strengths) {
        v<-gh_variance(X,strength);Y<-ad_outcomes(X,sqrt(v)*eta,scenarios)$Y
        meta<-data.frame(design='additive',rho=NA_real_,n=n,replication=replication,seed=seed,
          path=z$path,k_exponent=z$k_exponent,q_exponent=z$q_exponent,k=z$k,q=z$q,d=z$d,
          strength=strength,bandwidth=NA_real_,B=a$B)
        rows[[length(rows)+1L]]<-gh_rows(setup,Y,v,E,meta,scenarios)
      }
    }
  } else {
    x<-runif(n);eta<-rnorm(n);E<-matrix(sample(c(-1,1),n*a$B,TRUE),n)
    Uall<-gs_basis(x,max(dims$k));qmax<-max(dims$q)
    Gs<-list(polynomial=ns_polynomials(x,qmax),fourier=co_null_basis(co_fourier(x,2:qmax),
      co_fourier(x,max(dims$k)+seq_len(qmax-1L)),0))
    scenarios<-data.frame(alternative='null',delta=0)
    h<-.1*n^(-1/5);H<-dnorm(outer(2*x-1,2*x-1,'-')/h);diag(H)<-0
    for(design in names(Gs))for(i in seq_len(nrow(dims))) {
      z<-dims[i,];G<-Gs[[design]][,seq_len(z$q),drop=FALSE]
      setup<-gh_series_setup(Uall[,seq_len(z$k),drop=FALSE],G)
      # The kernel is indexed by q, so only large_k and small_q paths are needed.
      use_kernel<-design=='polynomial' && z$path!='baseline'
      if(use_kernel)ker<-gh_kernel_setup(H,G)
      for(strength in a$strengths) {
        v<-gh_variance(matrix(2*x-1,ncol=1),strength);Y<-matrix(1+sqrt(v)*eta,ncol=1)
        meta<-data.frame(design=design,rho=if(design=='fourier')0 else NA_real_,n=n,
          replication=replication,seed=seed,path=z$path,k_exponent=z$k_exponent,q_exponent=z$q_exponent,
          k=z$k,q=z$q,d=1L,strength=strength,bandwidth=NA_real_,B=a$B)
        rows[[length(rows)+1L]]<-gh_rows(setup,Y,v,E,meta,scenarios)
        if(use_kernel) {meta$bandwidth<-h;rows[[length(rows)+1L]]<-gh_rows(ker,Y,v,E,meta,scenarios,TRUE)}
      }
    }
  }
  rows<-do.call(rbind,rows);rownames(rows)<-NULL
  stopifnot(all(is.finite(rows$projected)),all(is.finite(rows$bootstrap_pvalue)))
  list(rows=rows,runtime=data.frame(n=n,replication=replication,total_sec=proc.time()[['elapsed']]-start))
}

gh_run <- function(a=gh_defaults(),base_dir=gh_base) {
  stopifnot(a$mode%in%c('univariate','additive'),a$M>0,a$B>0,grepl('^[A-Za-z0-9_.-]+$',a$output_name))
  root<-file.path(base_dir,'results',a$output_name);out<-file.path(base_dir,'tables',a$output_name)
  dir.create(root,recursive=TRUE,showWarnings=FALSE);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  lock<-file.path(root,'RUNNING.lock');if(!dir.create(lock,showWarnings=FALSE))stop('Run locked; inspect owner before resuming.')
  on.exit(unlink(lock,recursive=TRUE),add=TRUE);writeLines(as.character(Sys.getpid()),file.path(lock,'pid'))
  scientific<-a[setdiff(names(a),c('workers','batch_size','output_name'))]
  sources<-c('run_growing_series.R','run_nonnested_series.R','run_controlled_overlap.R','run_additive_dimension.R','run_growing_heteroskedastic.R')
  hashes<-setNames(unname(tools::md5sum(file.path(base_dir,sources))),sources)
  mf<-file.path(root,'manifest.rds')
  if(file.exists(mf)) {manifest<-readRDS(mf);stopifnot(identical(manifest$scientific,scientific),identical(manifest$source_md5,hashes))}
  else {
    manifest<-list(scientific=scientific,source_md5=hashes,started_at=Sys.time(),session=sessionInfo(),
      variance='exp(strength * h(Z)) / E[exp(strength * h(Z))], Z=sum(X)/sqrt(d), h(z)=max(-1,min(z,1)); independent U[-1,1] X; strengths .5 and 1.5; population mean variance one and support ratio exp(2*strength)',
      variance_estimates='HC0=e^2; HC1=n/(n-q)*e^2; HC2=e^2/(1-leverage); true conditional variance oracle',
      bootstrap='399 common Rademacher multipliers; frozen A and variance; HC1 reuses scaled HC0 draws; plus-one upper-tail p-values',
      ee='Unmodified published trace FSC and raw residual-product denominator for zero-diagonal H. FSC is homoskedastic-motivated; not relabeled as a heteroskedastic centering correction.',
      scope='Polynomial and zero-overlap Fourier univariate series; polynomial raw Gaussian kernel baseline h=.1*n^(-1/5) for large_k and small_q; additive multivariate series with dense/sparse .1/.2 alternatives. No full bootstrap.',
      thread_environment=Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS')))
    stopifnot(all(file.copy(file.path(base_dir,sources),file.path(root,sources))));saveRDS(manifest,mf)
  }
  write.csv(gh_dimensions(a),file.path(out,'dimensions.csv'),row.names=FALSE)
  start<-proc.time()[['elapsed']];all_rows<-all_times<-list()
  for(n in a$n_values) {
    paths<-file.path(root,sprintf('n%d_rep%04d.rds',n,seq_len(a$M)));pending<-which(!file.exists(paths))
    for(idx in split(pending,ceiling(seq_along(pending)/a$batch_size))) {
      one<-function(i)tryCatch({
        z<-gh_replication(n,i,a);z$scientific<-scientific;z$source_md5<-hashes
        tmp<-paste0(paths[i],'.tmp');saveRDS(z,tmp);stopifnot(file.rename(tmp,paths[i]));NULL
      },error=function(e)sprintf('n=%d rep=%d: %s',n,i,conditionMessage(e)))
      errs<-if(a$workers>1)parallel::mclapply(idx,one,mc.cores=a$workers,mc.preschedule=TRUE,mc.set.seed=FALSE) else lapply(idx,one)
      errs<-Filter(Negate(is.null),errs);if(length(errs))stop(paste(unlist(errs),collapse='\n'))
      done<-sum(file.exists(paths));cat(sprintf('%s n=%d: %d/%d; %.1fs\n',a$mode,n,done,a$M,proc.time()[['elapsed']]-start));flush.console()
    }
    saved<-lapply(paths,readRDS)
    for(i in seq_along(saved))stopifnot(identical(saved[[i]]$scientific,scientific),identical(saved[[i]]$source_md5,hashes),all(saved[[i]]$rows$replication==i))
    all_rows[[as.character(n)]]<-do.call(rbind,lapply(saved,`[[`,'rows'));all_times[[as.character(n)]]<-do.call(rbind,lapply(saved,`[[`,'runtime'))
  }
  rows<-do.call(rbind,all_rows);times<-do.call(rbind,all_times);rownames(rows)<-rownames(times)<-NULL
  write.csv(rows,file.path(out,'replications.csv'),row.names=FALSE);write.csv(times,file.path(out,'runtime.csv'),row.names=FALSE)
  manifest$completed_at<-Sys.time();manifest$last_session_sec<-proc.time()[['elapsed']]-start;saveRDS(manifest,mf)
  cat(sprintf('COMPLETE: %d samples, %d rows, %.1fs\n',nrow(times),nrow(rows),manifest$last_session_sec))
}
if(sys.nframe()==0L) {
  a<-gh_defaults()
  for(arg in commandArgs(trailingOnly=TRUE)) {
    p<-strsplit(arg,'=',fixed=TRUE)[[1]];if(length(p)!=2L||!p[1]%in%names(a))stop('Unknown argument: ',arg)
    a[[p[1]]]<-if(p[1]%in%c('mode','output_name'))p[2] else as.numeric(strsplit(p[2],',',fixed=TRUE)[[1]])
  }
  gh_run(a)
}
