script<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))
base<-dirname(script);source(file.path(base,"run_matched_kernel.R"))
near<-function(x,y,tol=1e-9)stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol)))
set.seed(14371);n<-73L;q<-9L;k<-23L;x<-runif(n)
U<-gs_basis(x,k);E<-matrix(sample(c(-1,1),n*399L,TRUE),n);Y<-matrix(1+rnorm(n),n)
Gs<-list(polynomial=ns_polynomials(x,q),fourier=co_null_basis(co_fourier(x,2:q),co_fourier(x,k+seq_len(q-1)),.5))
for(G in Gs)for(h in c(.04,.012,.004)) {
  H<-mk_h(x,h);shared<-mk_shared(H);M<-diag(n)-tcrossprod(G);A<-M%*%H%*%M
  sp<-mk_spectrum(H,G,shared);A2<-A%*%A
  near(shared$trH4,sum(eigen(H,symmetric=TRUE,only.values=TRUE)$values^4))
  near(sp['trace_A4'],sum(A2^2));near(sp['deff_A'],sum(A^2)^2/sum(A2^2))
  near(sp['oracle_skewness'],sqrt(8)*sum(A2*A)/sum(A^2)^1.5)
  C<-M%*%U;S<-tcrossprod(C);S2<-S%*%S
  hw<-mk_hw_spectrum(U,G);near(hw['deff_HW_A'],sum(S^2)^2/sum(S2^2))
  meta<-data.frame(n=n,q=q);z<-mk_kernel(H,E,H%*%E,G,Y,meta,data.frame(alternative="null",delta=0),shared)
  e<-M%*%Y;Q<-as.numeric(crossprod(e,H%*%e));sig2<-sum(e^2)/(n-q)
  qb<-colSums(E*(A%*%E));scale<-sqrt(2*sum((tcrossprod(as.vector(e))*H)^2))
  near(z$bootstrap_pvalue,(1+sum(qb>=Q/sig2))/400)
  near(z$ee_trace,Q/scale+sum(diag(tcrossprod(G)%*%H))/sqrt(2*sum(H^2)))
  near(z$standardized_centering_loss,sum(diag(tcrossprod(G)%*%H))/sqrt(2*sum(H^2)))
  scaled<-mk_kernel(3.7*H,E,3.7*H%*%E,G,Y,meta,data.frame(alternative="null",delta=0))
  for(f in c("deff_H","deff_A","oracle_skewness","ee_trace","bootstrap_pvalue","feasible_projected"))near(z[[f]],scaled[[f]])
}
a<-mk_defaults();p<-file.path(base,"results",a$output_name,"pilot_n100.rds")
if(file.exists(p)) {
  b<-readRDS(p)$selected
  serial<-lapply(1:2,function(i)mk_replication(100L,i,a,b)$rows)
  parallel<-parallel::mclapply(1:2,function(i)mk_replication(100L,i,a,b)$rows,mc.cores=2L,mc.set.seed=FALSE)
  stopifnot(identical(serial,parallel))
  # Recover an old baseline kernel cell on exactly the same data and multipliers.
  for(i in 1:2) {
    seed<-as.integer(a$seed+10000L+i);set.seed(seed);x<-runif(100);Y<-matrix(1+rnorm(100),100)
    E<-matrix(sample(c(-1,1),100*a$B,TRUE),100);G<-ns_polynomials(x,5L)
    H<-mk_h(x,.1*100^(-.2));z<-mk_kernel(H,E,H%*%E,G,Y,data.frame(n=100,q=5),data.frame(alternative="null",delta=0))
    old<-readRDS(file.path(base,"results","ee_kernel_univariate_20261013",sprintf("evaluation_n100_rep%04d.rds",i)))$rows
    old<-old[old$design=="polynomial" & old$q==5 & old$test=="kernel" & !is.na(old$h_exponent) & abs(old$h_exponent-.2)<1e-9,]
    stopifnot(nrow(old)>=1)
    for(f in c("quadratic","sigma2_hat","trace_A","trace_A2","feasible_projected","ee_trace","bootstrap_pvalue"))near(z[[f]],old[[f]][1])
  }
  cat("PASS: serial/parallel identity and old baseline kernel results reproduced on paired data.\n")
}
cat("PASS: exact fourth-trace expansion, effective dimensions, Gaussian skewness, E&E statistic, bootstrap ranks, and positive-rescaling invariance against direct dense/eigenvalue calculations.\n")
