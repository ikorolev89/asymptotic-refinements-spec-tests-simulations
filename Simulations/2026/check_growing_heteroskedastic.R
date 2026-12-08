script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))
base<-dirname(script);source(file.path(base,'run_growing_heteroskedastic.R'))
near<-function(x,y,tol=1e-9)stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol)))
set.seed(613);n<-67L;k<-17L;q<-6L;x<-runif(n);U<-gs_basis(x,k)
Gs<-list(polynomial=ns_polynomials(x,q),fourier=co_null_basis(co_fourier(x,2:q),co_fourier(x,k+seq_len(q-1)),0))
E<-matrix(sample(c(-1,1),n*399,TRUE),n);sc<-data.frame(alternative=c('null','signal'),delta=c(0,.2))
for(G in Gs)for(strength in c(0,.5,1.5)) {
  v<-gh_variance(matrix(2*x-1,ncol=1),strength);eta<-rnorm(n)
  Y<-cbind(1+sqrt(v)*eta,1+sqrt(v)*eta+.2*cos(2*pi*x));R<-diag(n)-tcrossprod(G);e<-R%*%Y
  setup<-gh_series_setup(U,G);S<-tcrossprod(U);Hlist<-list(hw=S,sl=S-diag(diag(S)))
  H<-dnorm(outer(2*x-1,2*x-1,'-')/(.1*n^(-.2)));diag(H)<-0;Hlist$kernel<-H
  meta<-data.frame(n=n,q=q,B=399)
  zz<-rbind(gh_rows(setup,Y,v,E,meta,sc),gh_rows(gh_kernel_setup(H,G),Y,v,E,meta,sc,TRUE))
  for(test in names(Hlist)) {
    H<-Hlist[[test]];A<-R%*%H%*%R;ell<-diag(tcrossprod(G));c1<-n/(n-q)
    btrue<-sum(A^2*outer(v,v));mutrue<-sum(diag(A)*v)
    if(test!='kernel')for(w in list(v,e[,1]^2,e[,1]^2/(1-ell))) {
      mm<-gh_moments(setup$tests[[test]]$A,w)
      near(mm,c(sum(diag(A)*w),sum(A^2*outer(w,w)),sum(diag(A)^2*w^2)))
      raw<-setup$tests[[test]]$A;raw$square<-NULL;near(mm,gh_moments(raw,w))
    }
    for(j in 1:2)for(hc in c('hc0','hc1','hc2')) {
      row<-zz[zz$test==test & zz$alternative==sc$alternative[j] & zz$hc==hc,];stopifnot(nrow(row)==1)
      w<-switch(hc,hc0=e[,j]^2,hc1=c1*e[,j]^2,hc2=e[,j]^2/(1-ell))
      mu<-sum(diag(A)*w);bv<-sum(A^2*outer(w,w));Q<-as.numeric(crossprod(e[,j],H%*%e[,j]))
      near(row$quadratic,Q);near(row$oracle,(Q-mutrue)/sqrt(2*btrue))
      near(row$projected,(Q-mu)/sqrt(2*bv));near(row$feasible_half_variance,bv)
      near(row$conventional,(Q-sum(diag(H)*w))/sqrt(2*sum(H^2*outer(w,w))))
      near(row$mean_only,(Q-mu)/sqrt(2*sum(H^2*outer(w,w))))
      Z<-sqrt(w)*E;qb<-colSums(Z*(A%*%Z));near(row$bootstrap_pvalue,(1+sum(qb>=Q))/400)
      conditional_e2<-diag(R%*%diag(v)%*%R)
      expected<-switch(hc,hc0=conditional_e2,hc1=c1*conditional_e2,hc2=conditional_e2/(1-ell))
      near(row$expected_center_error,sum(diag(A)*(expected-v))/sqrt(2*btrue))
      if(test!='hw')near(row$ee_published,Q/sqrt(2*sum(H^2*outer(e[,j]^2,e[,j]^2)))+
        sum(diag(tcrossprod(G)%*%H))/sqrt(2*sum(H^2)))
      else stopifnot(is.na(row$ee_published))
    }
  }
  raw<-gh_rows(gh_kernel_setup(Hlist$kernel,G),Y,v,E,meta,sc,TRUE)
  scaled<-gh_rows(gh_kernel_setup(2.7*Hlist$kernel,G),Y,v,E,meta,sc,TRUE)
  for(f in c('oracle','projected','mean_only','conventional','ee_published','bootstrap_pvalue'))near(raw[[f]],scaled[[f]])
}
# Exhaust all Rademacher sign vectors to check the actual fixed-bootstrap variance.
N<-6;A<-matrix(rnorm(N*N),N);A<-(A+t(A))/2;v<-exp(seq(-1,1,length.out=N))
signs<-t(as.matrix(expand.grid(rep(list(c(-1,1)),N))));Z<-sqrt(v)*signs;qb<-colSums(Z*(A%*%Z))
near(mean(qb),sum(diag(A)*v));near(mean((qb-mean(qb))^2),2*(sum(A^2*outer(v,v))-sum(diag(A)^2*v^2)))
# Analytic population normalization for the univariate exponential variance.
for(s in c(.5,1.5))near(integrate(function(x)gh_variance(matrix(x,ncol=1),s)/2,-1,1)$value,1)
# Independent check via the lower-tail Irwin--Hall CDF of the uniform sum.
for(d in sort(unique(gh_dimensions(gh_defaults())$d))) for(s in c(.5,1.5)) {
  tail_prob <- function(z) {
    x <- (d - sqrt(d) * z) / 2
    vapply(x, function(t) {
      j <- 0:floor(t)
      2 * sum((-1)^j * choose(d,j) * (t-j)^d) / factorial(d)
    }, numeric(1))
  }
  normalizer <- 1 + integrate(function(z) s*sinh(s*z)*tail_prob(z), 0, 1, rel.tol=1e-11)$value
  near(gh_variance_normalizer(d,s), normalizer)
  x <- matrix(rep(c(-1,-.1,0,.1,1), d), ncol=d)
  v <- gh_variance(x,s)
  near(v, exp(s*pmin(1,pmax(-1,rowSums(x)/sqrt(d))))/normalizer)
  near(max(v)/min(v), exp(2*s))
}
a<-gh_defaults();a$B<-39L;a$n_values<-100L
for(mode in c('univariate','additive')) {
  a$mode<-mode
  serial<-lapply(1:2,function(i)gh_replication(100L,i,a)$rows)
  parallel<-parallel::mclapply(1:2,function(i)gh_replication(100L,i,a)$rows,mc.cores=2,mc.set.seed=FALSE)
  stopifnot(identical(serial,parallel),nrow(serial[[1]])==if(mode=='univariate')84L else 180L)
}
cat('PASS: independent dense weighted traces and quadratic forms, all HC conventions, bootstrap ranks, published E&E formula, exact conditional variance-estimator bias, rescaling invariance, exhaustive Rademacher variance, population variance normalization, serial/parallel reproducibility.\n')
