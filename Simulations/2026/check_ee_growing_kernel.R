script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script); source(file.path(base, "run_ee_growing_kernel.R"))
near <- function(x, y) stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-9)))
set.seed(9813); n <- 73L; k <- 19L; q <- 6L
x <- runif(n); U <- gs_basis(x, k)
E <- matrix(sample(c(-1,1), n*399L, TRUE), n)
sc <- data.frame(alternative = c("null", "dense"), delta = c(0,.2))
Y <- cbind(1+rnorm(n), 1+rnorm(n)+.2*sqrt(2)*cos(2*pi*x))
Gs <- list(polynomial = ns_polynomials(x, q), fourier = co_null_basis(co_fourier(x, 2:q),
  co_fourier(x, k+seq_len(q-1)), .5), additive = ad_qr(cbind(1, matrix(runif(n*(q-1),-1,1),n))))
for (name in names(Gs)) {
  G <- Gs[[name]]; R <- diag(n)-tcrossprod(G); e <- R %*% Y
  meta <- data.frame(split="evaluation",design=name,rho=NA_real_,n=n,replication=1L,data_seed=9813L,
    k_exponent=.4,q_exponent=.5,k=k,q=q,d=q-1,B=399L)
  S <- tcrossprod(U); hs <- list(hw=S,sl=S-diag(diag(S)))
  old <- list()
  for (test in names(hs)) {
    H <- hs[[test]]; A <- R %*% H %*% R; Q <- colSums(e*(H %*% e)); sig2 <- colSums(e^2)/(n-q)
    trH <- sum(diag(H)); trH2 <- sum(H^2); trA <- sum(diag(A)); trA2 <- sum(A^2)
    qb <- colSums(E*(A %*% E))
    old[[test]] <- data.frame(sc,replication=1L,test=test,quadratic=Q,sigma2_hat=sig2,
      known_conventional=(Q-trH)/sqrt(2*trH2),known_projected=(Q-trA)/sqrt(2*trA2),
      feasible_conventional=(Q/sig2-trH)/sqrt(2*trH2),feasible_projected=(Q/sig2-trA)/sqrt(2*trA2),
      trace_A=trA,trace_A2=trA2,bootstrap_pvalue=vapply(Q/sig2,function(v)(1+sum(qb>=v))/400,numeric(1)))
  }
  z <- ek_series(U,G,Y,meta,sc,do.call(rbind,old))
  for (test in names(hs)) {
    H <- hs[[test]]; A <- R %*% H %*% R
    r <- z[z$test==test,]
    near(r$known_mean,(colSums(e*(H%*%e))-sum(diag(A)))/sqrt(2*sum(H^2)))
    if(test=='sl') for(j in 1:2) {
      scale<-sqrt(2*sum((diag(e[,j])%*%H%*%diag(e[,j]))^2))
      near(r$ee_scale[j],scale)
      near(r$ee_trace[j],crossprod(e[,j],H%*%e[,j])/scale+sum(diag(tcrossprod(G)%*%H))/sqrt(2*sum(H^2)))
    }
  }
  for(hp in c(1/5,1/6,1/7)) {
    h<-.1*n^(-hp); H<-dnorm(outer(2*x-1,2*x-1,'-')/h);diag(H)<-0
    A<-R%*%H%*%R; m<-meta;m$test<-'kernel';m$h_exponent<-hp;m$bandwidth<-h
    z<-ek_kernel(H,E,H%*%E,G,Y,m,sc)
    near(z$trace_A,sum(diag(A))+rep(0,2));near(z$trace_A2,sum(A^2)+rep(0,2))
    near(z$diagonal_fraction,rep(sum(diag(A)^2)/sum(A^2),2))
    qb<-colSums(E*(A%*%E))
    for(j in 1:2) {
      Q<-as.numeric(crossprod(e[,j],H%*%e[,j]));sig2<-sum(e[,j]^2)/(n-q)
      scale<-sqrt(2*sum((diag(e[,j])%*%H%*%diag(e[,j]))^2))
      near(z$quadratic[j],Q);near(z$ee_scale[j],scale)
      near(z$ee_trace[j],Q/scale+sum(diag(tcrossprod(G)%*%H))/sqrt(2*sum(H^2)))
      near(z$bootstrap_pvalue[j],(1+sum(qb>=Q/sig2))/400)
    }
    scaled<-ek_kernel(3.7*H,E,3.7*H%*%E,G,Y,m,sc)
    for(f in c('known_mean','feasible_mean','known_projected','feasible_projected','ee_trace','bootstrap_pvalue')) near(z[[f]],scaled[[f]])
  }
}
a<-ek_defaults()
for(mode in c('univariate','additive')) {
  a$mode<-mode
  serial<-lapply(1:2,function(i)ek_replication(100L,i,'evaluation',a)$rows)
  par<-parallel::mclapply(1:2,function(i)ek_replication(100L,i,'evaluation',a)$rows,mc.cores=2,mc.set.seed=FALSE)
  stopifnot(identical(serial,par))
  for(z in serial) {
    stopifnot(nrow(z)==if(mode=='univariate')80L else 40L,max(z$previous_max_error,na.rm=TRUE)<1e-8)
    stopifnot(all(is.na(z$ee_trace[z$test=='hw'])),all(is.finite(z$ee_trace[z$test!='hw'])))
  }
}
a$mode<-'additive';z<-ek_replication(100L,1L,'reference',a)$rows
stopifnot(nrow(z)==8L,all(z$alternative=='null'))
cat('PASS: dense E&E denominator and trace FSC, series and kernel projected moments, kernel bootstrap ranks, positive-rescaling invariance, serial/parallel reproducibility, and agreement with prior evaluation/reference samples.\n')
