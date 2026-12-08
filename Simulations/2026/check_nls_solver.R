# Prepared checks: execute explicitly before any revised production run.
arg <- grep("^--file=", commandArgs(), value=TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", arg[[1]])))
source(file.path(script_dir, "run_conference_bootstrap.R"))
near <- function(x,y,tol=1e-7)stopifnot(isTRUE(all.equal(unname(x),unname(y),tolerance=tol,check.attributes=FALSE)))
check_fit <- function(fit,Y,X,J) {
  stopifnot(fit$converged,all(is.finite(fit$residuals)),
    fit$nls_solver==nls_solver_spec()$version)
  d <- fit$nls_diagnostics
  near(fit$objective,min(d$objective[d$valid]),1e-12)
  near(fit$fitted,exp(as.vector(build_W(X,J)%*%fit$theta_hat)))
  near(sum(fit$residuals^2),fit$objective,1e-12)
  P <- diag(length(Y))-fit$M_F_hat
  near(P,t(P));near(P%*%P,P);near(sum(diag(P)),J+1)
  near(crossprod(fit$G_hat),diag(J+1))
}
set.seed(20261007)
X <- runif(80,0,2);Y <- exp(-.75+2*X-X^2)+rnorm(80)
basis <- build_nls_basis(X,3L);rng <- .Random.seed
fit <- fit_nls_model(Y,X,3L,basis=basis)
stopifnot(identical(.Random.seed,rng),identical(fit$nls_basis,basis))
check_fit(fit,Y,X,3L)
near(fit$G_hat%*%t(fit$G_hat),tcrossprod(qr.Q(qr(fit$F_hat))))
stopifnot(inherits(try(fit_nls_model(Y,rev(X),3L,basis=basis),silent=TRUE),"try-error"))
constant <- fit_nls_model(Y,X,0L)
check_fit(constant,Y,X,0L);near(constant$fitted,rep(mean(Y),length(Y)),1e-5)

# Recorded bootstrap responses from the 61 failure cases: no dependency on live
# office output or its subsequent progress. Keep the original-start information.
cases <- readRDS(file.path(script_dir,"nls_regression_cases","failed_draws_20261007.rds"))
stopifnot(length(cases)==61L)
for(key in names(cases)) {
  z <- cases[[key]];J <- length(z$original_theta)-1L
  b <- build_nls_basis(z$X,J)
  start <- as.vector(crossprod(b$Q,b$W%*%z$original_theta))
  fit <- fit_nls_model(z$Y,z$X,J,basis=b,start_phi=start)
  check_fit(fit,z$Y,z$X,J)
  reference <- z$optimizers$orthogonal_zero$value
  stopifnot(fit$objective<=reference+1e-6*(1+abs(reference)))
}

# A convergence code is not enough: compare against both previously observed
# solutions on the 16 unflagged draws with different local minima.
cases <- read.csv(file.path(script_dir,"nls_regression_cases","successful_fit_disagreements_20261007.csv"))
for(i in seq_len(nrow(cases))) {
  z <- cases[i,];set.seed(z$rep_seed)
  X <- runif(z$n,0,2)
  data <- generate_scenario_data(z$n,X,z$dgp,.3,TRUE,.5,"paper")
  if(z$design=="quadratic")data$Y <- exp(-.75+2*X-X^2)+data$eps+
    if(z$dgp=="h1").3*cos(2*pi*X) else 0
  original <- fit_nls_model_legacy(data$Y,X,z$J)
  stopifnot(original$converged)
  original$M_proj <- original$M_F_hat
  original <- adjust_fit_variance(original,"hc1")
  fitted <- data$Y-original$residuals
  V <- draw_bootstrap_multipliers(399L,z$n,"rademacher")
  Ystar <- fitted+V[z$draw,]*sqrt(original$Sigma_hat_vec)
  basis <- build_nls_basis(X,z$J)
  fit <- fit_nls_model(Ystar,X,z$J,basis=basis,start_phi=nls_bootstrap_start(fitted,basis))
  check_fit(fit,Ystar,X,z$J)
  target <- min(z$raw_objective,z$qr_tight_objective)
  stopifnot(fit$objective<=target+1e-6*(1+abs(target)))
}

# The projection and both bootstrap statistics use the same cached X basis.
a <- conference_defaults("smoke");a$B <- 19L
z <- conference_replication(400043L,100L,3L,"h0",a)
stopifnot(all(z$rows$fit_converged),all(is.finite(z$rows$pvalue)),
  nrow(z$nls_summary)==20L,z$runtime$optimizer_calls==sum(z$nls_summary$starts),
  all(z$rows$valid_draws[!startsWith(z$rows$method,"normal_")]==19L))
cat("PASS: basis/model equivalence, QR projection, objective selection, RNG preservation, cached basis validation, 61 reported failures, 16 unflagged local-minimum disagreements, shared bootstrap draws.\n")
