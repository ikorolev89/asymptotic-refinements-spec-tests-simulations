script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
base <- dirname(script); args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args)==1)
tag <- args[1]; root <- file.path(base,"results",tag); out <- file.path(base,"tables",tag)
manifest <- readRDS(file.path(root,"manifest.rds")); a <- manifest$scientific
stopifnot(!is.null(manifest$completed_at), identical(unname(manifest$source_md5),
  unname(tools::md5sum(file.path(root,names(manifest$source_md5))))))
rows <- read.csv(file.path(out,"replications.csv")); times <- read.csv(file.path(out,"runtime.csv"))
rows$k_exponent <- a$k_exponents[match(round(rows$k_exponent,12),round(a$k_exponents,12))]
rows$h_exponent <- a$h_exponents[match(round(rows$h_exponent,12),round(a$h_exponents,12))]
keys <- c("design","rho","n","k_exponent","q_exponent","k","q","d","test","h_exponent","bandwidth")
key <- function(z,fields=keys) do.call(paste,c(z[fields],sep="|"))
expected <- if(a$mode=="univariate") length(a$n_values)*a$M*length(a$k_exponents)*length(a$q_exponents)*
  (1+length(a$rho_values))*(2+length(a$h_exponents)) else length(a$n_values)*length(a$k_exponents)*length(a$q_exponents)*
  2*(a$M_reference+a$M*(1+2*length(a$deltas)))
stopifnot(nrow(rows)==expected,!anyDuplicated(rows[c("split",keys,"replication","alternative","delta")]),
  max(rows$previous_max_error,na.rm=TRUE)<1e-8,all(is.na(rows$ee_trace[rows$test=="hw"])),
  all(is.finite(rows$ee_trace[rows$test!="hw"])),all(is.finite(rows$feasible_projected)))
methods <- c("known_conventional","known_mean","known_projected","feasible_conventional","feasible_mean",
  "feasible_projected","ee_uncorrected","ee_trace","fixed_bootstrap")
evaluation <- rows[rows$split=="evaluation",]; reference <- rows[rows$split=="reference",]
if(nrow(reference)) stopifnot(!any(unique(reference$data_seed)%in%unique(evaluation$data_seed)))
egroups <- split(evaluation,key(evaluation)); rgroups <- if(nrow(reference)) split(reference,key(reference)) else list()
rates <- paired <- cutoffs <- diagnostics <- list()
score <- function(z,m) if(m=="fixed_bootstrap")1-z$bootstrap_pvalue else z[[m]]
for(id in names(egroups)) {
  ev<-egroups[[id]]; meta<-ev[1,keys]; mm<-if(meta$test=="hw")setdiff(methods,c("ee_uncorrected","ee_trace")) else methods
  rules<-list(); ref<-rgroups[[id]]
  if(!is.null(ref)) for(m in mm) {
    sc<-score(ref,m);cv<-as.numeric(quantile(sc,1-a$alpha,type=1));above<-mean(sc>cv);at<-mean(sc==cv)
    w<-(a$alpha-above)/at;stopifnot(nrow(ref)==a$M_reference,at>0,w>=-1e-9,w<=1+1e-9)
    w<-min(1,max(0,w));rules[[m]]<-c(cv=cv,w=w)
    cutoffs[[length(cutoffs)+1L]]<-cbind(meta,data.frame(method=m,M_reference=nrow(ref),cutoff=cv,boundary_weight=w))
  }
  for(z in split(ev,paste(ev$alternative,ev$delta))) {
    stopifnot(nrow(z)==a$M);smeta<-cbind(meta,z[1,c("alternative","delta")]);decisions<-list()
    for(m in mm) {
      sc<-score(z,m);stopifnot(all(is.finite(sc)))
      decisions[[m]]<-list(nominal=as.numeric(if(m=="fixed_bootstrap") z$bootstrap_pvalue<=a$alpha else sc>qnorm(1-a$alpha)))
      if(length(rules)) decisions[[m]]$size_adjusted<-as.numeric(sc>rules[[m]]["cv"])+rules[[m]]["w"]*(sc==rules[[m]]["cv"])
      dist<-c(mean_stat=NA,variance_stat=NA,variance_mcse=NA,sd_stat=NA,q05=NA,q50=NA,q95=NA,q99=NA,
        skewness=NA,rmse_to_oracle=NA,target_variance=NA)
      if(m!="fixed_bootstrap") {
        v<-z[[m]];centered<-v-mean(v)
        target<-if(z$alternative[1]!="null")NA_real_ else switch(m,
          known_projected=1,known_mean=mean(z$projection_variance_ratio),
          feasible_projected=mean(z$gaussian_feasible_variance),
          feasible_mean=mean(z$projection_variance_ratio*z$gaussian_feasible_variance),NA_real_)
        dist<-c(mean_stat=mean(v),variance_stat=var(v),variance_mcse=sd(centered^2)/sqrt(nrow(z)),sd_stat=sd(v),
          setNames(as.numeric(quantile(v,c(.05,.5,.95,.99),type=8)),c("q05","q50","q95","q99")),
          skewness=mean(centered^3)/mean(centered^2)^1.5,rmse_to_oracle=sqrt(mean((v-z$known_projected)^2)),target_variance=target)
      }
      for(rule in names(decisions[[m]])) {
        d<-decisions[[m]][[rule]];p<-mean(d);N<-length(d);se<-sd(d)/sqrt(N);zz<-qnorm(.975)
        if(rule=="nominal") { center<-(p+zz^2/(2*N))/(1+zz^2/N);half<-zz*sqrt(p*(1-p)/N+zz^2/(4*N^2))/(1+zz^2/N);lo<-center-half;hi<-center+half }
        else {lo<-max(0,p-zz*se);hi<-min(1,p+zz*se)}
        rates[[length(rates)+1L]]<-cbind(smeta,data.frame(method=m,rule=rule,M=N,rejection_rate=p,mcse=se,ci_low=lo,ci_high=hi),as.data.frame(as.list(dist)))
      }
    }
    pairs<-list(c("feasible_mean","feasible_projected"),c("feasible_projected","known_projected"),c("fixed_bootstrap","feasible_projected"))
    if(meta$test!="hw")pairs<-c(pairs,list(c("ee_trace","feasible_projected"),c("ee_trace","feasible_mean")))
    for(pair in pairs)for(rule in names(decisions[[pair[1]]])) {
      delta<-decisions[[pair[1]]][[rule]]-decisions[[pair[2]]][[rule]]
      paired[[length(paired)+1L]]<-cbind(smeta,data.frame(rule=rule,first=pair[1],second=pair[2],difference=mean(delta),paired_mcse=sd(delta)/sqrt(length(delta))))
    }
    if(z$alternative[1]=="null") {
      dz<-meta
      for(f in c("trace_H","trace_H2","trace_A","trace_A2","trace_PH","projection_variance_ratio","diagonal_fraction",
        "overlap_a","overlap_b","max_null_leverage","kernel_pair_effective_count","kernel_max_pair_energy",
        "kernel_max_row_energy","kernel_operator_bound_ratio","ee_scale_relative_to_homoskedastic","gaussian_feasible_variance"))
        dz[[paste0("mean_",f)]]<-if(any(is.finite(z[[f]])))mean(z[[f]],na.rm=TRUE) else NA_real_
      diagnostics[[length(diagnostics)+1L]]<-dz
    }
  }
}
rates<-do.call(rbind,rates);paired<-do.call(rbind,paired);diagnostics<-do.call(rbind,diagnostics)
runtime<-aggregate(cbind(kernel_sec,total_sec)~split+n,times,mean)
for(obj in c("rates","paired","diagnostics","runtime"))write.csv(get(obj),file.path(out,paste0(if(obj=="runtime")"runtime_summary" else obj,".csv")),row.names=FALSE)
if(length(cutoffs))write.csv(do.call(rbind,cutoffs),file.path(out,"cutoffs.csv"),row.names=FALSE)

method_labels<-c(known_conventional="Known variance: conventional",known_mean="Known variance: mean only",known_projected="Oracle",
  feasible_conventional="Conventional",feasible_mean="Mean only",feasible_projected="Projected",ee_uncorrected="E&E without FSC",ee_trace="E&E",fixed_bootstrap="Fast bootstrap")
plot_methods<-c("ee_trace","feasible_mean","feasible_projected","known_projected","fixed_bootstrap")
colors<-c(ee_trace="#0072B2",feasible_mean="#A35DA8",feasible_projected="#D55E00",known_projected="#333333",fixed_bootstrap="#009E73")
design_id<-function(z)paste(z$design,z$rho)
design_title<-function(z)if(z$design[1]=="additive")"Multivariate additive" else if(z$design[1]=="polynomial")"Polynomial null" else sprintf("Fourier null, rho = %.1f",z$rho[1])
start_plot<-function(file,nr,nc) {
  png(file.path(out,file),width=1700,height=450*nr+170,res=150)
  layout(rbind(matrix(seq_len(nr*nc),nrow=nr,byrow=TRUE),rep(nr*nc+1,nc)),heights=c(rep(1,nr),.18))
  par(mar=c(3.6,3.7,2.7,.8),oma=c(.3,0,3,0),mgp=c(2.2,.7,0))
}
finish_plot<-function(title,mm) {
  mtext(title,outer=TRUE,line=1.1,cex=1.08);par(mar=c(0,0,0,0));plot.new()
  legend("center",legend=method_labels[mm],col=colors[mm],lty=1,lwd=2,pch=16,horiz=TRUE,bty="n",cex=.9);dev.off()
}
plot_rates<-function(z,mm,title,power=FALSE) {
  stopifnot(nrow(z)==length(a$n_values)*length(mm))
  plot(range(a$n_values),c(0,if(power)100 else 100*max(.10,z$rejection_rate+.015)),type="n",log="x",xaxt="n",
    xlab="Sample size n",ylab="Rejection rate (%)",main=title,cex.main=.9)
  axis(1,at=a$n_values,labels=a$n_values);abline(h=5,lty=3,col="#888888")
  for(m in mm) {d<-z[z$method==m,];d<-d[order(d$n),];lines(d$n,100*d$rejection_rate,type="b",col=colors[m],lwd=2,pch=16)}
}
plots<-density_plots<-power_plots<-character()
for(did in unique(design_id(rates))) {
  rr<-rates[design_id(rates)==did,];slug<-gsub("[^A-Za-z0-9]","_",did)
  for(test in c("hw","sl")) {
    mm<-if(test=="hw")setdiff(plot_methods,"ee_trace") else plot_methods
    file<-paste0(slug,"_",test,"_size.png");plots<-c(plots,file);start_plot(file,length(a$k_exponents),length(a$q_exponents))
    for(kp in a$k_exponents)for(qp in a$q_exponents) {
      z<-rr[rr$test==test & rr$alternative=="null" & rr$rule=="nominal" & rr$k_exponent==kp & rr$q_exponent==qp & rr$method%in%mm,]
      plot_rates(z,mm,sprintf("k exponent %.3f; q exponent %.2f",kp,qp))
    }
    finish_plot(paste(design_title(rr),if(test=="hw")"- Hong-White" else "- Sun-Li"),mm)
  }
  if(any(rr$test=="kernel"))for(kp in a$k_exponents) {
    file<-sprintf("%s_kernel_k%03d.png",slug,round(1000*kp));plots<-c(plots,file);start_plot(file,length(a$h_exponents),length(a$q_exponents))
    for(hp in a$h_exponents)for(qp in a$q_exponents) {
      z<-rr[rr$test=="kernel" & rr$rule=="nominal" & rr$k_exponent==kp & rr$q_exponent==qp & rr$h_exponent==hp & rr$method%in%plot_methods,]
      plot_rates(z,plot_methods,sprintf("h = 0.1 n^(-1/%d); q exponent %.2f",round(1/hp),qp))
    }
    finish_plot(sprintf("%s - kernel - q indexed by k = round(n^%.3f log n)",design_title(rr),kp),plot_methods)
  }
  # Paired distributions at the largest n,k,q; the bootstrap shares the projected statistic.
  zz<-evaluation[design_id(evaluation)==did & evaluation$n==max(a$n_values) & evaluation$k==max(evaluation$k) &
    evaluation$q_exponent==max(a$q_exponents) & evaluation$alternative=="null",]
  groups<-split(zz,paste(zz$test,zz$h_exponent));groups<-groups[!grepl("^hw",names(groups))]
  file<-paste0(slug,"_distributions.png");density_plots<-c(density_plots,file)
  start_plot(file,if(length(groups)>1)2 else 1,if(length(groups)>1)2 else 1)
  dm<-setdiff(plot_methods,"fixed_bootstrap")
  for(z in groups) {
    den<-lapply(dm,function(m)density(z[[m]],bw=.22,n=512,from=-3.5,to=5));names(den)<-dm
    title<-if(z$test[1]=="sl")"Sun-Li" else sprintf("Kernel: h = 0.1 n^(-1/%d)",round(1/z$h_exponent[1]))
    plot(c(-3.5,5),c(0,max(vapply(den,function(d)max(d$y),numeric(1)),.4)),type="n",xlab="Statistic",ylab="Density",main=title)
    curve(dnorm(x),add=TRUE,col="#999999",lty=3);abline(v=qnorm(.95),lty=3,col="#bbbbbb")
    for(m in dm)lines(den[[m]],col=colors[m],lwd=2)
  }
  finish_plot(sprintf("%s - n=%d, k=%d, q=%d",design_title(rr),zz$n[1],zz$k[1],zz$q[1]),dm)
}
if(a$mode=="additive")for(alt in c("dense","sparse"))for(delta in a$deltas)for(rule in c("nominal","size_adjusted")) {
  file<-sprintf("sl_%s_delta%02d_%s.png",alt,round(100*delta),rule);power_plots<-c(power_plots,file)
  start_plot(file,length(a$k_exponents),length(a$q_exponents))
  for(kp in a$k_exponents)for(qp in a$q_exponents) {
    z<-rates[rates$test=="sl" & rates$alternative==alt & rates$delta==delta & rates$rule==rule &
      rates$k_exponent==kp & rates$q_exponent==qp & rates$method%in%plot_methods,]
    plot_rates(z,plot_methods,sprintf("k exponent %.3f; q exponent %.2f",kp,qp),TRUE)
  }
  finish_plot(sprintf("Sun-Li - %s GAM, delta %.1f - %s power",alt,delta,rule),plot_methods)
}

html_table<-function(d)paste0('<div class="scroll"><table><thead><tr>',paste0('<th>',names(d),'</th>',collapse=''),
  '</tr></thead><tbody>',paste(apply(d,1,function(r)paste0('<tr>',paste0('<td>',r,'</td>',collapse=''),'</tr>')),collapse='\n'),'</tbody></table></div>')
wide<-function(z,mm=c("feasible_conventional",plot_methods)) {
  fields<-c(keys,"alternative","delta","rule");d<-unique(z[fields]);id<-function(x)key(x,fields)
  for(m in mm) {r<-z[z$method==m,];v<-r$rejection_rate[match(id(d),id(r))];d[[method_labels[m]]]<-ifelse(is.na(v),"—",sprintf("%.1f",100*v))}
  d$h_exponent<-ifelse(is.na(d$h_exponent),"—",paste0("1/",round(1/d$h_exponent)))
  d$bandwidth<-ifelse(is.na(d$bandwidth),"—",sprintf("%.4f",d$bandwidth));d$rho<-ifelse(is.na(d$rho),"—",d$rho)
  d$k_exponent<-signif(d$k_exponent,4);d
}
largest<-rates[rates$n==max(a$n_values) & rates$k==max(rates$k) & rates$q_exponent==max(a$q_exponents) & rates$alternative=="null" & rates$rule=="nominal",]
summary_fields<-c("design","rho","test","h_exponent","k","q","method","mean_stat","variance_stat","target_variance","q95","rejection_rate","rmse_to_oracle")
distribution_table<-largest[largest$method%in%c("ee_trace","feasible_mean","feasible_projected","known_projected"),summary_fields]
write.csv(distribution_table,file.path(out,"largest_dimension_distributions.csv"),row.names=FALSE)
dt<-distribution_table;dt$method<-method_labels[dt$method];dt$h_exponent<-ifelse(is.na(dt$h_exponent),"—",paste0("1/",round(1/dt$h_exponent)))
dt$rho<-ifelse(is.na(dt$rho),"—",dt$rho)
for(f in c("mean_stat","variance_stat","target_variance","q95","rmse_to_oracle"))dt[[f]]<-ifelse(is.na(dt[[f]]),"—",sprintf("%.3f",dt[[f]]))
dt$rejection_rate<-sprintf("%.1f",100*dt$rejection_rate)
dg<-diagnostics[diagnostics$n==max(a$n_values) & diagnostics$k==max(diagnostics$k) & diagnostics$q==max(diagnostics$q),
  c("design","rho","test","h_exponent","k","q","mean_projection_variance_ratio","mean_diagonal_fraction",
    "mean_trace_PH","mean_ee_scale_relative_to_homoskedastic","mean_kernel_pair_effective_count","mean_kernel_max_row_energy")]
for(f in names(dg)[7:ncol(dg)])dg[[f]]<-ifelse(is.na(dg[[f]]),"—",sprintf("%.4f",dg[[f]]))
dg$rho<-ifelse(is.na(dg$rho),"—",dg$rho);dg$h_exponent<-ifelse(is.na(dg$h_exponent),"—",paste0("1/",round(1/dg$h_exponent)))
images<-function(files)paste0('<img src="',files,'" alt="Simulation comparison">')
title<-if(a$mode=="univariate")"E&E and Gaussian kernels with growing null dimension" else "E&E in the multivariate additive series design"
text<-c('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',paste0('<title>',title,'</title>'),
  '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1350px;margin:40px auto;padding:0 22px;color:#182333}h2{margin-top:36px}img{width:100%;height:auto}table{border-collapse:collapse;font-size:12px;width:100%;margin:18px 0}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf2f6}.scroll{overflow-x:auto}a{color:#0768a8}summary{cursor:pointer;font-weight:600}details{margin:18px 0}pre{overflow-x:auto}</style></head><body>',
  paste0('<h1>',title,'</h1>'),
  sprintf('<p>Each cell has %d evaluation replications; the fast bootstrap uses %d Rademacher draws. The grid is n = %s, k = round(n<sup>α</sup> log n) with α = 1/3 or 0.4, and q = round(k<sup>γ</sup>) with γ = 1/4 or 1/2. Simulated samples and series bootstrap decisions are paired exactly with the earlier larger-k experiments.</p>',a$M,a$B,paste(a$n_values,collapse=', ')),
  if(a$mode=="univariate")c('<p>X is uniform on [0,1], Y=1+ε, with independent standard normal errors. Null models are polynomials of degree q−1, or Fourier mixtures √ρ φ_j(X)+√(1−ρ)ψ_j(X) with ρ=1,0.5,0 and an intercept. The high-frequency ψ terms lie beyond the largest series test span. These experiments evaluate size only.</p>',
    '<p>Kernel distances use Z=2X−1, so the covariate support has width two, as in the paper’s uniform [0,2] design. We use exact raw Gaussian weights φ((Z_i−Z_j)/h), zero diagonal, and h=0.1 n<sup>−1/5</sup>, 0.1 n<sup>−1/6</sup>, or 0.1 n<sup>−1/7</sup>. The latter powers give larger bandwidths at a given n. There is no kernel approximation, truncation, row normalization, or multivariate product kernel.</p>',
    '<p>For kernel rows, k only indexes the null-dimension path and the shared Fourier-null construction; it is not a kernel tuning parameter. Identical q/null models can therefore produce duplicate kernel rows across k paths. The parameter ρ controls overlap with the Fourier series space; it does not prescribe overlap with the kernel matrix. Actual kernel projection effects are measured by the matrix diagnostics.</p>') else c(
    '<p>The covariates are independent uniform [−1,1], d=q−1. The linear null is 1+√(3/d)Σ_j X_j. Test series are fully additive Fourier expansions with exactly k columns including the intercept. Dense and sparse alternatives are respectively √(2/d)Σ_j cos(πX_j) and √2 cos(πX_1), with δ=0.1 or 0.2. Both signals have unit population variance and lie exactly in the test span. Errors are independent standard normal.</p>',
    sprintf('<p>There are also %d independent null reference replications per cell for size-adjusted power. No multivariate kernel was added.</p>',a$M_reference)),
  '<h2>Statistics</h2><p>Let e be the OLS residuals, P the null projection, A=(I−P)H(I−P), and Q=e′He. All scalar-variance methods use σ̂²=e′e/(n−q). Conventional: [Q/σ̂²−tr(H)]/√[2tr(H²)]. Mean only: [Q/σ̂²−tr(A)]/√[2tr(H²)]. Projected: [Q/σ̂²−tr(A)]/√[2tr(A²)]. Oracle replaces σ̂² by the true σ²=1 in the projected statistic.</p>',
  '<p>E&E is Q/√[2Σ_ij h_ij² e_i²e_j²] + tr(PH)/√[2tr(H²)], using raw residuals and their general trace correction. It is applied to zero-diagonal Sun–Li and kernel matrices. Hong–White receives the mean-only comparator but no statistic labeled published E&E. The fast bootstrap uses the projected matrix and fixed scalar variance, without re-estimation. Source: <a href="https://www.sciencedirect.com/science/article/pii/S0304407699000482">Ellison and Ellison (2000), Proposition 1 and Remark 2</a>.</p>',
  '<p>Under the Gaussian null, the oracle conditional mean and variance are exactly zero and one. The known-variance mean-only conditional variance is tr(A²)/tr(H²). With RSS/(n−q), projected conditional variance is [n−q−tr(A)²/tr(A²)]/(n−q+2); the mean-only version multiplies this by tr(A²)/tr(H²). The target-variance column averages these exact conditional formulas over covariate draws. These are not exact formulas for E&E’s random-denominator statistic.</p>',
  '<h2>Largest-dimension comparison</h2><p>n=1600, k=141, q=12. Rejection rates are percentages at the nominal 5% level. An empirical 95th percentile above 1.645 indicates an upper tail beyond the normal critical value.</p>',
  html_table(dt),'<h2>Distribution plots</h2><p>Common density bandwidth 0.22; displayed range −3.5 to 5. The gray dotted curve is standard normal. Tables use every observation, including values outside the displayed range.</p>',images(density_plots),
  '<h2>Projection and denominator diagnostics</h2>',html_table(dg),
  '<h2>Size across sample sizes</h2>',images(plots),
  '<details><summary>All nominal-level null rejection rates (%)</summary>',html_table(wide(rates[rates$alternative=="null" & rates$rule=="nominal",])), '</details>',
  if(a$mode=="additive")c('<h2>Multivariate power</h2><p>Size-adjusted power uses independent reference cutoffs. Fractional rejection at cutoff ties achieves exactly 5% rejection in the reference sample; evaluation rates average over this boundary randomization. Adjusted Monte Carlo errors condition on the estimated reference cutoff and exclude cutoff-estimation uncertainty.</p>',
    '<details open><summary>Sun–Li power at n=1600, δ=0.1: nominal and size-adjusted (%)</summary>',html_table(wide(rates[rates$n==1600 & rates$test=="sl" & rates$delta==.1,])), '</details>',
    '<details><summary>All Sun–Li power plots</summary>',images(power_plots),'</details>'),
  '<h2>Validation and timing</h2>',
  sprintf('<p>All %d samples and %d observations completed without exclusions in %.1f seconds. Source hashes, expected counts, eligibility, finite statistics, and reproduction of the earlier series results were checked; the maximum discrepancy from those results is %.3g. Direct dense-matrix checks independently verify E&E’s denominator and trace correction, projected moments, bootstrap ranks, positive-rescaling invariance, and serial/parallel reproducibility.</p>',nrow(times),nrow(rows),manifest$last_session_sec,max(rows$previous_max_error,na.rm=TRUE)),
  sprintf('<p>At a true 5%% rejection probability, Monte Carlo standard error is about %.2f percentage points. Wilson intervals and paired comparison errors are provided in the CSV files. Empirical variance errors use the sample variance of squared centered statistics.</p>',100*sqrt(.05*.95/a$M)),
  '<p>Mean elapsed seconds per paired sample; series bootstrap decisions are reused, and the kernel timing includes matrix construction, all null regressions and bootstrap calculations:</p>',html_table(transform(runtime,kernel_sec=round(kernel_sec,4),total_sec=round(total_sec,4))),
  '<p><a href="rates.csv">Rates, moments, quantiles and uncertainty</a> · <a href="paired.csv">Paired comparisons</a> · <a href="diagnostics.csv">Matrix diagnostics</a> · <a href="largest_dimension_distributions.csv">Largest-dimension distributions</a> · <a href="replications.csv">All replications</a></p>',
  sprintf('<details><summary>Reproduce or resume</summary><pre>env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/run_ee_growing_kernel.R %s output_name=%s\nRscript --vanilla Simulations/2026/make_ee_growing_kernel_output.R %s</pre></details>',
    paste(vapply(names(a),function(nm)paste0(nm,'=',if(is.character(a[[nm]]))a[[nm]] else paste(sprintf('%.17g',a[[nm]]),collapse=',')),character(1)),collapse=' '),tag,tag),
  '</body></html>')
writeLines(text,file.path(out,"report.html"))
stopifnot(all(file.copy(c(script,file.path(base,"check_ee_growing_kernel.R")),root,overwrite=TRUE)))
cat(sprintf('Verified %d observations; %d rate/moment rows. Report: %s\n',nrow(rows),nrow(rates),normalizePath(file.path(out,'report.html'))))
print(distribution_table,row.names=FALSE);print(runtime,row.names=FALSE)
