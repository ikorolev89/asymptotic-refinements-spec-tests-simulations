script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]));base<-dirname(script)
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1);tag<-args[1]
root<-file.path(base,'results',tag);out<-file.path(base,'tables',tag)
manifest<-readRDS(file.path(root,'manifest.rds'));a<-manifest$scientific
stopifnot(!is.null(manifest$completed_at),identical(unname(manifest$source_md5),unname(tools::md5sum(file.path(root,names(manifest$source_md5))))))
rows<-read.csv(file.path(out,'replications.csv'));runtime<-read.csv(file.path(out,'runtime.csv'))
expected<-a$M*length(a$n_values)*if(a$mode=='univariate')84 else 180
keys<-c('design','rho','n','path','k_exponent','q_exponent','k','q','d','strength','bandwidth','test','hc','alternative','delta')
key<-function(z,fields=keys)do.call(paste,c(z[fields],sep='|'))
stopifnot(nrow(rows)==expected,!anyDuplicated(rows[c(keys,'replication')]),all(is.finite(rows$projected)),
  all(rows$bootstrap_pvalue>0 & rows$bootstrap_pvalue<=1),all(is.na(rows$ee_published[rows$test=='hw'])))
groups<-split(seq_len(nrow(rows)),key(rows));rates<-diagnostics<-paired<-list()
methods<-c('conventional','mean_only','projected','bootstrap','oracle','oracle_conventional','oracle_mean_only','ee_published')
labels<-c(conventional='Conventional',mean_only='Mean only',projected='Projected',bootstrap='Fast bootstrap',
  oracle='Oracle',oracle_conventional='Oracle conventional',oracle_mean_only='Oracle mean only',ee_published='E&E (unchanged FSC)')
for(ii in groups) {
  z<-rows[ii,];stopifnot(nrow(z)==a$M);meta<-z[1,keys];decisions<-list()
  mm<-if(meta$test=='hw')setdiff(methods,'ee_published') else methods
  for(method in mm) {
    stat<-if(method=='bootstrap')rep(NA_real_,nrow(z)) else z[[method]]
    reject<-if(method=='bootstrap')z$bootstrap_pvalue<=a$alpha else stat>qnorm(1-a$alpha)
    stopifnot(all(!is.na(reject)));decisions[[method]]<-as.numeric(reject)
    p<-mean(reject);N<-length(reject);zz<-qnorm(.975)
    center<-(p+zz^2/(2*N))/(1+zz^2/N);half<-zz*sqrt(p*(1-p)/N+zz^2/(4*N^2))/(1+zz^2/N)
    dist<-if(method=='bootstrap')rep(NA_real_,6) else c(mean(stat),var(stat),
      quantile(stat,.95,type=8,names=FALSE),sqrt(mean((stat-z$oracle)^2)),
      mean((stat-mean(stat))^3)/mean((stat-mean(stat))^2)^1.5,sd((stat-mean(stat))^2)/sqrt(N))
    names(dist)<-c('mean_stat','variance_stat','q95','rmse_to_oracle','skewness','variance_mcse')
    rates[[length(rates)+1L]]<-cbind(meta,data.frame(method=method,M=N,rejection_rate=p,mcse=sqrt(p*(1-p)/N),
      ci_low=center-half,ci_high=center+half),as.data.frame(as.list(dist)))
  }
  pairs<-list(c('projected','oracle'),c('bootstrap','projected'),c('mean_only','projected'))
  if(meta$test!='hw')pairs<-c(pairs,list(c('ee_published','projected')))
  for(pair in pairs) {
    diff<-decisions[[pair[1]]]-decisions[[pair[2]]]
    paired[[length(paired)+1L]]<-cbind(meta,data.frame(first=pair[1],second=pair[2],difference=mean(diff),paired_mcse=sd(diff)/sqrt(nrow(z))))
  }
  if(meta$alternative=='null') {
    dd<-meta
    for(f in c('oracle_center','feasible_center','oracle_half_variance','feasible_half_variance','standardized_center_error',
      'variance_ratio','projection_variance_ratio','oracle_diagonal_fraction','feasible_diagonal_fraction','expected_center_error',
      'max_null_leverage','max_hc2_factor','mean_true_variance','max_true_variance','min_true_variance','mean_estimated_variance','ee_center_mismatch'))
      dd[[paste0('mean_',f)]]<-if(all(is.na(z[[f]])))NA_real_ else mean(z[[f]])
    dd$rmse_center_error<-sqrt(mean(z$standardized_center_error^2))
    dd$median_variance_ratio<-median(z$variance_ratio);dd$p95_max_leverage<-quantile(z$max_null_leverage,.95,names=FALSE)
    dd$p95_max_hc2_factor<-quantile(z$max_hc2_factor,.95,names=FALSE)
    diagnostics[[length(diagnostics)+1L]]<-dd
  }
}
rates<-do.call(rbind,rates);diagnostics<-do.call(rbind,diagnostics);paired<-do.call(rbind,paired)
hcgroups<-split(seq_len(nrow(rows)),key(rows,setdiff(keys,'hc')));hcpairs<-list()
for(ii in hcgroups) {
  z<-rows[ii,];hh<-lapply(split(z,z$hc),function(d)d[order(d$replication),])
  for(pair in list(c('hc0','hc1'),c('hc2','hc1')))for(method in c('projected','bootstrap')) {
    dec<-function(d)if(method=='bootstrap')as.numeric(d$bootstrap_pvalue<=a$alpha) else as.numeric(d$projected>qnorm(1-a$alpha))
    diff<-dec(hh[[pair[1]]])-dec(hh[[pair[2]]])
    hcpairs[[length(hcpairs)+1L]]<-cbind(z[1,setdiff(keys,'hc')],data.frame(method=method,first=pair[1],second=pair[2],
      difference=mean(diff),paired_mcse=sd(diff)/sqrt(length(diff))))
  }
}
hcpaired<-do.call(rbind,hcpairs)
write.csv(rates,file.path(out,'rates.csv'),row.names=FALSE);write.csv(diagnostics,file.path(out,'diagnostics.csv'),row.names=FALSE)
write.csv(paired,file.path(out,'paired_methods.csv'),row.names=FALSE);write.csv(hcpaired,file.path(out,'paired_hc.csv'),row.names=FALSE)
write.csv(aggregate(total_sec~n,runtime,mean),file.path(out,'runtime_summary.csv'),row.names=FALSE)

esc<-function(x)gsub('>','&gt;',gsub('<','&lt;',gsub('&','&amp;',as.character(x),fixed=TRUE),fixed=TRUE),fixed=TRUE)
html_table<-function(d)paste0('<div class="scroll"><table><thead><tr>',paste0('<th>',esc(names(d)),'</th>',collapse=''),
  '</tr></thead><tbody>',paste(apply(d,1,function(z)paste0('<tr>',paste0('<td>',esc(z),'</td>',collapse=''),'</tr>')),collapse='\n'),'</tbody></table></div>')
null<-rates[rates$alternative=='null',]
view<-function(z,metric='rejection_rate') {
  f<-c('design','test','strength','n','path','k','q');id<-function(w)key(w,f)
  d<-unique(z[f]);d<-d[order(d$design,d$test,d$strength,d$path,d$n),]
  columns<-list(c('conventional','hc1'),c('ee_published','hc1'),c('projected','hc1'),c('bootstrap','hc0'),c('bootstrap','hc1'),c('bootstrap','hc2'),c('oracle','hc1'))
  lab<-c('Conventional HC1','E&E','Projected HC1','Bootstrap HC0','Bootstrap HC1','Bootstrap HC2','Oracle')
  for(i in seq_along(columns)) {
    rr<-z[z$method==columns[[i]][1] & z$hc==columns[[i]][2],];v<-rr[[metric]][match(id(d),id(rr))]
    d[[lab[i]]]<-ifelse(is.na(v),'—',sprintf(if(metric=='rejection_rate')'%.1f' else '%.3f',v*if(metric=='rejection_rate')100 else 1))
  };d
}

colors<-c('#888888','#d97706','#0a995c','#8b5bbb','#1c75bc','#222222')
plot_specs<-list(c('conventional','hc1'),c('projected','hc1'),c('bootstrap','hc1'),c('bootstrap','hc0'),c('bootstrap','hc2'),c('oracle','hc1'))
plot_labels<-c('Conventional HC1','Projected HC1','Bootstrap HC1','Bootstrap HC0','Bootstrap HC2','Oracle normal')
figures<-character()
for(design in unique(null$design))for(test in unique(null$test[null$design==design])) {
  filename<-paste0(design,'_',test,'_size.png');figures<-c(figures,filename)
  z<-null[null$design==design & null$test==test & null$path%in%c('large_k','small_q'),]
  png(file.path(out,filename),width=1800,height=1350,res=150)
  layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(1,1,.16))
  par(mar=c(3.6,4.1,2.8,1),oma=c(0,0,2,0),mgp=c(2.4,.8,0))
  for(strength in a$strengths)for(path in c('small_q','large_k')) {
    zz<-z[z$strength==strength & z$path==path,]
    ylim<-c(0,max(.10,zz$rejection_rate[zz$method%in%c('conventional','projected','bootstrap','oracle')],na.rm=TRUE)*1.07)
    plot(range(a$n_values),100*ylim,type='n',xlab='n',ylab='Rejection (%)',main=paste0('strength=',strength,', ',if(path=='small_q')'q ~ k^(1/4)' else 'q ~ k^(1/2)'),xaxt='n')
    axis(1,at=a$n_values);abline(h=5,col='gray60',lty=3)
    for(i in seq_along(plot_specs)) {
      r<-zz[zz$method==plot_specs[[i]][1]&zz$hc==plot_specs[[i]][2],];r<-r[order(r$n),]
      lines(r$n,100*r$rejection_rate,type='b',pch=15+i,col=colors[i],lty=if(i==6)2 else 1,lwd=1.6)
    }
  }
  mtext(paste(design,toupper(test),'— size with heteroskedastic errors'),outer=TRUE,line=.6,cex=1.15)
  par(mar=c(0,0,0,0));plot.new();legend('center',legend=plot_labels,col=colors,pch=16:21,lty=c(rep(1,5),2),horiz=TRUE,bty='n',cex=.8)
  dev.off()
}
if(a$mode=='additive')for(alt in c('dense','sparse'))for(delta in a$deltas) {
  filename<-paste0('power_',alt,'_',round(delta*100),'.png');figures<-c(figures,filename)
  z<-rates[rates$alternative==alt & rates$delta==delta & rates$path=='large_k',]
  png(file.path(out,filename),width=1800,height=1350,res=150)
  layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(1,1,.16));par(mar=c(3.6,4.1,2.8,1),oma=c(0,0,2,0),mgp=c(2.4,.8,0))
  for(strength in a$strengths)for(test in c('hw','sl')) {
    zz<-z[z$strength==strength & z$test==test,]
    plot(range(a$n_values),c(0,100),type='n',xlab='n',ylab='Rejection (%)',main=paste(toupper(test),'strength=',strength),xaxt='n');axis(1,at=a$n_values)
    for(i in seq_along(plot_specs)) {
      r<-zz[zz$method==plot_specs[[i]][1]&zz$hc==plot_specs[[i]][2],];r<-r[order(r$n),]
      lines(r$n,100*r$rejection_rate,type='b',pch=15+i,col=colors[i],lty=if(i==6)2 else 1,lwd=1.6)
    }
  }
  mtext(paste('Additive',alt,'alternative, delta=',delta,', k ~ n^0.4 log(n), q ~ sqrt(k)'),outer=TRUE,line=.6,cex=1.1)
  par(mar=c(0,0,0,0));plot.new();legend('center',legend=plot_labels,col=colors,pch=16:21,lty=c(rep(1,5),2),horiz=TRUE,bty='n',cex=.8);dev.off()
}

design<-if(a$mode=='univariate')'polynomial' else 'additive'
tests<-if(a$mode=='univariate')c('hw','sl','kernel') else c('hw','sl')
filename<-paste0(design,'_strong_distributions.png');figures<-c(figures,filename)
png(file.path(out,filename),width=if(length(tests)==3)2100 else 1800,height=1350,res=150)
nt<-length(tests);layout(rbind(seq_len(nt),nt+seq_len(nt),rep(2*nt+1,nt)),heights=c(1,1,.14))
par(mar=c(3.8,3.8,2.8,1),oma=c(0,0,2,0))
for(n in range(a$n_values))for(test in tests) {
  z<-rows[rows$design==design & rows$test==test & rows$n==n & rows$path=='large_k' &
    rows$strength==max(a$strengths) & rows$hc=='hc1' & rows$alternative=='null',]
  curves<-c('projected','oracle','mean_only');cc<-c('#d97706','#222222','#8b5bbb')
  dens<-lapply(curves,function(m)density(z[[m]],from=-3.5,to=5,n=512))
  ymax<-max(vapply(dens,function(d)max(d$y),numeric(1)),dnorm(0))
  plot(c(-3.5,5),c(0,ymax*1.05),type='n',xlab='Statistic',ylab='Density',main=paste(toupper(test),', n=',n,', q=',z$q[1],sep=''))
  xx<-seq(-3.5,5,length.out=512);lines(xx,dnorm(xx),col='gray65',lty=3);abline(v=qnorm(.95),lty=3,col='gray65')
  for(i in seq_along(dens))lines(dens[[i]],col=cc[i],lwd=2,lty=if(i==2)2 else 1)
}
mtext(paste(design,'— strong heteroskedasticity, k ~ n^0.4 log n, q ~ sqrt(k)'),outer=TRUE,line=.6,cex=1.15)
par(mar=c(0,0,0,0));plot.new();legend('center',legend=c('Projected HC1','Oracle','Mean only HC1'),col=c('#d97706','#222222','#8b5bbb'),lty=c(1,2,1),horiz=TRUE,bty='n');dev.off()

dimensions<-read.csv(file.path(out,'dimensions.csv'))
diagview<-diagnostics[diagnostics$hc=='hc1' & diagnostics$path=='large_k',c('design','test','strength','n','q',
  'mean_standardized_center_error','rmse_center_error','mean_variance_ratio','mean_oracle_diagonal_fraction','mean_feasible_diagonal_fraction','mean_max_null_leverage')]
for(f in names(diagview)[6:ncol(diagview)])diagview[[f]]<-sprintf('%.3f',diagview[[f]])
all_hc<-null[null$path=='large_k' & null$method%in%c('projected','bootstrap'),c('design','test','strength','n','hc','method','rejection_rate','mean_stat','variance_stat')]
for(f in c('rejection_rate','mean_stat','variance_stat'))all_hc[[f]]<-ifelse(is.na(all_hc[[f]]),'—',sprintf('%.3f',all_hc[[f]]))
texts<-c('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Growing dimensions with heteroskedastic errors</title>',
 '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1320px;margin:40px auto;padding:0 22px;color:#182333}h2{margin-top:36px}img{width:100%;height:auto}table{border-collapse:collapse;font-size:12px;width:100%;margin:18px 0}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #ddd}th{background:#edf2f6}.scroll{overflow-x:auto}a{color:#0768a8}summary{cursor:pointer;font-weight:600}details{margin:18px 0}</style></head><body>',
 paste0('<h1>Heteroskedastic extension: ',a$mode,'</h1>'),
 '<p>Independent bounded uniform covariates, conditionally Gaussian errors, 1,000 replications and 399 shared Rademacher bootstrap draws. Average population conditional variance equals one. No samples were excluded.</p>',
 if (grepl('h(Z)', manifest$variance, fixed=TRUE))
   '<p>I cap the standardized sum of the uniform covariates at −1 and 1 before exponentiating and divide by the population mean of the exponential. For a single uniform covariate the index equals that covariate. At every dimension the maximum-to-minimum conditional variance ratios are exp(1)≈2.72 and exp(3)≈20.09 for λ=0.5 and 1.5.</p>' else
 '<p>For univariate designs, Z=2X−1 is uniform [−1,1], and σ²(Z)=exp(λZ)/[sinh(λ)/λ], with λ=0.5 or 1.5. These give population variance ranges of exp(1)≈2.72 and exp(3)≈20.09. The λ=0.5 law matches the paper’s original variance function after shifting its [0,2] covariate. In the multivariate design, σ²(X)=exp(λΣX_j/√d)/[sinh(λ/√d)/(λ/√d)]^d. Thus Var(log σ²)=λ²/3 at every d; the multivariate maximum/minimum variance range itself is not fixed across d.</p>',
 '<p>Three paths: baseline k=round(n^(1/3)log n), q=round(√k); large_k k=round(n^0.4 log n), q=round(√k); small_q k=round(n^0.4 log n), q=round(k^(1/4)). The intercept is included in q and k.</p>',html_table(dimensions),
 if(a$mode=='univariate')'<p>The null mean is constant and fitted by degree-(q−1) polynomials or a high-frequency Fourier null with population overlap ρ=0 relative to the series space (apart from the intercept). The tests use Fourier Hong–White and diagonal-deleted Sun–Li weights. Raw Gaussian kernels are used only with polynomial nulls, h=0.1n^(−1/5), on Z∈[−1,1], for the large_k and small_q paths. These experiments assess null rejection only. Heteroskedastic weighting can change the relevant overlap; ρ=0 refers to the original unweighted population spaces.</p>' else
 '<p>There are d=q−1 independent U[−1,1] covariates. The linear null mean is 1+√(3/d)ΣX_j. The test basis has exactly k additive Fourier terms including the intercept, balanced over coordinates. Dense departures are δ√(2/d)Σcos(πX_j), and sparse departures are δ√2 cos(πX_1), δ=0.1,0.2. Both signals have unit population variance and lie in the test span. The variance estimates are recomputed separately for every alternative.</p>',
 '<h2>Statistics and interpretation</h2><p>A=M_W H M_W and Q=e′He. The feasible projected statistic is [Q−tr(A V)]/√[2tr((A V)²)], with V=diag(e²) for HC0, n/(n−q)diag(e²) for HC1, and diag(e_i²/(1−P_ii)) for HC2. The oracle uses the actual conditional variance vector; it has exact conditional mean zero and variance one under the Gaussian null. The mean-only statistic uses the same projected center but retains the H-based scale.</p>',
 '<p>For Sun–Li and kernels, E&E keeps the published residual-product denominator and unmodified FSC tr(P_W H)/√[2tr(H²)]. This FSC was motivated by homoskedastic centering. Here it is an unchanged benchmark, not a newly justified heteroskedastic centering correction; the separate weighted mean-only statistic isolates centering versus scaling. E&E is the same across the HC rows.</p>',
 '<p>The fast bootstrap fixes A and V and uses errors √V times shared Rademacher multipliers, with plus-one upper-tail p-values. It does not re-estimate the model. Its exact conditional quadratic-form variance is 2{tr((A V)²)−Σa_ii²v_i²}; the diagonal fraction therefore measures a source of finite-sample difference from Gaussian-error oracle draws. HC2 corrects leverage but is not in general conditionally unbiased for σ_i² under heteroskedasticity. Exact expected centering errors under the null are included in diagnostics.</p>',
 '<p>There is also a useful exact identity for variance estimation. Under the Gaussian null, set Ω=M_W Σ M_W and write the HC variance estimates as v̂_i=c_i e_i², where c_i is fixed conditional on X. Then E[tr((A V̂)²)|X]=Σ_iΣ_j a_ij² c_i c_j(Ω_iiΩ_jj+2Ω_ij²). This distinguishes bias in the variance estimates themselves from the additional fourth-moment contribution to their quadratic trace. In particular, large diagonal entries can make the feasible variance term substantially larger than its oracle counterpart even when centering is approximately correct.</p>',
 '<h2>Null rejection probabilities (%)</h2><p>Nominal level 5%. The Monte Carlo standard error near 5% is 0.69 percentage points. Full rates include Wilson intervals and paired method/HC differences. Oracle normal rejection need not equal 5% because the standardized quadratic form need not be normally distributed.</p>',
 '<h3>Larger basis and q≈√k</h3>',html_table(view(null[null$path=='large_k',])),
 '<details><summary>Baseline dimension path</summary>',html_table(view(null[null$path=='baseline',])),'</details>',
 '<details><summary>Smaller q comparison</summary>',html_table(view(null[null$path=='small_q',])),'</details>',
 '<details><summary>Projected normal and bootstrap results for every HC convention</summary>',html_table(all_hc),'</details>',
 '<h2>Distribution and variance-estimation diagnostics</h2>',
 '<p>Center error is [tr(A V)−tr(A Σ)]/√[2tr((A Σ)²)]; a positive error lowers the feasible statistic. Variance ratio is tr((A V)²)/tr((A Σ)²). Diagonal fractions refer to the corresponding variance-weighted matrix. These are summaries under the null, not pointwise consistency claims for residual squares.</p>',html_table(diagview),
 '<details><summary>Empirical statistic variances, larger dimension path</summary>',html_table(view(null[null$path=='large_k',],'variance_stat')),'</details>',
 '<h2>Figures</h2>',paste0('<img src="',figures,'" alt="Heteroskedastic simulation comparison">'),
 if(a$mode=='additive')'<p>Power figures use nominal critical values and must be read alongside the null rejection rates. No independent reference draws or size-adjusted power were computed in this focused extension. Dense and sparse results concern additive departures; interactions were not included.</p>' else '',
 '<h2>Validation and reproducibility</h2><p>Independent dense formulas agree with the optimized weighted trace and quadratic-form calculations. Checks cover all HC estimates, observed statistics, bootstrap ranks, the unchanged E&E formula, exact conditional variance-estimator bias, positive rescaling invariance, exhaustive Rademacher variance, variance normalization, and serial/parallel reproducibility. Cached dense series moments also agree with the independent diagonal-plus-low-rank formula. Production manifests record source hashes and parameters; no manuscript files were changed.</p>',
 sprintf('<p>Run elapsed time: %.1f minutes. Seed: %d. Earlier homoskedastic runs are a separate experiment and are not treated as paired with these results.</p>',manifest$last_session_sec/60,a$seed),
 '<p><a href="rates.csv">All rates and moments</a> · <a href="diagnostics.csv">Matrix and variance-estimation diagnostics</a> · <a href="paired_methods.csv">Paired method differences</a> · <a href="paired_hc.csv">Paired HC differences</a> · <a href="runtime_summary.csv">Runtime</a></p>',
 '</body></html>')
writeLines(texts,file.path(out,'report.html'));stopifnot(file.copy(script,out,overwrite=TRUE))
cat(sprintf('Verified %d rows; %d rate/moment rows. Report: %s\n',nrow(rows),nrow(rates),normalizePath(file.path(out,'report.html'))))
print(view(null[null$path=='large_k' & null$n==max(a$n_values),]),row.names=FALSE)
