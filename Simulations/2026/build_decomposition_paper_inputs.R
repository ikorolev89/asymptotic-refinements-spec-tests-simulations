# Build manuscript exhibits from the saved five-way null decomposition.
# Reads original RDS files only; no new data generation, model fits, or bootstrap.
arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", arg[[1]])))
source(file.path(script_dir, "make_decomposition_output.R"))
tag <- "decomposition_paper_20261006"
prefixes <- c(constant="decomposition_main_nls_het_20260929",
              quadratic="decomposition_quadratic_round_20260930")
variants <- decomposition_variants()
results <- list(); provenance <- list(); summaries <- paired <- moments <- list()
near <- function(a,b) stopifnot(max(abs(a-b)) < 1e-10)
for (design in names(prefixes)) for (n in c(100L,400L)) {
  js <- if (design=="constant") 0:3 else 2:3
  for (J in js) {
    rel <- file.path("results",paste0(prefixes[[design]],"_n",n,"_het_dh0p5_tun_base"),
                     sprintf("sim_nls_n%d_J%d_normal_het.rds",n,J))
    path <- file.path(script_dir,rel); r <- readRDS(path); cfg <- r$params
    stopifnot(cfg$n==n,cfg$J==J,cfg$M_sim==1000L,cfg$model_type=="nls",
      cfg$heteroskedastic,cfg$delta_het==.5,cfg$error_type=="normal",
      cfg$variance_estimator=="hc1",cfg$tuning_label=="tun_base",
      nrow(r$failure_log)==0L,nrow(r$test_stats_h0)==1000L,
      length(unique(r$replication_seeds))==1000L)
    if (design=="quadratic") near(cfg$true_beta,c(-.75,2,-1))
    for (test in names(test_label_map())) {
      c <- r$decomposition_components_h0
      c <- c[c$test_key==test,]
      cs <- lapply(variants,function(v) {
        z <- c[c$variant_key==v,];z <- z[order(z$replication),]
        stopifnot(identical(z$replication,1:1000),all(z$scale>0),
                  identical(as.integer(z$seed),r$replication_seeds))
        near((z$quadratic_form-z$center)/z$scale,r$test_stats_h0[,paste0(test,"_",v)])
        z
      })
      for(i in 2:4) near(cs[[1]]$quadratic_form,cs[[i]]$quadratic_form)
      near(cs[[4]]$center,cs[[5]]$center);near(cs[[4]]$scale,cs[[5]]$scale)
      for(v in variants) {
        z <- r$test_stats_h0[,paste0(test,"_",v)]
        stopifnot(all(is.finite(z)))
        moments[[length(moments)+1L]] <- data.frame(design=design,n=n,J=J,test_key=test,
          variant_key=v,variance=var(z),skewness=mean((z-mean(z))^3)/sd(z)^3,
          q95=unname(quantile(z,.95)),min=min(z),max=max(z))
      }
    }
    tabs <- decomposition_tables(list(r),.05)
    stopifnot(all(tabs$size$common_valid==1000L),all(tabs$size$excluded_share==0))
    summaries[[length(summaries)+1L]] <- cbind(design=design,tabs$size)
    paired[[length(paired)+1L]] <- cbind(design=design,tabs$paired_errors)
    results[[paste(design,n,J,sep="_")]] <- r
    provenance[[length(provenance)+1L]] <- data.frame(design=design,n=n,J=J,
      source=file.path("Simulations/2026",rel),md5=unname(tools::md5sum(path)))
  }
}
sizes <- do.call(rbind,summaries); errors <- do.call(rbind,paired)
moments <- do.call(rbind,moments); provenance <- do.call(rbind,provenance)
sizes <- merge(sizes,moments,by=c("design","n","J","test_key","variant_key"),sort=FALSE)
out <- file.path(script_dir,"tables",tag); fig <- file.path(script_dir,"figures",tag)
inputs <- file.path(script_dir,"paper_inputs")
invisible(lapply(c(out,fig,inputs),ensure_dir))
write.csv(sizes,file.path(out,"decomposition_size.csv"),row.names=FALSE)
write.csv(errors,file.path(out,"decomposition_paired_errors.csv"),row.names=FALSE)
write.csv(provenance,file.path(out,"sources.csv"),row.names=FALSE)
saveRDS(list(sources=provenance,alpha=.05,n=c(100L,400L),
  J=list(constant=0:3,quadratic=2:3),figure_J=3L,
  generator_md5=tools::md5sum(file.path(script_dir,"build_decomposition_paper_inputs.R")),
  R_version=R.version.string),file.path(out,"manifest.rds"))

design_labels <- c(constant="Constant mean",quadratic="Nonconstant mean")
tests <- c(hw="Hong--White",sl="Sun--Li",ker="Kernel")
fmt <- function(x) sprintf("%.3f",x)
nl <- " \\\\"
size_row <- function(design,n,J,test,show_J=FALSE) {
  z <- sizes[sizes$design==design & sizes$n==n & sizes$J==J & sizes$test_key==test,]
  z <- z[match(variants,z$variant_key),];stopifnot(nrow(z)==5L)
  paste0(paste(c(n,if(show_J)J,tests[[test]],sprintf("%.1f",100*z$rejection_rate)),collapse=" & "),nl)
}
make_size_table <- function(supplement=FALSE,designs=if(supplement)names(prefixes) else "quadratic") {
  nc <- if(supplement)8L else 7L
  constant_only <- identical(designs,"constant")
  label <- if(supplement)"tbl_supp_decomposition_size" else if(constant_only)
    "tbl_supp_decomposition_constant_size" else "tbl_sim_decomposition_size"
  title <- if(supplement)"Five-Way Decomposition at Additional Polynomial Orders" else
    paste0("Five-Way Decomposition of Null Rejection Rates, $J=3$",if(constant_only)": Constant Mean")
  lines <- c("% Generated from saved RDS results by build_decomposition_paper_inputs.R.",
    "\\begin{table}[H]","\\centering\\footnotesize\\singlespacing",
    paste0("\\caption{",title,"}\\label{",label,"}"),
    paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}",if(supplement)"cclrrrrr" else "clrrrrr","@{}}"),
    "\\hline",paste0(paste(c("$n$",if(supplement)"$J$","Test","Feasible","Known $F_0$",
      "Known $\\Sigma$","Oracle","\\makecell{Projected\\\\oracle}"),collapse=" & "),nl),"\\hline")
  for(design in designs) {
    lines <- c(lines,paste0("\\multicolumn{",nc,"}{l}{\\textbf{",design_labels[[design]],"}}",nl),"\\hline")
    js <- if(!supplement)3L else if(design=="constant")0:2 else 2L
    for(n in c(100L,400L)) for(J in js) for(test in names(tests))
      lines <- c(lines,size_row(design,n,J,test,supplement))
    lines <- c(lines,"\\hline")
  }
  c(lines,"\\end{tabular*}","\\medskip","\\begin{minipage}{0.98\\textwidth}",
    paste0("\\footnotesize\\singlespacing \\emph{Notes:} Entries are rejection rates in percent at the standard-normal 5\\% upper-tail cutoff. Heteroskedastic NLS uses ",
      if(length(designs)==2L)"$m_0(x)=1$ or $m_0(x)=\\exp(-0.75+2x-x^2)$" else
        if(constant_only)"$m_0(x)=1$" else "$m_0(x)=\\exp(-0.75+2x-x^2)$",
      ". All five statistics use the same 1,000 valid samples in each cell, with no exclusions. Known $F_0$ and known $\\Sigma$ replace only the indicated input; oracle normalization replaces both. The first four columns retain the fitted-residual quadratic form; the last substitutes the projected true errors while retaining the oracle centering and scaling. Estimated variances use HC1. Smoothing is at the baseline choice. An individual rejection rate near 5\\% has Monte Carlo standard error about 0.7 percentage points. No bootstrap is used."),
    "\\end{minipage}","\\end{table}")
}
writeLines(make_size_table(),file.path(inputs,"decomposition_main_size.tex"))
writeLines(make_size_table(designs="constant"),file.path(inputs,"decomposition_constant_size.tex"))
writeLines(make_size_table(TRUE),file.path(inputs,"decomposition_supplement_size.tex"))
contrasts <- c("F_estimated_variance","F_known_variance","variance_known_F","residual_approximation")
maxima <- c("% Generated from saved RDS results by build_decomposition_paper_inputs.R.",
  "\\begin{table}[H]","\\centering\\footnotesize\\singlespacing",
  "\\caption{Largest Paired Statistic RMSE Across Tests and Polynomial Orders}\\label{tbl_sim_decomposition_rmse}",
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lcrrrr@{}}","\\hline",
  paste0("Null mean & $n$ & $\\hat T_{\\mathrm{feas}}-T_{F_0}$ & $T_{\\Sigma}-T_{\\mathrm{or}}$ & $T_{F_0}-T_{\\mathrm{or}}$ & $T_{\\mathrm{or}}-T_{\\mathrm{proj}}$",nl),"\\hline")
max_rows <- list()
for(design in names(prefixes)) for(n in c(100L,400L)) {
  e <- errors[errors$design==design & errors$n==n,]
  values <- vapply(contrasts,function(cc)max(e$rmse[e$contrast==cc]),numeric(1))
  max_rows[[length(max_rows)+1L]] <- cbind(data.frame(design=design,n=n),as.data.frame(as.list(values)))
  maxima <- c(maxima,paste0(paste(c(design_labels[[design]],n,fmt(values)),collapse=" & "),nl))
}
maxima <- c(maxima,"\\hline","\\end{tabular*}","\\medskip","\\begin{minipage}{0.98\\textwidth}",
  "\\footnotesize\\singlespacing \\emph{Notes:} Each entry is the largest $\\{M^{-1}\\sum_{m=1}^{M}(T_{a,m}-T_{b,m})^2\\}^{1/2}$ across the three tests and the fitted orders $J=0,1,2,3$ for the constant mean or $J=2,3$ for the nonconstant mean. Differences are computed within the same original sample, with $M=1{,}000$. The first two contrasts replace the estimated derivative matrix at estimated and known variance, respectively. The third replaces the variance estimate at known derivative matrix; the fourth replaces fitted residuals by projected true errors. These are discrepancies in standardized statistic units, not additive shares of a rejection-rate distortion.",
  "\\end{minipage}","\\end{table}")
writeLines(maxima,file.path(inputs,"decomposition_main_rmse.tex"))
write.csv(do.call(rbind,max_rows),file.path(out,"decomposition_max_rmse.csv"),row.names=FALSE)

if("--tables-only" %in% commandArgs(trailingOnly=TRUE)) {
  cat("PASS: verified 12 saved RDS files and built four decomposition tables; figures unchanged.\n")
  quit(save="no")
}

# An illustrative J=3, n=400 Hong--White comparison: three short paths, with
# common endpoints, bandwidth, and axes. Tables retain all tests and cells.
groups <- list(F=c(1,2,4),Sigma=c(1,3,4),residual=c(4,5))
group_labels <- c(F="Replace F first",Sigma="Replace Sigma first",residual="Residual approximation")
variant_labels <- c(feas_corr="Feasible",knownf_corr="Known F",partinfeas_corr="Known Sigma",
                   oraclem_corr="Oracle",fullinfeas_corr="Projected oracle")
colors <- c(feas_corr="#0072B2",knownf_corr="#009E73",partinfeas_corr="#009E73",
            oraclem_corr="#D55E00",fullinfeas_corr="#7A5195")
styles <- c(feas_corr="solid",knownf_corr="longdash",partinfeas_corr="longdash",
            oraclem_corr="dotted",fullinfeas_corr="solid")
draws <- lapply(names(prefixes),function(design)results[[paste(design,400,3,sep="_")]]$test_stats_h0[,paste0("hw_",variants)])
names(draws) <- names(prefixes)
limits <- c(min(-3,floor(min(unlist(draws)))),max(5,ceiling(max(unlist(draws)))))
grid <- sort(unique(c(seq(limits[1],limits[2],length.out=2401),qnorm(.95))))
dens <- cdfs <- list()
for(design in names(draws)) {
  z <- draws[[design]];bw <- bw.nrd0(z[,1])
  for(group in names(groups)) {
    idx <- groups[[group]]; ref <- tail(idx,1)
    for(i in idx) {
      d <- density(z[,i],bw=bw,from=limits[1],to=limits[2],n=1024)
      dens[[length(dens)+1L]] <- data.frame(design=design,group=group,variant=variants[i],
        panel="Density",x=d$x,y=d$y)
      if(i!=ref)cdfs[[length(cdfs)+1L]] <- data.frame(design=design,group=group,variant=variants[i],
        panel="CDF gap (pp)",x=grid,y=100*(ecdf(z[,i])(grid)-ecdf(z[,ref])(grid)))
    }
  }
}
dens <- do.call(rbind,dens);cdfs <- do.call(rbind,cdfs)
normal <- data.frame(x=grid,y=dnorm(grid),panel="Density")
for(object in c("dens","cdfs","normal")) {
  d <- get(object);d$panel <- factor(d$panel,levels=c("Density","CDF gap (pp)"))
  if("group" %in% names(d)) d$group <- factor(d$group,levels=names(groups))
  if("variant" %in% names(d))d$variant <- factor(d$variant,
    levels=c("fullinfeas_corr","feas_corr","knownf_corr","partinfeas_corr","oraclem_corr"))
  assign(object,d)
}
common_limits <- data.frame(panel=factor(rep(c("Density","CDF gap (pp)"),each=2),
                                          levels=c("Density","CDF gap (pp)")),
                           x=limits,y=c(0,max(dens$y,normal$y)*1.03,min(cdfs$y),max(cdfs$y)))
for(design in names(draws)) {
  p <- ggplot2::ggplot()+
    ggplot2::geom_blank(data=common_limits,ggplot2::aes(x,y))+
    ggplot2::geom_line(data=normal,ggplot2::aes(x,y),color="grey65",linetype="dashed",linewidth=.45)+
    ggplot2::geom_hline(data=data.frame(panel=factor("CDF gap (pp)",levels=levels(dens$panel))),
                       ggplot2::aes(yintercept=0),color="grey65",linewidth=.4)+
    ggplot2::geom_vline(xintercept=qnorm(.95),color="grey80",linewidth=.3)+
    ggplot2::geom_line(data=dens[dens$design==design,],
      ggplot2::aes(x,y,color=variant,linetype=variant),linewidth=.7)+
    ggplot2::geom_step(data=cdfs[cdfs$design==design,],
      ggplot2::aes(x,y,color=variant,linetype=variant),linewidth=.55)+
    ggplot2::facet_grid(panel~group,scales="free_y",labeller=ggplot2::labeller(group=group_labels))+
    ggplot2::scale_color_manual(values=colors,breaks=variants,labels=variant_labels)+
    ggplot2::scale_linetype_manual(values=styles,breaks=variants,labels=variant_labels)+
    ggplot2::coord_cartesian(xlim=limits)+
    ggplot2::labs(x="Statistic",y=NULL,color=NULL,linetype=NULL)+
    ggplot2::guides(color=ggplot2::guide_legend(nrow=2,byrow=TRUE),
                    linetype=ggplot2::guide_legend(nrow=2,byrow=TRUE))+
    ggplot2::theme_bw(base_size=9.5)+ggplot2::theme(legend.position="bottom",
      panel.grid.minor=ggplot2::element_blank(),legend.key.width=grid::unit(1.5,"lines"),
      panel.spacing=grid::unit(.6,"lines"),plot.margin=ggplot2::margin(4,4,4,4))
  ggplot2::ggsave(file.path(fig,paste0("hw_paths_",design,"_n400_J3.png")),p,
                  width=7.2,height=4.8,dpi=300)
}
cat("PASS: 12 original RDS files; 1,000 valid paired draws in all 36 test/design cells.\n")
cat("Checked saved statistics, unchanged first-four quadratic forms, shared last-two normalization, and source hashes.\n")
cat("Built manuscript tables and three-path figures; no simulations or model fits run.\n")
