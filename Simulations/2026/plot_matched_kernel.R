arg<-grep("^--file=",commandArgs(),value=TRUE)
base<-dirname(normalizePath(sub("^--file=","",arg[1])))
out<-file.path(base,"tables","matched_kernel_20261014")
r<-read.csv(file.path(out,"comparison_rates.csv"));r<-r[r$test=="kernel",]
methods<-c("feasible_conventional","feasible_mean","ee_trace","feasible_projected","fixed_bootstrap")
labels<-c("Conventional","Mean only","E&E","Projected","Fast bootstrap")
colors<-c("#777777","#A35DA8","#0072B2","#D55E00","#009E73")
for(design in c("polynomial","fourier_1","fourier_0_5","fourier_0")) {
  if(design=="polynomial")z<-r[r$design=="polynomial",] else {
    rho<-switch(design,fourier_1=1,fourier_0_5=.5,fourier_0=0)
    z<-r[r$design=="fourier" & r$rho==rho,]
  }
  paths<-unique(z[c("k_exponent","q_exponent")]);paths<-paths[order(paths$k_exponent,paths$q_exponent),]
  png(file.path(out,paste0("size_",design,".png")),width=1700,height=1900,res=150)
  layout(rbind(matrix(1:8,nrow=4,byrow=TRUE),c(9,9)),heights=c(rep(1,4),.18))
  par(mar=c(3.6,4,3,.8),oma=c(.3,0,3,0),mgp=c(2.1,.7,0))
  ymax<-max(.10,z$rejection_rate[z$method%in%methods]+.01)
  for(i in seq_len(nrow(paths)))for(policy in c("baseline","matched")) {
    zz<-z[abs(z$k_exponent-paths$k_exponent[i])<1e-9 & z$q_exponent==paths$q_exponent[i] & z$policy==policy,]
    title<-sprintf("%s; k exponent %.3f, q exponent %.2f",if(policy=="baseline")"Original bandwidth" else "Matched dimension",paths$k_exponent[i],paths$q_exponent[i])
    plot(c(100,1600),c(0,100*ymax),type="n",log="x",xaxt="n",xlab="Sample size n",ylab="Rejection rate (%)",main=title,cex.main=.9)
    axis(1,at=c(100,400,800,1600),labels=c(100,400,800,1600));abline(h=5,lty=3,col="#999999")
    for(j in seq_along(methods)) {
      d<-zz[zz$method==methods[j],];d<-d[order(d$n),];stopifnot(nrow(d)==4)
      lines(d$n,100*d$rejection_rate,type="b",pch=15+j,col=colors[j],lwd=1.8)
    }
  }
  mtext(if(design=="polynomial")"Polynomial null: original and matched-dimension kernels" else paste0("Fourier null, rho = ",rho,": original and matched-dimension kernels"),outer=TRUE,line=1,cex=1.05)
  par(mar=c(0,0,0,0));plot.new();legend("center",legend=labels,col=colors,lwd=2,pch=16:20,horiz=TRUE,bty="n",cex=.9)
  dev.off()
}
cat("Saved four grid comparison plots.\n")
