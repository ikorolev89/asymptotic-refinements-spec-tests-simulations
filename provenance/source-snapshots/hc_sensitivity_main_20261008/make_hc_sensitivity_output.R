# Tables use three procedure groups, HC0--HC3 subcolumns, and J rows.
script_arg <- grep("^--file=",commandArgs(),value=TRUE)
script_dir <- dirname(normalizePath(sub("^--file=","",script_arg[[1]])))
source(file.path(script_dir,"functions.R"))
a <- parse_cli_args(list(output_name="hc_sensitivity_main_20261008",allow_pilot=FALSE))
out <- file.path(script_dir,"tables",a$output_name)
status <- read.csv(file.path(out,"status.csv"))
x <- read.csv(file.path(out,"rejection_rates.csv"))
stopifnot(status$complete,nrow(x)==864L,all(x$excluded==0L),all(x$common_valid==x$attempted),
  all(x$B==399L),!anyDuplicated(x[c("design","n","J","dgp","test_key","variance_estimator","method")]))
if(!a$allow_pilot)stopifnot(all(x$attempted==1000L),file.exists(file.path(out,"verification.txt")))
methods <- c(normal_corrected="Corr. normal",fixed_corrected="Fixed boot.",partial_corrected="Intermediate")
hcs <- c("hc0","hc1","hc2","hc3")
tests <- c(hw="Hong--White",sl="Sun--Li",ker="Kernel")
inputs <- if(a$allow_pilot)file.path(out,"paper_inputs") else file.path(script_dir,"paper_inputs")
ensure_dir(inputs);nl <- " \\\\"
html <- c('<!doctype html><html lang="en"><meta charset="utf-8">',
 '<meta name="viewport" content="width=device-width, initial-scale=1"><title>HC sensitivity results</title>',
 '<style>body{max-width:1150px;margin:36px auto;padding:0 24px;color:#171717;background:white;font-family:Georgia,"Times New Roman",serif}h1{font-size:26px}h2{font-size:22px;font-weight:normal;text-align:center}p{line-height:1.5}.table-wrap{overflow-x:auto}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:15px}th,td{padding:4px 7px;text-align:right;white-space:nowrap}th{font-weight:normal}th:first-child,td:first-child{text-align:left}.group th{border-top:1px solid #222;border-bottom:1px solid #222;text-align:center}.panel th{border-top:1.5px solid #222;border-bottom:1px solid #222;text-align:left;font-weight:bold}.test th{text-align:center;font-style:italic;border-top:1px solid #555}.last td{border-bottom:1px solid #222}.notes{font-size:14px;margin:16px 4px 0}.exhibit{margin:36px 0 58px}a{color:#234966}@media print{@page{size:letter portrait;margin:.65in}body{margin:0;padding:0}.intro{display:none}.exhibit{break-after:page;margin:0}.exhibit:last-child{break-after:auto}h2{font-size:14pt}table{font-size:9pt}th,td{padding:2px 3px}.notes{font-size:9pt;line-height:1.3}.table-wrap{overflow:visible}}</style>',
 '<div class="intro"><h1>HC conventions: corrected test and bootstrap calibration</h1>',
 sprintf('<p>Baseline smoothing; heteroskedastic NLS; M = %s per cell; B = 399 common Rademacher draws. All conventions and procedures use paired samples. No full reestimation bootstrap. Completed in %.1f minutes.</p>',format(unique(x$attempted),big.mark=","),status$session_elapsed_sec/60),
 if(a$allow_pilot)'<p><strong>PILOT ONLY: these are not production estimates.</strong></p>' else '<p>All HC1 decisions reproduce the existing baseline results. No fit failures or excluded samples.</p>',
 '<p><a href="rejection_rates.csv">Rejection rates (CSV)</a> · <a href="paired_comparisons.csv">Paired comparisons (CSV)</a> · <a href="verification.txt">Verification</a></p></div>')
for(design in c("constant","quadratic"))for(dgp in c("h0","h1")) {
  title <- paste0(if(design=="constant")"Constant Mean" else "Nonconstant Mean",": ",
                  if(dgp=="h0")"Size" else "Raw Power"," and HC Conventions")
  lines <- c(paste0("% Generated from ",a$output_name," by make_hc_sensitivity_output.R."),
    "\\begin{table}[H]","\\centering\\scriptsize\\singlespacing",
    paste0("\\caption{",title,"}\\label{tbl_hc_",design,"_",dgp,"}"),
    "\\begingroup\\setlength{\\tabcolsep}{2pt}",
    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lrrrrrrrrrrrr@{}}","\\hline")
  html <- c(html,paste0('<section class="exhibit"><h2>',title,'</h2><div class="table-wrap"><table>'))
  for(n in c(100L,400L)) {
    panel <- paste0("Panel ",if(n==100L)"A" else "B",": ")
    lines <- c(lines,paste0("\\multicolumn{13}{l}{\\textbf{",panel,"$n=",n,"$}}",nl),"\\hline",
      paste0(" & ",paste(paste0("\\multicolumn{4}{c}{",methods,"}"),collapse=" & "),nl),
      "\\cline{2-5}\\cline{6-9}\\cline{10-13}",
      paste0("$J$ & ",paste(rep(toupper(hcs),3),collapse=" & "),nl),"\\hline")
    html <- c(html,sprintf('<tr class="panel"><th colspan="13">%s<i>n</i> = %d</th></tr>',panel,n),
      paste0('<tr class="group"><th></th>',paste0('<th colspan="4">',methods,'</th>',collapse=""),'</tr>'),
      paste0('<tr><th><i>J</i></th>',paste0('<th>',rep(toupper(hcs),3),'</th>',collapse=""),'</tr>'))
    for(test in names(tests)) {
      lines <- c(lines,paste0("\\multicolumn{13}{c}{\\emph{",tests[[test]],"}}",nl))
      html <- c(html,paste0('<tr class="test"><th colspan="13">',gsub("--","–",tests[[test]],fixed=TRUE),'</th></tr>'))
      orders <- if(design=="constant")0:3 else 2:3
      for(J in orders) {
        vals <- c()
        for(method in names(methods))for(hc in hcs) {
          z <- x[x$design==design & x$dgp==dgp & x$n==n & x$J==J & x$test_key==test &
            x$method==method & x$variance_estimator==hc,]
          stopifnot(nrow(z)==1L);vals <- c(vals,z$rejection_rate)
        }
        vals <- sprintf("%.3f",vals)
        lines <- c(lines,paste0(paste(c(J,vals),collapse=" & "),nl))
        html <- c(html,paste0('<tr',if(J==tail(orders,1))' class="last"' else '',
          '><td>',J,'</td>',paste0('<td>',vals,'</td>',collapse=""),'</tr>'))
      }
      lines <- c(lines,"\\hline")
    }
  }
  note_tex <- paste0("Rejection probabilities at the nominal 5\\% level for heteroskedastic NLS with ",
    if(design=="constant")"$m_0(x)=1$" else "$m_0(x)=\\exp(-0.75+2x-x^2)$",
    if(dgp=="h0")" under the null. " else " under $Y=m_0(X)+0.3\\cos(2\\pi X)+\\varepsilon$; power is not size-adjusted. ",
    "All columns use baseline smoothing: $k_n=12,20$ at $n=100,400$ and $h_n=0.1n^{-1/5}$. ",
    "Let $q=J+1$ and $\\ell_i=1-[\\hat M_Z]_{ii}$. HC0, HC1, HC2 and HC3 multiply squared residuals by ",
    "$1$, $n/(n-q)$, $(1-\\ell_i)^{-1}$ and $(1-\\ell_i)^{-2}$, respectively. ",
    "Each convention is used for observed normalization and bootstrap error generation. Intermediate bootstrap applies the same HC rule to projected bootstrap residuals, using the original derivative projection. ",
    sprintf("There are $M=%s$ common valid samples per cell, $B=399$ common Rademacher draws, and no exclusions or full-bootstrap refits. ",unique(x$attempted)),
    "Samples and multipliers are shared across conventions and procedures. Rate Monte Carlo SEs are $\\{\\hat p(1-\\hat p)/M\\}^{1/2}$; method differences use paired samples.")
  lines <- c(lines,"\\end{tabular*}\\par\\endgroup","\\medskip","\\begin{minipage}{0.98\\textwidth}",
    paste0("\\footnotesize\\singlespacing \\emph{Notes:} ",note_tex),"\\end{minipage}","\\end{table}")
  writeLines(lines,file.path(inputs,paste0("hc_sensitivity_",design,"_",dgp,".tex")))
  note_html <- paste0('Rejection probabilities at the nominal 5% level. ',
    if(design=="constant")'Constant null mean m₀(x) = 1. ' else 'Nonconstant null mean m₀(x) = exp(−0.75 + 2x − x²). ',
    if(dgp=="h1")'The alternative adds 0.3 cos(2πX); power is not size-adjusted. ' else '',
    'Baseline smoothing: k = 12, 20 at n = 100, 400; kernel bandwidth h = 0.1 n<sup>−1/5</sup>. ',
    'With q = J + 1 and ℓᵢ the fitted derivative leverage, HC0, HC1, HC2 and HC3 multiply squared residuals by 1, n/(n − q), (1 − ℓᵢ)<sup>−1</sup> and (1 − ℓᵢ)<sup>−2</sup>. ',
    'The same HC convention governs observed normalization, bootstrap error generation and the intermediate method’s variance recomputation from projected bootstrap residuals. ',
    sprintf('M = %s common valid samples per cell; B = 399 shared Rademacher draws. No fit failures or exclusions. ',format(unique(x$attempted),big.mark=",")),
    'Rate Monte Carlo SE = √[p̂(1 − p̂)/M]; comparisons use paired samples. All three procedures use the corrected statistic. No model is refitted within the bootstrap.')
  html <- c(html,paste0('</table></div><p class="notes"><em>Notes:</em> ',note_html,'</p></section>'))
}
writeLines(c(html,'</html>'),file.path(out,"hc_sensitivity_report.html"))
groups <- split(x,interaction(x[c("design","n","dgp","method","variance_estimator")],drop=TRUE))
summary <- do.call(rbind,lapply(groups,function(z)cbind(z[1,c("design","n","dgp","method","variance_estimator")],
  data.frame(min_rate=min(z$rejection_rate),max_rate=max(z$rejection_rate),mean_rate=mean(z$rejection_rate),
    mean_absolute_size_error=if(z$dgp[1]=="h0")mean(abs(z$rejection_rate-.05)) else NA_real_))))
write.csv(summary,file.path(out,"rejection_summary.csv"),row.names=FALSE)
cat("Built four table inputs and the HTML report, with J rows and HC0--HC3 subcolumns within each procedure.\n")
