# A self-contained, offline table report. No network assets or Pandoc needed.
write_html <- function(path,profile,panel,d,jobs,scores,pairs,diagnostics,groups,ranges) {
  esc <- function(v)gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",as.character(v),fixed=TRUE),fixed=TRUE),fixed=TRUE)
  tab <- function(x) {
    if(!NROW(x))return("<p>No verified rows for this section.</p>")
    txt <- lapply(x,function(v){
      if(is.numeric(v))v <- format(v,digits=5,trim=TRUE)
      v[is.na(v)|trimws(v)=="NA"] <- "–"
      paste0("<td>",esc(v),"</td>")
    })
    paste0("<div><table><thead><tr>",paste0("<th>",esc(names(x)),"</th>",collapse=""),
      "</tr></thead><tbody>",paste0("<tr>",do.call(paste0,txt),"</tr>",collapse="\n"),
      "</tbody></table></div>")
  }
  status <- jobs$status%in%c("ok","warning")
  title <- paste("Chicago 2017",panel,profile,sep=" · ")
  comp <- if(NROW(pairs))subset(pairs,reference%in%c("gls","pnar","seasonal","mlp","gwn") &
                                       metric%in%c("RMSE","median_MAE","CRPS","NLPD"))
  g <- if(NROW(groups))subset(groups,metric%in%c("CRPS","coverage","IS95"),
                                     select=c(method,group,metric,joint,shuffled,difference))
  z <- if(NROW(ranges))subset(ranges,metric=="CRPS")
  view <- function(keys)if(NROW(scores))scores[,keys,drop=FALSE]
  writeLines(c("<!doctype html><html lang='en'><meta charset='utf-8'>",
    "<meta name='viewport' content='width=device-width,initial-scale=1'>",
    paste0("<title>",esc(title),"</title>"),
    "<style>body{max-width:1180px;margin:2em auto;padding:0 1em;color:#132c44;font:16px/1.5 system-ui}h1,h2{line-height:1.2}h2{margin:1.5em 0 .4em}p{max-width:86ch}strong{color:#a4410b}div{overflow:auto;margin-bottom:1.2em}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px}th,td{text-align:right;padding:.38em .55em;border-bottom:1px solid #d9e5ea;white-space:nowrap}th{background:#16475d;color:white}tr:nth-child(even){background:#f1f7f8}td:first-child,th:first-child{text-align:left}td:last-child{white-space:normal}a{color:#006267}</style>",
    paste0("<h1>",esc(title),"</h1>"),
    sprintf("<p>%d of %d jobs verified · %d warnings · %d sites · %d valid site-months.</p>",
            sum(status),length(status),sum(jobs$status=="warning"),ncol(d$Y),sum(d$mask)),
    if(profile=="smoke")"<p><strong>Functional smoke test. These short chains cannot establish convergence.</strong></p>",
    if(!all(status))"<p><strong>Incomplete. Review missing jobs before comparing methods.</strong></p>",
    "<p>All models use the same 2017 origins. The trend stays at its December 2015 value. All months of 2016 update lagged inputs and filters. The larger geography overlaps the earlier confirmation study.</p>",
    "<h2>Individual sites</h2>",
    "<p>RMSE and MAE use means or submitted points. Median MAE uses lower count medians. Smaller CRPS, NLPD and interval scores are better. Coverage targets 0.95. Neural scores average losses over the scheduled seeds. Dashes indicate unavailable metrics.</p>",
    tab(view(c("method","seeds","status","RMSE","MAE","median_MAE","CRPS","NLPD","coverage","width","IS95","bias"))),
    "<h2>Network totals</h2>",
    "<p>Totals sum valid sites inside each predictive draw. Only GLS and RE-GLS supply a joint predictive distribution.</p>",
    tab(view(c("method","total_RMSE","total_bias","total_median_MAE","total_CRPS","total_coverage","total_width","total_IS95"))),
    "<h2>Selected paired differences</h2>",
    "<p>Model minus reference. The 95% ranges use 5,000 circular resamples of three-month blocks, with all sites together. Treat these as sensitivity to 12 months conditional on the fits and seeds. See paired.csv for all finite contrasts.</p>",
    tab(comp),
    "<h2>Cross-site dependence</h2>",
    "<p>Independent site permutations preserve each marginal sample. Shuffled values average scores over 20 permutations. High means above the training median volume. Differences include shared parameter uncertainty and common effects.</p>",
    tab(g),tab(z),
    "<h2>Sampling and stability</h2>",
    "<p>Continuous checks include identified lag effects and conditional discount log odds. The discrete checks summarize cumulative grid indicators. Peak share is the largest single contribution to a cell mean.</p>",
    tab(diagnostics),
    "<h2>Job ledger</h2>",tab(jobs[,c("host","method","seed","status","note")]),
    "<p>Read REPORTING.md in the launcher bundle for diagnostics and interpretation. All CSV files are alongside this report.</p></html>"),path,useBytes=TRUE)
}
