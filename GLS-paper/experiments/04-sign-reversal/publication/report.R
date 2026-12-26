# The two source equations are shared across designs. Restrict the structural
# contrast to the remaining 28 targets, with 29 cross-series candidates each.
s4p_scores <- function(row, streams) {
  pairs <- read.csv(file.path(row$dir,"pairs.csv"))
  scores <- read.csv(file.path(row$dir,"scores.csv"))
  truth <- readRDS(file.path(dirname(row$dir),"truth.rds"))
  steady_rows <- s4p_steady(streams[[5L*row$replicate]])
  result <- lapply(c("continuous","paired_1se"),function(choice) {
    p <- pairs[pairs$decision==choice,]
    z <- scores[scores$decision==choice,]
    pos <- cbind(p$target,p$source)
    stopifnot(nrow(z)==1L,z$method=="gls-adaptive",nrow(p)==900L,
              all(pos %in% 1:30),!anyDuplicated(p[c("target","source")]),
              all(p$true_pre==truth$A_pre[pos]),all(p$true_post==truth$A_post[pos]),
              is.logical(p$selected),!anyNA(p$selected),
              all(is.finite(p$estimated_pre)),all(is.finite(p$estimated_post)))
    keep <- p$target>2L & p$target!=p$source
    active <- keep & p$true_pre!=0
    reversing <- active & p$true_pre!=p$true_post
    stable <- active & !reversing
    matched <- active & !p$target %in% steady_rows
    null <- keep & !active
    stopifnot(sum(matched)==28L,sum(active)==56L,sum(null)==756L,
              if (row$design=="mixed") identical(matched,reversing) else !any(stable))
    selected <- p$selected
    pre <- sign(p$true_pre)*p$estimated_pre
    post <- sign(p$true_pre)*p$estimated_post
    correct <- selected & pre>0 & sign(p$estimated_post)==sign(p$true_post)
    avg <- function(x,group) if (any(group)) mean(x[group]) else NA_real_
    data.frame(design=row$design,rho=row$rho,replicate=row$replicate,
      method=if(choice=="continuous") "GLS" else "GLSS",
      reverse_correct=avg(correct,reversing),matched_reverse_correct=avg(correct,matched),
      steady_correct=avg(correct,stable),false_reversal=avg(selected & pre*post<0,stable),
      wrong_steady_sign=avg(selected & pre>0 & post<0,stable),
      reversal_retained=avg(selected,reversing),steady_retained=avg(selected,stable),
      excluded=avg(!selected,null),selected=sum(selected & keep),
      reverse_pre=avg(pre,reversing),reverse_post=avg(post,reversing),
      steady_pre=avg(pre,stable),steady_post=avg(post,stable),
      mae=z$test_MAE,rmse=z$test_RMSE,nlp=z$mean_neg_log_prob,
      coverage90=z$coverage90,width90=z$width90)
  })
  do.call(rbind,result)
}

s4p_report <- function(ctx,jobs) {
  if (!nrow(jobs) || any(jobs$status!="complete"))
    stop("Unfinished jobs. Inspect inventory.csv and repeat --action=run before reporting.",call.=FALSE)
  scores <- do.call(rbind,lapply(seq_len(nrow(jobs)),function(i) s4p_scores(jobs[i,],ctx$streams)))
  if (ctx$config$profile=="smoke") {
    write.csv(scores,file.path(ctx$out,"smoke-scores.csv"),row.names=FALSE)
    message("Smoke test complete. No publication estimates made.")
    return(invisible(NULL))
  }
  tmp <- tempfile(".report-",tmpdir=ctx$out)
  if (!dir.create(tmp)) stop("Cannot stage report.")
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  result <- s4p_tables(scores,tmp)
  d <- s4p_diagnostics(jobs,tmp)
  write.csv(jobs[c("design","rho","replicate","record_sha256","elapsed_seconds")],
            file.path(tmp,"fits.csv"),row.names=FALSE)
  writeLines(capture.output(dput(list(runtime=ctx$config$runtime,mixed_scorer=ctx$mixed_scorer))),
             file.path(tmp,"runtime.txt"))
  check <- sprintf("%d fits passed, %d flagged, %d missing or incomplete.",
                   sum(d$status=="pass"),sum(d$status=="flag"),sum(d$status=="missing"))
  writeLines(c("Study 4. Common and mixed sign reversals",
    "Adaptive rank-one GLS and its paired one-standard-error GLSS selection share one posterior.",
    "Each fit used four chains of 15,000 iterations, including 5,000 warmup iterations.",
    "Matched panels share the first 150 responses and source paths. Only 14 steady target rows change.",
    "The common panel has 56 reversing downstream links. Mixed has 28 reversing and 28 steady.",
    "Primary recovery requires retention and both training-regime average signs correct.",
    "Matched recovery compares precisely the 28 links reversing in both designs.",
    "False reversal counts opposite estimated signs among all steady links, with dropped links counted as zero.",
    "wrong_steady_sign also requires the correct pre-switch sign. Exclusion uses 756 inactive links.",
    "Pre/post effects average the zero-to-one log mean contrast aligned by the true initial sign.",
    "All forecast scores use all 30 series at 75 post-switch test times and cannot measure switch anticipation.",
    "NLP is mean negative log predictive probability. Intervals use the 5th and 95th percentiles of the posterior predictive count mixture.",
    "CSV rates are fractions. The table uses percentages and requires LaTeX booktabs.",
    "Each SE uses 50 independent replicate values or 50 paired differences, never individual links.",
    "Common strengths other than 0.25, when requested, appear only in the CSVs.",
    "Diagnostic warnings never exclude fits. Review before publication. R-hat <= 1.01 and ESS >= 400.",
    "Chain signs retain the historical denominator of 58 active cross-links including both source equations.",
    check),file.path(tmp,"README.txt"))
  files <- list.files(tmp)
  id <- substr(digest::digest(setNames(unname(tools::md5sum(file.path(tmp,files))),files),algo="sha256"),1,12)
  name <- paste0("study4-results-",id)
  dest <- file.path(ctx$out,name)
  if (dir.exists(dest)) {
    if (!identical(unname(tools::md5sum(file.path(tmp,files))),unname(tools::md5sum(file.path(dest,files)))))
      stop("A previous export with the same ID differs. Inspect ",dest)
  } else if (!file.rename(tmp,dest)) stop("Cannot publish results.")
  old <- setwd(ctx$out)
  on.exit(setwd(old),add=TRUE)
  pack <- tempfile(".pack-",tmpdir=ctx$out)
  on.exit(unlink(pack),add=TRUE)
  if (utils::tar(pack,file.path(name,files),compression="gzip",tar="internal")!=0L ||
      !file.rename(pack,paste0(dest,".tar.gz"))) stop("Cannot package the results.")
  print(subset(result$summary,rho==.25 & metric %in% c("reverse_correct","steady_correct","false_reversal")),
        row.names=FALSE,digits=4)
  message(check," Review diagnostics-summary.csv before publication.\nCompact results: ",dest,".tar.gz")
}
