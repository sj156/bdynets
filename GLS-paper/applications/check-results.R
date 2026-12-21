# Run from the repository root with Rscript GLS-paper/applications/check-results.R
app <- "GLS-paper/applications"
source(file.path(app,"results.R"))
source(file.path(app,"divvy/study/scripts/design.R"))
source(file.path(app,"divvy/study/scripts/io.R"))
local({
  base <- tempfile("application results ")
  dir.create(base)
  on.exit(unlink(base,recursive=TRUE))
  jobs <- divvy_plan("smoke")
  for (i in seq_len(nrow(jobs))) {
    job <- jobs[i,]
    horizon <- if (i>4L) "divvy-summer-24h" else "divvy-summer"
    model <- if (i%%2L) "gls" else "adaptive-gls"
    expected <- file.path(base,horizon,model,if(i<=2L) "annual" else "fit")
    stopifnot(identical(study_job_path(base,job),expected))
  }
  for (study in c("divvy-summer","divvy-summer-24h","chicago-crime","pems")) {
    root <- file.path(base,study)
    stopifnot(job_path(root,"adaptive_gls")==file.path(root,"adaptive-gls","fit"),
              job_path(root,"gls")==file.path(root,"gls","fit"),
              competitor_path(root,"PNAR1")==job_path(root,"pnar"),
              competitor_path(root,"sa-PGSS")==job_path(root,"sa_pgss"),
              competitor_path(root,"Graph-WaveNet")==job_path(root,"gwn"),
              competitor_path(root,"STGCN")==job_path(root,"stgcn"))
    test <- data.frame(model=c("PNAR1","PNAR2","Graph-WaveNet"), cells=10L,
                       RMSE=1,MAE=.5,NLPD=c(.1,Inf,NA),coverage95=c(.95,.9,NA))
    publish_scores(root,test)
    path <- file.path(root,"competitors","scores.csv")
    saved <- read.csv(path)
    stopifnot(identical(saved$model,c("PNAR(1)","PNAR(2)","Graph WaveNet")),
              identical(saved$NLPD,test$NLPD), !nzchar(Sys.readlink(path)))
    stopifnot(inherits(try(publish_scores(root,rbind(test,test)),silent=TRUE),"try-error"),
              identical(read.csv(path),saved))
  }
})
message("Application result paths and score publication passed.")
