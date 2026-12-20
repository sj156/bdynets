# One child per panel. Use the existing job lock, chain records and rank-one fit.
task <- readRDS(commandArgs(TRUE)[1L])
config <- task$config
.libPaths(task$libraries)
for (part in c("options","io","gls"))
  source(file.path(config$here,paste0("driver-",part,".R")))
case <- dirname(task$row$dir)
Sys.setenv(GLS_GRID_WORKERS_PER_RUN=as.character(task$per),
           BDYNETS_REVERSAL_METHODS=s4_method_dir(config),
           BDYNETS_FLAT_STUDY_ROOT=dirname(dirname(case)))
if (task$row$design=="common") {
  s4_gls(config,case)
} else {
  s4_stage(config,case,"adaptive-gls",function() {
    input <- file.path(case,"data.rds")
    run <- function(script,args,log) s4_script(config,script,args,file.path(task$row$dir,log))
    args <- c(input,"adaptive",if(config$profile=="full") "formal" else "smoke")
    run("fit_gls.R",args,"fit.log")
    run("publication/score-mixed.R",args,"score.log")
    run("audit_gls.R",c(s4_rep_parent(case),s4_case_id(case),"adaptive"),"audit.log")
    task$artifacts
  })
}
