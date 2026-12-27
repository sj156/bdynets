# Continuous GLS forecasts with a training screen or optional validation-selected GLSS.
s4_gls <- function(config,case) {
  type <- if (identical(config$model,"adaptive")) "adaptive" else "dynamic"
  s4_stage(config,case,config$methods,function() {
    profile <- if(config$profile=="full") "formal" else "smoke"
    dest <- s4_gls_dir(case,s4_method_dir(config),type)
    s4_script(config,"fit_gls.R",c(file.path(case,s4_data_name()),type,profile),file.path(dest,"fit.log"))
    s4_script(config,"score_gls.R",c(file.path(case,s4_data_name()),type,profile),file.path(dest,"score.log"))
    s4_script(config,"audit_gls.R",c(s4_rep_parent(case),s4_case_id(case),type),file.path(dest,"audit.log"))
    file.path(substring(dest,nchar(case)+2L),c("fit.rds","scored.rds","pairs.csv","scores.csv",
      if (bdynets:::.gls_launcher_selection() == "dss") "validation-path.csv" else "amplitude-screen.csv","diagnostics.csv","chain-signs.csv","support-agreement.csv"))
  })
}
