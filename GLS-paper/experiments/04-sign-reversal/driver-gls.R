# One fit supplies continuous GLS and validation-selected GLSS.
s4_gls <- function(config,case) {
  s4_stage(config,case,"gls",function() {
    profile <- if(config$profile=="full") "formal" else "smoke"
    dest <- file.path(case,s4_method_dir(config),"gls-dynamic")
    s4_script(config,"fit_gls.R",c(file.path(case,"panel.rds"),"dynamic",profile),file.path(dest,"fit.log"))
    s4_script(config,"score_gls.R",c(file.path(case,"panel.rds"),"dynamic",profile),file.path(dest,"score.log"))
    s4_script(config,"audit_gls.R",c(dirname(case),basename(case)),file.path(dest,"audit.log"))
    file.path(s4_method_dir(config),"gls-dynamic",c("fit.rds","scored.rds","pairs.csv","scores.csv",
      "validation-path.csv","diagnostics.csv","chain-signs.csv","support-agreement.csv"))
  })
}
