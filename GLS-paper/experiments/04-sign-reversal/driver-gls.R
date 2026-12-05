# One fit supplies continuous GLS and validation-selected GLSS.
s4_gls <- function(config,case) {
  s4_stage(config,case,"gls",function() {
    profile <- if(config$profile=="full") "formal" else "smoke"
    dest <- s4_gls_dir(case,s4_method_dir(config))
    s4_script(config,"fit_gls.R",c(file.path(case,s4_data_name()),"dynamic",profile),file.path(dest,"fit.log"))
    s4_script(config,"score_gls.R",c(file.path(case,s4_data_name()),"dynamic",profile),file.path(dest,"score.log"))
    s4_script(config,"audit_gls.R",c(s4_rep_parent(case),s4_case_id(case)),file.path(dest,"audit.log"))
    file.path(if(s4_flat()) "gls" else file.path(s4_method_dir(config),"gls-dynamic"),c("fit.rds","scored.rds","pairs.csv","scores.csv",
      "validation-path.csv","diagnostics.csv","chain-signs.csv","support-agreement.csv"))
  })
}
