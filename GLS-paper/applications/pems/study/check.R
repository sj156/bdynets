#!/usr/bin/env Rscript
# Run from the repository root with the checkout installed. No model fitting.
library(bdynets)
app <- file.path("GLS-paper","applications","pems")
source(file.path(app,"data.R"))
for (file in c("panel.R","projection.R","report.R")) source(file.path(app,"study",file))
archive <- file.path(app,"workstation","pems-orange-county-workdays.zip")
for (profile in c("pilot","full")) {
  cfg <- pems_profile(profile)
  panel <- pems_data(archive,cfg)
  a <- pems_audit(panel)
  x <- panel$workday
  valid <- x$split$validation
  test <- x$split$test
  y <- x$Y_raw[valid,]
  m <- x$quality_mask[valid,]
  stopifnot(sum(m)==if (profile=="pilot") 3456L else 52127L,
            sum(a$clean_history[test,])==if (profile=="pilot") 3451L else 48351L,
            sum(x$quality_mask[test,])==cfg$cells)
  # Deterministic rate arrays test the score code only. No study results are written.
  rates <- array(c(0.8*y+1,1.2*y+1),c(dim(y),2L))
  loss <- pems_masked_loss(y,rates,m)
  stopifnot(max(abs(pems_masked_loss(y,rates,m | TRUE)-
                 gls_dss_validation_loss(y,rates,"mean_neg_log_prob")))<1e-10)
  sizes <- c(20, 300)
  nb_loss <- pems_masked_loss(y,rates,m,sizes)
  stopifnot(max(abs(pems_masked_loss(y,rates,m | TRUE,sizes)-
                 gls_dss_validation_loss(y,rates,"mean_neg_log_prob",nb_size=sizes)))<1e-10)
  p1 <- dpois(y[m],rates[,,1][m],log=TRUE)
  p2 <- dpois(y[m],rates[,,2][m],log=TRUE)
  reference <- log(2)-mean(pmax(p1,p2)+log1p(exp(-abs(p1-p2))))
  stopifnot(abs(mean(loss)-reference)<1e-10)
  y[!m] <- NA_real_
  rates[rep(!m,2L)] <- NA_real_
  stopifnot(identical(loss,pems_masked_loss(y,rates,m)),
            identical(nb_loss,pems_masked_loss(y,rates,m,sizes)))
  # Exercise the report's empty-detector path without fitting to test data.
  idx <- rep(test,ncol(x$Y))
  y0 <- c(x$Y_raw[test,])
  z <- data.frame(period="test",row=idx,series=rep(seq_len(ncol(x$Y)),each=length(test)),
      timestamp=x$time_labels[idx],valid=c(x$quality_mask[test,]),observed=y0,
      level=.95,log_score=-1,mean_intensity=1,count_lower=0,count_upper=2)
  tab <- pems_tables(z,"check",x,a,pems_profile("pilot")$sites)
  stopifnot(sum(tab$by_station$cells)==cfg$cells,
            all(is.na(tab$by_station$RMSE[tab$by_station$cells==0])),
            all(tab$by_station$model=="check"))
  if (profile=="full") stopifnot(setequal(tab$by_station$segment[tab$by_station$cells==0],
                                            c(282L,930L,931L)))
  message(profile," passed lag, graph, masking, pooled loss and detector checks.")
}
