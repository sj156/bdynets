audit_fit <- function(meta,stability,profile) {
  t <- if(profile=="full")c(1.01,400,200) else c(1.05,100,100)
  d <- meta$detail
  s <- meta$diagnostics
  z <- subset(s,parameter!="discount")
  q <- data.frame(term=z$parameter,kind="scalar",Rhat=z$Rhat,bulk=z$ESS_bulk,tail=z$ESS_tail)
  stopifnot(nrow(d$terms)>0,length(d$odds)==3L)
  q <- rbind(q,data.frame(term="discount_log_odds",kind="conditional",
                           Rhat=d$odds[1],bulk=d$odds[2],tail=d$odds[3]),d$terms)
  q$flag <- with(q,!is.finite(Rhat+bulk+tail)|Rhat>t[1]|bulk<t[2]|tail<t[3])
  cuts <- d$discount_splits
  cuts$flag <- with(cuts,!is.finite(Rhat+ESS)|Rhat>t[1]|ESS<t[2]|minimum_switches==0)
  grid <- sort(meta$control$discount_grid)
  counts <- d$counts
  chains <- meta$control$n_chains
  stopifnot(chains==if(profile=="full")10L else 4L,
            nrow(counts)==length(grid),ncol(counts)==chains,
            all(colSums(counts)==(meta$control$n_iter-meta$control$burn_mcmc)%/%meta$control$thin))
  occupancy <- data.frame(chain=rep(seq_len(chains),each=length(grid)),discount=rep(grid,chains),
                          count=c(counts),share=c(sweep(counts,2,colSums(counts),"/")))
  safe <- function(x,f)if(all(is.finite(x)))f(x) else NA_real_
  overall <- data.frame(chains=chains,kept_per_chain=colSums(counts)[[1L]],
      forecasts_per_chain=length(meta$draws)%/%chains,max_Rhat=safe(q$Rhat,max),min_bulk=safe(q$bulk,min),min_tail=safe(q$tail,min),
      continuous_flags=sum(q$flag),grid_flags=sum(cuts$flag),floor=mean(occupancy$share[occupancy$discount==min(grid)]),
      min_split_switches=min(cuts$minimum_switches),stability)
  flags <- c(if(sum(q$flag)>0)paste(sum(q$flag),"continuous diagnostics flagged"),
             if(any(cuts$flag))"Cumulative discount diagnostics flagged",
             if(stability$peak_share>=.5)"Single draw dominates a forecast mean",
             if(stability$relative_spread>.05)"Chain RMSE spread exceeds 5%",
             if(stability$crps_width>1e-5)"Wide numerical CRPS bounds")
  list(summary=overall,continuous=q,splits=cuts,occupancy=occupancy,flags=flags)
}
