# Generate paired panels before any model fitting or validation.
study <- function(name) getFromNamespace(paste0(".gls_study_", name), "bdynets")
base_cases <- c("physical_static","physical_dynamic","mixed_static","mixed_dynamic")
case_ids <- c(base_cases,paste0(base_cases,"_q015"))
case_signals <- setNames(rep(c(.10,.15),each=length(base_cases)),case_ids)
split_grid <- list(train = 1:1200, validation = 1201:1500, test = 1501:1800)

grid_template <- function(seed) {
  cfg <- bdynets::gls_study_control("full", seed = seed)
  graph <- bdynets::gls_grid(3L)
  pairs <- bdynets::gls_all_pairs(graph)
  k <- nrow(graph$edges)
  # Draw 20 physical sources, then move 12 of the same slots while preserving
  # their target, sign and coefficient magnitude.
  set.seed(study("seed")("grid2", "support", cfg))
  one <- which(pairs$pair_class == "one-hop")
  slots <- one[sample.int(length(one), 20L)]
  moved <- slots
  dest <- rep(c("one-hop","two-hop","far/unreachable"), c(8L,8L,4L))
  for (i in 9:20) {
    eligible <- which(pairs$target == pairs$target[slots[i]] & pairs$pair_class == dest[i])
    eligible <- setdiff(eligible, moved[seq_len(i-1L)])
    if (!length(eligible)) stop("No source available for the requested rewiring.")
    moved[i] <- eligible[sample.int(length(eligible), 1L)]
  }
  self <- which(pairs$pair_class == "self")
  links <- list(physical = c(self, slots), mixed = c(self, moved))
  stopifnot(identical(pairs$target[links$physical], pairs$target[links$mixed]),
            !anyDuplicated(links$physical), !anyDuplicated(links$mixed))
  # Carry the class-specific mixed-grid amplitudes into their paired physical
  # slots; a small heterogeneous multiplier is reused across the four cells.
  size <- c(rep(cfg$self_multiplier,k), rep(cfg$one_hop_multiplier,8),
            rep(cfg$two_hop_multiplier,8), rep(cfg$far_multiplier,4)) * runif(k+20, .85, 1.15)
  sign <- c(sample(rep(c(1,1,-1,1,-1), length.out=k)),
            sample(rep(c(1,1,-1,1,-1), length.out=20)))
  set.seed(study("seed")("DGP", "means", cfg))
  means <- runif(k, cfg$target_mean_min, cfg$target_mean_max)
  Q <- study("fourier_design")(1800L, 300L, 2L)
  gamma <- study("make_true_season")(k, cfg)
  season <- Q %*% t(gamma)
  alpha <- log(means) - log(colMeans(exp(season)))
  set.seed(study("seed")("grid2", "phase", cfg))
  phase <- runif(1, 0, 2*pi)
  factor <- sqrt(2) * sin(2*pi*(1:1800)/450 + phase)
  list(seed=seed, graph=graph, pairs=pairs, k=k, links=links, size=size, sign=sign,
       means=means, center=log1p(means), scale=cfg$x_scale, alpha=alpha, Q=Q, gamma=gamma,
       season=season, factor=factor, phase=phase, static_energy=cfg$static_energy_fraction)
}

grid_noise <- function(seed, k=24L) {
  set.seed(seed)
  list(initial=runif(k), u=matrix(runif(1800L*k),1800L,k))
}

simulate_grid_case <- function(design, case, gain, noise, alpha=design$alpha) {
  dyn <- grepl("dynamic",case)
  q <- unname(case_signals[[case]])
  ix <- if (grepl("physical",case)) design$links$physical else design$links$mixed
  k <- design$k
  effects <- gain * q * design$size * design$sign
  coordinates <- as.matrix(design$pairs[ix,c("target","source")])
  B <- L <- matrix(0,k,k)
  B[coordinates] <- effects * if (dyn) sqrt(design$static_energy) else 1
  if (dyn) L[coordinates] <- effects * sqrt(1-design$static_energy)
  fixed <- sweep(design$season,2L,alpha,"+")
  pre <- qpois(noise$initial,design$means)
  last <- pre
  Y <- lambda <- network <- matrix(0,1800L,k,dimnames=list(NULL,design$graph$edges$name))
  for (t in seq_len(nrow(Y))) {
    x <- (log1p(last)-design$center)/design$scale
    net <- as.numeric(B %*% x)
    if (dyn) net <- net + design$factor[t] * as.numeric(L %*% x)
    mu <- exp(fixed[t,] + net)
    if (any(!is.finite(mu)) || max(mu)>1e5) stop("Unstable grid DGP.")
    Y[t,] <- last <- qpois(noise$u[t,],mu)
    lambda[t,] <- mu
    network[t,] <- net
  }
  list(Y=Y,lambda=lambda,pre=pre,B=B,L=L,network=network,alpha=alpha,
       rms=sqrt(mean(network^2)),signal=q)
}

# Ten independent pilot designs, each shared across all four factorial cells.
# The mixed-dynamic cell anchors RMS matching separately at each signal.
calibrate_grid <- function(signal=.10) {
  cases <- names(case_signals)[case_signals==signal]
  anchor <- cases[grepl("^mixed_dynamic",cases)]
  stopifnot(length(cases)==4L,length(anchor)==1L)
  seeds <- 165392L + (1:10)*997L
  pilots <- lapply(seeds,grid_template)
  noises <- lapply(seeds + 17239L,grid_noise)
  gains <- setNames(rep(1,4L),cases)
  history <- list()
  for (step in 0:2) {
    rows <- lapply(cases,function(case) {
      rms <- vapply(seq_along(seeds),function(i)
        simulate_grid_case(pilots[[i]],case,gains[[case]],noises[[i]])$rms, numeric(1))
      data.frame(step=step,case=case,signal=signal,pilot_seed=seeds,noise_seed=seeds+17239L,gain=gains[[case]],rms=rms)
    })
    tab <- do.call(rbind,rows)
    history[[step+1L]] <- tab
    pooled <- vapply(cases, function(case) sqrt(mean(tab$rms[tab$case == case]^2)), numeric(1))
    if (step<2) gains <- gains * as.numeric(pooled[anchor]) / pooled
  }
  if (max(abs(pooled/pooled[anchor]-1))>.015) stop("Pilot RMS mismatch exceeds 1.5%.")
  list(gains=gains,history=do.call(rbind,history),pooled=pooled)
}

grid_count_checksum <- function(Y) {
  path <- tempfile()
  on.exit(unlink(path))
  writeBin(as.integer(Y), path, size = 4L, endian = "little")
  unname(tools::md5sum(path))
}

save_grid_inputs <- function(directory, seed=20261130L) {
  out <- file.path(directory,"inputs")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  targets <- file.path(out,paste0(case_ids,".rds"))
  if (any(file.exists(targets))) stop("Output panels already exist; use a fresh run directory.")
  calibrations <- lapply(c(.10,.15),calibrate_grid)
  cal <- list(gains=do.call(c,lapply(calibrations,`[[`,"gains")),
              history=do.call(rbind,lapply(calibrations,`[[`,"history")))
  write.csv(cal$history,file.path(directory,"pilot_calibration.csv"),row.names=FALSE)
  des <- grid_template(seed)
  get_seed <- function(label) study("seed")("grid2 innovations",label,list(seed=seed))
  official <- grid_noise(get_seed("final"))
  prep <- lapply(1:3,function(i) grid_noise(get_seed(paste("intercept",i))))
  summary <- list()
  hashes <- setNames(character(length(case_ids)), case_ids)
  for (case in case_ids) {
    gain <- cal$gains[[case]]
    # Nuisance intercepts target the same 24 predeclared means, using independent
    # calibration innovations; official panel counts never enter this step.
    alpha <- des$alpha
    for (step in seq_along(prep)) {
      pilot <- simulate_grid_case(des,case,gain,prep[[step]],alpha)
      alpha <- alpha + log(des$means/colMeans(pilot$lambda))
    }
    z <- simulate_grid_case(des,case,gain,official,alpha)
    raw_x <- log1p(rbind(z$pre,head(z$Y,-1)))
    standardized <- study("standardize_from_train")(raw_x,split_grid$train)
    p <- des$pairs; at <- as.matrix(p[,c("target","source")])
    theta <- z$B[at] + outer(z$L[at],des$factor)
    theta_fit <- theta * (standardized$scale[p$source]/des$scale)
    # Centering differences also shift the baseline, with a time-varying shift
    # when a dynamic coefficient multiplies a nonzero centering difference.
    shift <- (standardized$center - des$center)/des$scale
    baseline <- sweep(des$season, 2L, alpha + as.numeric(z$B %*% shift), "+") +
      outer(des$factor,as.numeric(z$L %*% shift))
    reconstructed <- baseline
    for (a in 1:des$k) {
      rows <- which(p$target==a)
      reconstructed[,a] <- baseline[,a] + rowSums(standardized$X[,p$source[rows],drop=FALSE] *
        t(theta_fit[rows,,drop=FALSE]))
    }
    stopifnot(max(abs(reconstructed-log(z$lambda)))<1e-10,
              sum(rowSums(theta_fit^2)>0)==44L)
    input <- list(case_id=case,signal=z$signal,graph=des$graph,pairs=p,Y=z$Y,covariates=des$Q,
      pre_history=matrix(z$pre,nrow=1L,dimnames=list(NULL,colnames(z$Y))),split=split_grid,
      truth_lambda=z$lambda,truth_theta=theta_fit,truth_baseline=baseline,
      generator=list(B=z$B,L=z$L,alpha=alpha,gamma=des$gamma,phase=des$phase,
        factor=des$factor,center=des$center,scale=des$scale,means=des$means),
      metadata=list(seed=seed,final_noise_seed=get_seed("final"),gain=gain,
        train_center=standardized$center,train_scale=standardized$scale,
        truth_scale="training-standardized log1p lag"))
    dest <- file.path(out,paste0(case,".rds"))
    hashes[case] <- grid_count_checksum(z$Y)
    tmp <- tempfile(tmpdir=out); saveRDS(input,tmp)
    if (!file.rename(tmp,dest)) stop("Could not publish ",dest)
    summary[[case]] <- data.frame(case=case,signal=z$signal,gain=gain,panel_rms=z$rms,
      target_min=min(des$means),target_max=max(des$means),observed_min=min(colMeans(z$Y)),
      observed_max=max(colMeans(z$Y)),noise_seed=get_seed("final"))
  }
  write.csv(do.call(rbind,summary),file.path(directory,"generator_summary.csv"),row.names=FALSE)
  write.csv(data.frame(case_id=case_ids, md5=unname(hashes)),
            file.path(out,"count_checksums.csv"),row.names=FALSE)
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if (!length(args) %in% 1:2) stop("Rscript generate_grid.R <new-run-directory> [seed]")
  save_grid_inputs(args[1L], if (length(args)==2L) as.integer(args[2L]) else 20261130L)
}
