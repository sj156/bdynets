# Run from the pilot directory with Rscript --vanilla summary-diagnostics.R.
# Only completed, matched pilot chains enter these diagnostic calculations.
# The CSV means are descriptive across draws, including for nonmixing chains.
local({
    here <- if (file.exists("input/panel.rds")) "." else {
        path <- grep("^--file=", commandArgs(), value=TRUE)[1L]
        dirname(normalizePath(sub("^--file=", "", path)))
    }
    root <- Sys.getenv("DIVVY_OUTPUT", file.path(here,"results"))
    out <- file.path(root, "diagnostics")
    dir.create(out, recursive=TRUE, showWarnings=FALSE)
    panel_path <- file.path(here, "input", "panel.rds")
    ids <- rownames(readRDS(panel_path)$Y)
    panel_hash <- digest::digest(file=panel_path, algo="sha256")
    methods <- c("graphMoDE","MoDE")
    retained <- 2001:4000
    snapshots <- seq.int(2010L,4000L,10L)
    stats <- c("logLik","meanD","gateLL","groups")
    cat("Rank-normalized split R-hat, bulk ESS and tail ESS from posterior",
        as.character(packageVersion("posterior")), "\n")
    cat("For fitted_rate only, 200 saved snapshots per chain (every tenth retained sweep).\n")
    cat("All other quantities use all 2,000 retained draws per chain.\n")

    # Count non-self site proposals separately from all visited stations.
    # Discounts are proposed once per occupied class, including rejections
    # outside the bounds. Order proposals exclude pairs of empty experts.
    counts <- function(st) {
        c(sweeps=nrow(st),site_visits=nrow(st)*length(ids),
          site_proposals=sum(st[,"site_proposals"]),site_moves=sum(st[,"site_moves"]),
          order_proposals=sum(st[,"order_proposals"]),order_moves=sum(st[,"order_moves"]),
          discount_proposals=sum(st[,"groups"]),discount_moves=sum(st[,"discount_moves"]))
    }
    rates <- function(jobs, method, phase) {
        ix <- if (phase=="retained") retained else 1:2000
        cnt <- do.call(rbind,lapply(jobs,function(j) counts(j$stats[ix,])))
        df <- data.frame(method=method,phase=phase,chain=0:4,rbind(colSums(cnt),cnt))
        stopifnot(all(df$site_moves<=df$site_proposals),
            all(df$site_proposals<=df$site_visits),
            all(df$order_moves<=df$order_proposals),
            all(df$discount_moves<=df$discount_proposals))
        df$site_acceptance <- with(df, site_moves/site_proposals)
        df$site_per_visit <- with(df, site_moves/site_visits)
        df$order_acceptance <- with(df, order_moves/order_proposals)
        df$discount_acceptance <- with(df, discount_moves/discount_proposals)
        df[,c("method","phase","chain","sweeps","site_visits","site_proposals",
            "site_moves","site_acceptance","site_per_visit","order_proposals",
            "order_moves","order_acceptance","discount_proposals","discount_moves",
            "discount_acceptance")]
    }

    # Each row follows a station even when its expert changes lag order.
    # fitted_rate averages conditional intensities over the 168 training hours.
    station_quantities <- function(j) {
        z <- j$z[retained,]
        group_sizes <- t(apply(z,1,tabulate,nbins=10L))
        pos <- row(z) + (z-1L)*nrow(z)
        gather <- function(mat) matrix(mat[pos],nrow(z),ncol(z))
        stopifnot(all(rowSums(group_sizes>0)==j$stats[retained,"groups"]),
            max(abs(rowSums((group_sizes>0)*j$d[retained,])/rowSums(group_sizes>0) -
                    j$stats[retained,"meanD"]))<1e-12)
        means <- t(vapply(snapshots, function(i) {
            a <- j$snap[[as.character(i)]]
            stopifnot(identical(dim(a),c(168L,10L)))
            k <- j$z[i,]
            occupied <- sort(unique(k))
            colMeans(exp(a[,occupied,drop=FALSE]))[match(k,occupied)]
        }, numeric(length(ids))))
        list(lag_order=z, group_size=gather(group_sizes),
             discount=gather(j$d[retained,]), fitted_rate=means)
    }
    diagnose <- function(x, method, key, station=NA_integer_) {
        stopifnot(ncol(x)==4L, all(is.finite(x)))
        flat <- function(v) min(v)==max(v)
        constant <- flat(x)
        stuck <- sum(apply(x,2L,flat))
        # For all-constant quantities, the diagnostic is undefined.
        # Retain posterior's output for partial constants and tied tails.
        rhat <- bulk <- tail <- NA_real_
        if (!constant) {
            rhat <- posterior::rhat(x)
            bulk <- posterior::ess_bulk(x)
            tail <- posterior::ess_tail(x)
        }
        pass <- stuck==0 && all(is.finite(c(rhat,bulk,tail))) &&
                rhat<1.01 && bulk>=400 && tail>=400
        m <- colMeans(x)
        data.frame(method=method,quantity=key,station=station,id=ids[station],
            draws_per_chain=nrow(x),stride=length(retained)/nrow(x),mean=mean(m),
            chain1=m[1],chain2=m[2],chain3=m[3],chain4=m[4],
            constant_chains=stuck,constant_all=constant,
            rhat=rhat,bulk=bulk,tail=tail,pass=pass,row.names=NULL)
    }
    summarize <- function(d) {
        worst <- function(x,fun) if (all(is.na(x))) NA_real_ else fun(x,na.rm=TRUE)
        data.frame(method=d$method[1L],quantity=d$quantity[1L],series=nrow(d),
            pass=sum(d$pass),constant_all=sum(d$constant_all),
            any_constant_chain=sum(d$constant_chains>0L),
            undefined=sum(!is.finite(d$rhat)|!is.finite(d$bulk)|!is.finite(d$tail)),
            max_rhat=worst(d$rhat,max),min_bulk=worst(d$bulk,min),min_tail=worst(d$tail,min))
    }
    draw_tables <- accept_tables <- list()
    hashes <- NULL
    for (method in methods) {
        jobs <- lapply(1:4,function(i) {
            job <- readRDS(file.path(root,paste0(method,"-",i,".rds")))
            m <- job$meta
            stopifnot(m$method==method, m$chain==i, m$sweeps==4000L, m$warmup==2000L,
                job$i==m$sweeps, identical(m$ids,ids), m$hash[["input/panel.rds"]]==panel_hash,
                identical(as.integer(names(job$snap)),snapshots),
                all(job$z %in% 1:10), all(is.finite(job$stats)))
            job
        })
        if (is.null(hashes)) hashes <- jobs[[1]]$meta$hash
        stopifnot(all(vapply(jobs,function(j) identical(j$meta$hash,hashes),logical(1L))))
        accept_tables[[method]] <- rbind(rates(jobs,method,"warmup"),
                                        rates(jobs,method,"retained"))
        keys <- c(stats,if (method=="graphMoDE") c("logKappa","logH"))
        for (key in keys) {
            x <- do.call(cbind,lapply(jobs,function(j)j$stats[retained,key]))
            draw_tables[[paste(method,key)]] <- diagnose(x,method,key)
        }
        by_station <- lapply(jobs,station_quantities)
        for (key in names(by_station[[1L]])) {
            draw_tables[[paste(method,key)]] <- do.call(rbind,lapply(seq_along(ids),function(i) {
                x <- do.call(cbind,lapply(by_station,function(st)st[[key]][,i]))
                diagnose(x,method,key,i)
            }))
        }
    }
    draws <- do.call(rbind,unname(draw_tables))
    summary <- do.call(rbind,lapply(unname(draw_tables),summarize))
    acceptance <- do.call(rbind,unname(accept_tables))
    stopifnot(nrow(draws)==810,nrow(summary)==18,nrow(acceptance)==20)
    write.csv(draws,file.path(out,"draws.csv"),row.names=FALSE)
    write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
    write.csv(acceptance,file.path(out,"acceptance.csv"),row.names=FALSE)
    cat("Criteria: no constant chain, R-hat < 1.01 and both ESS >= 400.\n")
    print(summary,digits=5,row.names=FALSE)
    cat("Retained draws. Chain 0 aggregates all chains. Acceptance uses eligible proposals.\n")
    print(acceptance[acceptance$phase=="retained",],digits=5,row.names=FALSE)
})
