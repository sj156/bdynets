# Read-only reporting of completed urban MH draws. No fitting or random draws.
.gmde_urban_trace_extract <- function(root, times=c(1L,84L,168L)) {
    reg <- jsonlite::read_json(file.path(root,"registration.json"),simplifyVector=TRUE)
    pos <- read.csv(file.path(jsonlite::read_json(file.path(root,"graph/registration.json"))$dataset,"data/sites.csv"))
    stopifnot(identical(pos$site_id,1:100),identical(as.integer(times),c(1L,84L,168L)))
    corners <- c(1L,10L,91L,100L)
    centre <- pos$site_id[which.min((pos$x_km-5)^2+(pos$y_km-5)^2)]
    sites <- c(corners[1:2],centre,corners[3:4])
    result <- list(times=times,sites=sites,positions=pos)
    cfg <- jsonlite::read_json(file.path(root,"graph/registration.json"),simplifyVector=TRUE)$config
    result$first_lag <- if (is.null(cfg$first_lag)) 0L else cfg$first_lag
    for (arm in c("graph","mode")) {
        tr <- read.csv(file.path(root,arm,"recovery/traces.csv"))
        stopifnot(nrow(tr)==16000L)
        theta <- lapply(1:10,function(k) array(NA_real_,c(2000L,4L,3L,k+1L)))
        field <- if(arm=="graph") array(NA_real_,c(2000L,4L,5L,10L)) else NULL
        for(ch in 1:4) {
            folder <- file.path(root,arm,paste0("chain-",ch))
            done <- readRDS(file.path(folder,"done.rds"))
            stopifnot(done$completed==4000L,done$chain==ch)
            for(last in seq.int(2050L,4000L,50L)) {
                b <- readRDS(file.path(folder,sprintf("block-%04d.rds",last)))
                stopifnot(identical(b$iterations,seq.int(last-49L,last)),length(b$draws)==50L)
                for(j in 1:50) {
                    it <- b$iterations[j]; draw <- b$draws[[j]]
                    for(k in 1:10) {
                        stopifnot(identical(dim(draw$theta[[k]]),c(169L,k+1L)))
                        # Stored theta includes t=0, so observation time t is row t+1.
                        theta[[k]][it-2000L,ch,,] <- draw$theta[[k]][times+1L,,drop=FALSE]
                    }
                    if(arm=="graph") {
                        stopifnot(identical(dim(draw$field),c(100L,10L)))
                        field[it-2000L,ch,,] <- draw$field[sites,,drop=FALSE]
                    } else {
                        want <- as.numeric(tr[tr$chain==ch & tr$iteration==it,paste0("pi",1:10)])
                        stopifnot(max(abs(want-draw$pi))<1e-12)
                    }
                }
            }
        }
        stopifnot(all(vapply(theta,function(x) all(is.finite(x)),logical(1))),
                  is.null(field)||all(is.finite(field)))
        result[[arm]] <- list(trace=tr,theta=theta,field=field)
    }
    result
}
.gmde_urban_trace_panel <- function(values,iterations,title,burn=NULL) {
    stopifnot(is.matrix(values),ncol(values)==4L,nrow(values)==length(iterations),all(is.finite(values)))
    yr <- range(values); pad <- if(diff(yr)>0) .05*diff(yr) else max(abs(yr[1])*.05,.05)
    plot(NA,xlim=range(iterations),ylim=yr+c(-pad,pad),xlab="MCMC iteration",ylab="Parameter value",main=title,cex.main=1)
    if(!is.null(burn)) abline(v=burn,lty=2,col="#777777")
    cc <- c("#2166ac","#d73027","#238b45","#762a83")
    for(ch in 1:4) lines(iterations,values[,ch],col=adjustcolor(cc[ch],alpha.f=.80),lwd=.65)
}
.gmde_urban_trace_legend <- function(note) {
    mtext("Blue: chain 1     Red: chain 2     Green: chain 3     Purple: chain 4",side=1,outer=TRUE,line=.2,cex=.8)
    mtext(note,side=1,outer=TRUE,line=1.5,cex=.75)
}
.gmde_urban_trace_scalar_page <- function(data,arm,vars,labels,title,nr,nc) {
    par(mfrow=c(nr,nc),mar=c(3.3,3.3,2,1),oma=c(3,0,3,0),mgp=c(2,.55,0),family="sans")
    tr <- data[[arm]]$trace
    for(j in seq_along(vars)) {
        var <- vars[j]
        values <- sapply(1:4,function(ch) {
            d <- tr[tr$chain==ch,];stopifnot(identical(d$iteration,1:4000))
            if(var=="h") exp(d$log_h) else if(var=="kappa") exp(d$log_kappa) else d[[var]]
        })
        .gmde_urban_trace_panel(values,1:4000,labels[j],burn=2000)
    }
    mtext(title,side=3,outer=TRUE,line=.7,font=2,cex=1.3)
    .gmde_urban_trace_legend("Dashed line: end of warmup (2000). Original component labels; all 4000 iterations.")
}
.gmde_urban_trace_theta_page <- function(data,arm,k,tt) {
    p <- k+1L; nc <- if(p<=3L) p else 3L; nr <- ceiling(p/nc)
    par(mfrow=c(nr,nc),mar=c(3.3,3.3,2,1),oma=c(3,0,3,0),mgp=c(2,.55,0),family="sans")
    coef_names <- if (isTRUE(data$first_lag == 1L)) {
        c("Intercept",paste0("Lag ",seq_len(k)," coefficient"))
    } else c("Intercept","Current-time coefficient",if(k>1)paste0("Lag ",1:(k-1)," coefficient"))
    for(j in 1:p) .gmde_urban_trace_panel(data[[arm]]$theta[[k]][,,tt,j],2001:4000,coef_names[j])
    if(p<nr*nc) for(j in seq_len(nr*nc-p)) plot.new()
    name <- if(arm=="graph")"graphMoDE (Exp-W)" else "MoDE"
    mtext(sprintf("%s: theta, component k=%d, observation time t=%d",name,k,data$times[tt]),side=3,outer=TRUE,line=.7,font=2,cex=1.2)
    .gmde_urban_trace_legend("MCMC iteration on horizontal axis; observation time t is fixed. Retained draws only (2001-4000).")
}
.gmde_urban_trace_field_page <- function(data,k) {
    par(mfrow=c(2,3),mar=c(3.3,3.3,2,1),oma=c(3,0,3,0),mgp=c(2,.55,0),family="sans")
    for(j in 1:5) {
        id <- data$sites[j];pos <- data$positions[id,]
        .gmde_urban_trace_panel(data$graph$field[,,j,k],2001:4000,
            sprintf("phi: site %d, coordinates (%.1f, %.1f)",id,pos$x_km,pos$y_km))
    }
    plot.new();plot.window(xlim=c(0,10),ylim=c(0,10),asp=1)
    abline(v=0:10,h=0:10,col="#dddddd",lwd=.5)
    pos <- data$positions[data$sites,]
    points(pos$x_km,pos$y_km,pch=21,bg="#344e64",cex=1.4)
    text(pos$x_km,pos$y_km,pos$site_id,pos=ifelse(pos$x_km<5,4,2),cex=.8)
    title("Fixed geometry: four corners and center",cex.main=.9)
    mtext(sprintf("graphMoDE (Exp-W): membership field phi, component k=%d",k),side=3,outer=TRUE,line=.7,font=2,cex=1.3)
    .gmde_urban_trace_legend("Iterations 2001-4000; sites selected by geometry, without trace or generating-label selection.")
}
countdlm_urban_parameter_traces <- function(root,out,cache=NULL) {
    root <- normalizePath(root)
    stopifnot(!dir.exists(out),dir.create(out,recursive=FALSE))
    read_cfg <- function(arm)
        jsonlite::read_json(file.path(root,arm,"registration.json"),simplifyVector=TRUE)$config
    gcfg <- read_cfg("graph")
    mcfg <- read_cfg("mode")
    for (key in c("first_lag","rho","discount_bounds","adjustment"))
        stopifnot(identical(gcfg[[key]],mcfg[[key]]))
    first <- if (is.null(gcfg$first_lag)) 0L else gcfg$first_lag
    data <- if(is.null(cache)) .gmde_urban_trace_extract(root) else readRDS(cache)
    stopifnot(first %in% 0:1, identical(as.integer(first),
        if(is.null(data$first_lag)) 0L else as.integer(data$first_lag)))
    write.csv(data$positions[data$sites,],file.path(out,"selected-spatial-sites.csv"),row.names=FALSE)
    # Verify every site's meaning in each chain without relabeling the draws.
    slots <- do.call(rbind,lapply(c("graph","mode"),function(arm) do.call(rbind,lapply(1:4,function(ch) {
        d <- data[[arm]]$trace;d <- d[d$chain==ch & d$iteration>2000,]
        data.frame(model=arm,chain=ch,k=1:10,N_min=vapply(d[paste0("N",1:10)],min,numeric(1)),
                   N_max=vapply(d[paste0("N",1:10)],max,numeric(1)))
    }))))
    write.csv(slots,file.path(out,"slot-occupancy.csv"),row.names=FALSE)
    scalar_pages <- list(
        list(arm="graph",vars=c("h","kappa","log_h","log_kappa"),labels=c("h (original scale)","kappa (original scale)","log h (sampling scale)","log kappa (sampling scale)"),title="graphMoDE (Exp-W): global parameters",nr=2,nc=2),
        list(arm="graph",vars=paste0("d",1:10),labels=paste0("d[",1:10,"]"),title="graphMoDE (Exp-W): component discounts d",nr=2,nc=5),
        list(arm="mode",vars=paste0("d",1:10),labels=paste0("d[",1:10,"]"),title="MoDE: component discounts d",nr=2,nc=5),
        list(arm="mode",vars=paste0("pi",1:10),labels=paste0("pi[",1:10,"]"),title="MoDE: global mixture weights pi",nr=2,nc=5))
    grDevices::pdf(file=file.path(out,"scalar-parameters.pdf"),width=15,height=9,family="Helvetica",useDingbats=FALSE)
    for(p in scalar_pages) do.call(.gmde_urban_trace_scalar_page,c(list(data=data),p))
    invisible(dev.off())
    pngs <- c("graph-global","graph-discounts","mode-discounts","mode-weights")
    for(j in seq_along(scalar_pages)) {
        ragg::agg_png(file.path(out,paste0(pngs[j],".png")),width=2200,height=1300,res=150)
        do.call(.gmde_urban_trace_scalar_page,c(list(data=data),scalar_pages[[j]]))
        invisible(dev.off())
    }
    ragg::agg_png(file.path(out,"graph-parameters-overview.png"),width=2400,height=1850,res=150)
    .gmde_urban_trace_scalar_page(data,"graph",c("h","kappa",paste0("d",1:10)),
        c("h","kappa",paste0("d[",1:10,"]")),"graphMoDE (Exp-W): h, kappa and d[1]-d[10]",3,4)
    invisible(dev.off())
    ragg::agg_png(file.path(out,"mode-parameters-overview.png"),width=2400,height=1950,res=150)
    .gmde_urban_trace_scalar_page(data,"mode",c(paste0("d",1:10),paste0("pi",1:10)),
        c(paste0("d[",1:10,"]"),paste0("pi[",1:10,"]")),"MoDE: d[1]-d[10] and pi[1]-pi[10]",4,5)
    invisible(dev.off())
    for(arm in c("graph","mode")) {
        grDevices::pdf(file=file.path(out,paste0(arm,"-dynamic-coefficients.pdf")),width=15,height=11,family="Helvetica",useDingbats=FALSE)
        for(tt in 1:3) for(k in 1:10) .gmde_urban_trace_theta_page(data,arm,k,tt)
        invisible(dev.off())
        # A clearly labelled preview; the PDF includes all ten slots and all coefficients.
        ragg::agg_png(file.path(out,paste0(arm,"-theta-k1-preview.png")),width=2000,height=1650,res=150)
        par(mfrow=c(3,2),mar=c(3.3,3.3,2,1),oma=c(3,0,3,0),mgp=c(2,.55,0),family="sans")
        for(tt in 1:3) for(j in 1:2)
            .gmde_urban_trace_panel(data[[arm]]$theta[[1]][,,tt,j],2001:4000,
                sprintf("t=%d: %s",data$times[tt],c("Intercept",if(first==1L) "Lag 1 coefficient" else "Current-time coefficient")[j]))
        mtext(paste(if(arm=="graph")"graphMoDE (Exp-W)" else "MoDE",": theta example (k=1; all components in full PDF)"),side=3,outer=TRUE,line=.7,font=2,cex=1.3)
        .gmde_urban_trace_legend("MCMC iterations at fixed observation times t=1,84,168. Retained draws only.")
        invisible(dev.off())
    }
    grDevices::pdf(file=file.path(out,"graph-spatial-field.pdf"),width=15,height=10,family="Helvetica",useDingbats=FALSE)
    for(k in 1:10) .gmde_urban_trace_field_page(data,k)
    invisible(dev.off())
    ragg::agg_png(file.path(out,"graph-spatial-k1-preview.png"),width=2200,height=1500,res=150)
    .gmde_urban_trace_field_page(data,1L)
    invisible(dev.off())
    metadata <- list(parent=basename(root),parent_completion_sha256=digest::digest(file=file.path(root,"completion.json"),algo="sha256"),
        role="Read-only parameter trace plots; no refitting or diagnostics rerun",theta_times=data$times,spatial_sites=data$sites,
        selection_rule="Times 1,84,168; four corners and closest site to (5,5), smallest site_id breaks ties; user approved.",
        original_slot_labels=TRUE,thinning=1L,smoothing=FALSE,iterations_scalar=c(1,4000),iterations_theta_field=c(2001,4000),
        scalar_parameters=32L,theta_selected_components_per_model=195L,spatial_selected_components=50L,
        pdf_pages=list(scalar_parameters=4L,graph_theta=30L,mode_theta=30L,graph_spatial=10L),
        fixed_settings=list(rho=gcfg$rho,c=gcfg$adjustment,graph_nu=gcfg$nu,graph_tau=gcfg$tau,
            first_lag=first,discount_bounds=gcfg$discount_bounds,mode_dirichlet_alpha=mcfg$dirichlet_alpha),
        parameter_change_does_not_imply_label_change=TRUE)
    jsonlite::write_json(metadata,file.path(out,"report.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
    cat("Saved parameter traces:",normalizePath(out),"\n")
    invisible(metadata)
}
