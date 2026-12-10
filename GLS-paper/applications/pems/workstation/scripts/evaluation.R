atomic_rds <- function(x,path) bdynets::bdynets_atomic_write(path,function(p) saveRDS(x,p))
atomic_csv <- function(x,path) bdynets::bdynets_atomic_write(path,function(p) write.csv(x,p,row.names=FALSE))
status <- function(output,stage,detail=NULL) {
    jsonlite::write_json(list(stage=stage,detail=detail,updated=as.character(Sys.time())),
        file.path(output,'status.json'),auto_unbox=TRUE,pretty=TRUE)
    cat(format(Sys.time()),stage,if(is.null(detail)) '' else detail,'\n');flush.console()
}

expanded_dss <- function(fit,input,output,workers=8L) {
    target<-file.path(output,'dss_expanded.rds')
    if(file.exists(target)) return(readRDS(target))
    pathfile<-file.path(output,'dss_training_path.rds')
    if(file.exists(pathfile)) raw<-readRDS(pathfile) else {
        engine<-getFromNamespace('run_general_dss','bdynets')
        expr<-as.list(body(engine));boundary<-quote(support <- D > cfg$dss_zero_tolerance)
        cut<-which(vapply(expr,identical,logical(1),y=boundary))
        if(length(cut)!=1L) stop('DSS training-path extraction boundary changed.')
        body(engine)<-as.call(c(expr[seq_len(cut-1L)],list(quote(list(D=D,lambdas=lambdas,type=type,objective=objective,draws=draws)))))
        raw<-engine(fit,fit$X[fit$train_rows,,drop=FALSE],fit$covariates[fit$train_rows,,drop=FALSE],
            fit$X,fit$covariates,fit$Y,input$split$validation,fit$signal,fit$control)
        atomic_rds(raw,pathfile)
    }
    columns<-lapply(seq_len(ncol(raw$D)),function(j)unname(raw$D[,j]))
    keep<-which(!duplicated(columns,fromLast=TRUE))
    D<-raw$D[,keep,drop=FALSE]
    candidates<-data.frame(candidate=seq_along(keep),raw_index=keep,lambda=raw$lambdas[keep],
        candidate_type=raw$type[keep],n_selected=colSums(D>fit$control$dss_zero_tolerance))
    cfg<-fit$control
    ids<-getFromNamespace('.gls_general_draw_indices','bdynets')(
        getFromNamespace('.gls_general_chain_ids','bdynets')(fit),cfg$dss_validation_draws,
        getFromNamespace('method_seed','bdynets')('general DSS validation draws',fit$signal,cfg))
    evfit<-getFromNamespace('.gls_general_draw_view','bdynets')(fit,ids,
        getFromNamespace('.gls_general_prediction_fields','bdynets'))
    X<-fit$X;Q<-fit$covariates;Y<-fit$Y;validation<-input$split$validation
    seed<-getFromNamespace('method_seed','bdynets')('general DSS validation CRN',fit$signal,cfg)
    cache<-file.path(output,'validation_cache');dir.create(cache,showWarnings=FALSE)
    files<-file.path(cache,sprintf('candidate-%04d.rds',seq_len(ncol(D))))
    jobs<-which(!file.exists(files))
    if(length(jobs)) {
        workers<-min(workers,length(jobs));cl<-parallel::makePSOCKcluster(workers,outfile='')
        on.exit(try(parallel::stopCluster(cl),silent=TRUE),add=TRUE)
        paths<-.libPaths()
        parallel::clusterCall(cl,function(paths){.libPaths(paths);loadNamespace('bdynets');NULL},paths)
        parallel::clusterExport(cl,c('evfit','D','X','Q','Y','validation','cfg','seed','files'),envir=environment())
        parallel::parLapplyLB(cl,jobs,function(j) {
            loss<-getFromNamespace('validation_general_deviance','bdynets')(
                evfit,X,Q,Y,validation,D[,j],seq_len(nrow(evfit$alpha)),seed,cfg,by_time=TRUE)
            bdynets::bdynets_atomic_write(files[j],function(p)saveRDS(list(candidate=j,by_time=loss),p))
            cat('Validation candidate',j,'complete\n');NULL
        },chunk.size=1L)
    }
    loss<-vapply(files,function(p)readRDS(p)$by_time,numeric(length(validation)))
    means<-colMeans(loss);best<-order(means,candidates$n_selected,seq_along(means))[1L]
    dates<-substr(input$time_labels[validation],1,10)
    # Divvy uses one-day (8 x 3h) blocks. PeMS uses intact 96-bin workdays.
    day_loss<-rowsum(loss,dates)/as.numeric(table(dates))
    differences<-sweep(day_loss,1L,day_loss[,best],'-')
    se<-apply(differences,2L,stats::sd)/sqrt(nrow(day_loss))
    eligible<-which(means-means[best]<=se+1e-12)
    pick<-eligible[order(candidates$n_selected[eligible],means[eligible],eligible)[1L]]
    candidates$validation_deviance<-means;candidates$paired_day_se<-se
    candidates$minimum<-seq_len(nrow(candidates))==best
    candidates$eligible<-seq_len(nrow(candidates)) %in% eligible
    candidates$chosen<-seq_len(nrow(candidates))==pick
    result<-structure(list(d=D[,pick],selected=D[,pick]>cfg$dss_zero_tolerance,path=candidates,
        validation_rows=validation,full_validation_loss=means[which(candidates$candidate_type=='continuous full')[1L]],
        validation_loss=means[pick],policy='Expanded raw multiplier path, validation minimum then smallest support within one paired whole-workday SE.',
        minimum_candidate=best,chosen_candidate=pick,validation_by_time=loss,
        validation_draws=length(ids),projection_draws=length(raw$draws)),class=c('gls_dss','list'))
    atomic_rds(result,target);atomic_csv(candidates,file.path(output,'validation_path.csv'))
    atomic_csv(data.frame(date=rownames(day_loss),day_loss),file.path(output,'validation_by_day.csv'))
    result
}

pnar_calendar <- function(input,order=1L) {
    scaler<-function(z) {
        z<-log1p(z);tr<-z[input$split$train,,drop=FALSE]
        sd<-apply(tr,2,stats::sd);sd[sd<1e-8|!is.finite(sd)]<-1
        sweep(sweep(z,2,colMeans(tr)),2,sd,'/')
    }
    lags<-list(scaler(input$lag1_counts))
    if(order==2L) lags[[2]]<-scaler(input$lag2_counts)
    tr<-input$split$train;te<-input$split$test;K<-ncol(input$Y)
    mu<-matrix(NA_real_,length(te),K)
    for(k in seq_len(K)) {
        design<-cbind(Intercept=1,input$covariates)
        for(z in lags) design<-cbind(design,z[,k],drop(z %*% input$graph$W[k,]))
        valid<-tr[input$quality_mask[tr,k]]
        model<-suppressWarnings(glm.fit(design[valid,,drop=FALSE],input$Y_raw[valid,k],family=poisson()))
        b<-model$coefficients;b[!is.finite(b)]<-0
        eta<-drop(design[te,,drop=FALSE]%*%b);mu[,k]<-exp(pmin(12,pmax(-15,eta)))
    }
    y<-input$Y_raw[te,,drop=FALSE]
    data.frame(model=paste0('PNAR(',order,')'),row=rep(te,K),series=rep(seq_len(K),each=length(te)),
        observed=as.vector(y),mean_intensity=as.vector(mu),count_lower=as.vector(qpois(.025,mu)),
        count_upper=as.vector(qpois(.975,mu)),level=.95,log_score=as.vector(dpois(y,mu,log=TRUE)))
}

score_frames <- function(frames) {
    values<-lapply(split(frames,frames$model),function(z) {
        z<-z[z$valid,,drop=FALSE];y<-z$observed;mu<-pmax(z$mean_intensity,1e-12)
        d<-2*(mu-y);i<-y>0;d[i]<-2*(y[i]*log(y[i]/mu[i])-y[i]+mu[i])
        data.frame(Method=z$model[1],Cells=nrow(z),Deviance=mean(d),MAE=mean(abs(y-mu)),
            RMSE=sqrt(mean((y-mu)^2)),Log_score=mean(z$log_score),
            Coverage95=mean(y>=z$count_lower & y<=z$count_upper),Width95=mean(z$count_upper-z$count_lower))
    });do.call(rbind,values)
}

write_application_report <- function(saved,output) {
    frames<-saved$forecast_summary
    atomic_csv(frames,file.path(output,'predictions.csv'))
    scores<-score_frames(frames);atomic_csv(scores,file.path(output,'test_metrics.csv'))
    atomic_csv(saved$diagnostics,file.path(output,'MCMC_diagnostics.csv'))
    atomic_csv(data.frame(saved$fit$pairs,multiplier=saved$dss$d),file.path(output,'DSS_selection.csv'))
    day<-do.call(rbind,lapply(split(frames,frames$date),function(z)cbind(date=z$date[1],score_frames(z))))
    atomic_csv(day,file.path(output,'test_metrics_by_day.csv'))
    diagnostics<-saved$diagnostics
    diagnostic_summary<-do.call(rbind,lapply(split(diagnostics,diagnostics$ParameterType),function(z)
        data.frame(type=z$ParameterType[1],parameters=nrow(z),finite_rhat=sum(is.finite(z$SplitRhat)),
            pass_rhat=sum(z$PassRhat),pass_ess=sum(z$PassESS))))
    atomic_csv(diagnostic_summary,file.path(output,'diagnostic_summary.csv'))
    lines<-c('PeMS urban workday application: GLS / GLSS',
        'Design reference: Divvy manuscript archived application.',
        sprintf('Profile: %s; %d iterations, %d warmup, %d chains.',saved$profile,saved$control$n_iter,saved$control$burn_mcmc,saved$control$n_chains),
        '184 detectors; 438 self/one-hop lag relationships; 768/288/288 workday rows.',
        'Real calendar lags; latent evolution marginalizes omitted 15-minute steps; invalid outcomes excluded.',
        sprintf('GLSS selected %d / %d relationships using validation only.',sum(saved$dss$selected),nrow(saved$fit$pairs)),
        'Test metrics use the same 51544 valid original observations for every method.',
        'Poisson means are clamped to exp(-15)..exp(12), as in the package application.',
        'See MCMC_diagnostics.csv before claiming convergence. Completed iterations do not establish convergence.',
        'PeMS counts are detector counts, not independent network trips.',
        capture.output(print(scores,row.names=FALSE)),
        'Quality and calendar adaptations are recorded in the frozen input and package source patch.')
    writeLines(lines,file.path(output,'application_report.txt'))
    p<-frames[frames$model %in% c('GLS','GLSS') & frames$valid,,drop=FALSE]
    means<-aggregate(cbind(observed,mean_intensity)~model+row,p,mean)
    png(file.path(output,'test_forecasts.png'),width=1600,height=800,res=150)
    par(mar=c(4,4,3,1))
    obs<-means[means$model=='GLS',];plot(obs$row,obs$observed,type='l',col='#333333',lwd=1.4,
        xlab='Test working-time row (15-minute bins)',ylab='Mean valid detector count',
        main='Held-out PeMS counts and one-step predictions')
    cols<-c(GLS='#1B6CA8',GLSS='#C36B21')
    for(m in names(cols)) {z<-means[means$model==m,];lines(z$row,z$mean_intensity,col=cols[m],lwd=1.3)}
    legend('topleft',c('Observed',names(cols)),col=c('#333333',cols),lty=1,bty='n');dev.off()
    invisible(scores)
}
