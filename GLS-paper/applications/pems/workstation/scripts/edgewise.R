# Edge-wise predictive candidates inside the archived Divvy DSS framework.
# No posterior refit; all selection uses validation observations only.
entry<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1L])
here<-dirname(normalizePath(gsub("~+~"," ",entry,fixed=TRUE)));script_path<-normalizePath(gsub("~+~"," ",entry,fixed=TRUE))
source(file.path(here,'environment.R'))
main<-function() {
args<-commandArgs(TRUE)
action<-if(length(args))match.arg(args[1L],c('plan','run','resume')) else 'plan'
workers<-if(length(args)>1L)as.integer(args[2L]) else 12L
original<-file.path(Sys.getenv("PEMS_RESULTS_DIR",file.path(project,"results")),'workday_lag1_480_grid8_n20000_b15000')
out<-file.path(Sys.getenv("PEMS_RESULTS_DIR",file.path(project,"results")),'workday_lag1_480_grid8_n20000_b15000/edgewise')
input_path<-file.path(project,'data/workday-input.rds')
divvy_select_path<-file.path(project,'scripts/select_divvy_dss_path.R')
divvy_refit_path<-file.path(project,'scripts/divvy_dss_variant_path.R')
divvy<-new.env(parent=globalenv())
sys.source(divvy_select_path,divvy);sys.source(divvy_refit_path,divvy)
select_path<-divvy$select_divvy_dss_path
input<-readRDS(input_path);fit<-readRDS(file.path(original,'fit_index.rds'));cfg<-fit$control
raw<-readRDS(file.path(original,'dss_training_path.rds'))
fn<-function(n)getFromNamespace(n,'bdynets')
P<-nrow(fit$pairs);validation<-input$split$validation;block<-96L
stopifnot(P==876L,length(validation)==288L,all(cfg$pems_train_steps==1L),
    all(cfg$pems_all_steps==1L),workers>=1L,workers<=24L,nrow(raw$D)==P,
    length(raw$draws)==600L,all(is.finite(raw$D)),all(raw$D>=0))
path_ids<-sprintf('path_%03d',seq_len(ncol(raw$D)))
add_ids<-sprintf('only_%04d',seq_len(P));drop_ids<-sprintf('drop_%04d',seq_len(P))
D<-cbind(raw$D,diag(P),1-diag(P))
meta<-data.frame(id=c(path_ids,add_ids,drop_ids),
    type=c(as.character(raw$type),rep('single retained relation',P),rep('single deleted relation',P)),
    edge_index=c(rep(NA_integer_,ncol(raw$D)),seq_len(P),seq_len(P)),
    lambda=c(raw$lambdas,rep(NA_real_,2L*P)),
    n_selected=colSums(D>cfg$dss_zero_tolerance),stringsAsFactors=FALSE)
colnames(D)<-meta$id
full<-which(raw$type=='continuous full');zero<-which(raw$type=='zero network')
stopifnot(length(full)==1L,length(zero)==1L,all(D[,full]==1),all(D[,zero]==0))
cat('Frozen posterior:',original,'\n',P,'relations; ',ncol(raw$D),
    'path candidates + ',P,'singleton candidates + ',P,'deletion candidates.\n',
    'Divvy selector: circular paired one-SE, block=',block,' retained bins.\n',sep='')
if(action=='plan') quit(save='no',status=0L)
if(!dir.exists(out))dir.create(out,recursive=TRUE)
lock<-filelock::lock(file.path(out,'.selection.lock'),timeout=0)
if(is.null(lock))stop('Selection already running.')
on.exit(filelock::unlock(lock),add=TRUE)
atomic<-function(x,p)bdynets::bdynets_atomic_write(p,function(q)saveRDS(x,q))
stage<-function(name,detail='') {
    jsonlite::write_json(list(stage=name,detail=detail,updated=as.character(Sys.time())),
        file.path(out,'status.json'),auto_unbox=TRUE,pretty=TRUE)
    cat(format(Sys.time()),name,detail,'\n');flush.console()
}
chain_all<-fn('.gls_general_chain_ids')(fit)
ids<-fn('.gls_general_draw_indices')(chain_all,cfg$dss_validation_draws,
    fn('method_seed')('general DSS validation draws',fit$signal,cfg))
seed<-fn('method_seed')('general DSS validation CRN',fit$signal,cfg)
files<-c(script_path,file.path(here,'environment.R'),divvy_select_path,divvy_refit_path,
    input_path,file.path(original,c('fit_index.rds','dss_training_path.rds','validation_path.csv','application_configuration.rds')))
software<-readRDS(file.path(original,'application_configuration.rds'))$identity$source_sha256
current_hash<-vapply(names(software),function(p)digest::digest(file=p,algo='sha256'),character(1))
stopifnot(identical(unname(current_hash),unname(software)))
context<-list(version='edgewise-divvy-v1',sources=setNames(vapply(files,function(p)
    digest::digest(file=p,algo='sha256'),character(1)),files),
    software=software,draw_ids=ids,validation_rows=validation,seed=seed,rng=RNGkind(),
    selection_block=block,zero_tolerance=cfg$dss_zero_tolerance)
signature<-digest::digest(context,algo='sha256')
protocol_path<-file.path(out,'protocol.rds')
if(file.exists(protocol_path)) stopifnot(identical(readRDS(protocol_path)$context,context)) else {
    atomic(list(context=context,policy='Archived Divvy circular-block paired one-SE; validation-only.',
        edge_screen='Singleton versus zero and delete-one versus full, each scored with the same posterior draws and RNG seed.',
        joint_screen='Drop all relations whose deletion loss increase is at most its paired circular-block SE; validate both the binary support and its training-only nonnegative projection refit.',
        caveat='This adds edge-wise candidates to Divvy DSS. It is predictive screening, not p-value testing, not causal discovery, and not a new MCMC fit.'),protocol_path)
    prov<-file.path(out,'provenance');dir.create(prov,showWarnings=FALSE)
    file.copy(c(divvy_select_path,divvy_refit_path,script_path),prov,overwrite=FALSE)
    jsonlite::write_json(list(original=original,posterior_refit=FALSE,relations=P,
        path_candidates=ncol(raw$D),single_keep_candidates=P,single_drop_candidates=P,
        validation_draws=length(ids),projection_draws=length(raw$draws),circular_block=block,
        selector_source=divvy_select_path,refit_source=divvy_refit_path,
        signature=signature),file.path(out,'manifest.json'),auto_unbox=TRUE,pretty=TRUE)
}
if(file.exists(file.path(out,'selection_results.rds'))) {
    cat('Completed selection already exists.\n');quit(save='no',status=0L)
}
cache<-file.path(out,'validation_cache');dir.create(cache,showWarnings=FALSE)
valid_loss<-function(v)is.numeric(v)&&length(v)==length(validation)&&all(is.finite(v))
save_loss<-function(id,d,loss,origin) {
    stopifnot(valid_loss(loss))
    atomic(list(signature=signature,id=id,d=unname(d),by_time=unname(loss),origin=origin),
        file.path(cache,paste0(id,'.rds')))
}
# Reuse the verified original path evaluations: exact same model, draw IDs, seed and kernel.
oldpath<-read.csv(file.path(original,'validation_path.csv'))
for(j in seq_len(nrow(oldpath))) {
    index<-oldpath$raw_index[j];id<-path_ids[index];p<-file.path(cache,paste0(id,'.rds'))
    if(!file.exists(p)) {
        receipt<-readRDS(file.path(original,'validation_cache',sprintf('candidate-%04d.rds',oldpath$candidate[j])))
        stopifnot(valid_loss(receipt$by_time),abs(mean(receipt$by_time)-oldpath$validation_deviance[j])<1e-9)
        save_loss(id,D[,index],receipt$by_time,'verified original path cache')
    }
}
# expanded_dss evaluates each distinct multiplier vector once (keep last).
# Recover aliases by exact vector identity, never just by shared support.
for(index in setdiff(seq_along(path_ids), oldpath$raw_index)) {
    match_index <- oldpath$raw_index[vapply(oldpath$raw_index,function(k)
        identical(unname(D[,k]),unname(D[,index])),logical(1))]
    stopifnot(length(match_index)==1L)
    receipt <- readRDS(file.path(cache,paste0(path_ids[match_index],'.rds')))
    stopifnot(identical(receipt$signature,signature),valid_loss(receipt$by_time),
              identical(receipt$d,unname(D[,index])))
    alias_path <- file.path(cache,paste0(path_ids[index],'.rds'))
    if(!file.exists(alias_path)) save_loss(path_ids[index],D[,index],receipt$by_time,
        paste('identical multipliers to',path_ids[match_index]))
}
view<-fn('.gls_general_draw_view')(fit,ids,fn('.gls_general_prediction_fields'))
X<-fit$X;Q<-fit$covariates;Y<-fit$Y
stage('reference_verification','Reproduce full and zero validation losses before reusing original path scores')
for(j in c(full,zero)) {
    replay<-fn('validation_general_deviance')(view,X,Q,Y,validation,D[,j],seq_len(nrow(view$alpha)),seed,cfg,by_time=TRUE)
    cached<-readRDS(file.path(cache,paste0(meta$id[j],'.rds')))$by_time
    stopifnot(max(abs(replay-cached))<1e-12)
}
writeLines('PASS full and zero original validation losses reproduced exactly before original path cache reuse.',
    file.path(out,'reference_validation.txt'))
evaluate<-function(matrix_d,candidates) {
    paths<-file.path(cache,paste0(candidates$id,'.rds'))
    pending<-integer()
    for(j in seq_along(paths)) {
        if(!file.exists(paths[j])) {pending<-c(pending,j);next}
        z<-readRDS(paths[j]);stopifnot(identical(z$signature,signature),
            identical(z$id,candidates$id[j]),identical(z$d,unname(matrix_d[,j])),valid_loss(z$by_time))
    }
    if(length(pending)) {
        cl<-parallel::makePSOCKcluster(min(workers,length(pending)),outfile='')
        on.exit(try(parallel::stopCluster(cl),silent=TRUE),add=TRUE)
        parallel::clusterCall(cl,function(paths,rng) {
            .libPaths(paths);do.call(RNGkind,as.list(rng));loadNamespace('bdynets');NULL
        },.libPaths(),context$rng)
        parallel::clusterExport(cl,c('view','X','Q','Y','validation','cfg','seed','signature'),envir=environment())
        parallel::clusterExport(cl,c('matrix_d','candidates','paths'),envir=environment())
        parallel::parLapplyLB(cl,pending,function(j) {
            by_time<-getFromNamespace('validation_general_deviance','bdynets')(
                view,X,Q,Y,validation,matrix_d[,j],seq_len(nrow(view$alpha)),seed,cfg,by_time=TRUE)
            stopifnot(length(by_time)==length(validation),all(is.finite(by_time)))
            receipt<-list(signature=signature,id=candidates$id[j],d=unname(matrix_d[,j]),
                by_time=unname(by_time),origin='edgewise validation')
            bdynets::bdynets_atomic_write(paths[j],function(p)saveRDS(receipt,p))
            cat('Validated',candidates$id[j],'\n');NULL
        },chunk.size=1L)
    }
    vapply(paths,function(p)readRDS(p)$by_time,numeric(length(validation)))
}
tryCatch({
    stage('edgewise_validation',paste('Evaluating',2L*P,'new single-edge perturbations; original path cached'))
    losses<-evaluate(D,meta)
    oldchoice<-select_path(losses[,seq_len(ncol(raw$D)),drop=FALSE],meta$n_selected[seq_len(ncol(raw$D))],block)
    path_table<-cbind(meta[seq_len(ncol(raw$D)),],validation_deviance=oldchoice$loss,
        paired_se=oldchoice$paired_se,eligible=oldchoice$eligible,
        chosen=seq_len(ncol(raw$D))==oldchoice$pick)
    write.csv(path_table,file.path(out,'divvy_rule_path_selection.csv'),row.names=FALSE)
    # A two-model paired SE is symmetric regardless of which model has lower mean loss.
    pair_se<-function(a,b)max(select_path(cbind(a,b),c(0L,1L),block)$paired_se)
    add_index<-match(add_ids,meta$id);drop_index<-match(drop_ids,meta$id)
    delta_drop<-colMeans(losses[,drop_index,drop=FALSE])-mean(losses[,full])
    gain_add<-mean(losses[,zero])-colMeans(losses[,add_index,drop=FALSE])
    se_drop<-vapply(drop_index,function(j)pair_se(losses[,full],losses[,j]),numeric(1))
    se_add<-vapply(add_index,function(j)pair_se(losses[,zero],losses[,j]),numeric(1))
    removable<-delta_drop<=se_drop+1e-12
    edges<-data.frame(fit$pairs,only_validation_deviance=colMeans(losses[,add_index,drop=FALSE]),
        gain_over_zero=gain_add,paired_se_add=se_add,singleton_gain_over_one_se=gain_add>se_add,
        drop_validation_deviance=colMeans(losses[,drop_index,drop=FALSE]),
        drop_minus_full=delta_drop,paired_se_drop=se_drop,individually_removable=removable)
    write.csv(edges,file.path(out,'edgewise_validation.csv'),row.names=FALSE)
    binary<-as.numeric(!removable);refitted<-numeric(P)
    checks<-vector('list',length(raw$objective));solver<-fn('nnlasso_path')
    for(a in seq_along(raw$objective)) {
        z<-raw$objective[[a]];local<-which(binary[z$ii]>0);kkt<-0
        if(length(local)) {
            refit<-divvy$divvy_dss_refit_target(z$G[local,local,drop=FALSE],z$cv[local],solver)
            refitted[z$ii[local]]<-refit$d;kkt<-refit$kkt
        }
        objective<-function(d)z$yy-2*sum(z$cv*d)+sum(d*(z$G%*%d))
        checks[[a]]<-data.frame(target=a,support=length(local),kkt=kkt,
            binary_training_loss=objective(binary[z$ii]),refit_training_loss=objective(refitted[z$ii]))
    }
    checks<-do.call(rbind,checks)
    stopifnot(all(refitted[binary==0]==0),all(refitted>=0),
        all(checks$refit_training_loss<=checks$binary_training_loss+1e-7*(1+abs(checks$binary_training_loss))))
    write.csv(checks,file.path(out,'training_projection_refit_checks.csv'),row.names=FALSE)
    D<-cbind(D,joint_binary=binary,joint_refit=refitted)
    meta<-rbind(meta,data.frame(id=c('joint_binary','joint_refit'),
        type=c('combined delete-one screen','training-only nonnegative support refit'),
        edge_index=NA_integer_,lambda=NA_real_,n_selected=c(sum(binary>cfg$dss_zero_tolerance),sum(refitted>cfg$dss_zero_tolerance))))
    stage('joint_validation',paste(sum(removable),'individually removable; validate joint support and its training projection'))
    losses<-evaluate(D,meta)
    choice<-select_path(losses,meta$n_selected,block)
    selected<-D[,choice$pick]
    table<-cbind(meta,validation_deviance=choice$loss,paired_se=choice$paired_se,
        eligible=choice$eligible,minimum=seq_len(nrow(meta))==choice$best,chosen=seq_len(nrow(meta))==choice$pick)
    write.csv(table,file.path(out,'all_candidate_validation.csv'),row.names=FALSE)
    edges$selected_multiplier<-selected;edges$selected<-selected>cfg$dss_zero_tolerance
    write.csv(edges,file.path(out,'edgewise_validation.csv'),row.names=FALSE)
    atomic(list(context=context,D=D,metadata=meta,losses=losses,choice=choice,
        selected=selected,edges=edges),file.path(out,'validation_selection.rds'))
    stage('test_prediction',paste('Frozen validation choice:',meta$id[choice$pick],'; support',sum(edges$selected)))
    oldframe<-readRDS(file.path(original,'summary_GLS.rds'))
    framefile<-file.path(out,'selected_forecast_summary.rds')
    if(file.exists(framefile)) frame<-readRDS(framefile) else {
        if(identical(unname(selected),rep(1,P))) frame<-oldframe else {
            pred<-predict(fit,rows=input$split$test,conditioning_rows=validation,d=selected,label='GLSS')
            frame<-bdynets::gls_forecast_summary(pred,input$Y,quantile_type=1L)
            rm(pred);gc(FALSE)
        }
        atomic(frame,framefile)
    }
    decorate<-function(z,label) {
        index<-cbind(z$row,z$series);z$model<-label;z$observed<-input$Y_raw[index]
        z$valid<-input$quality_mask[index];z$timestamp<-input$time_labels[z$row]
        z$date<-substr(z$timestamp,1,10);z
    }
    oldframe<-decorate(oldframe,'GLS')
    frame<-decorate(frame,'GLSS edgewise / Divvy rule')
    stopifnot(identical(frame$row,oldframe$row),identical(frame$series,oldframe$series),
        identical(frame$observed,oldframe$observed),sum(frame$valid)==51544L,
        all(is.finite(frame$mean_intensity)))
    source(file.path(here,'evaluation.R'))
    scores<-score_frames(rbind(oldframe,frame))
    write.csv(scores,file.path(out,'test_metrics.csv'),row.names=FALSE)
    write.csv(frame,file.path(out,'predictions.csv'),row.names=FALSE)
    daily<-do.call(rbind,lapply(split(rbind(oldframe,frame),c(oldframe$date,frame$date)),
        function(z)cbind(date=z$date[1L],score_frames(z))))
    write.csv(daily,file.path(out,'test_metrics_by_day.csv'),row.names=FALSE)
    summary<-c('PeMS per-relation predictive validation, using the archived Divvy DSS framework.',
        'Workday lags 1 and 480; 20000/15000 posterior, eight discounts 0.2 to 0.9.',
        'Divvy circular-block paired one-SE selector used directly; block is 96 retained 15-minute records.',
        sprintf('%d lambda-path candidates, %d singleton candidates, %d delete-one candidates, two combined candidates.',ncol(raw$D),P,P),
        'Every candidate has finite validation losses. Test observations are used only after selection is frozen.',
        sprintf('%d relations are individually removable under the full-reference one-SE screen.',sum(removable)),
        'Individually removable does not guarantee joint removability; combined supports were separately validated.',
        sprintf('Chosen candidate: %s; selected %d / %d relations.',meta$id[choice$pick],sum(edges$selected),P),
        'Selected support is a predictive projection; this is not a p-value test or proof of causal edges.',
        'See the full-run rank diagnostic summary for mixing and ESS.',
        capture.output(print(table[table$chosen | table$minimum,],row.names=FALSE)),
        capture.output(print(scores,row.names=FALSE)))
    writeLines(summary,file.path(out,'selection_report.txt'))
    average<-aggregate(cbind(observed,mean_intensity)~model+row,
        rbind(oldframe[oldframe$valid,],frame[frame$valid,]),mean)
    obs<-average[average$model==oldframe$model[1L],]
    png(file.path(out,'selected_forecasts.png'),width=1800,height=1000,res=150)
    par(mar=c(5,5,3,1));plot(obs$row,obs$observed,type='l',col='#222222',lwd=1.5,
        ylim=c(0,1.15*max(average$observed,average$mean_intensity)),
        xlab='Test row (15-minute retained records)',ylab='Mean valid detector count',main='Edgewise selection: held-out one-step predictions')
    for(m in unique(average$model)) {z<-average[average$model==m,];lines(z$row,z$mean_intensity,
        col=if(m==oldframe$model[1L])'#1B6CA8' else '#C36B21')}
    legend('topright',c('Observed','Full reference','Edgewise / Divvy selection'),col=c('#222222','#1B6CA8','#C36B21'),lty=1,bty='n',cex=.85)
    dev.off()
    html_escape<-function(z) {z<-gsub('&','&amp;',z,fixed=TRUE);z<-gsub('<','&lt;',z,fixed=TRUE);gsub('>','&gt;',z,fixed=TRUE)}
    pic<-jsonlite::base64_enc(readBin(file.path(out,'selected_forecasts.png'),'raw',n=file.info(file.path(out,'selected_forecasts.png'))$size))
    writeLines(c('<!doctype html><html><meta charset="utf-8"><title>PeMS edgewise selection</title>',
        '<style>body{font:16px/1.5 system-ui;max-width:1150px;margin:40px auto;padding:0 20px}pre{white-space:pre-wrap;font-size:14px}img{max-width:100%}</style>',
        '<h1>PeMS edgewise predictive selection</h1>',paste0('<pre>',html_escape(paste(summary,collapse='\n')),'</pre>'),
        paste0('<img alt="Held-out selected forecast" src="data:image/png;base64,',gsub('[\r\n]','',pic),'">'),
        '<p><a href="edgewise_validation.csv">All 876 lag-specific relations</a> | <a href="all_candidate_validation.csv">All candidate scores</a> | <a href="test_metrics.csv">Test metrics</a></p></html>'),
        file.path(out,'selection_report.html'),useBytes=TRUE)
    atomic(list(context=context,choice=choice,selected=selected,edges=edges,scores=scores),file.path(out,'selection_results.rds'))
    stage('complete',paste('Chosen',meta$id[choice$pick],'; selected',sum(edges$selected),'relations'))
    print(scores,row.names=FALSE)
},error=function(e){stage('failed',conditionMessage(e));stop(e)})
}
main()
