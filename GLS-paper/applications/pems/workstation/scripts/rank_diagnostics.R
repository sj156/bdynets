# Divvy-style posterior rank-normalized diagnostics from retained draws only.
entry<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1L])
source(file.path(dirname(normalizePath(gsub("~+~"," ",entry,fixed=TRUE))),'environment.R'))
args<-commandArgs(TRUE);out<-if(length(args)) args[1] else 'results/pems_divvy_full_20261206'
if(!requireNamespace('posterior',quietly=TRUE)) stop('posterior is required for rank diagnostics.')
fit<-readRDS(file.path(out,'fit_index.rds'))
fields<-c('B','alpha','gamma','amplitude','theta_average','discount','tau','network_rms','chi')
ids<-seq_len(getFromNamespace('.gls_retained_draw_count','bdynets')(fit))
z<-getFromNamespace('.gls_general_draw_fields','bdynets')(fit,ids,fields)
chain<-getFromNamespace('.gls_general_chain_ids','bdynets')(fit)
block<-function(x,prefix) {
    if(is.null(x)) return(NULL)
    x<-matrix(x,nrow=length(ids));colnames(x)<-paste0(prefix,'[',seq_len(ncol(x)),']');x
}
M<-do.call(cbind,list(block(z$B,'B'),block(z$alpha,'alpha'),block(z$gamma,'gamma'),
    block(z$amplitude,'amplitude'),block(z$theta_average,'theta_average'),
    block(z$discount,'discount'),block(z$tau,'tau'),block(z$network_rms,'network_RMS'),block(z$chi,'chi')))
chains<-sort(unique(chain));counts<-table(chain)
stopifnot(length(unique(counts))==1L,length(chains)==3L,all(is.finite(M)))
draws<-array(NA_real_,c(as.integer(counts[1]),length(chains),ncol(M)),
    dimnames=list(iteration=NULL,chain=as.character(chains),variable=colnames(M)))
for(j in seq_along(chains)) draws[,j,]<-M[chain==chains[j],,drop=FALSE]
result<-as.data.frame(posterior::summarise_draws(posterior::as_draws_array(draws),
    mean=base::mean,sd=stats::sd,median=stats::median,rhat=posterior::rhat,
    ess_bulk=posterior::ess_bulk,ess_tail=posterior::ess_tail))
result$type<-sub('\\[.*$','',result$variable)
result$fixed_tau<-result$type=='tau' & !is.null(fit$control$fixed_tau)
result$frozen<-vapply(seq_len(ncol(M)),function(j) diff(range(M[,j]))==0,logical(1))
result$pass_rhat<-is.finite(result$rhat) & result$rhat<=1.01
result$pass_bulk_ess<-is.finite(result$ess_bulk) & result$ess_bulk>=400
result$pass_tail_ess<-is.finite(result$ess_tail) & result$ess_tail>=400
write.csv(result,file.path(out,'rank_MCMC_diagnostics.csv'),row.names=FALSE)
summary<-do.call(rbind,lapply(split(result,result$type),function(x)data.frame(type=x$type[1],
    parameters=nrow(x),fixed=sum(x$fixed_tau),frozen=sum(x$frozen),
    pass_rhat=sum(x$pass_rhat & !x$fixed_tau),pass_bulk_ess=sum(x$pass_bulk_ess & !x$fixed_tau),
    pass_tail_ess=sum(x$pass_tail_ess & !x$fixed_tau),
    max_rhat=if(any(is.finite(x$rhat)))max(x$rhat,na.rm=TRUE) else NA_real_)))
write.csv(summary,file.path(out,'rank_diagnostic_summary.csv'),row.names=FALSE)
scalar<-which(result$type %in% c('network_RMS','chi','discount','tau'))
png(file.path(out,'scalar_chain_traces.png'),width=1600,height=1100,res=150)
par(mfrow=c(2,2),mar=c(4,4,3,1));colors<-c('#1B6CA8','#C36B21','#2D8659')
for(j in scalar) {
    matplot(draws[,,j],type='l',lty=1,col=colors,xlab='Retained draw per chain',ylab=colnames(M)[j],main=result$type[j])
    if(result$type[j]=='network_RMS')legend('topright',paste('Chain',chains),col=colors,lty=1,bty='n',cex=.7)
};dev.off()
writeLines(c('Rank-normalized R-hat and bulk/tail ESS calculated with posterior.',
    'Thresholds match the Divvy checks: R-hat <= 1.01; bulk and tail ESS >= 400.',
    'Fixed tau is a design constant, not a sampled convergence target.',
    'Frozen discount occupancy is reported explicitly; undefined R-hat is not converted to a pass.'),file.path(out,'rank_diagnostic_notes.txt'))
print(summary,row.names=FALSE)
