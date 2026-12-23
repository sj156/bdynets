library(data.table)
setDTthreads(2)
ids=fread("nodes.csv")$station_id
root=commandArgs(TRUE)[1]
history=rbindlist(lapply(2:6,function(i){
 f=file.path(root,sprintf("raw_data/5min/D04/2026/2026_03/d04_text_station_5min_2026_03_%02d.txt.gz",i))
 a=fread(cmd=paste("gzip -dc",shQuote(f)),select=c(1,2,9,10),header=FALSE,fill=52)[V2%in%ids]
 setorder(a,V2,V1)
 stopifnot(nrow(a)==length(ids)*288,!anyDuplicated(a,by=c("V1","V2")),all(table(a$V2)==288))
 a[,.(time=V1[seq(1,288,3)],count=colSums(matrix(V10,3)),observed=colMeans(matrix(V9,3))),by=.(station=V2)]
}))
print(history[,.(cells=.N,partial=sum(observed<100),none=sum(observed==0),missing=sum(is.na(count)),zero=sum(count==0))])
print(history[observed<100,.N,by=station][order(-N)][1:10])
print(head(history,1))
fwrite(history,"history.csv")
