# Plot saved scalar, dynamic and spatial parameters. Run from this study directory.
# Arguments: source module, completed study root, v0, v2, v3 or v4, new output directory.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L,args[3] %in% c("v0","v2","v3","v4"))
source(args[1])
before <- get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
s <- args[3]
out <- args[4]
stopifnot(!dir.exists(out),dir.create(out))
for(m in c("graph","mode")) {
    reg <- jsonlite::read_json(file.path(args[2],m,"registration.json"),simplifyVector=TRUE)
    stopifnot(reg$config$first_lag==1,reg$config$rho==5,reg$config$K==10)
}
data <- .gmde_urban_trace_extract(args[2])
data$first_lag <- 1L
stopifnot(all(data$sites==c(1,10,45,91,100)))
label <- if(s=="v0") "V0  /  Original allocation MH" else if(s=="v2") "II  /  Candidate design, fixed paths" else if(s=="v3") "III  /  Joint label and paths" else "IV  /  Whole-group lag order"
open_pdf <- function(f,w=14,h=10) pdf(file.path(out,paste0(f,".pdf")),width=w,height=h,
    title=paste(label,f),useDingbats=FALSE)
for(m in c("graph","mode")){
    model <- if(m=="graph") "Exp-W" else "MoDE"
    open_pdf(paste0(m,"-parameters"))
    if(m=="graph"){
        .gmde_urban_trace_scalar_page(data,m,c(paste0("d",1:10),"h","kappa"),
        c(paste0("d[",1:10,"]"),"h","kappa"),paste(label,model,sep="     |     "),3,4)
    } else {
        for(key in c("d","pi")) .gmde_urban_trace_scalar_page(data,m,paste0(key,1:10),
            paste0(key,"[",1:10,"]"),paste(label,model,sep="     |     "),3,4)
    }
    dev.off()
    open_pdf(paste0(m,"-dynamic-coefficients"),15,11)
    for(tt in 1:3) for(k in 1:10) .gmde_urban_trace_theta_page(data,m,k,tt)
    dev.off()
}
open_pdf("graph-spatial-field")
for(k in 1:10) .gmde_urban_trace_field_page(data,k)
invisible(dev.off())
stopifnot(identical(before,get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)))
message(s," saved parameters plotted without sampling")
