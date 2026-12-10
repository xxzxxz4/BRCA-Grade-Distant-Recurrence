options(stringsAsFactors=FALSE,digits=16)
stopifnot(file.exists("logs/FINAL_PREFIT_SHA256.tsv"))
rd <- function(x)read.delim(x,check.names=FALSE)
wt <- function(x,p)write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
five <- 1826.25; ten <- 3652.5; yr <- 365.25
groups <- c("Grades 1-2","Grade 3")
scope <- c("From diagnosis","Conditional at 5 years")
M <- rd("../pilot_plus/data/processed/METABRIC_PATIENT_INPUT.tsv")
S <- rd("../gate_d/data/processed/SCANB_PATIENT_INPUT.tsv")
D <- list(METABRIC=M, "SCAN-B"=transform(S,follow=aj_follow,status=aj_status,grade_group=ifelse(g3==1,"Grade 3","Grades 1-2")))
folders <- c(METABRIC="../pilot_plus","SCAN-B"="../gate_d")
ref <- list(METABRIC=rd("../pilot_plus/COMPETING_RISK_RESULTS.tsv"),"SCAN-B"=rd("../gate_d/SCANB_COMPETING_RISK_RESULTS.tsv"))
ci <- function(x) quantile(x,c(.025,.975),names=FALSE,type=7)

aj <- function(idx,st,K) {
  exits <- tabulate(idx,K)
  d <- tabulate(idx[st==1L],K)
  m <- tabulate(idx[st==2L],K)
  risk <- pmax(1,rev(cumsum(rev(exits))))
  surv <- cumprod(1-(d+m)/risk)
  c(0,cumsum(c(1,head(surv,-1))*d/risk))
}
bands <- list(); differences <- list(); values <- list(); outfile <- list(); risk <- list()
for(cohort in names(D)) {
  d <- D[[cohort]]
  raw <- folders[[cohort]]
  reg <- rd(file.path(raw,"data/processed/AJ_BOOTSTRAP_MANIFEST.tsv"))
  pipe <- gzfile(file.path(raw,"data/processed/AJ_BOOTSTRAP_DRAWS.u16.gz"),"rb")
  for (i in seq_len(nrow(reg))) {
    a <- reg[i,]
    if(a$Group=="Overall") {
      stopifnot(length(readBin(pipe,"integer",size=2L,signed=FALSE,endian="little",n=a$N*a$B))==a$N*a$B)
      next
    }
    x <- d[d$grade_group==a$Group,]
    if(a$Scope==scope[2])x<-x[x$follow>five,]
    stopifnot(nrow(x)==a$N,a$B==2000)
    tt <- pmin(x$follow,ten)
    st <- ifelse(x$follow<=ten,x$status,0L)
    tu <- sort(unique(tt))
    idx <- match(tt,tu)
    K <- length(tu)
    point <- aj(idx,st,K)
    draw <- matrix(readBin(pipe,"integer",n=a$N*a$B,size=2L,signed=FALSE,endian="little"),nrow=a$N)
    stopifnot(all(draw>=1&draw<=a$N))
    b <- vapply(seq_len(a$B),function(j) aj(idx[draw[,j]],st[draw[,j]],K),numeric(K+1L))
    endpoints <- if(a$Scope==scope[1]) c(five,ten) else ten
    loc <- findInterval(endpoints,tu)+1L
    key <- paste(a$Scope,a$Group)
    values[[key]] <- b[loc,,drop=FALSE]
    rv <- ref[[cohort]]
    rv <- rv[rv$Scope==a$Scope & rv$Group==a$Group,]
    bci <- apply(b[loc,,drop=FALSE],1,ci)
    stopifnot(max(abs(point[loc]-rv$CIF))<1e-11,max(abs(bci[1,]-rv$CI_low))<1e-11,max(abs(bci[2,]-rv$CI_high))<1e-11)
    if(a$Scope==scope[1]) {
      fullci <- apply(b,1,ci)
      bands[[paste(cohort,key)]] <- data.frame(Cohort=cohort,Group=a$Group,Day=c(0,tu),CIF=point,
                                            Lower=fullci[1,],Upper=fullci[2,])
      rz <- c(0,2.5,5,7.5,10)
      risk[[paste(cohort,key)]] <- data.frame(Cohort=cohort,Group=a$Group,Year=rz,N=sapply(rz,function(i)sum(x$follow>i*yr)))
    }
  }
  stopifnot(length(readBin(pipe,"raw",n=1))==0)
  close(pipe)
  for(k in scope) {
    rv <- ref[[cohort]]
    rz <- rv[rv$Scope==k & rv$Group==groups[2],]
    ry <- rv[rv$Scope==k & rv$Group==groups[1],]
    diff <- values[[paste(k,groups[2])]]-values[[paste(k,groups[1])]]
    qs <- apply(diff,1,ci)
    differences[[paste(cohort,k)]] <- data.frame(Cohort=cohort,Scope=k,Years=rz$Years,
                        Risk_difference=rz$CIF-ry$CIF,CI_low=qs[1,],CI_high=qs[2,],B=ncol(diff))
    for(j in seq_len(nrow(diff))) {
      outfile[[length(outfile)+1L]]<-data.frame(Cohort=cohort,Scope=k,Years=rz$Years[j],Draw=seq_len(ncol(diff)),Risk_difference=diff[j,])
    }
  }
}
wt(do.call(rbind,bands),"figures/CIF_POINTWISE_CURVES.tsv")
wt(do.call(rbind,risk),"figures/CIF_RISK_TABLE.tsv")
wt(do.call(rbind,differences),"tables/CIF_ABSOLUTE_RISK_DIFFERENCES.tsv")
wt(do.call(rbind,outfile),"tables/CIF_DIFFERENCE_BOOTSTRAP.tsv")
cat("All original grade-specific AJ points and confidence bounds reproduced.\n")
print(do.call(rbind,differences))

