stopifnot(file.exists("logs/PREFIT_SHA256.tsv"))
options(stringsAsFactors=FALSE,digits=16)
wt <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
p <- read.delim("data/processed/SCANB_PATIENT_INPUT.tsv")
p <- p[!is.na(p$aj_follow) & !is.na(p$aj_status),]
p$follow <- p$aj_follow
p$status <- p$aj_status
p$grade_group <- ifelse(p$g3==1,"Grade 3","Grades 1-2")
yr <- 365.25
yr5 <- 5*yr
yr10 <- 10*yr
B <- 2000L
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261209)
aj <- function(t,status,k,nt) {
  freq <- tabulate(k,nbins=nt)
  dr <- tabulate(k[status==1L],nbins=nt)
  death <- tabulate(k[status==2L],nbins=nt)
  y <- rev(cumsum(rev(freq)))
  s <- cumprod(1-(dr+death)/pmax(1,y))
  inc <- c(1,head(s,-1L))*dr/pmax(1,y)
  data.frame(day=t, at_exit=freq, risk=y, DR=dr, death=death, CIF=cumsum(inc))
}
rows <- list()
curves <- list()
registry <- list()
draws <- gzfile("data/processed/AJ_BOOTSTRAP_DRAWS.u16.gz","wb")
for(scope in c("From diagnosis","Conditional at 5 years")) for(group in c("Overall","Grades 1-2","Grade 3")) {
  q <- if(group=="Overall") p else p[p$grade_group==group,]
  if(scope=="Conditional at 5 years") q <- q[q$follow>yr5,]
  endpoints <- if(scope=="From diagnosis") c(yr5,yr10) else yr10
  time <- pmin(q$follow,yr10)
  status <- ifelse(q$follow<=yr10,q$status,0L)
  grid <- sort(unique(time))
  map <- match(time,grid)
  end <- findInterval(endpoints,grid)
  a <- aj(grid,status,map,length(grid))
  bval <- matrix(NA_real_,B,length(end))
  for(r in seq_len(B)) {
    draw <- sample.int(nrow(q),nrow(q),replace=TRUE)
    writeBin(as.integer(draw),draws,size=2L,endian="little")
    bval[r,] <- c(0,aj(grid,status[draw],map[draw],length(grid))$CIF)[end+1L]
  }
  ci <- apply(bval,2,quantile,probs=c(.025,.975),type=7)
  key <- length(registry)+1L
  rows[[key]] <- data.frame(Scope=scope,Group=group,Years=endpoints/yr,N_start=nrow(q),
                            N_risk_strictly_after=sapply(endpoints,function(e)sum(q$follow>e)),
                            DR=sapply(endpoints,function(e)sum(q$status==1&q$follow<=e)),
                            Competing_death=sapply(endpoints,function(e)sum(q$status==2&q$follow<=e)),
                            CIF=a$CIF[end],CI_low=ci[1,],CI_high=ci[2,],Bootstrap_B=B)
  curves[[key]] <- data.frame(Scope=scope,Group=group,a)
  registry[[key]] <- data.frame(Block=key,Scope=scope,Group=group,N=nrow(q),B=B,
                         Seed=20261209,Index_origin=1L,Order="Patient input row order within subset")
}
close(draws)
wt(do.call(rbind,rows),"SCANB_COMPETING_RISK_RESULTS.tsv")
wt(do.call(rbind,curves),"figures/AJ_CURVE_SOURCE.tsv")
wt(do.call(rbind,registry),"data/processed/AJ_BOOTSTRAP_MANIFEST.tsv")
cat("Aalen-Johansen and patient bootstrap complete.\n")

