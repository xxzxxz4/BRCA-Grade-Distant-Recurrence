options(warn=1,digits=16)
a<-commandArgs(TRUE)[1]
rp<-file.path(a,"reports");fs<-file.path(a,"figure_source");pv<-file.path(a,"private");lp<-file.path(a,"logs")
stopifnot(file.exists(file.path(lp,"C1_INPUTS_VERIFIED.json")))
source(file.path(a,"scripts","cox_core.R"))
focal<-list("METABRIC"=read(file.path(pv,"METABRIC_Patient_Private.tsv")),
            "SCAN-B 2026"=read(file.path(pv,"SCANB2026_Patient_Private.tsv")))
set.seed(20261214)
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(20261214)
years<-seq(0,5,.25)
target<-years*365.25
B<-2000L
panels<-risks<-draws<-list()
calc <- function(index,group_id,m,reason) {
  w<-tabulate(index,nbins=length(reason))
  total<-rowsum(w,group_id,reorder=FALSE)
  relapse<-rowsum(w*(reason==1),group_id,reorder=FALSE)
  death<-rowsum(w*(reason==2),group_id,reorder=FALSE)
  at<-rev(cumsum(rev(drop(total))))
  dr<-ifelse(at>0,drop(relapse)/at,0)
  cr<-ifelse(at>0,drop(death)/at,0)
  survive<-cumprod(1-dr-cr)
  previous<-c(1,head(survive,-1))
  cbind(DR=c(0,cumsum(previous*dr))[m+1],Death=c(0,cumsum(previous*cr))[m+1])
}
for(k in names(focal)) {
  d<-focal[[k]]
  stopifnot(!anyNA(d$crtime),!anyNA(d$crstatus),all(d$crstatus%in%0:2))
  for(w in c(0,5)) {
    o<-w*365.25
    for(g in c(0,1)) {
      s<-d[d$g3==g & d$crtime>o,]
      stopifnot(nrow(s)>0)
      ti<-pmin(s$crtime-o,5*365.25)
      st<-ifelse(s$crtime-o<=5*365.25,s$crstatus,0)
      jj<-order(ti)
      ti<-ti[jj];st<-st[jj]
      n<-nrow(s)
      uniq<-unique(ti);gr<-match(ti,uniq)
      where<-findInterval(target,uniq)
      est<-calc(seq_len(n),gr,where,st)
      pp<-array(NA_real_,dim=c(length(target),2L,B))
      for(i in 1:B) pp[,,i]<-calc(sample.int(n,n,replace=TRUE),gr,where,st)
      lo<-apply(pp,c(1,2),quantile,probs=.025,type=7)
      hi<-apply(pp,c(1,2),quantile,probs=.975,type=7)
      stopifnot(all(is.finite(pp)),all(abs(est[,1]+est[,2])<=1+1e-12))
      rows <- data.frame(Cohort=k,Landmark_year=w,Grade=if(g==0)"Grade 1-2" else "Grade 3",
                     Elapsed_year=years,Diagnosis_year=w+years,N_start=n,
                     DR_CIF=est[,1],DR_low=lo[,1],DR_high=hi[,1],
                     Death_CIF=est[,2],Death_low=lo[,2],Death_high=hi[,2],
                     Bootstrap_requested=B,Bootstrap_valid=B)
      panels[[length(panels)+1L]]<-rows
      absolute<-w+0:5
      at<-vapply(absolute*365.25,function(t)sum(s$crtime>=t),0L)
      continue<-vapply(absolute*365.25,function(t)sum(s$crtime>t),0L)
      dr<-vapply(absolute*365.25,function(t)sum(s$crtime<=t & s$crstatus==1),0L)
      death<-vapply(absolute*365.25,function(t)sum(s$crtime<=t & s$crstatus==2),0L)
      cc<-vapply(absolute*365.25,function(t)sum(s$crtime<=t & s$crstatus==0),0L)
      stopifnot(all(continue+dr+death+cc==n))
      risks[[length(risks)+1L]]<-data.frame(Cohort=k,Landmark_year=w,Grade=rows$Grade[1],Diagnosis_year=absolute,
          At_risk_before=at,Continue_after=continue,DR_cumulative=dr,Competing_death_cumulative=death,Censor_cumulative=cc,N_start=n)
      last<-length(target)
      draws[[length(draws)+1L]]<-data.frame(Cohort=k,Landmark_year=w,Grade=rows$Grade[1],Replicate=seq_len(B),
          Horizon_DR_CIF=pp[last,1,],Horizon_Death_CIF=pp[last,2,])
    }
  }
}
all <- do.call(rbind,panels)
r <- do.call(rbind,risks)
endpoint <- merge(all[all$Elapsed_year==5,],r,by=c("Cohort","Landmark_year","Grade","Diagnosis_year","N_start"),sort=FALSE)
wr(endpoint,file.path(rp,"Landmark_Competing_Risk_Results.tsv"))
wr(r,file.path(rp,"Competing_Risk_Number_At_Risk.tsv"))
wr(all,file.path(fs,"Competing_Risk_Curves_Quarter_Year.tsv"))
wr(do.call(rbind,draws),file.path(fs,"CIF_Horizon_Bootstrap_No_ID.tsv"))
print(endpoint[,c("Cohort","Landmark_year","Grade","N_start","DR_cumulative","Competing_death_cumulative","DR_CIF","DR_low","DR_high","Death_CIF")],row.names=FALSE)
cat("2,000 bootstrap draws per cohort, grade, window; all finite.\n")

