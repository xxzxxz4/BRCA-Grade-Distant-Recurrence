# Rueda S5 only. This script derives patient/interval records without fitting.
options(stringsAsFactors=FALSE,digits=16)
wt <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
base <- normalizePath("../..")
source <- file.path(base,"data","raw","Rueda_Supp_Table_5.txt")
d <- read.delim(source,check.names=FALSE,colClasses="character",na.strings=c("","NA"))
stopifnot(nrow(d)==3240L,!anyDuplicated(d[["METABRIC.ID"]]))
asnum <- function(s) suppressWarnings(as.numeric(s))
pat <- data.frame(
  patient=d[["METABRIC.ID"]], cohort=d$Cohort, diagnosis_month=d$Date.Of.Diagnosis,
  er=d$ER.Status, tam=d$HT, stage=d$Stage, grade=asnum(d$Grade),
  age=asnum(d$Age.At.Diagnosis),size_mm=asnum(d$Size),nodes=asnum(d$Lymph.Nodes.Positive),
  chemo=d$CT, recurrence_history=d$Complete.Rec.History, follow_raw=asnum(d$T),
  tdr_raw=asnum(d$TDR),death=asnum(d$Death),dr=asnum(d$DR),cause=d$Last.Followup.Status)
pat$chemo[is.na(pat$chemo)] <- "(blank)"
pat$chemocat <- ifelse(pat$chemo %in% c("NO/NA","(blank)","N/A"),"NO_OR_UNKNOWN",
                       ifelse(pat$chemo=="OTHER","OTHER_RECORDED","NAMED_REGIMEN"))
pat$chemoDoc <- as.integer(pat$chemocat!="NO_OR_UNKNOWN")
pat$g3 <- as.integer(pat$grade==3L)
valid <- is.finite(pat$follow_raw)&is.finite(pat$tdr_raw)&pat$follow_raw>0&pat$tdr_raw>0&
         pat$dr %in% 0:1&pat$death %in% 0:1&!(pat$dr==1L&pat$tdr_raw>pat$follow_raw)
filters <- list(
    "ER positive"=pat$er %in% "pos",
    "Recorded TAM"=pat$tam %in% "TAM",
    "Stage I to III"=pat$stage %in% c("1","2","3"),
    "Known grade 1 to 3"=pat$grade %in% 1:3,
    "Complete recurrence history"=pat$recurrence_history %in% "YES",
    "Valid source time and event sequence"=valid)
flag <- rep(TRUE,nrow(pat))
reason <- rep("included",nrow(pat))
flow <- data.frame(Step="Unique Rueda S5",N=nrow(pat),Excluded_at_step=0L)
for (key in names(filters)) {
  subset <- filters[[key]]
  subset[is.na(subset)] <- FALSE
  rejected <- flag & !subset
  reason[rejected] <- key
  flag <- flag & subset
  flow <- rbind(flow,data.frame(Step=key,N=sum(flag),Excluded_at_step=sum(rejected)))
}
x <- pat[flag,]
stopifnot(nrow(x)==787L,identical(as.integer(table(x$grade)),c(66L,367L,354L)))
x$follow <- ifelse(x$dr==1L,x$tdr_raw,pmin(x$tdr_raw,x$follow_raw))
x$status <- ifelse(x$dr==1L,1L,ifelse(x$death==1L & x$follow_raw<=x$tdr_raw,2L,0L))
x$age10 <- x$age/10
x$size10 <- x$size_mm/10
x$complete_main <- complete.cases(x[c("age10","size10","nodes","chemoDoc")])
yr <- 365.25
cut <- c(5,10)*yr
stopifnot(sum(x$status==1&x$follow<=cut[1])==95L,
          sum(x$status==1&x$follow>cut[1]&x$follow<=cut[2])==63L,
          sum(!x$complete_main)==1L,all(x$stage %in% c("1","2","3")))
flow <- rbind(flow,data.frame(Step="Complete adjustment covariates",N=sum(x$complete_main),Excluded_at_step=sum(!x$complete_main)))
x$grade_group <- ifelse(x$g3==1L,"Grade 3","Grades 1-2")
wt(flow,"PATIENT_INCLUSION_FLOW.tsv")
wt(data.frame(patient=pat$patient,cohort=pat$cohort,er=pat$er,tam=pat$tam,stage=pat$stage,grade=pat$grade,
              history=pat$recurrence_history,eligible=flag,first_exclusion=reason),"data/processed/ALL_PATIENT_INCLUSION.tsv")
wt(x,"data/processed/METABRIC_PATIENT_INPUT.tsv")
wt(data.frame(item=c("DR and death recorded at same source day","Death logged after DR","Death without DR before or at censoring",
                     "Death logged after follow-up for distant event without DR","Other recorded outcome or censoring",
                     "Strictly at risk following 5 years","Strictly at risk following 10 years","Missing tumor diameter"),
              count=c(sum(x$dr==1 & x$death==1 & x$tdr_raw==x$follow_raw),
                      sum(x$dr==1 & x$death==1 & x$tdr_raw<x$follow_raw),sum(x$status==2L),
                      sum(x$dr==0 & x$death==1 & x$follow_raw>x$tdr_raw),sum(x$status==0L),
                      sum(x$follow>cut[1]),sum(x$follow>cut[2]),sum(!is.finite(x$size_mm)))),"logs/METABRIC_EVENT_QUALITY.tsv")
early <- x
early$start <- 0
early$stop <- pmin(early$follow,cut[1])
early$late <- 0L
early$event <- as.integer(early$status==1L & early$follow<=cut[1])
late <- x[x$follow>cut[1],]
late$start <- cut[1]
late$stop <- pmin(late$follow,cut[2])
late$late <- 1L
late$event <- as.integer(late$status==1L & late$follow<=cut[2])
ss <- rbind(early,late)
ss$lateG3 <- ss$late*ss$g3
stopifnot(all(ss$start<ss$stop),sum(ss$event)==158L,nrow(ss)==1397L)
wt(ss,"data/processed/METABRIC_START_STOP.tsv")

describe <- function(z,group) {
  numeric <- do.call(rbind,lapply(c("age","size_mm","nodes"),function(nm) {
    a<-z[[nm]]
    q<-quantile(a,c(.25,.5,.75),na.rm=TRUE,type=7,names=FALSE)
    data.frame(Group=group,N=nrow(z),Variable=nm,Level="Median [Q1, Q3]",
               Nonmissing=sum(is.finite(a)),Count=NA,Pct=NA,Q1=q[1],Median=q[2],Q3=q[3])
  }))
  factors <- do.call(rbind,lapply(c("cohort","stage","grade","chemocat","chemo"),function(nm) {
    a<-table(z[[nm]],useNA="ifany")
    data.frame(Group=group,N=nrow(z),Variable=nm,Level=names(a),Nonmissing=sum(!is.na(z[[nm]])),
               Count=as.integer(a),Pct=as.integer(a)/nrow(z),Q1=NA,Median=NA,Q3=NA)
  }))
  rbind(numeric,factors)
}
cutbase <- Reduce("&",filters[1:4])
history_compare <- pat[cutbase & pat$recurrence_history %in% c("YES","NO"),]
wt(rbind(describe(x,"All eligible"),describe(x[x$g3==0,],"Grades 1-2"),describe(x[x$g3==1,],"Grade 3"),
         describe(history_compare[history_compare$recurrence_history=="NO",],"Incomplete recurrence history before time exclusion"),
         describe(history_compare[history_compare$recurrence_history=="YES",],"Complete recurrence history before time exclusion")),
   "METABRIC_BASELINE_CHARACTERISTICS.tsv")
rr<-list()
for (m in c("all eligible","complete covariates")) {
  y<-if(m=="all eligible") x else x[x$complete_main,]
  for (k in c("Overall","Grades 1-2","Grade 3")) {
    z<-if(k=="Overall") y else y[y$grade_group==k,]
    for (w in 1:2) {
      lo<-c(0,cut[1])[w]; hi<-cut[w]
      entered<-z$follow>lo
      rr[[length(rr)+1L]]<-data.frame(Sample=m,Grade_group=k,Window=c("0-5","5-10")[w],
          At_risk_at_start=sum(entered),At_risk_strictly_after_end=sum(z$follow>hi),
          DR=sum(z$status==1 & entered & z$follow<=hi),Competing_death=sum(z$status==2 & entered & z$follow<=hi),
          Person_years=sum(pmin(z$follow[entered],hi)-lo)/yr)
    }
  }
}
wt(do.call(rbind,rr),"METABRIC_RISK_SETS.tsv")
cat(R.version.string,"\n")
cat("Prepared S5 787 patients; 786 complete covariates; 158 DR in predefined windows.\n")

