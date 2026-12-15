library(survival)
library(splines)
options(warn=1,digits=16)
a<-commandArgs(TRUE)[1]
rp<-file.path(a,"reports");lp<-file.path(a,"logs");pv<-file.path(a,"private")
stopifnot(file.exists(file.path(lp,"C1_INPUTS_VERIFIED.json")))
source(file.path(a,"scripts","cox_core.R"))
d<-read(file.path(pv,"SCANB2026_Patient_Private.tsv"))
d$Stop<-pmin(d$follow,3652.5);d$Event<-as.integer(d$dr==1 & d$follow<=3652.5)
stopifnot(nrow(d)==3907,sum(d$Event)==270,all(is.finite(d$ror10)))
anch <- function(t) ns(log1p(t/365.25),knots=log1p(5),Boundary.knots=log1p(c(0,10)),intercept=FALSE)
origin <- drop(anch(2.5*365.25))
at <- function(t) sweep(anch(t),2,origin)
ttgrade <- function(x,t,...) x*at(t)
spec <- Surv(Stop,Event)~age10+size10+nodes+chemoDoc+ror10+g3+tt(g3)
warn <- character()
fit_one <- function(robust) {
  tryCatch(withCallingHandlers(
    if(robust)coxph(spec,d,tt=ttgrade,ties="efron",cluster=patient,robust=TRUE,singular.ok=FALSE)
    else coxph(spec,d,tt=ttgrade,ties="efron",robust=FALSE,singular.ok=FALSE),
    warning=function(e){warn<<-c(warn,conditionMessage(e));invokeRestart("muffleWarning")}),error=function(e)e)
}
m <- fit_one(TRUE)
m0 <- fit_one(FALSE)
status <- "estimated"
message <- paste(warn,collapse="; ")
condition <- NA_real_
if(inherits(m,"error")||inherits(m0,"error")) {
  status <- "not estimable"
  message <- paste(if(inherits(m,"error"))conditionMessage(m) else "",
                   if(inherits(m0,"error"))conditionMessage(m0) else "")
} else {
  ev <- eigen(cov2cor(solve(vcov(m0))),symmetric=TRUE,only.values=TRUE)$values
  condition <- max(ev)/min(ev)
  if(any(!is.finite(coef(m)))||any(!is.finite(vcov(m)))||condition>1e8||min(ev)<=0||
      any(grepl("converg|singular|infinite",warn,ignore.case=TRUE)))status<-"not estimable"
}
state <- data.frame(Status=status,Warning=message,Information_condition_number=condition,Events=sum(d$Event),
    At_risk_entry=nrow(d),Implementation="coxph tt evaluated in every true failure risk set with Efron ties",
    Loglik=if(inherits(m,"error"))NA else as.numeric(logLik(m)),
    Iterations=if(inherits(m,"error"))NA else max(m$iter))
wr(state,file.path(rp,"Continuous_Time_Model_Status.tsv"))
if(status=="estimated") {
  keys <- c("g3",grep("^tt\\(g3\\)",names(coef(m)),value=TRUE))
  stopifnot(length(keys)==3)
  make <- function(year,lc) {
    beta<-drop(lc%*%coef(m)[keys])
    se<-sqrt(diag(lc%*%vcov(m)[keys,keys]%*%t(lc)))
    data.frame(Log_HR=beta,SE=se,HR=exp(beta),CI_low=exp(beta-qnorm(.975)*se),CI_high=exp(beta+qnorm(.975)*se),
        Wald_P=2*pnorm(-abs(beta/se)))
  }
  years<-seq(.25,9.5,by=.25)
  day<-years*365.25
  x<-cbind(1,at(day))
  rows <- cbind(data.frame(Type="Pointwise",Year=years,Reference_year=NA_real_,
       At_risk_just_before=vapply(day,function(t)sum(d$Stop>=t),0L),
       Events_in_preceding_0p25y=vapply(day,function(t)sum(d$Event==1 & d$Stop>t-.25*365.25 & d$Stop<=t),0L),Status=status),
       make(years,x))
  compare <- matrix(c(0,drop(at(7.5*365.25)-at(2.5*365.25))),nrow=1)
  rr <- cbind(data.frame(Type="Fixed ratio 7.5 vs 2.5 years",Year=7.5,Reference_year=2.5,
       At_risk_just_before=sum(d$Stop>=7.5*365.25),Events_in_preceding_0p25y=NA_integer_,Status=status),make(7.5,compare))
  wr(rbind(rows,rr),file.path(rp,"Continuous_Time_Grade_Effects.tsv"))
  coeff <- data.frame(Term=names(coef(m)),Log_coefficient=unname(coef(m)),Cluster_SE=sqrt(diag(vcov(m))))
  wr(coeff,file.path(rp,"Continuous_Time_Coefficients.tsv"))
  v <- as.data.frame(as.table(vcov(m)));names(v)<-c("Row_term","Column_term","Covariance")
  wr(v,file.path(rp,"Continuous_Time_Covariance.tsv"))
} else {
  wr(data.frame(Type="None",Year=NA,Status=status,Reason=message),file.path(rp,"Continuous_Time_Grade_Effects.tsv"))
}
print(state,row.names=FALSE)

