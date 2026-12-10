stopifnot(file.exists("logs/PREFIT_SHA256.tsv"))
library(survival)
options(stringsAsFactors=FALSE,digits=16)
read <- function(p) read.delim(p,check.names=FALSE)
wt <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
s <- read("data/processed/SCANB_START_STOP.tsv")
m <- read("data/processed/METABRIC_BRIDGE_START_STOP.tsv")
bridge <- Surv(start,stop,event)~g3+lateG3+ageBand10+size10+lnPos
primary <- update(bridge,.~.+chemoEndo)
crude <- Surv(start,stop,event)~g3+lateG3

fit <- function(f,x,robust=FALSE) {
  if(robust) coxph(f,x,ties="efron",cluster=patient,robust=TRUE,x=TRUE,model=TRUE)
  else coxph(f,x,ties="efron",robust=FALSE,x=TRUE,model=TRUE)
}
extract <- function(f,x,cohort,label,warning="") {
  b <- coef(f)
  v <- vcov(f)
  A <- rbind(c(1,0),c(1,1),c(0,1))
  ix <- c("g3","lateG3")
  stopifnot(all(is.finite(b)),all(is.finite(v)))
  e <- as.numeric(A %*% b[ix])
  se <- sqrt(diag(A %*% v[ix,ix] %*% t(A)))
  hw <- qnorm(.975)*se
  data.frame(Cohort=cohort,Model=label,Contrast=c("Early HR","Late HR","Late/Early HR ratio"),
    N=length(unique(x$patient)),Late_N=sum(x$late==1),Early_DR=sum(x$event[x$late==0]),
    Late_DR=sum(x$event[x$late==1]),Log_effect=e,SE=se,Log_CI_halfwidth=hw,
    HR=exp(e),CI_low=exp(e-hw),CI_high=exp(e+hw),P_two_sided=2*pnorm(-abs(e/se)),
    Status=if(nzchar(warning)) "warning" else "estimated",Note=warning)
}
main <- fit(primary,s)
main_table <- extract(main,s,"SCAN-B","Treatment-adjusted primary")
stopifnot(sum(s$event)==206L,length(unique(s$patient))==3315L)
wt(main_table,"SCANB_TIME_VARYING_COX_RESULTS.tsv")
v <- vcov(main)
wt(data.frame(Term=names(coef(main)),Beta=coef(main),SE=sqrt(diag(v))),"data/processed/SCANB_COX_COEFFICIENTS.tsv")
wt(data.frame(Term=rownames(v),v,check.names=FALSE),"data/processed/SCANB_COX_COVARIANCE.tsv")
saveRDS(main,"data/processed/SCANB_PRIMARY_COX.rds")
capture.output(sessionInfo(),file="logs/R_SESSION_INFO.txt")

run <- function(f,x,label,robust=FALSE,require_counts=FALSE) {
  w <- character()
  result <- tryCatch({
    if(require_counts) {
      d <- table(factor(x$late[x$event==1],levels=0:1),factor(x$g3[x$event==1],levels=0:1))
      if(any(d<3L)||any(rowSums(d)<12L)) stop("Prespecified minimum of 3 events per grade per window and 12 per window not met")
    }
    f1 <- withCallingHandlers(fit(f,x,robust),warning=function(e) {
      w <<- unique(c(w,conditionMessage(e)))
      invokeRestart("muffleWarning")
    })
    extract(f1,x,"SCAN-B",label,paste(w,collapse=" | "))
  },error=function(e) {
    out <- main_table
    out$Model <- label
    out$N <- length(unique(x$patient))
    out$Late_N <- sum(x$late==1)
    out$Early_DR <- sum(x$event[x$late==0])
    out$Late_DR <- sum(x$event[x$late==1])
    out[,8:14] <- NA
    out$Status <- "not estimable"
    out$Note <- conditionMessage(e)
    out
  })
  result
}

endocohort <- s[s$treatment=="Endo",]
chemocohort <- s[s$treatment=="ChemoEndo",]
sens <- rbind(main_table,
  run(crude,s,"Crude"),
  run(primary,s,"Patient-cluster sandwich",robust=TRUE),
  run(bridge,s,"Common-covariate bridge"),
  run(update(primary,.~.-ageBand10-size10+splines::ns(ageBand10,df=3)+splines::ns(size10,df=3)),s,"Age and size splines"),
  run(bridge,endocohort,"Endo only",require_counts=TRUE),
  run(bridge,chemocohort,"ChemoEndo only",require_counts=TRUE),
  run(primary,s[!is.na(s$HER2)&s$HER2=="Negative",],"ER+/HER2-",require_counts=TRUE),
  run(primary,s[!is.na(s$ref_year)&s$ref_year%in%2010:2014,],"2010-2014 diagnosis",require_counts=TRUE),
  run(update(primary,.~.+late:ageBand10+late:size10+late:lnPos+late:chemoEndo),s,
      "Covariates allowed different slopes",require_counts=TRUE))
wt(sens,"SCANB_SENSITIVITY_ANALYSIS.tsv")

old <- read("../pilot_plus/PRIMARY_TIME_VARYING_COX_RESULTS.tsv")
old <- old[old$Model=="Adjusted primary",]
old$Cohort <- "METABRIC"
old$Model <- "Treatment-adjusted primary (Pilot Plus)"
ms <- extract(fit(bridge,m),m,"METABRIC","Common-covariate bridge")
cross <- rbind(old[,names(ms)],ms,main_table,sens[sens$Model=="Common-covariate bridge",])
wt(cross,"HARMONIZED_CROSS_COHORT_RESULTS.tsv")
make_ph <- function(model,lab) {
  z <- cox.zph(model,transform="km")$table
  data.frame(Check=lab,Term=rownames(z),Statistic=z[,1],DF=z[,2],P=z[,3],Details="KM time transform")
}
ph <- function(k) {
  d <- s[s$late==k,]
  make_ph(fit(Surv(start,stop,event)~g3+ageBand10+size10+lnPos+chemoEndo,d),paste("Within interval",k))
}
dgb <- residuals(main,type="dfbeta",collapse=s$patient)
colnames(dgb) <- names(coef(main))
wt(data.frame(Patient=rownames(dgb),dgb,check.names=FALSE),"data/processed/SCANB_PATIENT_DFBETA.tsv")
worst <- which.max(abs(dgb[,"lateG3"]))
df <- function(check,term,value,details) data.frame(Check=check,Term=term,Statistic=value,DF=NA,P=NA,Details=details)
diagnostics <- rbind(df("Convergence","Iterations",main$iter,"R survival Efron"),
    df("Partial log likelihood","Null",main$loglik[1],"Observed information"),
    df("Partial log likelihood","Full",main$loglik[2],"Observed information"),
    df("Covariance","Condition number",kappa(v,exact=TRUE),"Condition number of coefficient covariance"),
    df("Patient influence","Max abs DFBETA lateG3",abs(dgb[worst,"lateG3"]),rownames(dgb)[worst]),
    make_ph(main,"Piecewise primary"),ph(0),ph(1))
wt(diagnostics,"SCANB_MODEL_DIAGNOSTICS.tsv")
print(main_table)
print(sens[sens$Contrast=="Late/Early HR ratio",c("Model","N","Early_DR","Late_DR","HR","CI_low","CI_high","Status")])

