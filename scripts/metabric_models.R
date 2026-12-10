stopifnot(file.exists("logs/PREFIT_SHA256.tsv"))
library(survival)
options(stringsAsFactors=FALSE,digits=16)
read <- function(p) read.delim(p,check.names=FALSE)
wt <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
p <- read("data/processed/METABRIC_PATIENT_INPUT.tsv")
s <- read("data/processed/METABRIC_START_STOP.tsv")
d <- s[s$complete_main,]
main_formula <- Surv(start,stop,event)~g3+lateG3+age10+size10+nodes+chemoDoc
crude_formula <- Surv(start,stop,event)~g3+lateG3
fit <- function(f,x,sandwich=FALSE) {
  if(sandwich) coxph(f,x,ties="efron",x=TRUE,model=TRUE,cluster=patient,robust=TRUE)
  else coxph(f,x,ties="efron",x=TRUE,model=TRUE,robust=FALSE)
}
contrasts <- function(fit,x,label,warnings="") {
  b <- coef(fit)
  v <- vcov(fit)
  stopifnot(all(is.finite(b)),all(is.finite(v)))
  defs <- rbind(c(1,0),c(1,1),c(0,1))
  a <- as.numeric(defs %*% b[c("g3","lateG3")])
  se <- sqrt(diag(defs %*% v[c("g3","lateG3"),c("g3","lateG3")] %*% t(defs)))
  hw <- qnorm(.975)*se
  data.frame(Model=label,Contrast=c("Early HR","Late HR","Late/Early HR ratio"),
             N=length(unique(x$patient)),Late_N=sum(x$late==1),Early_DR=sum(x$event[x$late==0]),Late_DR=sum(x$event[x$late==1]),
             Log_effect=a,SE=se,Log_CI_halfwidth=hw,HR=exp(a),CI_low=exp(a-hw),CI_high=exp(a+hw),
             P_two_sided=2*pnorm(-abs(a/se)),Status=if(nzchar(warnings)) "warning" else "estimated",Note=warnings)
}
m <- fit(main_formula,d)
u <- fit(crude_formula,s)
main <- contrasts(m,d,"Adjusted primary")
write_primary <- rbind(main,contrasts(u,s,"Crude eligible"))
wt(write_primary,"PRIMARY_TIME_VARYING_COX_RESULTS.tsv")
saveRDS(list(adjusted=m,crude=u),"data/processed/COX_MODELS.rds")
capture.output(sessionInfo(),file="logs/R_SESSION_INFO.txt")

run <- function(x,label,f=main_formula,sandwich=FALSE) {
  w <- character()
  result <- tryCatch(withCallingHandlers(contrasts(fit(f,x,sandwich),x,label),
      warning=function(c) {w<<-c(w,conditionMessage(c));invokeRestart("muffleWarning")}),
    error=function(e) {
      out <- main
      out$Model <- label
      out$N <- length(unique(x$patient))
      out$Late_N <- sum(x$late==1)
      out$Early_DR <- sum(x$event[x$late==0])
      out$Late_DR <- sum(x$event[x$late==1])
      out[,7:13] <- NA
      out$Status <- "not estimable"
      out$Note <- conditionMessage(e)
      out
    })
  if(length(w)) {
    if(all(result$Status=="estimated")) result$Status <- "warning"
    result$Note <- paste(unique(c(result$Note[nzchar(result$Note)],w)),collapse=" | ")
  }
  result
}
imputed <- s
imputed$size10[is.na(imputed$size10)] <- median(p$size10,na.rm=TRUE)
df <- residuals(m,type="dfbeta",collapse=d$patient)
colnames(df) <- names(coef(m))
influence <- df[,"lateG3"]
stopifnot(length(influence)==786L,length(unique(d$patient))==786L)
top <- names(sort(abs(influence),decreasing=TRUE))[1]
wt(data.frame(patient=rownames(df),as.data.frame(df),check.names=FALSE),"data/processed/COX_PATIENT_DFBETA.tsv")
sens <- rbind(main,
             run(d,"Patient-cluster sandwich",sandwich=TRUE),
             run(d,"Hospital-stratified",update(main_formula,.~.+strata(cohort))),
             do.call(rbind,lapply(sort(unique(d$cohort)),function(k)run(d[d$cohort!=k,],paste("Omit hospital",k)))),
             run(imputed,"One missing diameter median imputed"),
             run(d,"Three-level chemo registration",update(main_formula,.~.-chemoDoc+factor(chemocat))),
             run(d,"Exclude chemo covariate",update(main_formula,.~.-chemoDoc)),
             run(d[d$chemoDoc==1,],"Restrict documented chemo",update(main_formula,.~.-chemoDoc)),
             run(d,"Spline in age and diameter",update(main_formula,.~.-age10-size10+splines::ns(age10,df=3)+splines::ns(size10,df=3))))
wt(sens,"SENSITIVITY_ANALYSIS.tsv")
make_ph <- function(model,lab) {
  z <- cox.zph(model,transform="km")$table
  data.frame(Check=lab,Term=rownames(z),Statistic=z[,1],DF=z[,2],P=z[,3],Detail="Schoenfeld diagnostic, KM transform")
}
within_ph <- function(k) {
  z <- d[d$late==k,]
  f <- fit(Surv(start,stop,event)~g3+age10+size10+nodes+chemoDoc,z)
  make_ph(f,paste("Within window",k))
}
diag_row <- function(check,term,stat,detail) data.frame(Check=check,Term=term,Statistic=stat,DF=NA,P=NA,Detail=detail)
diagnostics <- rbind(
  diag_row("Iterations","Adjusted",m$iter,"Efron ties, model-based covariance"),
  diag_row("Log partial likelihood","Adjusted",m$loglik[2],"Maximized partial likelihood"),
  diag_row("Covariance eigenvalue","Minimum",min(eigen(vcov(m),symmetric=TRUE,only.values=TRUE)$values),"Positive indicates nonsingular observed information"),
  diag_row("Maximum patient absolute DFBETA","lateG3",max(abs(influence)),paste("Patient",top)),
  make_ph(m,"Piecewise primary"),
  within_ph(0),within_ph(1))
wt(diagnostics,"MODEL_DIAGNOSTICS.tsv")
v <- vcov(m)
wt(data.frame(Term=names(coef(m)),Beta=coef(m),SE=sqrt(diag(v))),"data/processed/COX_COEFFICIENTS.tsv")
wt(data.frame(Term=rownames(v),v,check.names=FALSE),"data/processed/COX_COVARIANCE.tsv")
cat("Cox fit complete.\n"); print(write_primary)

