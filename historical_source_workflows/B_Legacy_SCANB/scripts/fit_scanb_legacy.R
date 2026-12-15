library(survival)
options(digits=16,warn=1)
arguments <- commandArgs(trailingOnly=TRUE)
a <- if(length(arguments)) arguments[1] else "gate_b_legacy"
rp <- file.path(a,"reports")
pv <- file.path(a,"private")
lp <- file.path(a,"logs")
fs <- file.path(a,"figure_source")
stopifnot(file.exists(file.path(lp,"QC_COMPLETE.json")),file.exists(file.path(rp,"Gate_B_Legacy_Statistical_Lock.sha256")))
source(file.path(a,"scripts","cox_core.R"))
programs <- c("E2F","G2M","Estrogen_early","Estrogen_late")
terms_grade <- c("g3","lateG3")
terms_program <- c("score","lateScore")
f0 <- Surv(start,stop,event)~g3+lateG3+age10+size10+nodes+chemoDoc
ff <- update(f0,.~.+score+lateScore)
fnul <- update(ff,.~.-lateScore)

write_report <- function(x,name) wr(x,file.path(rp,name))
group <- function(x,nm) do.call(rbind, x[[nm]])
merge_version <- function(dat,v) cbind(Version=as.integer(v),dat)
risk <- function(x) nread(x)[c(1,4,5,3,6)]
read_private <- function(v,expect) {
  x <- read(file.path(pv,paste0("SCANB_",v,"_Patient_Program_Input.tsv")))
  stopifnot(all(is.finite(as.matrix(x[,programs]))),length(unique(x$patient))==nrow(x))
  x$stop<-pmin(x$follow,1826.25)
  x$event<-as.integer(x$dr==1 & x$follow<=1826.25)
  x$start<-0
  x$late<-0L
  y<-x[x$follow>1826.25,]
  y$start<-1826.25
  y$stop<-pmin(y$follow,3652.5)
  y$event<-as.integer(y$dr==1 & y$follow<=3652.5)
  y$late<-1L
  d<-rbind(x,y)
  d$lateG3<-d$g3*d$late
  stopifnot(all(risk(d)==expect),all(d$start<d$stop))
  wr(d,file.path(pv,paste0("SCANB_",v,"_Start_Stop_Private.tsv")))
  d
}
d26 <- read_private(2026,c(3907,191,79,3016,217))
d22 <- read_private(2022,c(3315,152,54,2479,193))
cohorts <- list("2026"=d26,"2022"=d22)
score_attach <- function(x,p) {
  x$score<-x[[p]]
  x$lateScore<-x$score*x$late
  x
}
sens <- function(x,f,label,p,rob=FALSE) {
  z <- settings(x,f,robust=rob)
  vv <- if(rob) "patient-cluster" else "model"
  if(is.null(z$fit)) return(data.frame(Program=p,Model=label,Variance=vv,Contrast="Late/early interaction",
      as.list(nread(x)),Log_effect=NA,SE=NA,Log_CI_halfwidth=NA,HR=NA,CI_low=NA,CI_high=NA,Wald_P=NA,
      Score_P=NA,Score_Chi_square=NA,LRT_P=NA,Loglik=NA,Status=z$status,Note=z$note,check.names=FALSE))
  contr(z$fit,terms_program,x,label,p,vv,note=z$note,status=z$status)[3,]
}
contrast_point <- function(model,terms) {
  b <- coef(model)[terms]
  unname(c(b[1],b[1]+b[2],b[2]))
}
model_diag <- function(x,m,p,mname) {
  vh<-vcov(m)
  eig<-eigen(cov2cor(vh),symmetric=TRUE,only.values=TRUE)$values
  kn<-max(eig)/min(eig)
  cormat<-cor(m$x)
  vmax<-max(diag(solve(cormat)))
  adddiag(p,mname,"Fit","Iterations",m$iter)
  adddiag(p,mname,"Fit","Log partial likelihood",logLik(m))
  adddiag(p,mname,"Fit","Standardized information condition number",kn,
          status=if(kn>1e8||min(eig)<=0)"flagged" else "ok")
  adddiag(p,mname,"Fit","Minimum correlation-matrix eigenvalue",min(eig))
  adddiag(p,mname,"Collinearity","Maximum off-diagonal predictor correlation",max(abs(cormat-diag(ncol(cormat)))))
  adddiag(p,mname,"Collinearity","Maximum VIF across interval design",vmax)
  ph(m,p,mname)
  zz <- if(p=="Grade") Surv(start,stop,event)~g3+age10+size10+nodes+chemoDoc else
      Surv(start,stop,event)~g3+age10+size10+nodes+chemoDoc+score
  for (w in 0:1) {
    d <- settings(x[x$late==w,],zz)
    label <- paste0(mname,", window ",w)
    if(!is.null(d$fit)) ph(d$fit,p,label)
    else adddiag(p,label,"Schoenfeld KM","Model",NA,status=d$status,note=d$note)
  }
}
coef_rows <- list()
save_coefficients <- function(m,p,v,model,variance) {
  b<-coef(m)
  coef_rows[[length(coef_rows)+1]] <<- data.frame(Version=v,Program=p,Model=model,Variance=variance,
      Term=names(b),Coefficient=unname(b),SE=sqrt(diag(vcov(m))),Loglik=as.numeric(logLik(m)))
}
clinical <- list()
output <- list()
sensitivity <- list()
gradecomp <- list()
comassoc <- list()
influence <- list()
reference <- read("../07_BRCA_Clinical_Outcome_Discovery/results/gate_d/SCANB_TIME_VARYING_COX_RESULTS.tsv")
for (ver in names(cohorts)) {
  x0 <- cohorts[[ver]]
  m0 <- cfit(f0,x0)
  m0r <- cfit(f0,x0,robust=TRUE)
  q0 <- contr(m0,terms_grade,x0,"Model 0","Grade")
  q0r <- contr(m0r,terms_grade,x0,"Model 0","Grade","patient-cluster")
  if(ver=="2022") stopifnot(all(abs(q0$HR-reference$HR)<1e-10),all(abs(q0$Wald_P-reference$P_two_sided)<1e-10))
  clinical[[ver]] <- merge_version(rbind(q0,q0r),ver)
  savcov(m0,"Grade","Model 0","model")
  savcov(m0r,"Grade","Model 0","patient-cluster")
  save_coefficients(m0,"Grade",ver,"Model 0","model")
  save_coefficients(m0r,"Grade",ver,"Model 0","patient-cluster")
  model_diag(x0,m0,"Grade","Model 0")
  output[[ver]]<-list()
  for (nm in programs) {
    x <- score_attach(x0,nm)
    m <- cfit(ff,x)
    mr <- cfit(ff,x,robust=TRUE)
    mnull <- cfit(fnul,x)
    z <- coxph(ff,x,init=c(coef(mnull),0),control=coxph.control(iter.max=0),ties="efron",robust=FALSE)
    manual <- efficient(x,coef(mnull))
    diff <- abs(manual["chi"]-z$score)
    stopifnot(diff<1e-6)
    score_p <- pchisq(z$score,1,lower.tail=FALSE)
    lrt_stat <- 2*(as.numeric(logLik(m))-as.numeric(logLik(mnull)))
    lrt_p <- pchisq(lrt_stat,1,lower.tail=FALSE)
    fits <- rbind(contr(m,terms_program,x,"Model 1",nm,"model",score_p,z$score,lrt_p),
                  contr(mr,terms_program,x,"Model 1",nm,"patient-cluster"))
    output[[ver]][[nm]] <- merge_version(fits,ver)
    savcov(m,nm,"Model 1","model"); savcov(mr,nm,"Model 1","patient-cluster")
    save_coefficients(m,nm,ver,"Model 1","model")
    save_coefficients(mr,nm,ver,"Model 1","patient-cluster")
    cat(ver,nm,"n =",nread(x)[1],"score chi-square =",format(z$score,digits=12),"P =",format(score_p,digits=12),"\n")
    flush.console()
    adddiag(nm,"Model 1","Independent score","Abs Cox minus reference chi-square",diff)
    adddiag(nm,"Model 1","Independent score","Reference chi-square",manual["chi"])
    adddiag(nm,"Model 1","Independent score","Efficient information",manual["I"])
    adddiag(nm,"Model 1","Independent score","Nuisance gradient maximum",manual["nuisance_U_max"])
    model_diag(x,m,nm,"Model 1")
    if(ver!="2026") next
    ph(mnull,nm,"Common program association")
    cm <- unname(coef(mnull)["score"])
    cs <- sqrt(vcov(mnull)["score","score"])
    comassoc[[nm]] <- data.frame(Program=nm,N=nread(x)[1],Early_DR=nread(x)[4],Late_DR=nread(x)[5],
        Log_effect=cm,HR=exp(cm),CI_low=exp(cm-qnorm(.975)*cs),CI_high=exp(cm+qnorm(.975)*cs),Wald_P=2*pnorm(-abs(cm/cs)))
    px <- x[x$late==0,]
    db <- residuals(m,type="dfbeta",collapse=x$patient)
    ds <- residuals(m,type="dfbetas",collapse=x$patient)
    colnames(db)<-colnames(ds)<-names(coef(m))
    indices <- match(px$patient,rownames(ds))
    stopifnot(!anyNA(indices))
    db <- db[indices,"lateScore"]; ds <- ds[indices,"lateScore"]
    max_patient <- px$patient[which.max(abs(ds))]
    cut <- 2/sqrt(nrow(px))
    adddiag(nm,"Model 1","Influence","Max absolute DFBETA on interaction",max(abs(db)))
    adddiag(nm,"Model 1","Influence","Max absolute DFBETAS on interaction",max(abs(ds)))
    adddiag(nm,"Model 1","Influence","Above DFBETAS threshold",sum(abs(ds)>cut),note=sprintf("Threshold %.8f",cut))
    adddiag(nm,"Model 1","Influence","abs(Z)>3",sum(abs(px$score)>3))
    wr(data.frame(patient=px$patient,DFBETA=db,DFBETAS=ds,Extreme=abs(px$score)>3),
       file.path(pv,paste0(nm,"_Influence_Private.tsv")))
    plot_edge <- max(.25,ceiling(100*max(abs(ds)))/100 + .01)
    h <- hist(ds,breaks=seq(-plot_edge,plot_edge,length.out=51),plot=FALSE)
    influence[[nm]] <- data.frame(Program=nm,Left=head(h$breaks,-1),Right=tail(h$breaks,-1),Count=h$counts,Threshold=cut)
    sensitivity[[nm]] <- rbind(fits[fits$Contrast=="Late/early interaction",],
      sens(x,update(ff,.~.+strata(site)),"Hospital-stratified",nm),
      sens(x[x$operation==1,],ff,"Surgical specimen",nm),
      sens(x[x$stageI_III==1,],ff,"Known clinical stage I-III",nm),
      sens(x,update(ff,.~.+age10:late+size10:late+nodes:late+chemoDoc:late),"Clinical covariates x late",nm),
      sens(x,update(ff,.~.-chemoDoc),"Common clinical bridge",nm),
      sens(x[x$patient!=max_patient,],ff,"Omit highest influence",nm),
      sens(x[abs(x$score)<=3,],ff,"Exclude abs(Z) > 3",nm))
    q1 <- contr(m,terms_grade,x,"Model 1",nm)
    ll <- 2*(as.numeric(logLik(m))-as.numeric(logLik(m0)))
    gradecomp[[nm]] <- data.frame(Program=nm,Contrast=q0$Contrast,N=q0$N,Early_DR=q0$Early_DR,Late_DR=q0$Late_DR,
       Model0_HR=q0$HR,Model0_CI_low=q0$CI_low,Model0_CI_high=q0$CI_high,Model0_Wald_P=q0$Wald_P,
       Model1_HR=q1$HR,Model1_CI_low=q1$CI_low,Model1_CI_high=q1$CI_high,Model1_Wald_P=q1$Wald_P,
       Change_log_effect=q1$Log_effect-q0$Log_effect,HR_ratio_Model1_over_Model0=exp(q1$Log_effect-q0$Log_effect),
       Model0_loglik=as.numeric(logLik(m0)),Model1_loglik=as.numeric(logLik(m)),Added_joint_LRT=ll,
       Added_joint_P=pchisq(ll,2,lower.tail=FALSE))
  }
  diagrows <- list(merge_version(do.call(rbind,diagrows),ver))
  covs <- list(merge_version(do.call(rbind,covs),ver))
  if(ver=="2026") {
    diag26<-diagrows[[1]]; cov26<-covs[[1]]
    diagrows<-list(); covs<-list()
  }
}
full26<-group(output,"2026")
full22<-group(output,"2022")
int26<-full26[full26$Contrast=="Late/early interaction" & full26$Variance=="model",]
int26$Holm_P<-p.adjust(int26$Score_P,method="holm",n=4)
m_com<-do.call(rbind,comassoc)
m_com$Descriptive_Holm_Wald_P<-p.adjust(m_com$Wald_P,method="holm",n=4)
full26$Holm_P<-ifelse(full26$Contrast=="Late/early interaction"&full26$Variance=="model",
                    int26$Holm_P[match(full26$Program,int26$Program)],NA_real_)
write_report(full26,"SCANB_2026_Program_Results.tsv")
write_report(full22,"SCANB_2022_Sensitivity_Results.tsv")
write_report(int26,"Holm_Adjusted_Interaction_Results.tsv")
write_report(m_com,"Secondary_Common_Association_Results.tsv")
write_report(do.call(rbind,clinical),"SCANB_Clinical_Model_Results.tsv")
write_report(rbind(diag26,diagrows[[1]]),"Model_Diagnostics.tsv")
write_report(rbind(cov26,covs[[1]]),"Model_Covariance_Matrices.tsv")
write_report(do.call(rbind,coef_rows),"Model_Coefficients.tsv")
s <- do.call(rbind,sensitivity)
s22 <- full22[full22$Contrast=="Late/early interaction"&full22$Variance=="model",]
s22$Model <- "SCAN-B 2022 version"
write_report(rbind(merge_version(s,2026),s22[,names(merge_version(s,2026))]),"Sensitivity_Analysis_Results.tsv")
wr(do.call(rbind,influence),file.path(fs,"Influence_Histograms.tsv"))
write_report(do.call(rbind,gradecomp),"Grade_Effect_Comparison.tsv")

# Resample each patient with all available intervals. Cox Efron sees real replicated rows.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261214L)
units <- split(seq_len(nrow(d26)),match(d26$patient,unique(d26$patient)))
B <- 2000L
metric <- c("Program_early","Program_late","Program_interaction","Grade_base_early","Grade_base_late","Grade_base_interaction",
            "Grade_change_early","Grade_change_late","Grade_change_interaction")
values <- array(NA_real_,dim=c(B,length(programs),length(metric)),dimnames=list(NULL,programs,metric))
b_stats <- matrix(NA_integer_,nrow=B,ncol=2)
notes <- matrix("",nrow=B,ncol=length(programs))
for(i in seq_len(B)) {
  take <- sample.int(length(units),length(units),replace=TRUE)
  b <- d26[unlist(units[take],use.names=FALSE),]
  b0 <- settings(b,f0,keep_model=FALSE)
  ds <- nread(b)
  b_stats[i,] <- ds[c("Early_DR","Late_DR")]
  for(j in seq_along(programs)) {
    b1<-settings(score_attach(b,programs[j]),ff,keep_model=FALSE)
    notes[i,j]<-trimws(paste(b0$note,b1$note))
    if (is.null(b0$fit)||is.null(b1$fit)) next
    z0<-contrast_point(b0$fit,terms_grade)
    z1<-contrast_point(b1$fit,terms_grade)
    values[i,j,] <- c(contrast_point(b1$fit,terms_program), z0, z1-z0)
  }
  if (i%%100L==0L) {cat("Bootstrap",i,"of",B,"\n");flush.console()}
}
draws <- do.call(rbind,lapply(seq_along(programs),function(j) {
    mat <- values[,j,]
    data.frame(Replicate=seq_len(B),Program=programs[j],Status=ifelse(is.finite(mat[,1]),"complete","failed"),
               mat,Early_DR=b_stats[,1],Late_DR=b_stats[,2],Note=notes[,j],check.names=FALSE)
}))
wr(draws,file.path(fs,"Bootstrap_Fit_Draws_No_ID.tsv"))
bs <- lapply(programs,function(nm) {
  dd <- draws[draws$Program==nm,]
  do.call(rbind,lapply(metric,function(m) {
    v <- dd[[m]][is.finite(dd[[m]])]
    ci <- if(length(v)>0) quantile(v,c(.025,.5,.975),type=7,names=FALSE) else rep(NA,3)
    data.frame(Program=nm,Metric=m,Seed=20261214L,Target=B,Valid=length(v),Failed=B-length(v),
         Failure_rate=(B-length(v))/B,Log_CI_low=ci[1],Log_median=ci[2],Log_CI_high=ci[3],
         Exp_CI_low=exp(ci[1]),Exp_CI_high=exp(ci[3]))
  }))
})
bs <- do.call(rbind,bs)
write_report(bs,"Bootstrap_Results.tsv")
g <- do.call(rbind,gradecomp)
gb <- bs[grepl("^Grade_change",bs$Metric),]
stopifnot(identical(as.character(g$Program),as.character(gb$Program)))
g$Change_log_boot_low <- gb$Log_CI_low
g$Change_log_boot_high <- gb$Log_CI_high
g$Bootstrap_valid <- gb$Valid
write_report(g,"Grade_Effect_Comparison.tsv")
writeLines(c(capture.output(sessionInfo()),"2026 patient bootstrap; seed=20261214; B=2000; no regenerated METABRIC estimates"),
    file.path(lp,"R_MODEL_SESSION.txt"))
cat("All models and 2,000 paired patient resamples completed.\n")

