library(survival)
options(digits=16,warn=1)
args <- commandArgs(TRUE)
a <- if(length(args)) args[1] else "gate_c1_clinical_analysis"
rp <- file.path(a,"reports"); pv <- file.path(a,"private"); fs <- file.path(a,"figure_source"); lp <- file.path(a,"logs")
stopifnot(file.exists(file.path(lp,"C1_INPUTS_VERIFIED.json")))
source(file.path(a,"scripts","cox_core.R"))
write_report <- function(x,name) wr(x,file.path(rp,name))
baseA <- Surv(start,stop,event)~age10+size10+nodes+chemoDoc
baseB <- update(baseA,.~.+g3+lateG3)
baseC <- update(baseA,.~.+ror10)
baseD <- update(baseB,.~.+ror10)
pamF <- update(baseB,.~.+pam)
grade_terms <- c("g3","lateG3")
mainP <- "SCAN-B 2026"
metP <- "METABRIC"
init_fail <- list()
model_rows <- cov_rows <- contrasts <- covariates <- boot_fail <- list()

read_private <- function(nm,expected) {
  pat <- read(file.path(pv,paste0(nm,"_Patient_Private.tsv")))
  stopifnot(!anyNA(pat[,c("g3","age10","size10","nodes","chemoDoc","follow","dr")]),
            length(unique(pat$patient))==nrow(pat))
  pat$pam <- factor(pat$pam,levels=c("LumA","LumB","Other"))
  pat$rorCat <- factor(pat$rorCat,levels=c("Low","Intermediate","High"))
  pat$stop <- pmin(pat$follow,1826.25)
  pat$event <- as.integer(pat$dr==1 & pat$follow<=1826.25)
  pat$start <- 0
  pat$late <- 0L
  long <- pat[pat$follow>1826.25,]
  long$start <- 1826.25
  long$stop <- pmin(long$follow,3652.5)
  long$event <- as.integer(long$dr==1 & long$follow<=3652.5)
  long$late <- 1L
  d <- rbind(pat,long)
  d$lateG3 <- d$late*d$g3
  d$lateROR <- d$late*d$ror10
  stopifnot(all(nread(d)[c(1,4,5,3,6)]==expected),all(d$start<d$stop))
  wr(d,file.path(pv,paste0(nm,"_Start_Stop_Private.tsv")))
  d
}
x26 <- read_private("SCANB2026",c(3907,191,79,3016,217))
x22 <- read_private("SCANB2022",c(3315,152,54,2479,193))
xm <- read_private("METABRIC",c(786,95,63,609,394))
xmP <- xm[!is.na(xm$pam),]
stopifnot(all(nread(xmP)[c(1,4,5,3,6)]==c(559,71,42,429,270)))

cfit_pair <- function(d,f,label,cohort,strict=FALSE) {
  no <- settings(d,f,keep_model=TRUE)
  ro <- settings(d,f,robust=TRUE,keep_model=TRUE)
  if(strict&&(is.null(no$fit)||is.null(ro$fit))) stop(paste(label,no$note,ro$note))
  for (i in 1:2) {
    ff <- list(no,ro)[[i]]; va <- c("Model","Patient-cluster")[i]
    if(!is.null(ff$fit)) {
      m <- ff$fit
      beta <- coef(m); se <- sqrt(diag(vcov(m))); half <- qnorm(.975)*se
      model_rows[[length(model_rows)+1L]] <<- data.frame(Cohort=cohort,Model=label,Variance=va,
        Term=names(beta),as.list(nread(d)),Log_effect=unname(beta),SE=unname(se),HR=exp(unname(beta)),
        CI_low=exp(unname(beta-half)),CI_high=exp(unname(beta+half)),Wald_P=unname(2*pnorm(-abs(beta/se))),
        Loglik=as.numeric(logLik(m)),Iterations=max(m$iter),Status=ff$status,Note=ff$note)
      vars <- as.data.frame(as.table(vcov(m)))
      names(vars) <- c("Row_term","Column_term","Covariance")
      cov_rows[[length(cov_rows)+1L]] <<- cbind(data.frame(Cohort=cohort,Model=label,Variance=va),vars)
    } else {
      init_fail[[length(init_fail)+1L]] <<- data.frame(Cohort=cohort,Model=label,Variance=va,Status=ff$status,Note=ff$note)
    }
  }
  list(no=no,ro=ro,d=d,label=label,cohort=cohort)
}

read_contrast <- function(pair,terms=grade_terms,kind="Grade") {
  rows <- list()
  for(i in 1:2) {
    ff <- pair[[i]]; va <- c("Model","Patient-cluster")[i]
    if(is.null(ff$fit)) {
      rows[[i]] <- data.frame(Program=kind,Model=pair$label,Variance=va,
        Contrast=c("Early (0-5 y)","Late (5-10 y)","Late/early interaction"),as.list(nread(pair$d)),
        Log_effect=NA,SE=NA,Log_CI_halfwidth=NA,HR=NA,CI_low=NA,CI_high=NA,Wald_P=NA,Score_P=NA,
        Score_Chi_square=NA,LRT_P=NA,Loglik=NA,Status=ff$status,Note=ff$note,check.names=FALSE)
    } else rows[[i]] <- contr(ff$fit,terms,pair$d,pair$label,kind,va,note=ff$note,status=ff$status)
  }
  cbind(Cohort=pair$cohort,do.call(rbind,rows))
}
append_grade <- function(pair) {contrasts[[length(contrasts)+1L]] <<- read_contrast(pair); invisible(pair)}
lr <- function(high,low,df) {
  if(is.null(high)||is.null(low)) return(c(chi=NA,p=NA))
  val <- 2*(as.numeric(logLik(high))-as.numeric(logLik(low)))
  if(val < -1e-6) stop("Nested log likelihood check failed")
  c(chi=max(0,val),p=pchisq(max(0,val),df,lower.tail=FALSE))
}
rw <- function(model,terms) {
  if(is.null(model)) return(c(chi=NA,p=NA))
  beta <- coef(model)[terms]
  q <- unname(crossprod(beta,solve(vcov(model)[terms,terms,drop=FALSE],beta)))
  c(chi=q,p=pchisq(q,length(terms),lower.tail=FALSE))
}
score_at_null <- function(full,restrict,d) {
  init <- setNames(rep(0,length(coef(full))),names(coef(full)))
  init[names(coef(restrict))] <- coef(restrict)
  fit <- coxph(formula(full),data=d,init=init,control=coxph.control(iter.max=0),ties="efron",
               robust=FALSE,singular.ok=FALSE)
  c(chi=unname(fit$score),p=pchisq(fit$score,length(init)-length(coef(restrict)),lower.tail=FALSE))
}
dd <- function(pair,ph_terms=TRUE) {
  if(is.null(pair$no$fit)) return(invisible())
  d <- pair$d; m <- pair$no$fit; mro <- pair$ro$fit
  name <- pair$label; c <- pair$cohort
  observed_info <- solve(vcov(m))
  standardized <- cov2cor(observed_info)
  e <- eigen(standardized,symmetric=TRUE,only.values=TRUE)$values
  rank <- qr(observed_info)$rank
  design_c <- cor(m$x)
  vif <- tryCatch(diag(solve(design_c)),error=function(e)setNames(rep(NA,ncol(m$x)),colnames(m$x)))
  corcoef <- cov2cor(vcov(m))
  colpairs<-which(upper.tri(corcoef),arr.ind=TRUE)
  cond <- max(e)/min(e)
  adddiag(c,name,"Information","Rank",rank,status=if(rank!=length(coef(m)))"flagged" else "ok")
  adddiag(c,name,"Information","Minimum scaled eigenvalue",min(e),status=if(min(e)<=0)"flagged" else "ok")
  adddiag(c,name,"Information","Standardized condition number",cond,status=if(cond>1e8)"flagged" else "ok")
  adddiag(c,name,"Fit","Iterations",max(m$iter),status=pair$no$status,note=pair$no$note)
  adddiag(c,name,"Fit","Non-finite estimates",sum(!is.finite(coef(m))),status=pair$no$status)
  adddiag(c,name,"Fit","Log partial likelihood",as.numeric(logLik(m)))
  if("lateG3"%in%names(coef(m)) && !is.null(mro)) {
    h<-qnorm(.975)*sqrt(vcov(mro)["lateG3","lateG3"])
    adddiag(c,name,"Precision","Log interaction CI halfwidth",h,status=if(h>.80)"flagged" else "ok")
  }
  cbase <- d[d$late==0,]
  if(all(c("g3","ror10")%in%colnames(d)) && all(is.finite(cbase$ror10))) {
    adddiag(c,name,"Predictor correlation","Patient-level grade vs ROR bin",cor(cbase$g3,cbase$ror10))
  }
  covariates[[length(covariates)+1L]] <<- rbind(
    data.frame(Cohort=c,Model=name,Metric="VIF on interval design",Term1=names(vif),Term2="",Value=as.numeric(vif)),
    data.frame(Cohort=c,Model=name,Metric="Nominal coefficient correlation",Term1=rownames(corcoef)[colpairs[,1]],
               Term2=colnames(corcoef)[colpairs[,2]],Value=corcoef[colpairs]))
  if(ph_terms) ph(m,c,name)
  invisible()
}
within <- function(d) {
  for(w in 0:1) {
    q <- d[d$late==w,]
    z <- settings(q,Surv(start,stop,event)~age10+size10+nodes+chemoDoc+g3+ror10)
    label <- paste("D within window",w)
    if(is.null(z$fit)) adddiag(mainP,label,"Schoenfeld KM","Model",NA,status=z$status,note=z$note)
    else ph(z$fit,mainP,label)
  }
}

A <- cfit_pair(x26,baseA,"A",mainP,TRUE)
B <- append_grade(cfit_pair(x26,baseB,"B",mainP,TRUE))
C <- cfit_pair(x26,baseC,"C",mainP,TRUE)
D <- append_grade(cfit_pair(x26,baseD,"D",mainP,TRUE))
D0 <- cfit_pair(x26,update(baseD,.~.-lateG3),"D0: constant grade",mainP,TRUE)
for(m in list(A,B,C,D)) dd(m)
within(x26)
adjD <- read_contrast(D)
ii <- adjD$Contrast=="Late/early interaction"
sp <- score_at_null(D$no$fit,D0$no$fit,x26)
lp0 <- lr(D$no$fit,D0$no$fit,1)
adjD$Score_Chi_square[ii & adjD$Variance=="Model"]<-sp["chi"]
adjD$Score_P[ii & adjD$Variance=="Model"]<-sp["p"]
adjD$LRT_P[ii & adjD$Variance=="Model"]<-lp0["p"]
contrasts[[2]] <- adjD
diagrow <- data.frame(Cohort=mainP,Model="D",Test=c("Efficient score","LRT","Ordinary Wald","Patient-cluster Wald"),
    DF=1,Statistic=c(sp["chi"],lp0["chi"],rw(D$no$fit,"lateG3")["chi"],rw(D$ro$fit,"lateG3")["chi"]),
    P=c(sp["p"],lp0["p"],rw(D$no$fit,"lateG3")["p"],rw(D$ro$fit,"lateG3")["p"]),
    Role=c("Supportive","Supportive","Supportive","Sole primary"))
write_report(diagrow,"Primary_Test_Triangulation.tsv")
write_report(rbind(read_contrast(B),adjD),"Grade_Time_Interaction_Results.tsv")
cat("Primary D grade late-to-early, patient cluster:",adjD$HR[ii & adjD$Variance=="Patient-cluster"],
    "P:",adjD$Wald_P[ii & adjD$Variance=="Patient-cluster"],"\n");flush.console()

bm <- read(file.path(rp,"Historical_SCANB_Clinical_Results.tsv"))
bm <- bm[bm$Version==2026 & bm$Variance=="model",]
stopifnot(nrow(bm)==3L,max(abs(bm$HR-read_contrast(B)$HR[1:3]))<1e-9)
r26 <- cfit_pair(x26,update(baseD,.~.+lateROR),"D + ROR x late",mainP)
pr <- append_grade(cfit_pair(x26,pamF,"PAM50-adjusted",mainP))
pr0 <- cfit_pair(x26,update(pamF,.~.-lateG3),"PAM50 constant grade",mainP)
append_grade(r26)
dd(r26); dd(pr)
make_test <- function(label,full,low,terms) {
  rob <- rw(full$ro$fit,terms); ord <- rw(full$no$fit,terms)
  dif <- lr(full$no$fit,low$no$fit,length(terms))
  data.frame(Comparison=label,DF=length(terms),Robust_Wald_Chi_square=rob["chi"],Raw_robust_P=rob["p"],
        Model_Wald_Chi_square=ord["chi"],Model_Wald_P=ord["p"],LRT_Chi_square=dif["chi"],LRT_P=dif["p"],
        Status=if(is.na(rob["p"]))"not estimable" else "estimated")
}
sec <- rbind(make_test("D vs C: grade and grade x late",D,C,grade_terms),
             make_test("D + ROR x late vs D",r26,D,"lateROR"),
             make_test("PAM50 replacement: grade x late",pr,pr0,"lateG3"))
sec$Holm_P <- p.adjust(sec$Raw_robust_P,method="holm",n=3)
write_report(sec,"Secondary_Holm_Adjusted_Results.tsv")
logls <- rbind(make_test("B vs A",B,A,grade_terms),make_test("C vs A",C,A,"ror10"),
               make_test("D vs B",D,B,"ror10"))
write_report(logls,"Other_Model_Fit_Comparisons.tsv")
for(p in list(r26)) rr_terms <- read_contrast(p,c("ror10","lateROR"),"SSP-ROR")

# Patient DFBETA for the interaction; retained IDs stay private.
m <- D$no$fit
db <- residuals(m,type="dfbeta",collapse=x26$patient)
ds <- residuals(m,type="dfbetas",collapse=x26$patient)
colnames(db)<-colnames(ds)<-names(coef(m))
px<-x26[x26$late==0,]
ix <- match(px$patient,rownames(ds))
stopifnot(!anyNA(ix))
flag<-2/sqrt(nrow(px))
val<-ds[ix,"lateG3"]
wr(data.frame(patient=px$patient,Grade_inter_DFBETA=db[ix,"lateG3"],Grade_inter_DFBETAS=val,Above=abs(val)>flag),
   file.path(pv,"SCANB2026_Influence_Private.tsv"))
adddiag(mainP,"D","Influence","Maximum absolute DFBETA",max(abs(db[ix,"lateG3"])))
adddiag(mainP,"D","Influence","Maximum absolute DFBETAS",max(abs(val)))
adddiag(mainP,"D","Influence","Patient count above fixed threshold",sum(abs(val)>flag),note=sprintf("Threshold %.10f",flag))
edge<-max(.25,ceiling(100*max(abs(val)))/100+.01)
h<-hist(val,breaks=seq(-edge,edge,length.out=51),plot=FALSE)
wr(data.frame(Left=head(h$breaks,-1),Right=tail(h$breaks,-1),Count=h$counts,Threshold=flag),file.path(fs,"DFBETAS_Histogram.tsv"))

support <- list(
  list("Clinical covariates x late",x26,update(baseD,.~.+age10:late+size10:late+nodes:late+chemoDoc:late)),
  list("Hospital strata",x26,update(baseD,.~.+strata(site))),
  list("Diagnosis years 2011-2017",x26[x26$year%in%2011:2017,],baseD),
  list("Surgical specimens",x26[x26$operation==1,],baseD),
  list("Known stage I-III",x26[x26$knownStage==1,],baseD),
  list("SSP-ROR spline",x26,update(baseB,.~.+splines::ns(rorbin,knots=45,Boundary.knots=c(5,90)))),
  list("SSP-ROR plus PAM50",x26,update(baseD,.~.+pam)),
  list("Author ROR category",x26,update(baseB,.~.+rorCat)),
  list("Author Test.set TRUE",x26[which(x26$test==TRUE),],baseD)
)
supp <- lapply(support,function(j) append_grade(cfit_pair(j[[2]],j[[3]],j[[1]],mainP)))
stopifnot(all(nread(supp[[9]]$d)[c(1,4,5)]==c(1309,65,46)))
tsB <- append_grade(cfit_pair(supp[[9]]$d,baseB,"Author Test.set TRUE B",mainP))
write_report(rbind(read_contrast(tsB),read_contrast(supp[[9]])),"SSP_Training_Test_Sensitivity.tsv")

b22 <- append_grade(cfit_pair(x22,baseB,"B", "SCAN-B 2022",TRUE))
d22 <- append_grade(cfit_pair(x22,baseD,"D (SSP-ROR)","SCAN-B 2022",TRUE))
x22$ncn10 <- (x22$ncn-50)/10
n22 <- append_grade(cfit_pair(x22,update(baseB,.~.+ncn10),"D (NCN-ROR)","SCAN-B 2022",TRUE))
write_report(rbind(read_contrast(b22),read_contrast(d22),read_contrast(n22)),"SCANB2022_Version_Sensitivity.tsv")

cross26B <- append_grade(cfit_pair(x26,update(baseB,.~.-chemoDoc),"PAM50 bridge clinical",mainP,TRUE))
cross26P <- append_grade(cfit_pair(x26,update(baseB,.~.-chemoDoc+pam),"PAM50 bridge adjusted",mainP,TRUE))
metFull <- append_grade(cfit_pair(xm,baseB,"786 original clinical",metP,TRUE))
metB <- append_grade(cfit_pair(xmP,baseB,"559 clinical",metP,TRUE))
metPam <- append_grade(cfit_pair(xmP,pamF,"559 PAM50 adjusted",metP,TRUE))
bridge <- update(baseB,.~.-age10-nodes-chemoDoc+ageBridge+nodeBin)
metCB <- append_grade(cfit_pair(xmP,bridge,"PAM50 bridge clinical",metP,TRUE))
metCP <- append_grade(cfit_pair(xmP,update(bridge,.~.+pam),"PAM50 bridge adjusted",metP,TRUE))
hh <- read(file.path(rp,"Historical_METABRIC_Clinical_Results.tsv"))
hh <- hh[hh$Model=="Adjusted primary",]
stopifnot(nrow(hh)==3L,max(abs(hh$HR-read_contrast(metFull)$HR[1:3]))<1e-9)
for (pp in list(b22,d22,metB,metPam,metCB,metCP,cross26B,cross26P)) dd(pp)
mettab <- do.call(rbind,lapply(list(metFull,metB,metPam,metCB,metCP),read_contrast))
write_report(mettab,"METABRIC_PAM50_Adjusted_Results.tsv")
tab_cross <- do.call(rbind,lapply(list(B,pr,cross26B,cross26P,metB,metPam,metCB,metCP),read_contrast))
write_report(tab_cross,"Cross_Cohort_PAM50_Comparison.tsv")
changes <- list()
for(pair in list(list(metB,metPam),list(metCB,metCP),list(B,pr),list(cross26B,cross26P))) {
  p0<-read_contrast(pair[[1]]); p1<-read_contrast(pair[[2]])
  stopifnot(identical(p0$N,p1$N))
  changes[[length(changes)+1L]]<-data.frame(Cohort=p0$Cohort,Base=p0$Model,Adjusted=p1$Model,
     Variance=p0$Variance,Contrast=p0$Contrast,N=p0$N,From_HR=p0$HR,To_HR=p1$HR,Change_log=p1$Log_effect-p0$Log_effect)
}
write_report(do.call(rbind,changes),"PAM50_Grade_Effect_Changes.tsv")

both<-do.call(rbind,model_rows)
write_report(both[both$Cohort==mainP & both$Model%in%c("A","B","C","D"),],"SCANB2026_Model_ABCD_Results.tsv")
write_report(both,"Full_Model_Coefficients.tsv")
write_report(do.call(rbind,cov_rows),"Model_Covariance_Matrices.tsv")
write_report(do.call(rbind,diagrows),"Model_Diagnostics.tsv")
write_report(do.call(rbind,covariates),"Collinearity_Diagnostics.tsv")
write_report(if(length(init_fail))do.call(rbind,init_fail) else
    data.frame(Cohort=character(),Model=character(),Variance=character(),Status=character(),Note=character()),
    "Model_Failure_Log.tsv")
rr<-rbind(both[both$Term%in%c("ror10","lateROR","ncn10"),],NULL)
write_report(rr,"ROR_Association_Results.tsv")
write_report(rr_terms,"ROR_Time_Contrasts_Sensitivity.tsv")
sd <- do.call(rbind,contrasts)
write_report(sd,"Sensitivity_Analysis_Results.tsv")

# Use explicit copied rows and unique draw cluster IDs, shared between B and D.
RNGkind("Mersenne-Twister","Inversion","Rejection"); set.seed(20261214L)
units<-split(seq_len(nrow(x26)),match(x26$patient,unique(x26$patient)))
Bnum<-2000L
names_metric<-c("Early","Late","Interaction")
point<-function(m){
   beta<-coef(m)[grade_terms]
   unname(c(beta[1],sum(beta),beta[2]))
}
valB<-valD<-matrix(NA_real_,nrow=Bnum,ncol=3)
all_boot<-character(Bnum)
for(k in seq_len(Bnum)){
  take<-sample.int(length(units),length(units),replace=TRUE)
  b<-x26[unlist(units[take],use.names=FALSE),]
  b$patient<-rep(seq_along(take),lengths(units[take]))
  stopifnot(length(unique(b$patient))==3907L)
  fB<-settings(b,baseB,robust=TRUE,keep_model=FALSE)
  fD<-settings(b,baseD,robust=TRUE,keep_model=FALSE)
  if(!is.null(fB$fit) && !is.null(fD$fit)) {
    valB[k,]<-point(fB$fit);valD[k,]<-point(fD$fit)
  }
  all_boot[k]<-trimws(paste(fB$note,fD$note))
  if(k%%100L==0L){cat("Grade paired patient bootstrap",k,"of",Bnum,"\n");flush.console()}
}
delta<-valD-valB
names_draw<-function(m,prefix){colnames(m)<-paste0(prefix,"_",names_metric);m}
draws<-data.frame(Replicate=seq_len(Bnum),Status=ifelse(is.finite(delta[,1]),"complete","failed"),
  names_draw(valB,"B_log"),names_draw(valD,"D_log"),names_draw(delta,"Change_log"),Note=all_boot)
wr(draws,file.path(fs,"Grade_Bootstrap_Draws_No_ID.tsv"))
grade_summary<-lapply(seq_len(3),function(i){
  p0<-point(B$ro$fit)[i];p1<-point(D$ro$fit)[i]
  take<-is.finite(delta[,i]); qq<-function(q) if(any(take))quantile(q[take],c(.025,.975),type=7,names=FALSE) else c(NA,NA)
  v<-qq(delta[,i]);v0<-qq(valB[,i]);v1<-qq(valD[,i]); va<-qq(exp(valD[,i])-exp(valB[,i]))
  data.frame(Contrast=names_metric[i],N=3907,Seed=20261214,Requested=Bnum,Valid=sum(take),Failed=sum(!take),
      B_HR=exp(p0),D_HR=exp(p1),Change_log=p1-p0,Change_log_CI_low=v[1],Change_log_CI_high=v[2],
      D_over_B_HR=exp(p1-p0),D_over_B_CI_low=exp(v[1]),D_over_B_CI_high=exp(v[2]),Difference_HR=exp(p1)-exp(p0),
      Difference_HR_CI_low=va[1],Difference_HR_CI_high=va[2],
      B_boot_HR_low=exp(v0[1]),B_boot_HR_high=exp(v0[2]),D_boot_HR_low=exp(v1[1]),D_boot_HR_high=exp(v1[2]))
})
write_report(do.call(rbind,grade_summary),"Grade_Effect_Change_Bootstrap.tsv")
writeLines(c(capture.output(sessionInfo()),"Main model robust Wald; B/D matched cluster bootstrap RNG seed 20261214"),file.path(lp,"CORE_MODEL_SESSION.txt"))
cat("C1 primary and complete predefined model set finished.\n")

