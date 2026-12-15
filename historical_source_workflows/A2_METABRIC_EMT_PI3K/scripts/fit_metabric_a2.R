args<-commandArgs(trailingOnly=TRUE)
a<-if(length(args))args[1] else "gate_a2"
rp<-file.path(a,"reports"); pv<-file.path(a,"private"); lp<-file.path(a,"logs"); fs<-file.path(a,"figure_source")
if(!file.exists(file.path(lp,"A2_QC_COMPLETE.json")))stop("QC and statistical lock required")
library(survival)
options(digits=16,warn=1)
wr<-function(x,f)write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE,na="",fileEncoding="UTF-8")
read<-function(f)read.delim(f,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))
d<-read(file.path(pv,"METABRIC_Start_Stop_A2_Private.tsv"))
ref<-read("../07_BRCA_Clinical_Outcome_Discovery/results/pilot_plus/PRIMARY_TIME_VARYING_COX_RESULTS.tsv")
f0<-Surv(start,stop,event)~g3+lateG3+age10+size10+nodes+chemoDoc
ff<-update(f0,.~.+score+lateScore)
nread<-function(x)c(N=length(unique(x$patient)),Early_at_risk=sum(x$late==0),Late_at_risk=sum(x$late==1),
 Early_DR=sum(x$event[x$late==0]),Late_DR=sum(x$event[x$late==1]),
 Observed_beyond_10=length(unique(x$patient[x$follow>3652.5])))
settings<-function(x,f=ff,robust=FALSE,keep_model=TRUE){
 notes<-character()
 val<-tryCatch(withCallingHandlers({
  if(robust)coxph(f,x,cluster=patient,robust=TRUE,ties="efron",x=keep_model,model=keep_model,singular.ok=FALSE)
  else coxph(f,x,robust=FALSE,ties="efron",x=keep_model,model=keep_model,singular.ok=FALSE)
 },warning=function(w){notes<<-c(notes,conditionMessage(w));invokeRestart("muffleWarning")}),
 error=function(e)e)
 if(inherits(val,"error"))return(list(fit=NULL,status="not estimable",note=conditionMessage(val)))
 if(any(!is.finite(coef(val)))||any(!is.finite(vcov(val)))||any(diag(vcov(val))<=0)||
    any(grepl("converg|infinite|singular",notes,ignore.case=TRUE)))
 return(list(fit=NULL,status="not estimable",note=paste(c("Nonfinite/singular or convergence warning",notes),collapse="; ")))
 list(fit=val,status=if(length(notes))"warning" else "estimated",note=paste(notes,collapse="; "))
}
cfit<-function(f,x,...){
 z<-settings(x,f,...)
 if(is.null(z$fit))stop(z$note)
 z$fit
}

contr<-function(m,terms,d,label,program,var_type="model",test_inter=NA_real_,score_stat=NA_real_,
                LRT=NA_real_,note="",status="estimated"){
 cc<-matrix(c(1,0,1,1,0,1),nrow=3,byrow=TRUE)
 b<-drop(cc%*%coef(m)[terms])
 se<-sqrt(diag(cc%*%vcov(m)[terms,terms,drop=FALSE]%*%t(cc)))
 h<-qnorm(.975)*se
 da<-as.list(nread(d))
 data.frame(Program=program,Model=label,Variance=var_type,Contrast=c("Early (0-5 y)","Late (5-10 y)","Late/early interaction"),
 da,Log_effect=b,SE=se,Log_CI_halfwidth=h,HR=exp(b),CI_low=exp(b-h),CI_high=exp(b+h),Wald_P=2*pnorm(-abs(b/se)),
 Score_P=c(NA,NA,test_inter),Score_Chi_square=c(NA,NA,score_stat),LRT_P=c(NA,NA,LRT),
 Loglik=as.numeric(logLik(m)),Status=status,Note=note,check.names=FALSE)
}

# Hand-coded Efron effective score separately confirms the coxph score at the restricted maximum.
efficient<-function(df,b){
 x<-as.matrix(df[,c("g3","lateG3","age10","size10","nodes","chemoDoc","score","lateScore")])
 t0<-aeqSurv(Surv(df$start,df$stop,df$event));df$start<-t0[,1L];df$stop<-t0[,2L]
 n<-ncol(x);U<-numeric(n);I<-matrix(0,n,n)
 eta<-drop(x%*%c(b,0));w<-exp(eta-max(eta))
 for(t in sort(unique(df$stop[df$event==1]))){
  i<-df$start<t & df$stop>=t;j<-df$event==1 & df$stop==t
  rx<-x[i,,drop=FALSE];dx<-x[j,,drop=FALSE];rw<-w[i];dw<-w[j]
  R0<-sum(rw);D0<-sum(dw);R1<-colSums(rx*rw);D1<-colSums(dx*dw)
  R2<-crossprod(rx,rx*rw);D2<-crossprod(dx,dx*dw);k<-sum(j)
  U<-U+colSums(dx)
  for(jj in seq_len(k)-1L){
   frac<-jj/k;den<-R0-frac*D0;mu<-(R1-frac*D1)/den
   U<-U-mu;I<-I+(R2-frac*D2)/den-tcrossprod(mu)
  }
 }
 ix<-seq_len(n-1)
 nn<-solve(I[ix,ix,drop=FALSE],cbind(U[ix],I[ix,n]))
 u<-unname(U[n]-sum(I[n,ix]*nn[,1]));info<-unname(I[n,n]-sum(I[n,ix]*nn[,2]))
 if(!is.finite(info)||info<=0)stop("Nonpositive interaction efficient information")
 z<-u/sqrt(info)
 c(chi=z*z,U=u,I=info,nuisance_U_max=max(abs(U[ix])))
}
diagrows<-list()
adddiag<-function(program,model,check,term,value,p=NA_real_,df=NA_real_,status="ok",note=""){
 diagrows[[length(diagrows)+1]]<<-data.frame(Program=program,Model=model,Check=check,Term=term,Value=as.numeric(value),
 P=as.numeric(p),DF=as.numeric(df),Status=status,Note=note)
}
ph<-function(m,program,label){
 z<-tryCatch(cox.zph(m,transform="km")$table,error=function(e)e)
 if(inherits(z,"error")){
  adddiag(program,label,"Schoenfeld KM","Model",NA,status="not estimable",note=conditionMessage(z));return(invisible())
 }
 for(k in seq_len(nrow(z)))adddiag(program,label,"Schoenfeld KM",rownames(z)[k],z[k,1],z[k,3],z[k,2])
}
covs<-list()
savcov<-function(m,p,n,type){
 mat<-vcov(m)
 out<-as.data.frame(as.table(mat))
 names(out)<-c("Row_term","Column_term","Covariance")
 covs[[length(covs)+1]]<<-cbind(data.frame(Program=p,Model=n,Variance=type),out)
}
indexfit<-d[d$late==0,]
stopifnot(length(unique(d$patient))==786)
df<-d[is.finite(d$EMT)&is.finite(d$PI3K),]
stopifnot(all(nread(df)[c(1,3,4,5)]==c(561,431,71,43)))
m786<-cfit(f0,d);m0<-cfit(f0,df);m0cluster<-cfit(f0,df,robust=TRUE)
q786<-contr(m786,c("g3","lateG3"),d,"Model 0 (786 clinical complete)","Grade")
q0<-contr(m0,c("g3","lateG3"),df,"Model 0 (561 RNA matched)","Grade")
q0rob<-contr(m0cluster,c("g3","lateG3"),df,"Model 0 (561 RNA matched)","Grade","patient-cluster")
rp0<-ref[ref$Model=="Adjusted primary",]
stopifnot(nrow(rp0)==3L,max(abs(rp0$HR-q786$HR))<1e-10,max(abs(rp0$P_two_sided-q786$Wald_P))<1e-10)
wr(rbind(q786,q0,q0rob),file.path(rp,"METABRIC_Clinical_Model_Comparison.tsv"))
savcov(m786,"Grade","Clinical 786","model");savcov(m0,"Grade","Model 0 (561)","model");savcov(m0cluster,"Grade","Model 0 (561)","patient-cluster")
ph(m0,"Grade","Model 0 (561)")
output<-list();sout<-list();gradecomp<-list();infl<-list();distributions<-list()
base_dfb<-list()
sensitivity<-function(ds,fo,label,nm,rob=FALSE){
 fit<-settings(ds,fo,robust=rob)
 if(is.null(fit$fit)){
    return(data.frame(Program=nm,Model=label,Variance=if(rob)"patient-cluster" else "model",Contrast="Late/early interaction",
        as.list(nread(ds)),Log_effect=NA,SE=NA,Log_CI_halfwidth=NA,HR=NA,CI_low=NA,CI_high=NA,Wald_P=NA,
        Score_P=NA,Score_Chi_square=NA,LRT_P=NA,Loglik=NA,Status=fit$status,Note=fit$note,check.names=FALSE))
 }
 s<-contr(fit$fit,c("score","lateScore"),ds,label,nm,if(rob)"patient-cluster" else "model",note=fit$note,status=fit$status)
 s[3,]
}
for(nm in c("EMT","PI3K")){
 x<-df;x$score<-x[[nm]];x$lateScore<-x$score*x$late
 m<-cfit(ff,x);mr<-cfit(ff,x,robust=TRUE)
 missingterm<-update(ff,.~.-lateScore);zfit<-cfit(missingterm,x)
 s0<-coxph(ff,x,init=c(coef(zfit),0),control=coxph.control(iter.max=0),ties="efron",robust=FALSE)
 ind<-efficient(x,coef(zfit))
 diff<-abs(ind["chi"]-s0$score)
 stopifnot(diff<1e-6)
 sp<-pchisq(s0$score,1,lower.tail=FALSE);lrt<-pchisq(2*(as.numeric(logLik(m))-as.numeric(logLik(zfit))),1,lower.tail=FALSE)
 s1<-contr(m,c("score","lateScore"),x,"Adjusted Model 1",nm,"model",sp,s0$score,lrt)
 sr<-contr(mr,c("score","lateScore"),x,"Adjusted Model 1",nm,"patient-cluster")
 out<-rbind(s1,sr);output[[nm]]<-out
 name<-if(nm=="EMT")"EMT_Primary_Model_Results.tsv" else "PI3K_Secondary_Model_Results.tsv"
 wr(out,file.path(rp,name))
 savcov(m,nm,"Model 1","model");savcov(mr,nm,"Model 1","patient-cluster")
 cat(nm," n=",nread(x)[1]," chi-square=",s0$score," P=",sp,"\n")
 vh<-vcov(m); vc<-cov2cor(vh)
 eig<-eigen(vc,symmetric=TRUE,only.values=TRUE)$values
 info_k<-max(eig)/min(eig)
 cond_x<-cor(m$x)
 vmax<-max(diag(solve(cond_x)))
 adddiag(nm,"Model 1","Information","Interaction efficient information",ind["I"])
 adddiag(nm,"Model 1","Independent score check","Abs coxph minus independent chi-square",diff)
 adddiag(nm,"Model 1","Reference score","Independent chi-square",ind["chi"])
 adddiag(nm,"Model 1","Reference score","Nuisance gradient maximum",ind["nuisance_U_max"])
 adddiag(nm,"Model 1","Fit","Iterations",m$iter)
 adddiag(nm,"Model 1","Fit","Log partial likelihood",logLik(m))
 adddiag(nm,"Model 1","Fit","Standardized information condition number",info_k,
   status=if(info_k>1e8||min(eig)<=0)"flagged" else "ok")
 adddiag(nm,"Model 1","Fit","Minimum correlation-matrix eigenvalue",min(eig))
 adddiag(nm,"Model 1","Collinearity","Maximum off-diagonal predictor correlation",max(abs(cond_x-diag(ncol(cond_x)))))
 adddiag(nm,"Model 1","Collinearity","Maximum VIF across interval design",vmax)
 ph(m,nm,"Piecewise")
 for(late in 0:1){
  zz<-x[x$late==late,]
  z<-settings(zz,Surv(start,stop,event)~g3+age10+size10+nodes+chemoDoc+score)
  if(is.null(z$fit))adddiag(nm,paste0("Within window ",late),"Schoenfeld KM","Model",NA,status=z$status,note=z$note)
  else ph(z$fit,nm,paste0("Within window ",late))
 }
 dx<-residuals(m,type="dfbeta",collapse=x$patient)
 ds<-residuals(m,type="dfbetas",collapse=x$patient)
 colnames(dx)<-colnames(ds)<-names(coef(m))
 px<-subset(x,late==0)
 ix<-match(px$patient,rownames(ds));stopifnot(!anyNA(ix),length(ix)==561L)
 val<-ds[ix,"lateScore"]; vbeta<-dx[ix,"lateScore"]
 threshold<-2/sqrt(nrow(px))
 top<-px$patient[which.max(abs(val))]
 ag<-sum(abs(val)>threshold);extra<-sum(abs(px$score)>3)
 adddiag(nm,"Model 1","Influence","Max absolute DFBETA on interaction",max(abs(vbeta)))
 adddiag(nm,"Model 1","Influence","Max absolute scaled DFBETAS on interaction",max(abs(val)))
 adddiag(nm,"Model 1","Influence","Above 2/sqrt(n) DFBETAS",ag,note=paste0("Threshold ",format(threshold,digits=8)))
 adddiag(nm,"Model 1","Influence","Program Z absolute value above 3",extra)
 wr(data.frame(patient=px$patient,dfbeta=vbeta,dfbetas=val,extreme=abs(px$score)>3),file.path(pv,paste0(nm,"_Influence_Private.tsv")))
 hh<-hist(val,breaks=seq(-ceiling(100*max(abs(val)))/100-.01,ceiling(100*max(abs(val)))/100+.01,length.out=29),plot=FALSE)
 infl[[nm]]<-data.frame(Program=nm,Left=head(hh$breaks,-1),Right=tail(hh$breaks,-1),Count=hh$counts,Flag_threshold=threshold)
 for(gg in c("Overall","Grade 1-2","Grade 3")){
    dat<-px$score[if(gg=="Overall") rep(TRUE,nrow(px)) else if (gg=="Grade 1-2") px$g3==0 else px$g3==1]
    h<-hist(dat,breaks=seq(-ceiling(max(abs(px$score)))-0.001,ceiling(max(abs(px$score)))+0.001,length.out=33),plot=FALSE)
    qq<-quantile(dat,c(.25,.5,.75))
    distributions[[length(distributions)+1]]<-data.frame(Program=nm,Group=gg,N=length(dat),Left=head(h$breaks,-1),Right=tail(h$breaks,-1),
        Count=h$counts,Mean=mean(dat),SD=sd(dat),Q1=qq[1],Median=qq[2],Q3=qq[3],check.names=FALSE)
 }
 px$Cellularity<-factor(px$Cellularity,levels=c("low","moderate","high"))
 ctest<-sum(!is.na(px$Cellularity))
 adddiag(nm,"Descriptive, no outcome","Cellularity","Number with known pathology cellularity",ctest)
 for(category in c("low","moderate","high")){
     vv<-px$score[!is.na(px$Cellularity)&px$Cellularity==category]
     adddiag(nm,"Descriptive, no outcome","Cellularity",paste0(category," mean Z"),mean(vv),note=paste0("N=",length(vv)))
 }
 sb<-update(ff,.~.-age10-nodes-chemoDoc+ageBand10+lnPos)
 ks<-list(
    rbind(s1[3,],sr[3,]),
    sensitivity(x,update(ff,.~.+strata(cohort)),"Hospital-stratified",nm),
    sensitivity(x,sb,"Common clinical bridge",nm),
    sensitivity(x,update(ff,.~.+age10:late+size10:late+nodes:late+chemoDoc:late),"Clinical covariates with late terms",nm),
    sensitivity(x[x$patient!=top,],ff,"Omit highest interaction influence",nm),
    sensitivity(x[abs(x$score)<=3,],ff,"Exclude abs(Z) > 3",nm))
 for(hosp in sort(unique(x$cohort)))ks[[length(ks)+1]]<-sensitivity(x[x$cohort!=hosp,],ff,paste("Omit hospital",hosp),nm)
 cc<-x[x$Cellularity%in%c("low","moderate","high"),];cc$Cellularity<-factor(cc$Cellularity,levels=c("low","moderate","high"))
 ks[[length(ks)+1]]<-sensitivity(cc,ff,"Cellularity known, same subset",nm)
 ks[[length(ks)+1]]<-sensitivity(cc,update(ff,.~.+Cellularity),"Cellularity adjusted",nm)
 pa<-x[x$Pam50%in%c("LumA","LumB"),];pa$Pam50<-factor(pa$Pam50,levels=c("LumA","LumB"))
 ks[[length(ks)+1]]<-sensitivity(pa,update(ff,.~.+Pam50),"PAM50 LumA/B adjusted",nm)
 sout[[nm]]<-do.call(rbind,ks)
 g1<-contr(m,c("g3","lateG3"),x,"Model 1 (561 RNA matched)",nm)
 ll_diff<-2*(as.numeric(logLik(m))-as.numeric(logLik(m0)))
 g0<-q0
 gradecomp[[nm]]<-data.frame(Program=nm,Contrast=g0$Contrast,N=561,Early_DR=71,Late_DR=43,
    Model0_HR=g0$HR,Model0_CI_low=g0$CI_low,Model0_CI_high=g0$CI_high,Model0_Wald_P=g0$Wald_P,
    Model1_HR=g1$HR,Model1_CI_low=g1$CI_low,Model1_CI_high=g1$CI_high,Model1_Wald_P=g1$Wald_P,
    Change_log_effect=g1$Log_effect-g0$Log_effect,HR_ratio_Model1_over_Model0=exp(g1$Log_effect-g0$Log_effect),
    Model0_loglik=as.numeric(logLik(m0)),Model1_loglik=as.numeric(logLik(m)),Added_joint_LRT=ll_diff,Added_joint_df=2,
    Added_joint_p=pchisq(ll_diff,2,lower.tail=FALSE))
}

wr(do.call(rbind,covs),file.path(rp,"Model_Covariance_Matrices.tsv"))
wr(do.call(rbind,diagrows),file.path(rp,"Model_Diagnostics.tsv"))
wr(do.call(rbind,sout),file.path(rp,"Sensitivity_Analysis_Results.tsv"))
wr(do.call(rbind,distributions),file.path(fs,"Program_Score_Distribution.tsv"))
wr(do.call(rbind,infl),file.path(fs,"Interaction_Influence_Histogram.tsv"))
all_out<-do.call(rbind,output)
wr(all_out[all_out$Contrast=="Late/early interaction",],file.path(rp,"Time_Interaction_Results.tsv"))
wr(do.call(rbind,gradecomp),file.path(rp,"Grade_Effect_Attenuation.tsv"))

# Freeze same patient draws across all three nested models. All patient identifiers stay private.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261214L)
unit<-split(seq_len(nrow(df)),match(df$patient,unique(df$patient)))
B<-2000L; boots<-list()
bootvals<-function(obj,terms){
 b<-coef(obj)[terms]
 unname(c(b[1],sum(b),b[2]))
}
for(i in seq_len(B)){
 sampled<-sample.int(length(unit),length(unit),replace=TRUE)
 bdata<-df[unlist(unit[sampled],use.names=FALSE),]
 z0<-settings(bdata,f0,keep_model=FALSE)
 for(nm in c("EMT","PI3K")){
    bdata$score<-bdata[[nm]]
    bdata$lateScore<-bdata$score*bdata$late
    z1<-settings(bdata,ff,keep_model=FALSE)
    if(is.null(z0$fit)||is.null(z1$fit)){
       vals<-rep(NA_real_,9L);st<-"failed";notes<-paste(z0$note,z1$note)
    } else {
       bl<-bootvals(z0$fit,c("g3","lateG3")); ex<-bootvals(z1$fit,c("g3","lateG3"))
       vals<-c(bootvals(z1$fit,c("score","lateScore")),bl,ex-bl);st<-"complete";notes<-paste(z0$note,z1$note)
    }
    boots[[length(boots)+1]]<-data.frame(Replicate=i,Program=nm,Status=st,
       Score_early=vals[1],Score_late=vals[2],Score_interaction=vals[3],
       Grade_base_early=vals[4],Grade_base_late=vals[5],Grade_base_interaction=vals[6],
       Grade_change_early=vals[7],Grade_change_late=vals[8],Grade_change_interaction=vals[9],
       Early_DR=sum(bdata$event[bdata$late==0]),Late_DR=sum(bdata$event[bdata$late==1]),Note=trimws(notes))
 }
 if(i%%250==0)cat("Bootstrap completed:",i,"of",B,"\n")
}
draws<-do.call(rbind,boots)
wr(draws,file.path(fs,"Patient_Bootstrap_Replicates_No_ID.tsv"))
sumrows<-list()
for(nm in c("EMT","PI3K")){
 q<-draws[draws$Program==nm,]
 for(n in names(q)[4:12]){
    zz<-q[[n]][is.finite(q[[n]])]
    ci<-quantile(zz,c(.025,.5,.975),na.rm=TRUE,type=7)
    sumrows[[length(sumrows)+1]]<-data.frame(Program=nm,Metric=n,Seed=20261214L,Target=B,Valid=length(zz),Failed=B-length(zz),
       Failure_rate=(B-length(zz))/B,Log_CI_low=ci[1],Log_median=ci[2],Log_CI_high=ci[3],Exp_CI_low=exp(ci[1]),Exp_CI_high=exp(ci[3]))
 }
}
sumout<-do.call(rbind,sumrows)
wr(sumout,file.path(rp,"Bootstrap_Results.tsv"))
grade<-do.call(rbind,gradecomp)
gb<-sumout[grepl("^Grade_change",sumout$Metric),]
stopifnot(identical(as.character(grade$Program),as.character(gb$Program)))
grade$Change_log_boot_low<-gb$Log_CI_low;grade$Change_log_boot_high<-gb$Log_CI_high;grade$Bootstrap_valid<-gb$Valid
wr(grade,file.path(rp,"Grade_Effect_Attenuation.tsv"))
file.copy("../07_BRCA_Clinical_Outcome_Discovery/results/gate_d/MOLECULAR_DISCOVERY_RESULTS.tsv",file.path(rp,"Legacy_Program_Results.tsv"),overwrite=TRUE)
writeLines(c(capture.output(sessionInfo()),"Seed=20261214; replicates=2000; no external expression-outcome model"),file.path(lp,"R_MODEL_SESSION.txt"))
cat("All output tables written; METABRIC 561 RNA subjects only in molecular models.\n")
