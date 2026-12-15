wr<-function(x,f)write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE,na="",fileEncoding="UTF-8")
read<-function(f)read.delim(f,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))
nread<-function(x)c(N=sum(x$late==0),Early_at_risk=sum(x$late==0),Late_at_risk=sum(x$late==1),
 Early_DR=sum(x$event[x$late==0]),Late_DR=sum(x$event[x$late==1]),
 Observed_beyond_10=sum(x$late==0 & x$follow>3652.5))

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
