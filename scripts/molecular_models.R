stopifnot(file.exists("logs/MOLECULAR_PREFIT_SHA256.tsv"))
library(survival)
options(stringsAsFactors=FALSE,digits=16)
r <- function(p) read.delim(p,check.names=FALSE)
wt <- function(d,p) write.table(d,p,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
old <- "../pilot_plus"
x <- r("data/raw/METABRIC_SELECTED_ENTREZ_LOG2.tsv.gz")
p <- r(file.path(old,"data/processed/METABRIC_PATIENT_INPUT.tsv"))
s <- r(file.path(old,"data/processed/METABRIC_START_STOP.tsv"))
link <- r(file.path(old,"data/processed/MOLECULAR_COVERAGE_PATIENTS.tsv"))
stopifnot(!anyDuplicated(x$patient),setequal(x$patient,link$Patient[link$Primary_mRNA_match==1]))
p$RNA <- p$patient %in% x$patient
wt(do.call(rbind,lapply(c(FALSE,TRUE),function(linked) {
  a <- p[p$RNA==linked,]
  data.frame(RNA_matched=linked,N=nrow(a),Complete_clinical=sum(a$complete_main),
             Grade3=sum(a$g3),Median_age=median(a$age),Median_size=median(a$size_mm,na.rm=TRUE),
             LN_positive=sum(a$nodes>0),Chemo_documented=sum(a$chemoDoc),
             Early_DR=sum(a$status==1 & a$follow<=1826.25),
             Late_DR=sum(a$status==1 & a$follow>1826.25 & a$follow<=3652.5),
             At_risk_after_5=sum(a$follow>1826.25))
})),"data/processed/METABRIC_RNA_SELECTION.tsv")
p <- p[p$RNA & p$complete_main,]
x <- x[match(p$patient,x$patient),]
gmt <- strsplit(readLines(file.path(old,"data/raw/MSIGDB_HALLMARK_2025_1_ENTREZ_SELECTED.gmt")),"\t",fixed=TRUE)
sets <- setNames(lapply(gmt,function(z)paste0("g",z[-(1:2)])),vapply(gmt,"[","",1))
names0 <- c("HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT","HALLMARK_ESTROGEN_RESPONSE_EARLY","HALLMARK_ESTROGEN_RESPONSE_LATE")
stopifnot(setequal(names0,names(sets)),identical(x$patient,p$patient))
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261209)
base <- Surv(start,stop,event)~g3+lateG3+age10+size10+nodes+chemoDoc
full <- update(base,.~.+score_z+lateScore)
results <- list()
qc <- list()
params <- list()
scores <- list()
boot_all <- list()
diagnostics <- list()
coef_all <- list()
v_all <- list()
included_intervals <- list()
program_p <- setNames(rep(NA_real_,4),names0)
B <- 2000L
for (program in names0) {
  ids <- sets[[program]]
  mat <- as.matrix(x[,ids,drop=FALSE])
  valid <- colMeans(is.finite(mat))
  centers <- colMeans(mat,na.rm=TRUE)
  scales <- apply(mat,2,sd,na.rm=TRUE)
  pass <- valid>=.95 & is.finite(scales) & scales>0
  params[[program]] <- data.frame(Program=program,Entrez=sub("^g","",ids),
                                  Finite_N=colSums(is.finite(mat)),Proportion=valid,
                                  Mean=centers,SD=scales,Used=pass)
  genes <- sum(pass)
  passp <- rep(FALSE,nrow(x))
  score <- rep(NA_real_,nrow(x))
  raw <- score
  raw_mean <- raw_sd <- NA_real_
  if(genes>=.8*length(ids)) {
    z <- sweep(sweep(mat[,pass,drop=FALSE],2,centers[pass]),2,scales[pass],"/")
    passp <- rowMeans(is.finite(z))>=.8
    raw[passp] <- rowMeans(z[passp,,drop=FALSE],na.rm=TRUE)
    raw_mean <- mean(raw[passp])
    raw_sd <- sd(raw[passp])
    if(is.finite(raw_sd)&&raw_sd>0) score[passp] <- (raw[passp]-raw_mean)/raw_sd
  }
  sc <- data.frame(Program=program,patient=x$patient,grade=p$grade,Score_raw=raw,Score_z=score,
                   Finite_members=rowSums(is.finite(mat[,pass,drop=FALSE])),Used=is.finite(score))
  scores[[program]] <- sc
  d <- s[s$patient%in%x$patient[is.finite(score)],]
  d$score_z <- score[match(d$patient,x$patient)]
  d$lateScore <- d$score_z*d$late
  early <- sum(d$event[d$late==0])
  late <- sum(d$event[d$late==1])
  sample_n <- length(unique(d$patient))
  q <- data.frame(Program=program,Candidate_patients=nrow(x),Original_genes=length(ids),Used_genes=genes,
                  Analytic_N=sample_n,Early_DR=early,Late_DR=late,Late_N=sum(d$late==1),
                  Score_raw_mean=raw_mean,Score_raw_SD=raw_sd,Status="eligible")
  if(early<50L||late<30L||any(table(factor(d$late[d$event==1],levels=0:1),factor(d$g3[d$event==1],levels=0:1))<1L)) {
    q$Status <- "not run: coverage or event threshold"
    qc[[program]] <- q
    next
  }
  a <- coxph(base,d,ties="efron",robust=FALSE,x=TRUE)
  b <- coxph(full,d,ties="efron",robust=FALSE,x=TRUE)
  if(anyNA(coef(a))||anyNA(coef(b))||any(!is.finite(coef(b)))) {
    q$Status <- "not estimable: rank or convergence"
    qc[[program]] <- q
    next
  }
  qc[[program]] <- q
  patient_idx <- split(seq_len(nrow(d)),d$patient)
  X0 <- as.matrix(a$x)
  X1 <- as.matrix(b$x)
  y <- Surv(d$start,d$stop,d$event)
  fitboot <- function(xx,yb,ix) {
    tryCatch(suppressWarnings(survival::agreg.fit(xx[ix,,drop=FALSE],yb,rep.int(0L,length(ix)),offset=NULL,
        init=NULL,control=coxph.control(),weights=NULL,method="efron",rownames=NULL)$coefficients),
        error=function(e)rep(NA_real_,ncol(xx)))
  }
  boots <- matrix(NA_real_,B,5,dimnames=list(NULL,c("Base_grade","Ext_grade","Delta_grade","Score_early","Score_interaction")))
  for (j in seq_len(B)) {
    ix <- unlist(patient_idx[sample.int(length(patient_idx),replace=TRUE)],use.names=FALSE)
    yy <- y[ix,]
    aa <- fitboot(X0,yy,ix)
    bb <- fitboot(X1,yy,ix)
    boots[j,] <- c(aa[2],bb[2],bb[2]-aa[2],bb[7],bb[8])
  }
  boot_all[[program]] <- data.frame(Program=program,Draw=seq_len(B),boots)
  cv <- vcov(b)
  cc <- coef(b)
  add <- function(key,beta,se,boot=NULL,pv=NA) {
    hw <- if(is.finite(se)) qnorm(.975)*se else NA_real_
    boot <- boot[is.finite(boot)]
    bci <- if(length(boot)>0) quantile(boot,c(.025,.975),names=FALSE,type=7) else c(NA,NA)
    data.frame(Program=program,Role=if(program==names0[1])"Primary exploratory" else "Secondary exploratory",
             Estimand=key,N=sample_n,Early_DR=early,Late_DR=late,Log_estimate=beta,
             SE=se,Exp_estimate=exp(beta),Wald_CI_low=exp(beta-hw),Wald_CI_high=exp(beta+hw),P=pv,
             Bootstrap_log_low=bci[1],Bootstrap_log_high=bci[2],Bootstrap_valid=length(boot),Status="estimated")
  }
  get <- function(model,term,other=NULL) {
    co <- coef(model)
    v <- vcov(model)
    if(is.null(other)) c(co[[term]],sqrt(v[term,term]))
    else c(co[[term]]+co[[other]],sqrt(v[term,term]+v[other,other]+2*v[term,other]))
  }
  ea <- get(b,"score_z")
  la <- get(b,"score_z","lateScore")
  it <- get(b,"lateScore")
  gr0 <- get(a,"lateG3")
  gr1 <- get(b,"lateG3")
  p_self <- 2*pnorm(-abs(it[1]/it[2]))
  program_p[program] <- p_self
  results[[program]] <- rbind(
     add("Program early HR",ea[1],ea[2],boots[,"Score_early"],2*pnorm(-abs(ea[1]/ea[2]))),
     add("Program late HR",la[1],la[2],boots[,"Score_early"]+boots[,"Score_interaction"],2*pnorm(-abs(la[1]/la[2]))),
     add("Program late/early HR ratio",it[1],it[2],boots[,"Score_interaction"],p_self),
     add("Grade late/early ratio, clinical model",gr0[1],gr0[2],boots[,"Base_grade"]),
     add("Grade late/early ratio, extended model",gr1[1],gr1[2],boots[,"Ext_grade"]),
     add("Change in grade interaction, log scale",gr1[1]-gr0[1],NA_real_,boots[,"Delta_grade"]))
  v_all[[program]] <- data.frame(Program=program,Term=rownames(cv),cv,check.names=FALSE)
  coef_all[[program]] <- data.frame(Program=program,Term=names(cc),Beta=cc,SE=sqrt(diag(cv)))
  included_intervals[[program]] <- data.frame(Program=program,d)
  pr <- sc[sc$Used,]
  diagnostics[[program]] <- data.frame(Program=program,N=nrow(pr),
           Spearman_grade=cor(pr$grade,pr$Score_z,method="spearman"),
           Spearman_grade3=cor(pr$grade==3,pr$Score_z,method="spearman"),
           Grade12_mean=mean(pr$Score_z[pr$grade!=3]),Grade3_mean=mean(pr$Score_z[pr$grade==3]),
           Information_condition_number=kappa(cv,exact=TRUE),Bootstrap_nonfinite=sum(!is.finite(boots[,"Delta_grade"])),
           Clinical_loglik=a$loglik[2],Extended_loglik=b$loglik[2],Extended_iter=b$iter)
}
wt(do.call(rbind,qc),"MOLECULAR_DATA_QC.tsv")
wt(do.call(rbind,params),"data/processed/METABRIC_PROGRAM_GENE_PARAMETERS.tsv")
wt(do.call(rbind,scores),"data/processed/METABRIC_PATIENT_PROGRAM_SCORES.tsv")
if(length(results)) {
  res <- do.call(rbind,results)
  adj <- p.adjust(program_p[names0[-1]],method="BH",n=3L)
  res$BH_secondary_interaction <- ifelse(res$Estimand=="Program late/early HR ratio",adj[res$Program],NA_real_)
  wt(res,"MOLECULAR_DISCOVERY_RESULTS.tsv")
  wt(do.call(rbind,diagnostics),"MOLECULAR_MODEL_DIAGNOSTICS.tsv")
  wt(do.call(rbind,coef_all),"data/processed/MOLECULAR_COEFFICIENTS.tsv")
  wt(do.call(rbind,v_all),"data/processed/MOLECULAR_COVARIANCE.tsv")
  wt(do.call(rbind,included_intervals),"data/processed/MOLECULAR_START_STOP.tsv")
  o <- gzfile("data/processed/MOLECULAR_BOOTSTRAP_DRAWS.tsv.gz","wt")
  write.table(do.call(rbind,boot_all),o,sep="\t",quote=FALSE,row.names=FALSE,na="")
  close(o)
  print(res[res$Estimand=="Program late/early HR ratio",c("Program","N","Exp_estimate","Wald_CI_low","Wald_CI_high","P","BH_secondary_interaction")])
}

