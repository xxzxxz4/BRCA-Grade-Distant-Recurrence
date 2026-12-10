options(stringsAsFactors=FALSE,digits=16)
rd <- function(p)read.delim(p,check.names=FALSE,encoding="UTF-8")
wt <- function(x,p)write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
D <- "../gate_d"; M <- "../pilot_plus"
fig <- "figures"
supp <- file.path(fig,"Supplementary_Figures")
dir.create(supp,showWarnings=FALSE,recursive=TRUE)
met <- "#255D8A"; scan <- "#754F83"
low <- "#087E8B"; high <- "#BC5029"; ink <- "#20313B"; muted <- "#50626E"; grid <- "#DFE8ED"
co_col <- c(METABRIC=met,"SCAN-B"=scan)
gr_col <- c("Grades 1-2"=low,"Grade 3"=high)
axis_lwd <- .7
flowM <- rd(file.path(M,"PATIENT_INCLUSION_FLOW.tsv"))
flowS <- rd(file.path(D,"SCANB_PATIENT_INCLUSION_FLOW.tsv"))
baseline <- rd("tables/Table_1.tsv")
cx <- rd(file.path(D,"HARMONIZED_CROSS_COHORT_RESULTS.tsv"))
sensM <- transform(rd(file.path(M,"SENSITIVITY_ANALYSIS.tsv")),Cohort="METABRIC")
sensS <- rd(file.path(D,"SCANB_SENSITIVITY_ANALYSIS.tsv"))
cif <- rbind(transform(rd(file.path(M,"COMPETING_RISK_RESULTS.tsv")),Cohort="METABRIC"),
             transform(rd(file.path(D,"SCANB_COMPETING_RISK_RESULTS.tsv")),Cohort="SCAN-B"))
cb <- rd("figures/CIF_POINTWISE_CURVES.tsv")
rk <- rd("figures/CIF_RISK_TABLE.tsv")
qcr <- rd(file.path(D,"MOLECULAR_DATA_QC.tsv"))
scores <- rd(file.path(D,"data/processed/METABRIC_PATIENT_PROGRAM_SCORES.tsv"))
rna <- rd(file.path(D,"data/processed/METABRIC_RNA_SELECTION.tsv"))
mole <- rd(file.path(D,"MOLECULAR_DISCOVERY_RESULTS.tsv"))
dm <- rd(file.path(M,"MODEL_DIAGNOSTICS.tsv"))
ds <- rd(file.path(D,"SCANB_MODEL_DIAGNOSTICS.tsv"))
programs <- qcr$Program
plabs <- c("E2F targets","G2/M checkpoint","Estrogen response (early)","Estrogen response (late)")
labp <- setNames(plabs,programs)
geom <- list()
geom_key <- ""
letter <- function(key,txt) {
  title(txt,adj=0,line=1.08,cex.main=.95,col.main=ink)
  mtext(key,side=3,line=1.08,at=par("usr")[1],adj=0,font=2,cex=.92,col=ink)
}
start_panel <- function(key,txt) {
  f <- par("fig"); p <- par("plt")
  geom[[length(geom)+1L]] <<- data.frame(Figure=geom_key,Panel=key,Left=f[1]+diff(f[1:2])*p[1],
      Right=f[1]+diff(f[1:2])*p[2],Bottom=f[3]+diff(f[3:4])*p[3],Top=f[3]+diff(f[3:4])*p[4])
  title(paste(tolower(key),txt),adj=0,line=1.05,cex.main=.91,col.main=ink)
}
emit <- function(out,w,h,f) {
  for (ext in c("pdf","eps","svg","tiff","png")) {
    p <- paste0(out,".",ext)
    switch(ext,pdf=cairo_pdf(p,width=w,height=h,family="Arial",bg="white"),
      eps=cairo_ps(p,width=w,height=h,family="Arial",onefile=FALSE,bg="white",fallback_resolution=600),
      svg=svg(p,width=w,height=h,family="Arial",bg="white"),
      tiff=tiff(p,width=w,height=h,units="in",res=600,type="cairo",compression="lzw",bg="white"),
      png=png(p,width=w,height=h,units="in",res=350,type="cairo",bg="white"))
    dev.control(displaylist="enable")
    par(family="Arial",bg="white",col=ink,fg=ink,col.axis=ink,col.lab=ink,las=1,cex=.9,mgp=c(1.9,.49,0),tcl=-.18)
    geom <<- list();geom_key <<- basename(out)
    f()
    if(ext=="pdf") {
      saveRDS(recordPlot(),paste0(out,".rds"))
      if(length(geom)) wt(do.call(rbind,geom),paste0(out,"__layout.tsv"))
    }
    dev.off()
  }
}
src <- function(path,x)wt(x,file.path(fig,path))
rowplot <- function() {
  plot.new()
  plot.window(xlim=c(0,1),ylim=c(0,1))
}
flow_panel <- function(x,details,key,head,col) {
  rowplot();start_panel(key,head)
  n <- length(details)
  y <- seq(.88,.08,length.out=n)
  for (i in seq_len(n)) {
    if(i%%2==1)rect(0,y[i]-.039,1,y[i]+.039,border=NA,col="#F0F5F7")
    text(.014,y[i],details[i],adj=c(0,.5),cex=.77)
    text(.98,y[i],format(x[i],big.mark=","),adj=c(1,.5),font=2,col=col,cex=.8)
  }
}
src("F1_METABRIC_FLOW.tsv",flowM);src("F1_SCANB_FLOW.tsv",flowS);invisible(file.copy("tables/Table_1.tsv",file.path(fig,"F1_BASELINE.tsv"),overwrite=TRUE))
steps <- function(x, labels, key, heading, color) {
  rowplot();start_panel(key,heading)
  y <- seq(.85,.13,length.out=length(labels))
  for(i in seq_along(y)) {
    if(i<length(y)) arrows(.49,y[i]-.065,.49,y[i+1]+.067,length=.047,col=muted,lwd=.8)
    rect(.04,y[i]-.062,.96,y[i]+.062,col=if(i==length(y)) "#DCECF1" else "#F3F6F8",border=NA)
    text(.075,y[i],labels[i],adj=0,cex=.72)
    text(.92,y[i],format(x[i],big.mark=","),adj=1,col=color,font=2,cex=.80)
  }
}
emit(file.path(fig,"Fig1"),174/25.4,6.05,function() {
  par(mfrow=c(2,2),mar=c(.33,.55,2.3,.42),oma=c(.2,.35,.35,.3))
  steps(flowM$N[c(1,3,5,7,8)],c("Rueda S5, unique patients","ER+, tamoxifen recorded","I-III, known grade","Valid recurrence history","Primary Cox model"),"A","METABRIC selection",met)
  steps(flowS$N[c(1,2,4,7,11)],c("Workbook assay records","Author follow-up cohort","Invasive, diagnosis anchor","ER+, endocrine groups, grade","Primary Cox model"),"B","SCAN-B selection",scan)
  rowplot();start_panel("C","Time windows and contrast")
  segments(.11,.69,.89,.69,lwd=1.1,col=muted)
  points(c(.11,.5,.89),rep(.69,3),pch=19,cex=.78)
  text(c(.11,.5,.89),.79,c("Time zero","Year 5","Year 10"),cex=.75)
  text(c(.31,.69),.59,c("Early HR","Late HR"),font=2,cex=.84)
  text(.5,.38,"Histological grade 3 versus grades 1-2",cex=.72)
  text(.5,.26,"Primary contrast = late HR / early HR",font=2,cex=.76)
  text(.5,.13,"METABRIC: source initial-disease baseline",col=met,cex=.67)
  text(.5,.047,"SCAN-B: registry diagnosis",col=scan,cex=.67)
  rowplot();start_panel("D","Cohort composition")
  val <- function(key) {
    x <- baseline[baseline$Characteristic==key,c("METABRIC","SCAN-B")]
    as.numeric(sub(".*[(]([0-9.]+)%[)].*","\\1",unlist(x)))
  }
  for(i in 1:2) {
    vals <- val(c("Histological grade 3","Node-positive")[i])
    top <- .82-(i-1)*.38
    text(.055,top,c("Grade 3","Node-positive")[i],adj=0,cex=.79,font=2)
    for(j in 1:2) {
      y <- top-.095*j
      rect(.39,y-.023,.39+vals[j]*.0072,y+.023,col=co_col[j],border=NA)
      text(.05,y,names(co_col)[j],adj=0,col=co_col[j],cex=.69)
      text(.415+vals[j]*.0072,y,paste0(vals[j],"%"),adj=0,cex=.74)
    }
  }
})
pct <- function(x)paste0(round(100*x),"%")
cif_panel <- function(co,key) {
  par(mar=c(4.65,3.3,2.3,1.0))
  plot(NA,xlim=c(0,10),ylim=c(0,.34),xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="Cumulative incidence")
  h <- seq(0,.30,.10)
  abline(h=h,col=grid);abline(v=5,col=muted,lty=3)
  axis(2,at=h,labels=pct(h),cex.axis=.76,lwd=axis_lwd);axis(1,at=seq(0,10,2.5),cex.axis=.73,lwd=axis_lwd)
  box(bty="l",lwd=axis_lwd)
  start_panel(key,co)
  for (g in names(gr_col)) {
    z <- cb[cb$Cohort==co&cb$Group==g,]
    t <- z$Day/365.25
    sx <- c(t[1],rep(t[-1],each=2))
    sy <- function(v)c(rep(head(v,-1),each=2),tail(v,1))
    polygon(c(sx,rev(sx)),c(sy(z$Lower),rev(sy(z$Upper))),col=c("Grades 1-2"="#DBEFF1","Grade 3"="#F3E0D7")[g],border=NA)
  }
  for (g in names(gr_col)) {
    z <- cb[cb$Cohort==co&cb$Group==g,]
    lines(z$Day/365.25,z$CIF,type="s",lwd=1.65,col=gr_col[g],lty=ifelse(g=="Grade 3",2,1))
  }
  legend("topleft",names(gr_col),col=gr_col,lwd=1.6,lty=1:2,bty="n",inset=.025,cex=.70)
  mtext(if(co=="METABRIC") "Years from source initial-disease baseline" else "Years from registry diagnosis",side=1,line=1.50,cex=.73)
  for(j in 1:2) {
    g <- names(gr_col)[j]; a <- rk[rk$Group==g & rk$Cohort==co,]
    axis(1,at=a$Year,labels=a$N,cex.axis=.67,tick=FALSE,line=1.65+.63*j,col.axis=gr_col[g])
  }
  mtext("At risk",side=1,at=0,line=1.94,adj=.5,cex=.58)
}
rdiff <- rd("tables/CIF_ABSOLUTE_RISK_DIFFERENCES.tsv")
risk_difference <- function(x,key,name,labels) {
  par(mar=c(3.65,6.6,2.25,.65))
  y <- rev(seq_len(nrow(x)))
  plot(NA,xlim=c(-.080,.189),ylim=c(.32,length(y)+.7),axes=FALSE,xlab="",ylab="",xaxs="i")
  start_panel(key,name)
  abline(h=y,col=grid);abline(v=0,lty=2,col=muted)
  at <- c(-.05,0,.05,.10,.15)
  axis(1,at=at,labels=100*at,lwd=.68,cex.axis=.73)
  axis(2,at=y,labels=labels,tick=FALSE,cex.axis=.72)
  cc <- co_col[x$Cohort]
  segments(x$CI_low,y,x$CI_high,y,col=cc,lwd=1.5)
  points(x$Risk_difference,y,col=cc,pch=19,cex=.76)
  mtext("Grade 3 minus grades 1-2 (pp)",side=1,line=1.98,cex=.65)
}
src("F2_FIXED_HORIZONS.tsv",cif)
src("F2_ABSOLUTE_DIFFERENCES.tsv",rdiff)
emit(file.path(fig,"Fig2"),174/25.4,7.02,function() {
  par(mfrow=c(2,2),oma=c(.23,.35,.28,.3))
  cif_panel("METABRIC","A");cif_panel("SCAN-B","B")
  a <- rdiff[rdiff$Scope=="From diagnosis",]
  risk_difference(a,"C","Risk difference from cohort baseline",paste(a$Cohort,paste0(a$Years," y"),sep=" / "))
  b <- rdiff[rdiff$Scope=="Conditional at 5 years",]
  risk_difference(b,"D","Conditional difference, years 5-10",b$Cohort)
})
e <- function(x) sprintf("%.2f [%.2f, %.2f]",x$HR,x$CI_low,x$CI_high)
forest <- function(x,key,name,labs,lim=c(.12,5),colors=NULL,txt="Hazard ratio (95% CI)") {
  if(is.null(colors))colors<-co_col[x$Cohort]
  y<-rev(seq_len(nrow(x)))
  par(mar=c(3.65,6.95,2.15,.65))
  plot(NA,xlim=lim,ylim=c(.35,max(y)+.55),log="x",xaxs="i",axes=FALSE,xlab="",ylab="")
  start_panel(key,name)
  abline(h=y,col=grid);abline(v=1,lty=2,col=muted)
  ticks<-c(.02,.05,.10,.2,.5,1,2,4);ticks<-ticks[ticks>=lim[1]&ticks<=lim[2]]
  axis(1,at=ticks,labels=format(ticks,trim=TRUE),cex.axis=.75,lwd=.7)
  axis(2,at=y,labels=labs,tick=FALSE,cex.axis=.71)
  ok<-is.finite(x$HR)
  segments(x$CI_low[ok],y[ok],x$CI_high[ok],y[ok],col=colors[ok],lwd=1.55)
  points(x$HR[ok],y[ok],pch=19,col=colors[ok],cex=.78)
  if(any(!ok))text(rep(exp(mean(log(lim))),sum(!ok)),y[!ok],"Not estimable",col=muted,cex=.70)
  mtext(txt,side=1,line=2,cex=.73)
}
earlylate <- cx[cx$Contrast!="Late/Early HR ratio" & cx$Model!="Common-covariate bridge",]
inter <- cx[cx$Contrast=="Late/Early HR ratio"&cx$Model!="Common-covariate bridge",]
bridge <- cx[cx$Contrast=="Late/Early HR ratio"&cx$Model=="Common-covariate bridge",]
src("F3_CLINICAL_ESTIMATES.tsv",cx)
emit(file.path(fig,"Fig3"),174/25.4,6.1,function() {
  par(mfrow=c(2,2),oma=c(.12,.1,.3,.35))
  for (i in 1:2) {
    c <- names(co_col)[i]
    x <- earlylate[earlylate$Cohort==c,]
    forest(x,c("A","B")[i],paste(c,"adjusted"),
           paste(c("Years 0-5","Years 5-10"),e(x),sep="\n"),lim=c(.38,5),txt="Period-specific HR (95% CI)")
  }
  forest(inter,"C","Primary time interaction",paste(inter$Cohort,e(inter),paste0("P = ",formatC(inter$P_two_sided,digits=6,format="f")),sep="\n"),
    lim=c(.12,1.3),txt="Late / early HR ratio (95% CI)")
  forest(bridge,"D","Common-covariate bridge",paste(bridge$Cohort,e(bridge),sep="\n"),
    lim=c(.12,1.3),txt="Late / early HR ratio (95% CI)")
})
a <- sensM[sensM$Contrast=="Late/Early HR ratio",]
b <- sensS[sensS$Contrast=="Late/Early HR ratio",]
src("F4_METABRIC_SENSITIVITY.tsv",a);src("F4_SCANB_SENSITIVITY.tsv",b)
subset_models <- c("Endo only","ChemoEndo only","ER+/HER2-","2010-2014 diagnosis")
main_s <- !b$Model%in%subset_models
emit(file.path(fig,"Fig4"),174/25.4,7.85,function() {
  par(mfrow=c(2,2),oma=c(.1,.2,.4,.2))
  la <- c("Primary","Patient-clustered","Hospital-stratified","Omit hospital 1","Omit hospital 2","Omit hospital 3","Omit hospital 5",
     "Diameter imputed","3-level chemo record","No chemo adjustment","Chemo record present","Age and size splines")
  forest(a,"A","METABRIC sensitivity",la,lim=c(.015,5),txt="Late / early HR ratio (95% CI)")
  z <- b[main_s,]
  forest(z,"B","SCAN-B sensitivity",c("Primary","Crude","Patient-clustered","Bridge","Age and size splines","Time-varying covariates"),
         lim=c(.08,1.65),txt="Late / early HR ratio (95% CI)")
  z<-b[!main_s,]
  forest(z,"C","SCAN-B prespecified subgroups",z$Model,lim=c(.07,1.65),txt="Late / early HR ratio (95% CI)")
  par(mar=c(1.3,.8,2.3,.8))
  rowplot();start_panel("D","Follow-up supporting late estimates")
  text(c(.67,.89),.88,names(co_col),col=co_col,font=2,cex=.78)
  detail <- c("At risk beyond year 5","Distant events in years 5-10","At risk beyond year 10")
  v<-baseline[nrow(baseline)-c(1,2,0),]
  for (i in 1:3) {
    y<-.87-i*.19
    text(.02,y,detail[i],adj=0,cex=.75)
    text(c(.67,.89),y,c(v$METABRIC[i],v[["SCAN-B"]][i]),cex=.79)
  }
  text(.02,.12,"Source endpoints; risk counts before truncation.",adj=0,cex=.66,col=muted)
})
src("S1_SCHOENFELD_METABRIC.tsv",dm);src("S1_SCHOENFELD_SCANB.tsv",ds)
emit(file.path(supp,"FigS1"),174/25.4,4.2,function() {
  par(mfrow=c(1,2),oma=c(.25,.3,.3,.1))
  for(i in 1:2) {
    p <- list(dm,ds)[[i]]
    x <- p[p$Term=="GLOBAL"&is.finite(p$P),]
    par(mar=c(3.4,5.9,2.2,.65))
    plot(NA,xlim=c(0,1),ylim=c(.4,3.6),axes=FALSE,xlab="",ylab="")
    start_panel(c("A","B")[i],paste(names(co_col)[i],"diagnostics"))
    y<-3:1
    abline(h=y,col=grid);abline(v=.05,col=muted,lty=3)
    points(x$P,y,pch=19,col=co_col[i])
    axis(1,cex.axis=.79,lwd=.7)
    axis(2,at=y,labels=c("Piecewise","Years 0-5","Years 5-10"),tick=FALSE,cex.axis=.76)
    mtext("Global diagnostic P",1,line=2,cex=.77)
  }
})
src("S2_PROGRAM_QC.tsv",qcr);src("S2_RNA_SELECTION.tsv",rna)
emit(file.path(supp,"FigS2"),174/25.4,4.1,function() {
  par(mfrow=c(1,2),mar=c(.5,1.1,2.4,.58),oma=c(.2,.25,.2,.2))
  flow_panel(c(sum(rna$N),rna$N[rna$RNA_matched],qcr$Analytic_N[1],qcr$Early_DR[1],qcr$Late_DR[1]),
       c("Clinically eligible, METABRIC","RNA sample and clinical link","All clinical covariates and scores","Early distant recurrences","Late distant recurrences"),
       "A","RNA subset",met)
  flow_panel(qcr$Used_genes,plabs,"B","Program genes retained (of 200)",met)
})
box_summary <- do.call(rbind,lapply(split(scores[scores$Used,], list(scores$Program[scores$Used],scores$grade[scores$Used])),function(d) {
  a <- boxplot.stats(d$Score_z)
  data.frame(Program=d$Program[1],Grade=d$grade[1],N=a$n,Whisker_low=a$stats[1],
             Q1=a$stats[2],Median=a$stats[3],Q3=a$stats[4],Whisker_high=a$stats[5])
}))
src("S3_PROGRAM_SCORE_SUMMARIES.tsv",box_summary)
emit(file.path(supp,"FigS3"),174/25.4,6.1,function() {
  par(mfrow=c(2,2),mar=c(3.25,4.6,2.35,.95),oma=c(.1,.35,.35,.2))
  for(i in seq_along(programs)) {
    d<-scores[scores$Program==programs[i]&scores$Used,]
    boxplot(Score_z~factor(grade),d,outline=FALSE,col=c("#D0EAEC","#A8D1D5","#ECCDC3"),
      boxwex=.54,xlab="Histological grade",ylab="Program score (SD)",ylim=c(-3.7,3.7))
    abline(h=0,lty=3,col=muted)
    start_panel(LETTERS[i],plabs[i])
  }
})
src("S4_MOLECULAR_ALL_ESTIMATES.tsv",mole)
emit(file.path(supp,"FigS4"),174/25.4,6.5,function() {
  par(mfrow=c(2,1),oma=c(.05,.3,.25,.75))
  x<-mole[mole$Estimand=="Program late/early HR ratio",]
  z<-transform(x,HR=Exp_estimate,CI_low=Wald_CI_low,CI_high=Wald_CI_high)
  forest(z,"A","Program-by-time interactions",labp[z$Program],lim=c(.33,2.4),colors=rep(met,4),
       txt="Late / early HR ratio per score SD (Wald 95% CI)")
  q<-mole[mole$Estimand=="Change in grade interaction, log scale",]
  par(mar=c(3.75,8,2.25,1))
  y<-4:1
  plot(NA,xlim=c(-.16,.58),ylim=c(.25,4.6),axes=FALSE,xlab="",ylab="")
  start_panel("B","Grade interaction change after score adjustment")
  abline(h=y,col=grid);abline(v=0,lty=2,col=muted)
  axis(1,cex.axis=.75,lwd=.7);axis(2,at=y,labels=labp[q$Program],tick=FALSE,cex.axis=.71)
  segments(q$Bootstrap_log_low,y,q$Bootstrap_log_high,y,col=met,lwd=1.55)
  points(q$Log_estimate,y,pch=19,col=met)
  mtext("Change in log HR ratio (patient bootstrap 95% CI)",side=1,line=2,cex=.75)
})

