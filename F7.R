# Provenance: Original archive R/F7.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
local({
 X=getx("TCGA_expr_symbol");I=getx("TCGA_immune_analysis")$ssgsea;M=getx("TCGA_malignancy_scores")
 stopifnot(!anyDuplicated(colnames(X)),setequal(colnames(X),colnames(I)),setequal(colnames(X),colnames(M)))
 I=I[,colnames(X)];M=M[,colnames(X)]
 x=as.numeric(X["SIRPG",]);y=as.numeric(I["Exhausted_T",]);z=colMeans(I[c("Activated_CD8_T","Tem_CD8"),,drop=FALSE])
 stopifnot(all(is.finite(c(x,y,z))))
 corr=function(A,B,n){
  d=expand.grid(i=seq_len(nrow(A)),j=seq_len(nrow(B)))
  h=bind_rows(lapply(seq_len(nrow(d)),function(k){
   i=d$i[k];j=d$j[k];r=cor.test(as.numeric(A[i,]),as.numeric(B[j,]),method="spearman",exact=FALSE)
   data.frame(a=rownames(A)[i],b=rownames(B)[j],rho=unname(r$estimate),p=r$p.value)
  })) |> mutate(q=p.adjust(p,"BH"))
  tab(h,n);fig(ggplot(h,aes(a,b,fill=rho))+geom_tile()+geom_text(aes(label=sprintf("%.2f",rho)),size=3)+scale_fill_gradient2(low="#3785B8",high="#D15D4B",limits=c(-1,1))+labs(x=NULL,y=NULL),n,max(6,nrow(A)*.8+2),max(3,nrow(B)*.35+2))
 }
 corr(X[intersect(c(exh,"CD274","BTLA","VSIR"),rownames(X)),,drop=FALSE],rbind(SIRPG=x),"F7A")
 corr(rbind(SIRPG=x),I,"F7B")
 rx=resid(lm(rank(x)~rank(z)));ry=resid(lm(rank(y)~rank(z)))
 r=cor(rx,ry);df=length(x)-3
 raw=cor.test(x,y,method="spearman",exact=FALSE)
 tab(data.frame(n=length(x),rho=unname(raw$estimate),p=raw$p.value,partial_rho=r,partial_p=2*pt(-abs(r*sqrt(df/(1-r^2))),df)),"F7C")
 h=bind_rows(data.frame(a=x,b=y,model="Raw scores"),data.frame(a=rx,b=ry,model="CD8-adjusted rank residuals"))
 fig(ggplot(h,aes(a,b))+geom_point(alpha=.7)+geom_smooth(method="lm",formula=y~x,se=FALSE)+facet_wrap(~model,scales="free")+labs(x="SIRPG",y="Exhaustion"),"F7C",9,4)
 corr(rbind(SIRPG=x,Exhaustion=y),M,"F7D")
 h=data.frame(group=ifelse(x>median(x),"High","Low"),t(M)) |> pivot_longer(-group,names_to="program")
 tab(h |> group_by(program) |> summarise(cutoff=median(x),n_high=sum(group=="High"),n_low=sum(group=="Low"),p=wilcox.test(value~group,exact=FALSE)$p.value) |> mutate(q=p.adjust(p,"BH")),"F7E")
 fig(ggplot(h,aes(group,value,fill=group))+geom_boxplot(outlier.shape=NA)+geom_jitter(width=.12,height=0,size=.6)+facet_wrap(~program,scales="free_y")+theme(legend.position="none"),"F7E")
 m=filter(cache("tnk"),dataset==D1)
 a=bind_rows(mutate(m,metric="T/NK detected (%)"),mutate(filter(m,CD8),metric="CD8 detected (%)")) |> group_by(dataset,unit,id,stage,tissue,metric) |> summarise(value=100*mean(pos),.groups="drop")
 stageplot(filter(a,tissue=="Tumor"),"F7F")
 paired(select(a,dataset,unit,group=tissue,metric,value),"FS7_paired")
 library(survival)
 os=function(n){
  d=getx(paste0(n,"_SIRPG_survival"))
  if(n=="TCGA")d=transmute(d,time=OS.time,event=OS,sir=expr) else d=transmute(d,time=os_time,event=OS,sir=SIRPG)
  d=d |> drop_na() |> filter(time>0) |> mutate(z=as.numeric(scale(sir)),group=ifelse(sir>median(sir),"High","Low"))
  stopifnot(all(d$event%in%c(0,1)),length(unique(d$group))==2)
  fit=coxph(Surv(time,event)~z,data=d);s=summary(fit)
  km=survfit(Surv(time,event)~group,data=d);lr=survdiff(Surv(time,event)~group,data=d)
  grDevices::cairo_pdf(file.path(out,paste0("FS_OS_",n,".pdf")),6,5)
  tryCatch({plot(km,col=c("#BD563C","#216880"),lwd=2,xlab="Months",ylab="Overall survival",mark.time=TRUE,main=n);legend("topright",names(km$strata),col=c("#BD563C","#216880"),lwd=2,bty="n")},finally=dev.off())
  data.frame(cohort=n,n=nrow(d),events=sum(d$event),cutoff=median(d$sir),HR_per_SD=s$conf.int[1],lo=s$conf.int[3],hi=s$conf.int[4],p=s$coefficients[1,5],PH_p=cox.zph(fit)$table[1,3],logrank=pchisq(lr$chisq,1,lower.tail=FALSE))
 }
 tab(bind_rows(os("TCGA"),os("GSE53625")),"FS_OS")
})
