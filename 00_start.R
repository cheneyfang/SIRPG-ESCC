# Provenance: Original archive R/00_start.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
# Historical configuration; use the project root containing the existing analysis objects.
root <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
message("Project = ",root)
rd <- file.path(root,"分析结果","RData")
stopifnot(file.exists(file.path(rd,"T_NK_v2_annotated.rds")))
libs <- c(Sys.getenv("SIRPG_LIB",unset=""),file.path(root,"R_library"),.libPaths())
.libPaths(unique(libs[dir.exists(libs)]))
pk <- c("SeuratObject","Matrix","dplyr","tidyr","ggplot2","edgeR","limma","statmod","mgcv","igraph","survival","CellChat")
paths <- vapply(pk,function(n) paste(find.package(n,quiet=TRUE),collapse=""),"")
print(paths)
if(any(paths=="")) stop("Missing: ",paste(pk[paths==""],collapse=", "))
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(dplyr);library(tidyr);library(ggplot2)})
out <- file.path(root,"分析结果","Biology_revision",format(Sys.time(),"%Y%m%d_%H%M%S"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(out))
getx <- function(n) readRDS(file.path(rd,paste0(n,".rds")))
tab <- function(x,n) write.csv(x,file.path(out,paste0(n,".csv")),row.names=FALSE,fileEncoding="UTF-8")
fig <- function(p,n,w=7,h=5) {
 ggsave(file.path(out,paste0(n,".pdf")),plot=p,width=w,height=h,bg="white",device=grDevices::cairo_pdf)
 message(n," saved")
}
set.seed(4753288)
theme_set(theme_classic(base_size=11)+theme(axis.text.x=element_text(angle=35,hjust=1),strip.background=element_blank()))
D1="GSE145370";D2="GSE196756";V1="GSE160269";V2="GSE203115"
disc=c(D1,D2); val=c(V1,V2)
st=c(S133="IIIB",S134="IIIA",S135="IIA",S149="IIA",S150="IIIB",S158="IIB",S159="IIIB")
states=c("Teff/Tem","Tpex","Tex")
exh=c("PDCD1","HAVCR2","LAG3","TIGIT","CTLA4","TOX","ENTPD1","CXCL13")
markers=c("CD3D","CD3E","NKG7","EPCAM","KRT14","TP63","CD68","CD14","LYZ","DCN","COL1A1","MS4A1","CD79A","TPSB2","CPA3","PECAM1","VWF","MZB1","JCHAIN","DERL3")
tnkm=c("CCR7","SELL","TCF7","CD4","IL7R","FOXP3","IL2RA","CTLA4","CD8A","CD8B","GZMK","PDCD1","HAVCR2","NKG7","GNLY","KLRD1","TRDC","TRGC1","CD3D")
meta <- function(x){
 a=x[[]];a$cell=rownames(a);a$dataset=as.character(a$dataset);a$sample_id=as.character(a$sample_id)
 a$id=NA_character_;a$tissue=NA_character_
 i=a$dataset==D1;j=a$dataset==D2;k=a$dataset==V2
 s=sub("^GSM[0-9]+_","",a$sample_id)
 stopifnot(all(grepl("^S[0-9]+[AB]$",s[i])),all(grepl("^[123][TN]$",s[j])))
 a$id[i|j]=sub("[ABTN]$","",s[i|j]);a$tissue[i|j]=ifelse(grepl("[AT]$",s[i|j]),"Tumor","Adjacent")
 stopifnot(all(a$id[i]%in%names(st)))
 a$clinical=NA_character_;a$clinical[i]=unname(st[a$id[i]])
 a$stage=ifelse(i & a$tissue=="Tumor",sub("[AB]$","",a$clinical),NA_character_)
 a$id[k]=s[k];a$tissue[k]=as.character(a$tissue_type[k])
 a$unit=ifelse(is.na(a$id),NA,paste(a$dataset,a$id,sep="_"))
 a
}
layer <- function(x,n="data"){
 y=LayerData(x,assay="RNA",layer=n)
 stopifnot(identical(colnames(y),colnames(x)),!anyDuplicated(rownames(y)));y
}
emb <- function(x) {
 z=Embeddings(x,"umap");stopifnot(identical(rownames(z),colnames(x)))
 data.frame(U1=z[,1],U2=z[,2])
}
cloud <- function(u,g,n){
 a=transform(u,group=g);a=a[sample.int(nrow(a)),]
 fig(ggplot(a,aes(U1,U2,color=group))+geom_point(size=.12,alpha=.65)+guides(color=guide_legend(override.aes=list(size=3)))+theme_void(),n,8,5.6)
}
dots <- function(y,g,genes,n){
 genes=intersect(genes,rownames(y));stopifnot(length(genes)>0,length(g)==ncol(y))
 a=bind_rows(lapply(split(seq_along(g),g),function(i){
  b=y[genes,i,drop=FALSE];data.frame(group=as.character(g[i[1]]),gene=genes,pct=100*Matrix::rowMeans(b>0),avg=Matrix::rowMeans(b))
 }))
 tab(a,n);fig(ggplot(a,aes(factor(gene,levels=genes),group,size=pct,color=avg))+geom_point()+scale_color_viridis_c()+labs(x=NULL,y=NULL,size="% detected",color="Mean log RNA"),n,max(5,length(genes)*.43+3),5)
}
paired <- function(z,n){
 # Input: dataset, unit, group, metric, value. One row per biological unit / group / metric.
 stopifnot(!anyDuplicated(z[c("dataset","unit","group","metric")]))
 z$group=factor(z$group,levels=c("Adjacent","Tumor"))
 w=pivot_wider(z,names_from=group,values_from=value) |> filter(is.finite(Adjacent),is.finite(Tumor))
 r=w |> group_by(dataset,metric) |> summarise(pairs=n(),median_delta=median(Tumor-Adjacent),p=wp(Tumor-Adjacent),.groups="drop") |> group_by(dataset) |> mutate(q=p.adjust(p,"BH")) |> ungroup()
 tab(w,paste0(n,"_values"));tab(r,paste0(n,"_tests"))
 fig(ggplot(z,aes(group,value,group=unit))+geom_line(color="grey65")+geom_point(aes(color=group),size=1.8)+facet_wrap(vars(dataset,metric),scales="free_y",ncol=4)+labs(x=NULL,y=NULL)+theme(legend.position="none"),n,11, max(4,2.6*ceiling(nrow(r)/4)))
}
wp=function(x){x=x[is.finite(x)];if(length(x)<3)return(NA_real_);if(all(x==0))return(1);wilcox.test(x,exact=!any(x==0)&&!anyDuplicated(abs(x))&&length(x)<50)$p.value}
stageplot=function(z,n){
 z=filter(z,!is.na(stage),is.finite(value))
 tab(z,paste0(n,"_patients"))
 q=z |> group_by(metric) |> summarise(nII=sum(stage=="II"),nIII=sum(stage=="III"),p=if(length(unique(stage))==2 && length(unique(value))>1)wilcox.test(value~stage,exact=!anyDuplicated(value))$p.value else NA_real_,.groups="drop") |> mutate(q=p.adjust(p,"BH"))
 tab(q,paste0(n,"_tests"))
 fig(ggplot(z,aes(stage,value))+geom_point(aes(color=id),size=2.6,position=position_jitter(width=.07,height=0,seed=1))+stat_summary(fun=median,geom="point",shape=95,size=9)+facet_wrap(~metric,scales="free_y")+labs(x="Tumor stage",y=NULL),n,8,5)
}
versions=vapply(paths,function(p)read.dcf(file.path(p,"DESCRIPTION"),fields="Version")[1,1],character(1))
tab(data.frame(package=pk,version=versions,path=paths),"00_packages")
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
print(out)
cache=function(n) {
 p=file.path(out,paste0(n,".rds"))
 if(!file.exists(p)) stop("Run preparation first. Missing ",p)
 readRDS(p)
}
