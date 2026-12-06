# Provenance: Original archive R/01_prepare.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
# No plots. Correct sample labels, prepare data for 1, 4, 5, 6 and 7.
local({
 tnk=getx("T_NK_v2_annotated");a=meta(tnk);y=layer(tnk);C=layer(tnk,"counts")
 stopifnot(nrow(a)==63169,all(exh%in%rownames(y)),all(c("Exhaustion1","nCount_RNA","tnk_subtype")%in%names(a)))
 a$subtype=as.character(a$tnk_subtype);a$CD8=a$subtype%in%c("CD8_Tem","CD8_Tex")
 a$pos=as.numeric(C["SIRPG",])>0;a$sir=as.numeric(y["SIRPG",]);a$depth=log1p(a$nCount_RNA)
 a$score=as.numeric(a$Exhaustion1);a$mean8=Matrix::colMeans(y[exh,,drop=FALSE])
 stopifnot(all(is.finite(a$score)),all(a$pos==(a$sir>0)))
 a[,exh]=as.data.frame(t(as.matrix(y[exh,,drop=FALSE])))
 a=cbind(a,emb(tnk))
 audit=a |> filter(dataset%in%disc) |> count(dataset,sample_id,id,tissue,clinical,stage,stage_adj,name="TNK_n")
 print(audit,n=25);tab(audit,"01_mapping_old_new")
 stopifnot(nrow(audit)==20,sum(audit$stage=="II",na.rm=TRUE)==3,sum(audit$stage=="III",na.rm=TRUE)==4,all(table(audit$dataset[audit$tissue=="Tumor"])==c(7,3)))
 tab(a |> count(dataset,sample_id,tissue,CD8),"01_population")
 small=a[,c("cell","dataset","sample_id","id","unit","tissue","clinical","stage","subtype","CD8","pos","sir","depth","score","mean8",exh,"U1","U2")]
 saveRDS(small,file.path(out,"tnk.rds"))
 saveRDS(y[intersect(rownames(y),tnkm),,drop=FALSE],file.path(out,"tnkmarkers.rds"))
 i=which(a$dataset%in%disc & a$CD8)
 saveRDS(C[,i,drop=FALSE],file.path(out,"discovery_counts.rds"))
 old=getx("stage_changing");v=getx("volcano_data")[[D2]];g=getx("concordant_genes")
 both=intersect(old$stage_changing,rownames(v)[abs(v$avg_log2FC)>.25&v$p_val_adj<.05])
 tab(data.frame(gene=both,concordant=both%in%g$concordant),"01_HISTORICAL_only")
 print(c(intersection=length(both),concordant=sum(both%in%g$concordant)))
})
gc()
local({
 x=getx("CD8_trajectory");m=meta(x)
 stopifnot(all(states%in%as.character(m$cd8_state)),!anyDuplicated(m$cell))
 saveRDS(data.frame(cell=m$cell,state=as.character(m$cd8_state)),file.path(out,"states.rds"))
})
gc()
