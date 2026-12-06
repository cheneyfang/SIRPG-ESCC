# Provenance: Original archive R/L4.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
# Revision analysis. Save this specification before reading the results.
# Per patient and tissue/state: >=20 CD8 cells. Main DE: D1 BH<.05, logFC>=.25;
# D2 positive logFC (replication of direction only); tumor Tex vs Teff/Tem BH<.05 and logFC>0.
local({
 stopifnot(requireNamespace("edgeR",quietly=TRUE))
 de=function(B,a,ref,alt,paired=TRUE){
  stopifnot(ncol(B)==nrow(a),!anyDuplicated(a[c("unit","group")]))
  a$g=factor(a$group,c(ref,alt));a$pid=factor(a$unit)
  keep=!is.na(a$g)
  if(paired)keep=keep & a$unit%in%intersect(a$unit[which(a$g==ref)],a$unit[which(a$g==alt)])
  a=droplevels(a[keep,,drop=FALSE]);B=B[,keep,drop=FALSE]
  if(length(unique(a$g))<2 || min(table(a$g))<2)stop("Too few independent units for ",ref," vs ",alt,". Inspect F4_coverage. Do not relax filters after inspecting SIRPG.")
  X=if(paired)model.matrix(~pid+g,a) else model.matrix(~g,a)
  stopifnot(qr(X)$rank==ncol(X),nrow(X)>ncol(X),all(colSums(B)>0))
  y=edgeR::DGEList(counts=B)
  ok=edgeR::filterByExpr(y,group=a$g,min.count=10,min.total.count=15)
  y=edgeR::calcNormFactors(y[ok,,keep.lib.sizes=FALSE])
  y=edgeR::estimateDisp(y,X,robust=TRUE)
  fit=edgeR::glmQLFit(y,X,robust=TRUE)
  r=edgeR::glmQLFTest(fit,coef=ncol(X))$table
  data.frame(gene=rownames(r),logFC=r$logFC,p=r$PValue,q=p.adjust(r$PValue,"BH"),n_ref=sum(a$g==ref),n_alt=sum(a$g==alt))
 }
 pb=function(C,m,label,ref,alt,paired=TRUE){
  keep=m$group%in%c(ref,alt);m=m[keep,,drop=FALSE];C=C[,keep,drop=FALSE]
  z=split(seq_len(nrow(m)),interaction(m$unit,m$group,drop=TRUE))
  a=m[vapply(z,function(i)i[1],integer(1)),c("dataset","unit","group"),drop=FALSE];a$cells=lengths(z)
  a$eligible=a$cells>=20
  a$used=a$eligible & (!paired | a$unit%in%intersect(a$unit[a$eligible&a$group==ref],a$unit[a$eligible&a$group==alt]))
  tab(a,paste0("F4_coverage_",label));print(a)
  B=vapply(z,function(i) Matrix::rowSums(C[,i,drop=FALSE]),numeric(nrow(C)));rownames(B)=rownames(C)
  r=de(B[,a$eligible,drop=FALSE],a[a$eligible,,drop=FALSE],ref,alt,paired);tab(r,paste0("F4_DE_",label));r
 }
 m=cache("tnk") |> filter(CD8,dataset%in%disc) |> left_join(cache("states"),by="cell")
 C=cache("discovery_counts");stopifnot(identical(m$cell,colnames(C)),!anyNA(m$state))
 dsde=function(ds){
  i=which(m$dataset==ds);pb(C[,i],transform(m[i,],group=tissue),ds,"Adjacent","Tumor")
 }
 a=dsde(D1);b2=dsde(D2)
 i=which(m$tissue=="Tumor")
 e=pb(C[,i],transform(m[i,],group=state),"Tex_Teff","Teff/Tem","Tex")
 i=which(m$tissue=="Tumor"&m$dataset==D1)
 s=pb(C[,i],transform(m[i,],group=stage),"stage_CD8","II","III",FALSE)
 tab(s,"FS_stage_CD8")

 w=full_join(a,b2,by="gene",suffix=c("_D1","_D2"))
 names(e)[-1]=paste0(names(e)[-1],"_state")
 w=left_join(w,e,by="gene") |> mutate(tissue_pass=coalesce(q_D1<.05 & logFC_D1>=.25 & logFC_D2>0,FALSE),
 candidate=coalesce(tissue_pass & q_state<.05 & logFC_state>0,FALSE))
 tab(w,"Lite_CD8_before_tau"); print(filter(w,gene=="SIRPG"))
 message("CD8 only. No atlas, tau ranking or historical all-cell comparison in this step.")
})
