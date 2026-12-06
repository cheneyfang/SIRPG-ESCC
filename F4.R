# Provenance: Original archive R/F4.R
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
 # Matched historical population, corrected stage and patient-level contrasts.
 b=cache("bridge");stopifnot(identical(colnames(b$B),as.character(b$m$sample_id)))
 old=function(ds){
  i=b$m$dataset==ds;a=b$m[i,];a$unit=a$id
  if(ds==D1){a$group=a$stage;de(b$B[,i],a,"II","III",FALSE)}
  else {a$group=a$tissue;de(b$B[,i],a,"Adjacent","Tumor")}
 }
 bridge=full_join(old(D1),old(D2),by="gene",suffix=c("_stage","_tissue")) |>
 mutate(pass=abs(logFC_stage)>=.25 & abs(logFC_tissue)>=.25 & q_stage<.05 & q_tissue<.05 & logFC_stage*logFC_tissue>0)
 tab(bridge,"FS_corrected_stage_all_cells");print(filter(bridge,gene=="SIRPG"))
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
 vol=function(x,n){
  fig(ggplot(x,aes(logFC,-log10(pmax(q,1e-300)),color=q<.05&abs(logFC)>=.25))+geom_point(size=.65,alpha=.65)+geom_vline(xintercept=c(-.25,.25),linetype=2)+geom_hline(yintercept=-log10(.05),linetype=2)+labs(x="Tumor vs adjacent, log2 FC",y="-log10 BH FDR",color="Threshold"),n)
 }
 vol(a,"F4A");vol(b2,"F4B")
 tag=function(x,k){names(x)[-1]=paste0(names(x)[-1],"_",k);x}
 avg=cache("tauMeans");mx=apply(avg,1,max);tau=rowSums(1-avg/ifelse(mx>0,mx,NA_real_))/(ncol(avg)-1)
 spec=data.frame(gene=rownames(avg),tau=tau,peak=ifelse(mx>0,colnames(avg)[max.col(avg,ties.method="first")],NA),ties=rowSums(avg==mx))
 tab(data.frame(gene=rownames(avg),avg,check.names=FALSE),"F4_tau_means")
 w=Reduce(function(x,y)full_join(x,y,by="gene"),list(tag(a,"D1"),tag(b2,"D2"),tag(e,"state"),tag(s,"stage"),spec))
 w=w |> mutate(tissue_pass=coalesce(q_D1<.05 & logFC_D1>=.25 & logFC_D2>0,FALSE),
 candidate=tissue_pass & coalesce(q_state<.05 & logFC_state>0,FALSE),
 TNK=coalesce(peak=="T/NK cells"&ties==1,FALSE),
 rank_all=min_rank(desc(ifelse(candidate,tau,NA_real_))),
 rank_TNK=min_rank(desc(ifelse(candidate&TNK,tau,NA_real_))),
 score_gene=gene%in%exh) |> arrange(rank_all,gene)
 tab(w,"F4_full_table");tab(filter(w,candidate),"F4_candidates");print(filter(w,gene=="SIRPG"));print(table(w$candidate,w$TNK))
 fig(ggplot(filter(w,is.finite(logFC_D1),is.finite(logFC_D2)),aes(logFC_D1,logFC_D2,color=tissue_pass))+geom_point(size=.6,alpha=.55)+geom_hline(yintercept=0)+geom_vline(xintercept=0)+labs(x=D1,y=D2),"F4C")
 # Display up to 20 tissue candidates, ordered by state FDR. Average equal-weight patient means.
 sel=w |> filter(tissue_pass,is.finite(q_state)) |> arrange(q_state,gene) |> head(20)
 if(nrow(sel)){
  i=which(m$tissue=="Tumor");q=m[i,];j=split(i,interaction(q$unit,q$state,drop=TRUE));j=j[lengths(j)>=20]
  vals=bind_rows(lapply(j,function(k){
   z=Matrix::rowSums(C[sel$gene,k,drop=FALSE]);data.frame(gene=sel$gene,state=m$state[k[1]],unit=m$unit[k[1]],v=log2(1+1e6*z/sum(C[,k,drop=FALSE])))
  }))
  tab(vals,"F4D_patient_means")
  h=vals |> group_by(gene,state) |> summarise(avg=mean(v),.groups="drop")
  fig(ggplot(h,aes(factor(state,states),gene,fill=avg))+geom_tile()+scale_fill_viridis_c()+labs(x=NULL,fill="Mean log2 CPM+1"),"F4D",6,7)
 } else message("No tissue candidates. F4D omitted.")
 top=filter(w,!is.na(rank_TNK)) |> arrange(rank_TNK,gene) |> head(15)
 if(nrow(top))fig(ggplot(top,aes(tau,reorder(gene,tau),fill=gene=="SIRPG"))+geom_col()+labs(y=NULL)+theme(legend.position="none"),"F4E")
 else message("No qualifying T/NK candidates. F4E omitted; report null result.")
 u=cache("atlas") |> filter(dataset%in%disc) |> arrange(sir)
 fig(ggplot(u,aes(U1,U2,color=sir))+geom_point(size=.18)+scale_color_viridis_c()+theme_void()+labs(color="SIRPG log RNA"),"F4F")
})
