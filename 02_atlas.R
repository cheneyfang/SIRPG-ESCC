# Provenance: Original archive R/02_atlas.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
# Large object. Restart R first if memory is limited, then resume the same output folder.
local({
 x=getx("merged_v2_annotated");m=meta(x);y=layer(x);C=layer(x,"counts")
 stopifnot(nrow(m)==174946,!anyNA(m$celltype))
 m$ct=as.character(m$celltype);print(table(m$dataset,m$ct))
 tab(as.data.frame(table(m$dataset,m$ct)),"02_atlas_coverage")
 a=cbind(m[,c("dataset","cell","ct","sample_id")],emb(x))
 a$sir=as.numeric(y["SIRPG",]);a$cd47=as.numeric(y["CD47",])
 saveRDS(a,file.path(out,"atlas.rds"))
 saveRDS(y[intersect(rownames(y),markers),,drop=FALSE],file.path(out,"markers.rds"))
 # Discovery-only expression means. Average within sample and cell type, then average samples.
 ii=which(m$dataset%in%disc)
 k=interaction(m$sample_id[ii],m$ct[ii],drop=TRUE)
 z=split(ii,k);z=z[lengths(z)>=20]
 ann=bind_rows(lapply(z,function(i)data.frame(dataset=m$dataset[i[1]],sample=m$sample_id[i[1]],ct=m$ct[i[1]],n=length(i))))
 tab(ann,"02_tau_coverage")
 av=vapply(z,function(i){b=y[,i,drop=FALSE];b@x=expm1(b@x);Matrix::rowMeans(b)},numeric(nrow(y)))
 rownames(av)=rownames(y)
 tauMeans=sapply(split(seq_len(nrow(ann)),ann$ct),function(i)rowMeans(av[,i,drop=FALSE]))
 stopifnot(ncol(tauMeans)>=2,"T/NK cells"%in%colnames(tauMeans))
 saveRDS(tauMeans,file.path(out,"tauMeans.rds"))
 # Historical population bridge: all tumor cells from GSE145370, and all paired cells from GSE196756.
 j=which((m$dataset==D1&m$tissue=="Tumor")|m$dataset==D2)
 u=split(j,m$sample_id[j])
 B=vapply(u,function(i)Matrix::rowSums(C[,i,drop=FALSE]),numeric(nrow(C)))
 rownames(B)=rownames(C)
 saveRDS(list(B=B,m=m[unlist(lapply(u,function(i)i[1])),c("dataset","id","stage","tissue","sample_id")]),file.path(out,"bridge.rds"))
})
gc()
