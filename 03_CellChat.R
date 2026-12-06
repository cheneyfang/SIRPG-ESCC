# Provenance: Original archive R/03_CellChat.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
# Re-estimate on discovery tumors only. No reliance on old GSE160269 tumor labels.
# Patient-pooled, descriptive. B is explicitly set. Use predeclared CD47 -> SIRPG orientation.
local({
 stopifnot(requireNamespace("CellChat",quietly=TRUE))
 B=1000L;set.seed(4753288)
 x=getx("merged_v2_annotated");a=meta(x);u=cache("states")
 a$label=as.character(a$celltype);j=match(a$cell,u$cell);ok=!is.na(j)
 a$label[ok]=paste0("CD8_",u$state[j[ok]])
 ii=which(a$dataset%in%disc&a$tissue=="Tumor")
 stopifnot(all(paste0("CD8_",states)%in%a$label[ii]))
 idx=unlist(lapply(split(ii,a$label[ii]),function(i)if(length(i)>3500)sample(i,3500) else i),use.names=FALSE)
 M=layer(x)[,idx,drop=FALSE];md=data.frame(labels=a$label[idx],samples=a$unit[idx],row.names=a$cell[idx])
 tab(count(md,samples,labels),"03_CC_coverage");rm(x,a);gc()
 cc=CellChat::createCellChat(object=M,meta=md,group.by="labels")
 db=CellChat::CellChatDB.human
 it=db$interaction;old=which(as.character(it$interaction_name)=="SIRPG_CD47")
 stopifnot(length(old)==1L,!any(it$interaction_name=="CD47_SIRPG"))
 for(n in c("interaction_name","interaction_name_2","ligand","receptor","pathway_name"))it[[n]]=as.character(it[[n]])
 it$interaction_name[old]="CD47_SIRPG";it$interaction_name_2[old]="CD47 - SIRPG"
 it$ligand[old]="CD47";it$receptor[old]="SIRPG";it$pathway_name[old]="SIRP"
 rownames(it)[old]="CD47_SIRPG";db$interaction=it;cc@DB=db
 cc=CellChat::subsetData(cc)
 cc=CellChat::identifyOverExpressedGenes(cc,do.fast=FALSE)
 cc@var.features$features=union(cc@var.features$features,c("CD47","SIRPG"))
 cc=CellChat::identifyOverExpressedInteractions(cc)
 stopifnot("CD47_SIRPG"%in%rownames(cc@LR$LRsig))
 cc=CellChat::computeCommunProb(cc,type="triMean",nboot=B,seed.use=4753288L)
 cc=CellChat::filterCommunication(cc,min.cells=10)
 saveRDS(cc,file.path(out,"CC_discovery.rds"))
 allnet=CellChat::subsetCommunication(cc,thresh=.05)
 saveRDS(allnet,file.path(out,"CC_network.rds"))
 p=cc@net$prob[,,"CD47_SIRPG"];pv=cc@net$pval[,,"CD47_SIRPG"]
 res=expand.grid(source=rownames(p),target=colnames(p),stringsAsFactors=FALSE)
 res$ligand="CD47";res$receptor="SIRPG";res$prob=as.vector(p);res$pval=as.vector(pv);res$B=B
 res$report=ifelse(res$pval==0,paste0("<",1/B),format(res$pval,digits=4))
 tab(res,"03_CC_pair_all");saveRDS(res,file.path(out,"CC_pair.rds"))
 capture.output(sessionInfo(),file=file.path(out,"03_CC_versions.txt"))
})
gc()
