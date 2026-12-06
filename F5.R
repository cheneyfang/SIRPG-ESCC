# Provenance: Original archive R/F5.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
local({
 a=cache("atlas");m=cache("tnk")
 for(g in c("sir","cd47")){
  p=ggplot(a,aes(ct,.data[[g]],fill=ct))+geom_violin(scale="width",trim=TRUE)+stat_summary(fun=mean,geom="point",size=1.4)+labs(x=NULL,y=if(g=="sir")"SIRPG log RNA" else "CD47 log RNA")+theme(legend.position="none")
  fig(p,if(g=="sir")"F5A" else "F5D",9,5)
 }
 b=filter(m,dataset==D1) |> group_by(dataset,unit,id,stage,tissue) |> summarise(value=mean(sir),metric="T/NK mean SIRPG log RNA",.groups="drop")
 stageplot(filter(b,tissue=="Tumor"),"F5B");paired(select(b,dataset,unit,group=tissue,metric,value),"FS5B_paired")
 compareCD8(filter(m,dataset%in%disc),"F5C")
 if(!file.exists(file.path(out,"CC_pair.rds"))) {message("F5A-D saved. Run 03 then F5 for E/F."); d=NULL} else d=filter(cache("CC_pair"),prob>0,pval<.05)
 if(is.null(d)||!nrow(d))message("No available qualifying interactions. F5E/F omitted.") else {
 stopifnot(all(d$ligand=="CD47"&d$receptor=="SIRPG"))
 tab(d,"F5E_selected")
 fig(ggplot(d,aes(target,source,fill=prob))+geom_tile()+scale_fill_viridis_c()+labs(x="Receiver",y="Sender",fill="Inferred strength"),"F5E",8,6)
 g=igraph::graph_from_data_frame(d[,c("source","target","prob")],directed=TRUE)
 grDevices::cairo_pdf(file.path(out,"F5F.pdf"),width=10,height=10)
 tryCatch(plot(g,layout=igraph::layout_in_circle(g),vertex.size=13,vertex.label.cex=.72,vertex.label.dist=1.5,vertex.color="#8DC8C5",edge.width=1+6*igraph::E(g)$prob/max(d$prob),edge.arrow.size=.28,edge.curved=.2,margin=.25),finally=dev.off())
 }
})
