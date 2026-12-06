# Provenance: Original archive R/F3.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
# F3E is saved by F2.R. This script visualizes stored CellChat output.
local({
 d=cache("CC_network") |> filter(interaction_name!="CD47_SIRPG") |> mutate(across(c(source,target,ligand,receptor),as.character),pair=paste(ligand,receptor,sep=" / "))
 h=d |> group_by(source,target) |> summarise(weight=sum(prob),.groups="drop")
 tab(h,"F3A")
 fig(ggplot(h,aes(target,source,fill=weight))+geom_tile()+scale_fill_viridis_c()+labs(x="Receiver",y="Sender"),"F3A",9,6)
 e=filter(d,source=="Epithelial cells",target%in%c("CD8_Tex","CD8_Teff/Tem"))
 b=e |> filter(target=="CD8_Tex") |> slice_max(prob,n=15,with_ties=FALSE)
 tab(b,"F3B");fig(ggplot(b,aes(prob,reorder(pair,prob)))+geom_col(fill="#246F84")+labs(x="Inferred strength",y=NULL),"F3B")
 # Compare only pairs reported for both receivers. Missing values are not zeros.
 w=e |> group_by(pair,target) |> summarise(p=sum(prob),.groups="drop") |> pivot_wider(names_from=target,values_from=p) |> drop_na()
 w$delta=w[["CD8_Tex"]]-w[["CD8_Teff/Tem"]]
 tab(w,"F3C_all");q=slice_max(w,abs(delta),n=15,with_ties=FALSE)
 fig(ggplot(q,aes(delta,reorder(pair,delta),fill=delta>0))+geom_col()+labs(x="Tex minus Teff/Tem",y=NULL)+theme(legend.position="none"),"F3C")
 h=filter(d,target=="CD8_Tex",receptor%in%c("HAVCR2","CTLA4","PDCD1","TIGIT","LAG3","KLRC1","CD94:NKG2A"))
 tab(h,"F3D");if(nrow(h))fig(ggplot(h,aes(pair,source,size=prob,color=prob))+geom_point()+scale_color_viridis_c()+labs(x=NULL,y="Sender"),"F3D",9,5)
})
