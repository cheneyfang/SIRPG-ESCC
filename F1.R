# Provenance: Original archive R/F1.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
local({
 a=cache("atlas");m=cache("tnk")
 cloud(a[,c('U1','U2')],a$ct,"F1A");dots(cache("markers"),a$ct,markers,"F1B")
 cloud(m[,c('U1','U2')],m$subtype,"F1C");dots(cache("tnkmarkers"),m$subtype,tnkm,"FS1_TNK")
 z=m |> filter(dataset%in%disc) |> distinct(dataset,unit,id,tissue,stage)
 b=expand_grid(z,metric=sort(unique(m$subtype))) |>
 left_join(m |> filter(dataset%in%disc) |> count(unit,tissue,metric=subtype),by=c("unit","tissue","metric")) |>
 mutate(n=replace_na(n,0L)) |> group_by(unit,tissue) |> mutate(value=100*n/sum(n)) |> ungroup()
 tab(b,"F1_counts_pct")
 paired(b |> select(dataset,unit,group=tissue,metric,value),"F1D")
 stageplot(filter(b,dataset==D1,tissue=="Tumor",metric%in%c("CD8_Tex","CD8_Tem","Treg","NK")),"F1E")
 r=m |> filter(dataset==D1) |> group_by(dataset,unit,id,tissue,stage) |>
 summarise(eff=sum(subtype%in%c("CD8_Tem","NK")),supp=sum(subtype%in%c("CD8_Tex","Treg")),.groups="drop") |>
 mutate(value=log2((eff+1)/(supp+1)),metric="log2 effector / suppressive")
 stageplot(filter(r,tissue=="Tumor"),"F1F")
 paired(select(r,dataset,unit,group=tissue,metric,value),"FS_ratio_paired")
})
