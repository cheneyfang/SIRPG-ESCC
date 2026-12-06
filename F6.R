# Provenance: Original archive R/F6.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
local({
 a=cache("atlas");m=cache("tnk");y=cache("markers")
 for(ds in val){
  i=which(a$dataset==ds);u=a[i,]
  cloud(u[,c("U1","U2")],u$ct,paste0("F6A_",ds,"_jointUMAP"))
  dots(y[,i,drop=FALSE],u$ct,markers,paste0("F6A_",ds,"_markers"))
 }
 b=a |> filter(dataset%in%val) |> group_by(dataset,ct) |> summarise(n=n(),avg=mean(sir),.groups="drop")
 tab(b,"F6B");fig(ggplot(b,aes(ct,avg,fill=dataset))+geom_col()+facet_wrap(~dataset)+labs(y="Mean SIRPG log RNA",x=NULL)+theme(legend.position="none"),"F6B",11,5)
 q=m |> filter(dataset%in%val) |> group_by(dataset,subtype) |> summarise(avg=mean(sir),pct=100*mean(pos),.groups="drop")
 tab(q,"F6C");fig(ggplot(q,aes(subtype,avg,fill=dataset))+geom_col(position="dodge")+labs(y="Mean SIRPG log RNA"),"F6C",9,5)
 # Legacy descriptive comparison only. Both groups come from the joint atlas.
 h=m |> mutate(cohort=ifelse(dataset%in%disc,"discovery","replication")) |> group_by(cohort,subtype) |> summarise(avg=mean(sir),.groups="drop") |> pivot_wider(names_from=cohort,values_from=avg) |> drop_na()
 tab(h,"F6F_means")
 tests=function(z,scope)bind_rows(lapply(c("pearson","spearman"),function(method){
  ct=cor.test(z$discovery,z$replication,method=method)
  data.frame(scope,method,n=nrow(z),estimate=unname(ct$estimate),p=ct$p.value)
 }))
 tab(bind_rows(tests(h,"all"),tests(filter(h,!subtype%in%c("CD8_Tex","Treg")),"exclude_Tex_Treg")),"F6F_tests")
 fig(ggplot(h,aes(discovery,replication))+geom_point()+geom_text(aes(label=subtype),vjust=-.5,check_overlap=TRUE)+expand_limits(y=max(h$replication)*1.15)+labs(x="Discovery subset mean",y="Replication subset mean"),"F6F")
 # Esc labels are treated as sample identifiers. No assumption about donor uniqueness.
 compareCD8(filter(m,dataset==V2),"F6DE_Esc_samples")
 # Validate original column indices using raw gene counts before mapping GSE160269.
 tnk=getx("T_NK_v2_annotated");C=layer(tnk,"counts")
 stopifnot(identical(colnames(C),m$cell))
 jj=which(m$dataset==V1 & m$sample_id=="Tcell")
 ix=as.integer(sub("^Tcell_([0-9]+).*","\\1",m$cell[jj]))
 f=gzfile(file.path(root,"数据集","scRNA-seq",V1,"GSE160269_UMI_matrix_Tcell.txt.gz"),"rt")
 header=strsplit(trimws(readLines(f,1)),"[[:space:]]+")[[1]]
 stopifnot(!anyNA(ix),!anyDuplicated(ix),min(ix)>=1,max(ix)<=length(header))
 checks=list()
 for(k in seq_len(1500)){
  s=readLines(f,1,warn=FALSE);if(!length(s))break
  gene=sub("[[:space:]].*$","",s)
  if(!gene%in%rownames(C))next
  target=as.numeric(C[gene,jj]);if(sum(target>0)<100)next
  raw=scan(text=s,what="",quiet=TRUE)
  stopifnot(length(raw)==length(header)+1)
  obs=as.numeric(raw[1+ix])
  checks[[gene]]=data.frame(gene,n=length(ix),positive=sum(target>0),mismatch=sum(target!=obs))
  if(length(checks)>=12)break
 }
 close(f)
 ck=bind_rows(checks);tab(ck,"F6_barcode_checks")
 if(nrow(ck)<5 || anyNA(ck$mismatch) || any(ck$mismatch>0))stop("Column identity not verified. GSE160269 patient analysis withheld.")
 prefix=sub("-.*","",header[ix]);stopifnot(all(grepl("^P[0-9]+[TN]$",prefix)))
 v=m[jj,];v$id=sub("[TN]$","",prefix);v$unit=paste(V1,v$id,sep="_");v$tissue=ifelse(grepl("T$",prefix),"Tumor","Adjacent")
 tab(data.frame(cell=v$cell,raw=header[ix],id=v$id,tissue=v$tissue),"F6_mapping")
 tab(count(v,id,tissue,CD8),"F6_population")
 compareCD8(v,"F6DE_GSE160269")
})
