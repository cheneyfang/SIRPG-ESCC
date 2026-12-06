# Provenance: Original archive R/L6.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
local({
 m=cache("tnk")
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
