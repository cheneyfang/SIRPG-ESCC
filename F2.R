# Provenance: Original archive R/F2.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
local({
 x=getx("CD8_trajectory");a=meta(x);u=emb(x);y=layer(x)
 state=factor(a$cd8_state,states);pt=a$pseudotime
 stopifnot(!anyNA(state),sum(is.finite(pt))>100)
 cloud(u,state,"F2A")
 fig(ggplot(transform(u,pt=pt),aes(U1,U2,color=pt))+geom_point(size=.25)+scale_color_viridis_c(na.value="grey85")+theme_void()+labs(color="Pseudotime"),"F2B")
 tab(data.frame(state,pt) |> group_by(state) |> summarise(n=n(),missing=sum(!is.finite(pt)),median=median(pt,na.rm=TRUE)),"F2B_summary")
 curves=function(genes,n){
  v=bind_rows(lapply(intersect(genes,rownames(y)),function(g){
   d=data.frame(pt=pt,RNA=as.numeric(y[g,]));d=d[is.finite(d$pt),]
   fit=mgcv::gam(RNA~s(pt,k=6),data=d,method="REML")
   grid=data.frame(pt=seq(min(d$pt),max(d$pt),length.out=150))
   data.frame(gene=g,grid,mean_log=as.numeric(predict(fit,grid)))
  }))
  tab(v,n);fig(ggplot(v,aes(pt,mean_log))+geom_line(color="#176B80",linewidth=.85)+facet_wrap(~gene,scales="free_y",ncol=4)+labs(x="Conditional pseudotime",y="Fitted log RNA"),n,10,5)
 }
 curves(c("GZMK","TCF7","GZMB","PDCD1","TOX","HAVCR2","ENTPD1","LAG3"),"F2C")
 curves(exh,"F3E")
 pw=paste0("PW_",1:4);stopifnot(all(pw%in%names(a)))
 v=data.frame(state,a[,pw]);names(v)[-1]=c("Glycolysis","OXPHOS","IFN-gamma","Fatty acid metabolism")
 v=pivot_longer(v,-state,names_to="module")
 fig(ggplot(v,aes(state,value,fill=state))+geom_boxplot(outlier.shape=NA)+facet_wrap(~module,scales="free_y")+labs(y="Stored module score")+theme(legend.position="none"),"F2F")
 # Require both chains; count unique cell keys within patient, tumor only.
 t=getx("CD8_TCR_mapped") |> filter(grepl("A$",stag),!grepl("^NA_|_NA$",clonotype),!is.na(clonotype)) |> distinct(key,.keep_all=TRUE)
 stopifnot(nrow(t)>0,all(sub("A$","",t$stag)%in%names(st)))
 t=t |> mutate(clone=paste(stag,clonotype,sep=":")) |> add_count(clone,name="size") |>
 mutate(bin=cut(size,c(0,1,5,20,Inf),labels=c("1","2-5","6-20",">20")),state=factor(cd8_state,states))
 q=count(t,stag,state,bin);tab(q,"F2D")
 fig(ggplot(q,aes(state,n,fill=bin))+geom_col(position="fill")+facet_wrap(~stag)+labs(y="Fraction of TCR-mapped cells"),"F2D",9,6)
 ids=lapply(states,function(g)unique(t$clone[t$state==g]))
 h=expand.grid(i=1:3,j=1:3);h$shared=mapply(function(i,j)length(intersect(ids[[i]],ids[[j]])),h$i,h$j)
 h$from=states[h$i];h$to=states[h$j];tab(h,"F2E")
 fig(ggplot(h,aes(from,to,fill=shared))+geom_tile()+geom_text(aes(label=shared))+scale_fill_gradient(low="white",high="#60B8BF")+coord_equal(),"F2E")
})
