# Provenance: Original archive R/CD8_helpers.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
compareCD8=function(m,n){
 x=m |> filter(CD8,tissue=="Tumor",!is.na(unit)) |> left_join(cache("states"),by="cell")
 stopifnot(!anyNA(x$state),!anyDuplicated(x$cell))
 d=bind_rows(mutate(x,pop="All CD8"),mutate(x,pop=state))
 q=d |> group_by(dataset,unit,pop) |> group_modify(function(g,key){
  a=g$pos;b=!a
  if(min(sum(a),sum(b))<10)return(data.frame(pos_n=sum(a),neg_n=sum(b),eligible=FALSE))
  fit=lm(score~pos+depth,data=g)
  data.frame(pos_n=sum(a),neg_n=sum(b),eligible=TRUE,detected=mean(g$score[a]),undetected=mean(g$score[b]),
  delta=mean(g$score[a])-mean(g$score[b]),adjusted=unname(coef(fit)[2]),
  alt8=mean(g$mean8[a])-mean(g$mean8[b]))
 }) |> ungroup()
 tab(q,paste0(n,"_coverage"))
 if(!any(q$eligible)){message("No eligible paired units in ",n);return(invisible(NULL))}
 w=filter(q,eligible)
 r=w |> group_by(dataset,pop) |> summarise(n_units=n(),positive=sum(delta>0),median_delta=median(delta),p=wp(delta),adjusted_median=median(adjusted,na.rm=TRUE),adjusted_p=wp(adjusted),mean8_p=wp(alt8),.groups="drop") |> group_by(dataset) |> mutate(q=p.adjust(p,"BH"),adjusted_q=p.adjust(adjusted_p,"BH")) |> ungroup()
 print(r);tab(r,paste0(n,"_tests"))
 p=w |> select(dataset,unit,pop,undetected,detected) |> pivot_longer(c(undetected,detected),names_to="status") |> mutate(status=factor(status,c("undetected","detected")))
 fig(ggplot(p,aes(status,value,group=unit))+geom_line(alpha=.55,color="grey45")+geom_point(aes(color=status))+facet_grid(dataset~pop)+labs(x="SIRPG RNA",y="Mean exhaustion module score")+theme(legend.position="none"),paste0(n,"_paired"),11,6)
 fig(ggplot(w,aes(pop,adjusted,color=dataset))+geom_hline(yintercept=0,linetype=2)+geom_point(position=position_jitter(width=.12,height=0,seed=1))+facet_wrap(~dataset)+labs(y="Within-unit adjusted difference",x=NULL),paste0(n,"_depth"),9,5)
 genes=x |> semi_join(filter(w,pop=="All CD8"),by=c("dataset","unit")) |> group_by(dataset,unit,pos) |> summarise(across(all_of(exh),mean),.groups="drop") |>
 pivot_longer(all_of(exh),names_to="gene") |> pivot_wider(names_from=pos,values_from=value) |> mutate(delta=.data[["TRUE"]]-.data[["FALSE"]])
 tab(genes,paste0(n,"_markers"))
 fig(ggplot(genes,aes(gene,delta))+geom_hline(yintercept=0,linetype=2)+geom_boxplot(outlier.shape=NA)+geom_jitter(width=.12,height=0,alpha=.6)+facet_wrap(~dataset)+labs(y="Mean log RNA difference (+ minus -)"),paste0(n,"_markers"),10,5)
}
