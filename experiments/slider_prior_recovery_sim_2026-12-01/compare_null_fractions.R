# Compare completed 20% and 50% null simulations. No gene fitting here.
.cn_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.cn_src<-.cn_src[nzchar(.cn_src)]
if(!length(.cn_src)).cn_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
cn_dir<-if(length(.cn_src))dirname(normalizePath(tail(.cn_src,1),winslash="/"))else getwd()
compare_null_fractions<-function(root=cn_dir) {
  library(ggplot2)
  r20<-readRDS(file.path(root,"results_small_tail_pfilters","result.rds"))
  r50<-readRDS(file.path(root,"results_small_tail_pfilters_null50","result.rds"))
  stopifnot(r20$complete,r50$complete,identical(r20$truth,r50$truth),
    all(r20$config$null_gene_ids%in%r50$config$null_gene_ids))
  comparable<-setdiff(names(r20$config),c("null_fraction","null_gene_ids","output_dir","workers","display_plots"))
  stopifnot(identical(r20$config[comparable],r50$config[comparable]))
  out<-file.path(root,"results_small_tail_pfilters_null50")
  metrics<-rbind(transform(r20$metrics,null_fraction=.2),transform(r50$metrics,null_fraction=.5))
  metrics<-metrics[metrics$method==metrics$start,]
  cohorts<-rbind(transform(r20$selection$cohorts,simulation="20% null"),
                 transform(r50$selection$cohorts,simulation="50% null"))
  cohorts$pass_fraction<-cohorts$n_genes/18000
  write.csv(metrics,file.path(out,"comparison_null20_null50_metrics.csv"),row.names=FALSE)
  write.csv(cohorts,file.path(out,"comparison_null20_null50_cohorts.csv"),row.names=FALSE)
  filters<-c("All","p_lt_1e-02","p_lt_1e-04","p_lt_1e-06")
  metrics$Filter<-factor(metrics$filter,filters,c("No filter","p < 1e-2","p < 1e-4","p < 1e-6"))
  metrics$Null<-factor(metrics$null_fraction,c(.2,.5),c("20% null genes","50% null genes"))
  metrics$Method<-factor(metrics$method,c("NPMLE","Unimodal0"),c("NPMLE","Unimodal at zero"))
  metrics$Stage<-factor(metrics$stage,c("L1","Frozen"),c("L = 1","Frozen L = 4"))
  p<-ggplot(metrics,aes(Filter,100*tv_generating,color=Method,linetype=Stage,group=interaction(Method,Stage)))+
    geom_line(linewidth=.7)+geom_point(size=2)+facet_wrap(~Null)+
    scale_color_manual(values=c("NPMLE"="#D55E00","Unimodal at zero"="#0072B2"))+
    scale_y_continuous(limits=c(0,NA))+
    labs(title="Does increasing the null fraction change the benefit of filtering?",x=NULL,
      y="Total variation distance from generating prior (%)",color=NULL,linetype=NULL,
      caption="One dataset per scenario; lower is better. Remaining signal genes keep the same data.\nThe 50% null scenario also has fewer causal effects from which to estimate the prior.")+
    theme_bw(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),
      plot.caption=element_text(hjust=0))
  ggsave(file.path(out,"comparison_null20_null50_error.png"),p,width=12,height=6,dpi=160)
  get_priors<-function(r,label)do.call(rbind,lapply(r$priors,function(x) {
    if(x$start!=x$method||x$filter!="All")return(NULL)
    data.frame(delta=seq(-1,1,length.out=17),probability=x$prior,method=x$method,stage=x$stage,scenario=label)
  }))
  d<-rbind(get_priors(r20,"20% null genes"),get_priors(r50,"50% null genes"))
  d$Method<-factor(d$method,c("NPMLE","Unimodal0"),c("NPMLE","Unimodal at zero"))
  d$Stage<-factor(d$stage,c("L1","Frozen"),c("L = 1","Frozen L = 4"))
  d$marker<-ifelse(d$probability<1e-6,"Below 1e-6","At least 1e-6")
  d$display_probability<-ifelse(d$probability<1e-6,0,d$probability)
  truth<-data.frame(delta=seq(-1,1,length.out=17),probability=r50$truth)
  q<-ggplot(d,aes(delta,display_probability,color=Method,group=Method))+
    geom_line(data=truth,aes(delta,probability,color="Generating prior"),inherit.aes=FALSE,linewidth=.8)+
    geom_line(linewidth=.7)+geom_point(aes(shape=marker),size=1.8)+
    scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none")+
    scale_color_manual(values=c("NPMLE"="#D55E00","Unimodal at zero"="#0072B2","Generating prior"="black"))+
    facet_grid(Stage~scenario)+labs(title="Prior estimates with 20% and 50% null genes",subtitle="Unfiltered fits; identical generating slider prior for causal effects",
      x="Slider value",y="Prior probability",color=NULL)+theme_bw(base_size=12)+theme(legend.position="bottom")
  ggsave(file.path(out,"comparison_null20_null50_priors.png"),q,width=12,height=8,dpi=160)
  # Counts provided in the user's RCC console log; these are p-value-filter counts,
  # not counts of genes with a credible set or estimates of true signal fractions.
  real<-data.frame(tissue=c("Adipose Tissue","Adrenal Gland","Blood","Blood Vessel","Brain","Breast","Colon","Esophagus","Heart","Kidney","Liver","Lung","Muscle","Nerve","Ovary","Pancreas","Pituitary","Prostate","Salivary Gland","Skin","Small Intestine","Spleen","Stomach","Testis","Thyroid","Uterus","Vagina"),
    retained=c(4121,2451,3152,4255,2182,3279,3078,3177,2878,1228,2335,3529,4346,5178,2107,3207,3000,2320,2027,4730,1839,3282,2412,3775,5127,1780,1562),
    saved=c(18197,18126,18207,18199,18203,18180,18205,18188,18184,18026,18122,18193,18201,18207,18116,18138,18176,18152,18165,18214,18151,18184,18155,18221,18206,18071,18122))
  real$pass_fraction<-real$retained/real$saved
  write.csv(real,file.path(out,"real_tissue_p1e4_retention_from_user_log.csv"),row.names=FALSE)
  simulation<-cohorts[cohorts$filter=="p_lt_1e-04",]
  detection<-rbind(data.frame(group="RCC tissues",fraction=real$pass_fraction),
    data.frame(group=paste0("Simulation: ",simulation$simulation),fraction=simulation$pass_fraction))
  detection$group<-factor(detection$group,c("Simulation: 20% null","Simulation: 50% null","RCC tissues"))
  detp<-ggplot(detection,aes(100*fraction,group,color=group))+
    geom_point(position=position_jitter(height=.1,width=0,seed=20261202),size=2.6,alpha=.8)+
    scale_color_manual(values=c("Simulation: 20% null"="#D55E00","Simulation: 50% null"="#0072B2","RCC tissues"="grey30"),guide="none")+
    scale_x_continuous(limits=c(0,100),breaks=seq(0,100,10))+
    labs(title="Gene retention at minimum additive p < 1e-4",x="Percentage of all genes retained",y=NULL,
      subtitle="Each grey point is one tissue from the supplied RCC log.",
      caption="Simulated signals retain 15-25% total genetic PVE at n=500.\nP-value passage does not identify the true null fraction or count detected credible sets.")+
    theme_bw(base_size=12)+theme(panel.grid.minor=element_blank(),plot.caption=element_text(hjust=0))
  ggsave(file.path(out,"real_vs_simulated_retention.png"),detp,width=10,height=4.5,dpi=160)
  print(data.frame(minimum=min(real$pass_fraction),median=median(real$pass_fraction),maximum=max(real$pass_fraction)))
  invisible(list(metrics=metrics,cohorts=cohorts,real=real))
}
if(isTRUE(getOption("prior_recovery.compare_nulls",TRUE)))null_fraction_comparison<-compare_null_fractions()
