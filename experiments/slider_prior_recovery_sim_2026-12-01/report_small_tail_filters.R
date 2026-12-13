# Source after run_small_tail_filters.R completes; no gene refitting here.
.psf_report_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.psf_report_src<-.psf_report_src[nzchar(.psf_report_src)]
if(!length(.psf_report_src)).psf_report_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
psf_report_dir<-if(length(.psf_report_src))dirname(normalizePath(tail(.psf_report_src,1),winslash="/"))else getwd()
psf_report<-function(out=file.path(psf_report_dir,"results_small_tail_pfilters")) {
  library(ggplot2)
  r<-readRDS(file.path(out,"result.rds"));stopifnot(isTRUE(r$complete))
  grid<-seq(-1,1,length.out=17)
  filters<-c("All","p_lt_1e-02","p_lt_1e-04","p_lt_1e-06")
  labels<-c("No filter","Additive p < 0.01","Additive p < 0.0001","Additive p < 0.000001")
  cohorts<-r$selection$cohorts[match(filters,r$selection$cohorts$filter),]
  labels<-paste0(labels,"\n",format(cohorts$n_genes,big.mark=",",trim=TRUE)," genes")
  label_filter<-function(x)factor(x,levels=filters,labels=labels)
  d<-do.call(rbind,lapply(r$priors,function(x)data.frame(filter=x$filter,stage=x$stage,
    method=x$method,start=x$start,delta=grid,probability=x$prior)))
  d$Filter<-label_filter(d$filter)
  d$Stage<-factor(d$stage,c("L1","Frozen"),c("L = 1","Frozen L = 4"))
  main<-d[d$method==d$start,]
  main$Method<-factor(main$method,c("NPMLE","Unimodal0"),c("NPMLE","Unimodal at zero"))
  main$marker<-ifelse(main$probability<1e-6,"Below 1e-6","At least 1e-6")
  main$display_probability<-ifelse(main$probability<1e-6,0,main$probability)
  truth<-expand.grid(delta=grid,filter=filters,stage=c("L1","Frozen"))
  truth$probability<-rep(r$truth,8)
  truth$Filter<-label_filter(truth$filter)
  truth$Stage<-factor(truth$stage,c("L1","Frozen"),c("L = 1","Frozen L = 4"))
  common_theme<-theme_bw(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),
    strip.background=element_rect(fill="grey95"),plot.caption=element_text(hjust=0))
  colors<-c("NPMLE"="#D55E00","Unimodal at zero"="#0072B2","Generating prior"="black")
  p<-ggplot(main,aes(delta,display_probability,color=Method,group=Method))+
    geom_line(data=truth,aes(delta,probability,color="Generating prior",group=1),inherit.aes=FALSE,linewidth=.8)+
    geom_line(linewidth=.7)+geom_point(aes(shape=marker),size=1.8)+
    facet_grid(Stage~Filter)+scale_color_manual(values=colors)+
    scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none")+
    scale_x_continuous(breaks=c(-1,-.5,0,.5,1))+
    labs(title="Smaller positive tails: effect of additive-p-value filtering",
      subtitle=paste0(format(r$config$n_genes,big.mark=",",trim=TRUE)," simulated genes; ",100*r$config$null_fraction,"% null. Each extreme has 0.1% true probability; central plateau has 97%."),
      x="Slider value",y="Prior probability",color=NULL,
      caption="Frozen fits use the matching L=1 initialization. No online prior updates.\nDots: fitted probabilities below 1e-6 (displayed at zero); triangles: all other fitted probabilities.")+common_theme
  ggsave(file.path(out,"filter_comparison.png"),p,width=16,height=8,dpi=180)
  tailp<-p+coord_cartesian(ylim=c(0,.015))+
    labs(title="Tail detail: probabilities from 0 to 1.5%",subtitle="Same estimates and axes as the full comparison; central plateau is outside this vertical window.")
  ggsave(file.path(out,"filter_comparison_tails.png"),tailp,width=16,height=8,dpi=180)
  m<-r$metrics[r$metrics$method==r$metrics$start,]
  m$Filter<-label_filter(m$filter)
  m$Method<-factor(m$method,c("NPMLE","Unimodal0"),c("NPMLE","Unimodal at zero"))
  m$Stage<-factor(m$stage,c("L1","Frozen"),c("L = 1","Frozen L = 4"))
  ep<-ggplot(m,aes(Filter,100*tv_generating,color=Method,linetype=Stage,group=interaction(Method,Stage)))+
    geom_line(linewidth=.8)+geom_point(size=2)+scale_color_manual(values=colors[1:2])+
    scale_y_continuous(limits=c(0,NA))+
    labs(title="Prior recovery across additive-p-value thresholds",x=NULL,
      y="Total variation distance from generating prior (%)",color=NULL,linetype=NULL,
      caption="Lower is better. TV = 0.5 times the sum of absolute probability errors. One simulated dataset; no uncertainty intervals.")+common_theme
  ggsave(file.path(out,"filter_recovery_error.png"),ep,width=10,height=6,dpi=180)
  fd<-d[d$stage=="Frozen",]
  fd$Method<-factor(fd$method,c("NPMLE","Unimodal0"),c("Frozen NPMLE","Frozen unimodal at zero"))
  fd$Start<-factor(fd$start,c("NPMLE","Unimodal0"),c("NPMLE initialization","Unimodal initialization"))
  fd$marker<-ifelse(fd$probability<1e-6,"Below 1e-6","At least 1e-6")
  fd$display_probability<-ifelse(fd$probability<1e-6,0,fd$probability)
  ft<-expand.grid(delta=grid,filter=filters,Method=levels(fd$Method))
  ft$probability<-rep(r$truth,8);ft$Filter<-label_filter(ft$filter)
  ft$Method<-factor(ft$Method,levels(fd$Method))
  sp<-ggplot(fd,aes(delta,display_probability,color=Start,linetype=Start))+
    geom_line(data=ft,aes(delta,probability),inherit.aes=FALSE,color="black",linewidth=.7)+
    geom_line(linewidth=.7)+geom_point(aes(shape=marker),size=1.6)+facet_grid(Method~Filter)+
    scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none")+
    scale_color_manual(values=c("NPMLE initialization"="#D55E00","Unimodal initialization"="#0072B2"))+
    labs(title="Sensitivity of the frozen refit to its fixed starting prior",x="Slider value",y="Prior probability",
      color=NULL,linetype=NULL,caption="Black: generating prior. Both optimizers refit each saved matrix; no further gene fits.")+common_theme
  ggsave(file.path(out,"frozen_start_sensitivity.png"),sp,width=16,height=8,dpi=180)
  selection<-do.call(rbind,lapply(filters,function(k)data.frame(filter=k,delta=grid,
    probability=r$selection$selected_truth[[k]])))
  selection$Filter<-label_filter(selection$filter)
  st<-data.frame(delta=grid,probability=r$truth)
  selp<-ggplot(selection,aes(delta,probability))+
    geom_line(data=st,color="black",linewidth=.8)+geom_line(color="#7B3294",linewidth=.7)+
    geom_point(color="#7B3294",size=1.7)+facet_wrap(~Filter,nrow=1)+
    labs(title="Did selection change the realized causal slider distribution?",x="Slider value",y="Probability",
      caption="Black: generating prior. Purple: actual causal effects among retained genes; null genes contribute no causal effects.")+common_theme
  ggsave(file.path(out,"selected_causal_distribution.png"),selp,width=16,height=4.5,dpi=180)
  write.csv(m[,c("filter","stage","method","tv_generating","tv_selected_realized","p_zero","p_minus1","p_plus1","plateau_mass")],
    file.path(out,"main_comparison.csv"),row.names=FALSE)
  sensitivity<-do.call(rbind,lapply(filters,function(k)do.call(rbind,lapply(c("NPMLE","Unimodal0"),function(method){
    a<-fd[fd$filter==k&fd$method==method&fd$start=="NPMLE","probability"]
    b<-fd[fd$filter==k&fd$method==method&fd$start=="Unimodal0","probability"]
    data.frame(filter=k,method=method,tv_between_starts=sum(abs(a-b))/2)
  }))))
  write.csv(sensitivity,file.path(out,"start_sensitivity.csv"),row.names=FALSE)
  retention<-do.call(rbind,lapply(filters,function(filter)do.call(rbind,lapply(0:4,function(k){
    eligible<-r$design$n_causal==k;keep<-eligible&r$selection$masks[[filter]]
    data.frame(filter=filter,n_causal=k,n_original=sum(eligible),n_retained=sum(keep),
      retention=sum(keep)/sum(eligible),mean_retained_target_pve=mean(r$design$target_pve[keep]))
  }))))
  write.csv(retention,file.path(out,"filter_retention_by_causal_count.csv"),row.names=FALSE)
  stopifnot(all(r$metrics$kkt_gap<1e-6),all(r$diagnostics_l1$warning_count==0),
    all(r$diagnostics_multi$warning_count==0),nrow(r$design)==r$config$n_genes)
  saveRDS(list(comparison=p,tails=tailp,error=ep,sensitivity=sp,selection=selp),file.path(out,"plots.rds"))
  if(interactive())print(p)
  invisible(list(result=r,main=m,sensitivity=sensitivity))
}
if(isTRUE(getOption("prior_recovery.filter_report",TRUE)))small_tail_filter_report<-psf_report()
