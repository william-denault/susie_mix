fc_plot<-function(priors,scores,s,out) {
  if(!nrow(priors))return(invisible(NULL))
  library(ggplot2)
  priors$marker<-ifelse(priors$probability<s$plot_zero_tol,"Below tolerance","At or above tolerance")
  priors$display_probability<-ifelse(priors$probability<s$plot_zero_tol,0,priors$probability)
  cols<-c(NPMLE="#D55E00",Unimodal0="#0072B2")
  for(filter in unique(priors$filter)) {
    d<-priors[priors$filter==filter,]
    destination<-file.path(out,"plots",filter);dir.create(destination,recursive=TRUE,showWarnings=FALSE)
    make<-function(z,label)ggplot(z,aes(delta,display_probability,color=method,group=method))+
      geom_line(linewidth=.65)+geom_point(aes(shape=marker),size=1.3)+
      facet_wrap(~tissue,ncol=4,scales="free_y")+scale_color_manual(values=cols)+
      scale_shape_manual(values=c("Below tolerance"=16,"At or above tolerance"=17),guide="none")+
      labs(title=paste0("Frozen iteration-001 priors: ",label),subtitle=paste0("Gene filter: ",filter,"; zero pseudocounts: ",s$zero_pseudocount),
        x="Slider value",y="Prior probability",color=NULL,
        caption=paste0("Dots: probabilities below ",format(s$plot_zero_tol,scientific=TRUE)," (displayed at zero); triangles: otherwise. Saved variances and gene fits remain fixed."))+
      theme_bw(base_size=11)+theme(legend.position="bottom",plot.caption=element_text(hjust=0))
    h<-max(4,2.1*ceiling(length(unique(d$tissue))/4))
    p<-make(d,"NPMLE and unimodal at zero")
    ggsave(file.path(destination,"both_methods.png"),p,width=14,height=h,dpi=160)
    saveRDS(p,file.path(destination,"both_methods_plot.rds"))
    for(method in unique(d$method))ggsave(file.path(destination,paste0(method,".png")),
      make(d[d$method==method,],method),width=14,height=h,dpi=160)
    if(s$display_plots)print(p)
  }
  d<-scores[scores$evaluation_filter=="all_genes",]
  if(nrow(d)) {
    filters<-names(fc_masks(0,s));d$estimate_filter<-factor(d$estimate_filter,levels=filters)
    for(metric in c("data_loglik","penalized_loglik")) {
      d$score<-d[[metric]];d<-d[is.finite(d$score),,drop=FALSE]
      p<-ggplot(d,aes(estimate_filter,score,color=method,group=method))+geom_line()+geom_point(size=1.5)+
        facet_wrap(~tissue,ncol=4,scales="free_y")+scale_color_manual(values=cols)+
        labs(title=paste("Every estimate scored on ALL eligible saved genes:",metric),x="Filter used to estimate the prior",
          y="Frozen log-likelihood ratio score",color=NULL,
          caption="Identical evaluation rows within each tissue. Data score is relative to each fit's saved-coordinate evidence; source-prior data score is zero.")+
        theme_bw(base_size=10)+theme(legend.position="bottom",axis.text.x=element_text(angle=30,hjust=1),plot.caption=element_text(hjust=0))
      ggsave(file.path(out,"plots",paste0("all_genes_",metric,".png")),p,width=14,height=max(4,2.2*ceiling(length(unique(d$tissue))/4)),dpi=160)
    }
  }
}
