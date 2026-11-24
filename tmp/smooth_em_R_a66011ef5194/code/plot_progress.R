plot_smooth_em <- function(root="/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19") {
  if(!requireNamespace("ggplot2",quietly=TRUE))stop("Load/install ggplot2 in the analysis R library")
  x <- read.csv(file.path(root,"prior_history_long.csv"),stringsAsFactors=FALSE)
  stages <- unique(x[c("iteration","batch","stage")])
  selected <- c(0L,vapply(split(stages[stages$stage>0,,drop=FALSE],
    stages$iteration[stages$stage>0]),function(z)max(z$stage),integer(1)))
  z <- x[x$stage%in%selected,,drop=FALSE]
  snapshots <- unique(z[c("iteration","batch","stage")]);snapshots <- snapshots[order(snapshots$stage),]
  snapshots$label <- ifelse(snapshots$stage==0,"Start: smooth + 20% uniform",
    paste0("Pass ",snapshots$iteration+1," / batch ",snapshots$batch))
  z$snapshot <- factor(snapshots$label[match(z$stage,snapshots$stage)],levels=snapshots$label)
  p <- ggplot2::ggplot(z,ggplot2::aes(slider_value,probability,colour=snapshot))+
    ggplot2::geom_vline(xintercept=seq(-1,1,length.out=17),linetype="dashed",colour="grey85",linewidth=.25)+
    ggplot2::geom_line(linewidth=.6)+ggplot2::geom_point(size=.8)+ggplot2::facet_wrap(~tissue,ncol=4)+
    ggplot2::scale_y_continuous(labels=function(y)paste0(round(100*y),"%"))+
    ggplot2::labs(title="Smooth-start online EM: latest prior in each pass",x="Delta",y="Prior probability",colour=NULL)+
    ggplot2::theme_bw()+ggplot2::theme(legend.position="bottom",panel.grid.minor=ggplot2::element_blank())
  directory <- file.path(root,"plots");dir.create(directory,showWarnings=FALSE)
  for(ext in c("png","pdf"))ggplot2::ggsave(file.path(directory,paste0("prior_progress.",ext)),p,
    width=14,height=max(5,2.1*ceiling(length(unique(z$tissue))/4)+1.5),dpi=180)
  print(p);invisible(p)
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE)
  if(length(a))plot_smooth_em(a[1])else plot_smooth_em()
}
