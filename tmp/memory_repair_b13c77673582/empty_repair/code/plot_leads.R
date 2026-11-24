# Re-runnable post-processing. No filtering unless p_cutoff is supplied.
plot_initialization <- function(root,p_cutoff=NULL,outdir=NULL) {
  details <- as.data.frame(readRDS(file.path(root,"summary/lead_snps_details.rds")))
  grid <- seq(-1,1,length.out=17L);weights <- sprintf("delta_prob_%02d",1:17)
  keep <- details$status=="ok"
  if(!is.null(p_cutoff)) {
    if(length(p_cutoff)!=1||!is.finite(p_cutoff)||p_cutoff<=0||p_cutoff>1)stop("Invalid p cutoff")
    keep <- keep&details$p_additive<p_cutoff
  }
  d <- details[which(keep),,drop=FALSE]
  if(is.null(outdir))outdir <- file.path(root,"summary",if(is.null(p_cutoff))"plots_unfiltered"else paste0("plots_p_",format(p_cutoff,scientific=TRUE)))
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  write.csv(data.frame(p_cutoff=if(is.null(p_cutoff))NA_real_ else p_cutoff,n_rows=nrow(d)),file.path(outdir,"selection.csv"),row.names=FALSE)
  if(!nrow(d)) {
    writeLines("No eligible rows for this display; source tables unchanged.",file.path(outdir,"EMPTY.txt"))
    pdf(file.path(outdir,"slider_distributions.pdf"));plot.new();text(.5,.5,"No eligible rows for this display");dev.off()
    return(invisible(NULL))
  }
  colors <- c(add="#2563EB",slider="#DC5A33")
  groups <- c("ALL_TISSUES",sort(unique(d$tissue)));rows <- list()
  for(tissue in groups)for(type in names(colors)) {
    z <- d[d$lead_type==type&(tissue=="ALL_TISSUES"|d$tissue==tissue),,drop=FALSE]
    if(nrow(z))rows[[length(rows)+1L]] <- data.frame(tissue=tissue,lead_type=type,n=nrow(z),delta=grid,weight=colMeans(z[weights]))
  }
  pooled <- do.call(rbind,rows)
  write.csv(pooled,file.path(outdir,"pooled_posterior_weights.csv"),row.names=FALSE)
  pdf(file.path(outdir,"slider_distributions.pdf"),width=11,height=5.5)
  on.exit(dev.off(),add=TRUE)
  par(mfrow=c(1,2),mar=c(4,4,3,1))
  h <- lapply(names(colors),function(type) {
    x <- d$posterior_mean_slider[d$lead_type==type]
    if(length(x))hist(x,breaks=seq(-1,1,by=.05),plot=FALSE)else list(mids=seq(-.975,.975,by=.05),density=rep(0,40))
  })
  ymax <- max(vapply(h,function(x)max(x$density),numeric(1)))
  plot(NA,xlim=c(-1,1),ylim=c(0,ymax*1.05),xlab="Posterior mean slider",ylab="Density",main="Lead SNP slider estimates")
  for(i in seq_along(h))lines(h[[i]]$mids,h[[i]]$density,col=colors[i],lwd=2)
  legend("topright",legend=c("Additive lead","Slider BF lead"),col=colors,lwd=2,bty="n")
  draw <- function(tissue) {
    z <- pooled[pooled$tissue==tissue,,drop=FALSE]
    plot(NA,xlim=c(-1,1),ylim=c(0,max(z$weight)*1.05),xlab="Slider grid value",ylab="Mean posterior probability",main=tissue)
    for(type in names(colors)) {
      a <- z[z$lead_type==type,,drop=FALSE]
      if(nrow(a))lines(a$delta,a$weight,col=colors[type],type="o",pch=16,cex=.5,lwd=2)
    }
    abline(h=1/17,col="grey60",lty=3)
  }
  draw("ALL_TISSUES")
  par(mfrow=c(2,3),mar=c(4,4,3,1))
  for(tissue in setdiff(groups,"ALL_TISSUES"))draw(tissue)
  invisible(pooled)
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE)
  if(!length(a))stop("Expected run directory and optional additive p cutoff")
  plot_initialization(a[1],if(length(a)>1L)as.numeric(a[2])else NULL)
}
