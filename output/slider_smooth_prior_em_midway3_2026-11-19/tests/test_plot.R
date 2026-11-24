code <- "experiments/slider_smooth_prior_em/midway3_2026-11-19"
source(file.path(code,"plot_progress.R"))
root <- tempfile("smooth_em_plot_",tmpdir=normalizePath("tmp",winslash="/"));dir.create(root)
grid <- seq(-1,1,length.out=17)
x <- expand.grid(tissue=c("Tissue_A","Tissue_B"),stage=c(0L,1L,61L,62L,122L,183L,244L),slider_index=1:17)
x$iteration <- pmax(0L,as.integer((x$stage-1L)%/%61L));x$batch <- ifelse(x$stage==0,0L,(x$stage-1L)%%61L+1L)
x$slider_value <- grid[x$slider_index]
x$probability <- 1/17;x$prior_role <- ifelse(x$stage==0,"initial","updated");x$rho <- .8
write.csv(x,file.path(root,"prior_history_long.csv"),row.names=FALSE)
pdf(file.path(root,"printed.pdf"))
p <- plot_smooth_em(root)
stopifnot(nlevels(p$data$snapshot)==5L,nrow(p$data)==2L*17L*5L,
          all(file.exists(file.path(root,"plots",c("prior_progress.png","prior_progress.pdf")))))
dev.off()
cat("PASS: plot selects start plus each pass's latest committed prior.\n",root,"\n")
