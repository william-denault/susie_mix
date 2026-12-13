# After the run: Source to regenerate display figures and computational-work table.
# PSIM_RESULT_DIR can point to a different completed simulation directory.
library(ggplot2)
.source_files <- vapply(sys.frames(),function(f) if(is.null(f$ofile)) "" else f$ofile, "")
.source_files <- .source_files[nzchar(.source_files)]
if(!length(.source_files)) .source_files <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
root <- if(length(.source_files)) dirname(normalizePath(tail(.source_files,1),winslash="/")) else getwd()
out <- Sys.getenv("PSIM_RESULT_DIR",file.path(root,"results_18000_fast"))
r <- readRDS(file.path(out,"result.rds"))
stopifnot(isTRUE(r$complete),r$completed_updates==60L,nrow(r$design)==18000L,
  nrow(r$diagnostics_multi)==36000L,length(unique(r$design$gene))==18000L)
grid <- seq(-1,1,length.out=17)
stages <- c("L=1 initial estimate","After 60 minibatch updates")
d <- do.call(rbind,lapply(stages,function(stage) do.call(rbind,lapply(c("NPMLE","Unimodal0","Truth","Realized"),function(method) {
  p <- if(method=="Truth") r$truth else if(method=="Realized") r$realized else if(stage==stages[1]) r$initial[[method]] else r$priors[[paste0(method,": Online")]]
  data.frame(stage,method,delta=grid,probability=p)
}))))
full <- transform(d,view="All grid probabilities",segment="all")
tails <- transform(d[d$delta!=0,],view="Nonzero grid probabilities (enlarged)",segment=ifelse(delta<0,"left","right"))
d <- rbind(full,tails)
d$stage <- factor(d$stage,levels=stages)
d$view <- factor(d$view,levels=c("All grid probabilities","Nonzero grid probabilities (enlarged)"))
d$group <- interaction(d$method,d$segment)
d$marker <- ifelse(d$probability<1e-6,"Below 1e-6","At least 1e-6")
colors <- c(NPMLE="#D55E00",Unimodal0="#0072B2",Truth="black",Realized="grey60")
null_count <- sum(r$design$n_causal==0)
subtitle <- if(null_count>0) sprintf("%s null genes; remaining genes: 1-4 causal SNPs, 15-25%% PVE; 60 batches of 300; rho = 0.8",format(null_count,big.mark=",")) else
  "One tissue; 1-4 causal SNPs per gene; 15-25% total PVE; 60 batches of 300 genes; rho = 0.8"
p <- ggplot(d,aes(delta,probability,color=method,group=group))+
  geom_line(aes(linetype=method),linewidth=.7)+geom_point(aes(shape=marker),size=1.5)+
  facet_grid(view~stage,scales="free_y")+scale_color_manual(values=colors,
    labels=c(NPMLE="NPMLE / NPMLE start",Unimodal0="Zero-mode / zero-mode start",Truth="Generating prior",Realized="Realized causal effects"))+
  scale_linetype_manual(values=c(NPMLE=1,Unimodal0=1,Truth=1,Realized=3),guide="none")+
  scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none")+
  labs(title="Prior recovery in 18,000 simulated genes",subtitle=subtitle,
    x="Slider value",y="Prior probability",color=NULL,
    caption="Zero-mode restriction applies only to L=1 initialization. Online updates are unrestricted.\nSingle simulated dataset; independent SNPs. Lower row omits zero without renormalizing.")+
  theme_bw(base_size=11)+theme(legend.position="bottom",strip.text.y=element_text(angle=0),legend.box="vertical")+guides(color=guide_legend(ncol=2))
ggsave(file.path(out,"recovery_overview.png"),p,width=13,height=9,dpi=170)
ggsave(file.path(out,"recovery_overview.pdf"),p,width=13,height=9)
metrics <- r$metrics
metrics$initialization <- sub(":.*$","",metrics$method)
metrics$estimator <- sub("^[^:]*: ","",metrics$method)
metrics$extra_L1_fits <- ifelse(metrics$estimator=="Refreshed L1",18000L,0L)
metrics$multi_effect_fits <- ifelse(metrics$estimator %in% c("Raw L1","Start","Refreshed L1"),0L,18000L)
metrics$common_initial_L1_fits <- 18000L
metrics$extra_fit_after_multi <- 0L
write.csv(metrics,file.path(out,"recovery_and_work.csv"),row.names=FALSE)
write.csv(data.frame(delta=grid,generating_prior=r$truth,realized_prior=r$realized),file.path(out,"truth.csv"),row.names=FALSE)
audit <- data.frame(n_genes=nrow(r$design),n_null_genes=null_count,n_causal_effects=nrow(r$causal),
  target_pve_min=min(r$design$target_pve),target_pve_max=max(r$design$target_pve),
  max_signal_variance_error=max(abs(r$design$target_pve-r$design$genetic_variance)),
  l1_above_initial_iteration_budget=sum(r$diagnostics_l1$retried),multi_over_200_iterations=sum(r$diagnostics_multi$retried),
  multi_warning_count=sum(r$diagnostics_multi$warning_count),
  mean_true_causal_count=mean(r$design$n_causal),mean_active_fitted_effects=mean(r$diagnostics_multi$active))
write.csv(audit,file.path(out,"final_audit.csv"),row.names=FALSE)
print(audit);print(metrics[,c("method","tv_true","p_zero","n_below_1e6","extra_L1_fits","multi_effect_fits")],row.names=FALSE)
