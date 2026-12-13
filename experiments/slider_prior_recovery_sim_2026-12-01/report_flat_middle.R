# Source after run_flat_middle.R completes; generates scientific figures and audit.
.src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.src<-.src[nzchar(.src)]
if(!length(.src)).src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
flat_report_dir<-if(length(.src))dirname(normalizePath(tail(.src,1),winslash="/"))else getwd()
out<-file.path(flat_report_dir,"results_18000_flat_middle_null20")
old_dir<-Sys.getenv("PSIM_RESULT_DIR",unset=NA_character_)
Sys.setenv(PSIM_RESULT_DIR=out)
source(file.path(flat_report_dir,"make_report.R"))
if(is.na(old_dir))Sys.unsetenv("PSIM_RESULT_DIR")else Sys.setenv(PSIM_RESULT_DIR=old_dir)
stopifnot(sum(r$design$is_null)==3600L,nrow(r$design)==18000L,
  all(r$design$n_causal[r$design$is_null]==0),all(r$design$target_pve[r$design$is_null]==0),
  all(r$design$n_causal[!r$design$is_null]%in%1:4),
  all(r$design$target_pve[!r$design$is_null]>=.15&r$design$target_pve[!r$design$is_null]<=.25),
  !any(r$causal$gene%in%r$design$gene[r$design$is_null]),
  all(r$truth[c(1,17)]==.01),all(r$truth[8:11]==.175),all(r$truth>0))
for(p in r$priors)stopifnot(length(p)==17L,all(is.finite(p)),all(p>=0),abs(sum(p)-1)<1e-10)
for(k in c("Unimodal0: Raw L1","Unimodal0: Refreshed L1","NPMLE: Frozen multi Unimodal0","Unimodal0: Frozen multi Unimodal0")) {
  p<-r$priors[[k]];stopifnot(all(diff(p[1:9])>=-1e-10),all(diff(p[9:17])<=1e-10))
}
batches<-readRDS(file.path(out,"batches.rds"))
stopifnot(identical(sort(unlist(batches,use.names=FALSE)),seq_len(18000L)),all(lengths(batches)==300L))

stages<-c("Original L=1 estimate","After 60 minibatch updates","Frozen likelihood refits")
rows<-list()
for(start in c("NPMLE","Unimodal0")) for(stage in stages) {
  estimated<-switch(stage,"Original L=1 estimate"=list(Estimate=r$initial[[start]]),
    "After 60 minibatch updates"=list(Estimate=r$priors[[paste0(start,": Online")]]),
    "Frozen likelihood refits"=list(Unrestricted=r$priors[[paste0(start,": Frozen multi NPMLE")]],
      `Zero mode`=r$priors[[paste0(start,": Frozen multi Unimodal0")]]))
  for(method in names(estimated))rows[[length(rows)+1L]]<-data.frame(start,stage,method,delta=grid,probability=estimated[[method]])
  rows[[length(rows)+1L]]<-data.frame(start,stage,method="Truth",delta=grid,probability=r$truth)
  rows[[length(rows)+1L]]<-data.frame(start,stage,method="Realized",delta=grid,probability=r$realized)
}
d<-do.call(rbind,rows)
d$stage<-factor(d$stage,levels=stages)
d$start<-factor(d$start,levels=c("NPMLE","Unimodal0"),labels=c("NPMLE start","Zero-mode start"))
d$marker<-ifelse(d$probability<1e-6,"Below 1e-6","At least 1e-6")
colors<-c(Estimate="#0072B2",Unrestricted="#D55E00",`Zero mode`="#009E73",Truth="black",Realized="grey65")
base_plot<-function(data,title,caption)ggplot(data,aes(delta,probability,color=method,group=interaction(method,segment)))+
  geom_line(aes(linetype=method),linewidth=.65)+geom_point(aes(shape=marker),size=1.5)+
  facet_grid(start~stage)+scale_color_manual(values=colors)+
  scale_linetype_manual(values=c(Estimate=1,Unrestricted=1,`Zero mode`=1,Truth=1,Realized=3),guide="none")+
  scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none")+
  labs(x="Slider value",y="Prior probability",color=NULL,title=title,
    subtitle="18,000 genes; 20% null; 1-4 causal SNPs in other genes; 15-25% total PVE; rho = 0.8",caption=caption)+
  theme_bw(base_size=11)+theme(legend.position="bottom",strip.text.y=element_text(angle=0))
d$segment<-"all"
p<-base_plot(d,"Prior recovery with a flat middle and positive tails",
  "Truth: 17.5% at each of -0.125, 0, 0.125, 0.25; 1% at each endpoint. Online updates are unrestricted.\nDots: below 1e-6; triangles: otherwise. Lines connect discrete probabilities; this is one simulated dataset.")
ggsave(file.path(out,"flat_middle_comparison.png"),p,width=14,height=8,dpi=170)
ggsave(file.path(out,"flat_middle_comparison.pdf"),p,width=14,height=8)
tail_data<-d[abs(d$delta)>=.5,];tail_data$segment<-ifelse(tail_data$delta<0,"left","right")
p_tail<-base_plot(tail_data,"Tail recovery (original probability scale)",
  "Only grid points with |delta| >= 0.5 shown; probabilities are not renormalized. Truth has 1% at each endpoint.")
ggsave(file.path(out,"flat_middle_tails.png"),p_tail,width=14,height=7,dpi=170)
ggsave(file.path(out,"flat_middle_tails.pdf"),p_tail,width=14,height=7)
metrics<-r$metrics
metrics$p_minus1<-vapply(metrics$method,function(k)r$priors[[k]][1],0)
metrics$p_plus1<-vapply(metrics$method,function(k)r$priors[[k]][17],0)
metrics$plateau_mass<-vapply(metrics$method,function(k)sum(r$priors[[k]][8:11]),0)
write.csv(metrics,file.path(out,"metrics_with_tails.csv"),row.names=FALSE)
baseline_file<-file.path(flat_report_dir,"results_18000_null20/result.rds")
if(file.exists(baseline_file)) {
  old<-readRDS(baseline_file)
  write.csv(rbind(transform(old$metrics,scenario="50% spike at zero; 20% null"),
    transform(r$metrics,scenario="Flat middle; 20% null")),file.path(out,"comparison_with_spiked_prior.csv"),row.names=FALSE)
}
writeLines(c("PASS: 18,000 genes; exactly 3,600 null; remaining genes have 1-4 causal SNPs and 15-25% target PVE.",
  "PASS: all 60 disjoint batches completed; 36,000 multi-effect fits; probabilities finite and normalized.",
  "PASS: truth has a four-point 17.5% plateau, 1% endpoints, and strictly positive support.",
  "PASS: all designated zero-mode fits have nondecreasing left and nonincreasing right probability masses."),file.path(out,"flat_middle_validation.txt"))
print(metrics[,c("method","tv_true","p_zero","p_minus1","p_plus1","plateau_mass")],row.names=FALSE)
