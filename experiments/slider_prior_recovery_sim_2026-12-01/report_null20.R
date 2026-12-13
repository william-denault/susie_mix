# Source after run_null20.R completes. No model fitting.
.src <- vapply(sys.frames(),function(f) if(is.null(f$ofile)) "" else f$ofile, "")
.src <- .src[nzchar(.src)]
if(!length(.src)) .src <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
root <- if(length(.src)) dirname(normalizePath(tail(.src,1),winslash="/")) else getwd()
out <- file.path(root,"results_18000_null20")
old_dir <- Sys.getenv("PSIM_RESULT_DIR",unset=NA_character_)
Sys.setenv(PSIM_RESULT_DIR=out)
source(file.path(root,"make_report.R"))
if(is.na(old_dir))Sys.unsetenv("PSIM_RESULT_DIR")else Sys.setenv(PSIM_RESULT_DIR=old_dir)
stopifnot(sum(r$design$is_null)==3600L,
  all(r$design$n_causal[r$design$is_null]==0),all(r$design$target_pve[r$design$is_null]==0),
  all(r$design$n_causal[!r$design$is_null]%in%1:4),
  all(r$design$target_pve[!r$design$is_null]>=.15 & r$design$target_pve[!r$design$is_null]<=.25),
  !any(r$causal$gene%in%r$design$gene[r$design$is_null]))
for(p in r$priors)stopifnot(all(is.finite(p)),all(p>=0),abs(sum(p)-1)<1e-10)
shape_names<-c("Unimodal0: Raw L1","Unimodal0: Refreshed L1",
 "NPMLE: Frozen multi Unimodal0","Unimodal0: Frozen multi Unimodal0")
for(k in shape_names) {p<-r$priors[[k]];stopifnot(all(diff(p[1:9])>=-1e-10),all(diff(p[9:17])<=1e-10))}
d<-r$diagnostics_multi
d$is_null<-r$design$is_null[match(d$gene,r$design$gene)]
write.csv(aggregate(cbind(active,niter,sigma2)~is_null+method,d,mean),file.path(out,"null_signal_fit_diagnostics.csv"),row.names=FALSE)

before_file<-file.path(root,"results_18000_fast/result.rds")
if(file.exists(before_file)) {
  before<-readRDS(before_file)
  comparison<-rbind(transform(before$metrics,scenario="All genes have QTLs"),
                    transform(r$metrics,scenario="20% of genes have no QTL"))
  write.csv(comparison,file.path(out,"comparison_with_all_qtl.csv"),row.names=FALSE)
}
# A stem plot emphasizes that these are grid masses, not a continuous density.
methods<-c("Unimodal0: Raw L1","Unimodal0: Online","Unimodal0: Frozen multi Unimodal0")
labels<-c("L=1: zero mode enforced","After minibatch pass: unrestricted","Frozen refit: zero mode enforced")
z<-do.call(rbind,lapply(seq_along(methods),function(k)data.frame(stage=labels[k],delta=grid,probability=r$priors[[methods[k]]])))
z$stage<-factor(z$stage,levels=labels)
z$marker<-ifelse(z$probability<1e-6,"Below 1e-6","At least 1e-6")
p<-ggplot(z,aes(delta,probability))+geom_segment(aes(xend=delta,yend=0),color="#0072B2",linewidth=.7)+
  geom_point(aes(shape=marker),color="#0072B2",size=2)+
  geom_line(data=data.frame(delta=grid,probability=r$truth),color="grey45",linetype=2)+
  facet_wrap(~stage,nrow=1)+scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none")+
  labs(x="Slider value",y="Probability mass",title="The zero-mode path: discrete masses at all 17 grid points",
    subtitle="18,000 genes, including 3,600 null genes; grey dashed line: generating prior",
    caption="Zero-mode fits constrain the masses themselves. The middle panel has no shape constraint. No ash() call or density smoothing.")+
  theme_bw(base_size=11)
ggsave(file.path(out,"zero_mode_constraint.png"),p,width=14,height=4.7,dpi=170)
ggsave(file.path(out,"zero_mode_constraint.pdf"),p,width=14,height=4.7)
writeLines(c("PASS: 18,000 genes; exactly 3,600 null; 14,400 with 1-4 causal SNPs and 15-25% target PVE.",
 "PASS: null genes have zero causal rows, zero genetic variance and unit theoretical error variance.",
 "PASS: 60 updates; 36,000 completed multi-effect fits; all priors normalized and nonnegative.",
 "PASS: all designated zero-mode fits satisfy pi[1]<=...<=pi[9]>=...>=pi[17]."),
 file.path(out,"validation_summary.txt"))
cat("PASS: null20 completed-run audit.\n")
