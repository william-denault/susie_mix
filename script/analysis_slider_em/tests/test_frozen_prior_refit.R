.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
source("script/analysis_slider_em/slider_em_utils.R")
source("script/analysis_slider_em/frozen_prior_refit_functions.R")
options(prior_recovery.run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_simulation.R")
prior<-psim_true(CONFIG);g<-psim_gene(7L,CONFIG);st<-psim_stats(g)
f<-susieRSlidePrior::susie(X=g$X,y=g$y,L=1,standardize=FALSE,min_obs=5,
  delta_grid=psim_grid(),delta_prior=prior,estimate_prior_variance=FALSE,
  estimate_residual_variance=FALSE,scaled_prior_variance=.2,residual_variance=.8,
  coverage=NULL,tol=1e-8,max_iter=100)
a<-fpr_extract(f);ll<-psim_likelihood(st,st$y,f$sigma2,f$V)
M<-exp(ll-psim_lse(ll+log(prior)))
stopifnot(max(abs(drop(a$M)-M))<1e-8)

# Prior-independent forced/null posterior mass must enter as an additive term.
freeL<-seq(.1,1,length.out=17);fixedL<-.3
normal<-fixedL+sum(prior*freeL)
fake<-list(delta_grid=psim_grid(),delta_prior=prior,V=1,
  alpha=matrix(c(sum(prior*freeL),fixedL)/normal,1,2),
  delta_prior_counts=matrix(prior*freeL/normal,1,17),
  delta_forced=c(FALSE,TRUE),input_p=2L,converged=TRUE)
af<-fpr_extract(fake)
stopifnot(max(abs(drop(af$M)-(fixedL+freeL)/normal))<1e-12)
candidate<-rep(1/17,17)
stopifnot(abs(drop(af$M%*%candidate)-(fixedL+sum(candidate*freeL))/normal)<1e-12)
bad<-fake;bad$delta_prior[1]<-0
stopifnot(inherits(try(fpr_extract(bad),silent=TRUE),"try-error"))
null<-fake;null$V<-0;null$delta_prior_counts[,]<-0
stopifnot(nrow(fpr_extract(null)$M)==0)

# Known optimum, exact shape constraint, and optional zero pseudocounts.
counts<-c(1:8,30,8:1);Mcat<-diag(17)[rep(1:17,counts),]
for(u in c(FALSE,TRUE)) {
  fit<-fpr_fit(Mcat,psim_grid(),u)
  stopifnot(max(abs(fit$prior-counts/sum(counts)))<1e-6)
  fit10<-fpr_fit(Mcat,psim_grid(),u,10L)
  ct<-counts;ct[9]<-ct[9]+10
  stopifnot(max(abs(fit10$prior-ct/sum(ct)))<1e-6)
}

# Multi-effect saved-coordinate ratios versus recomputed FINAL residual ratios.
f4<-psim_fit(g,prior,4L,CONFIG,.001);a4<-fpr_extract(f4)
con<-st$X%*%t(f4$alpha*f4$mu)+st$H%*%t(f4$alpha*f4$mu_delta)
res<-st$y-rowSums(con)
ll4<-t(vapply(seq_len(4),function(l)psim_likelihood(st,res+con[,l],f4$sigma2,f4$V[l]),numeric(17)))
M4<-t(apply(ll4,1,function(v)exp(v-psim_lse(v+log(prior)))))
diff<-apply(abs(M4-a4$M),1,max)
stopifnot(tail(diff,1)<1e-7)
cat("Saved-coordinate vs final-residual discrepancies by effect:",diff,"\n")

# End-to-end indexed checkpoint reader and separate output publication.
root<-file.path("tmp",paste0("frozen_refit_test_",format(Sys.time(),"%Y%m%d_%H%M%S")))
dir.create(file.path(root,"source/iteration_001/results"),recursive=TRUE)
dir.create(file.path(root,"source/inputs"))
write.csv(data.frame(index=1L,gene="TEST"),file.path(root,"source/inputs/genes.csv"),row.names=FALSE)
cp<-list(complete=TRUE,iteration=1L,index=1L,gene="TEST",tissues=list(Tissue=list(status="ok",
  snps=colnames(f$alpha),sample_ids=as.character(seq_len(nrow(g$X))),n=nrow(g$X),fit_slide_prior=f)))
saveRDS(cp,file.path(root,"source/iteration_001/results/gene_000001.rds"))
s<-list(project_dir=root,results_root="source",iteration=1L,output_dir="output",tissues=NULL,
        converged_only=FALSE,zero_pseudocount=0L,display_plots=FALSE)
result<-fpr_run(s)
stopifnot(file.exists(file.path(result$output_dir,"refit.rds")),nrow(result$priors)==34)
cat("PASS: native L=1 likelihood recovery; forced/null offsets; zero-prior rejection; zero-V exclusion;\n",
 "known unrestricted/unimodal optima; 10 pseudocounts; indexed input and output plots.\n")
