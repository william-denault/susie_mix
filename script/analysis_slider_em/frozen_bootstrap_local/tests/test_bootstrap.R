# Run from the project root with mixsqp/ggplot2 available.
project<-normalizePath(".",winslash="/")
code<-file.path(project,"script/analysis_slider_em",c("frozen_refit_cached/helpers.R",
  "frozen_refit_cached/optimizer.R","frozen_bootstrap_local/bootstrap.R"))
for(file in code)source(file)
dir.create("tmp",showWarnings=FALSE)
root<-tempfile("frozen_boot_fixture_",tmpdir=file.path(project,"tmp"));dir.create(root)
grid<-seq(-1,1,length.out=17);genes<-paste0("G",1:6)
# Unequal effects per gene, interleaved rows, and a gene with zero active rows.
membership<-c(1L,2L,4L,5L,6L,2L,5L,1L,6L,5L,2L,5L)
M<-t(vapply(seq_along(membership),function(i).05+exp(-12*(grid-(i%%5-2)/8)^2),numeric(17)))
M<-M/rowMeans(M)
nlp<-c(NA,1,2,4,6,8)
cd<-data.frame(gene=genes[membership],tissue="Fixture",component=ave(seq_along(membership),membership,FUN=seq_along),
  V=.1,neg_log10_p=nlp[membership])
x<-list(tissue="Fixture",grid=grid,M=M,row_metadata=cd,
  genes=data.frame(gene=genes,tissue="Fixture",neg_log10_p=nlp,status="converged"))
dir.create(file.path(root,"input"))
input<-file.path(root,"input/input.rds");saveRDS(x,input);before<-unname(tools::md5sum(input))
groups<-fb_gene_rows(x);stopifnot(identical(lengths(groups),setNames(c(2L,3L,0L,1L,4L,2L),as.character(1:6))))
set.seed(123);rng_before<-.Random.seed;streams<-fb_streams(20261203,4)
draw<-fb_draw(6,streams[[1]])
stopifnot(identical(.Random.seed,rng_before),identical(draw,fb_draw(6,streams[[1]])))
args<-list(input_file=input,project_dir=project,code_files=code,n_boot=4L,update_every=2L,
  zero_pseudocount=2L,seed=20261203L,show_plots=FALSE,output_dir=file.path(root,"analysis"))
r<-do.call(bootstrap_frozen_all_genes,args)
stopifnot(r$complete,r$n_genes==6L,nrow(r$summary)==34L,all(r$counts$accepted==4L),
  file.exists(file.path(r$output_dir,"progress/after_000002/bootstrap_result.rds")),
  file.exists(file.path(r$output_dir,"plots/bootstrap_means_with_ci.png")),
  identical(before,unname(tools::md5sum(input))))
for(b in 1:4) {
  z<-readRDS(file.path(r$output_dir,"checkpoints",sprintf("bootstrap_%06d.rds",b)))
  stopifnot(length(z$draw)==6,identical(z$draw,fb_draw(6,streams[[b]])))
  freq<-tabulate(z$draw,nbins=6)
  for(method in c("NPMLE","Unimodal0")) {
    f<-z$methods[[method]]$fit
    # Independent weighted likelihood check: each entire gene is counted as
    # often as sampled; the fixed zero pseudocount penalty is added just once.
    row_loglik<-log(drop(M%*%f$prior))
    gene_loglik<-numeric(6)
    for(i in 1:6)gene_loglik[i]<-sum(row_loglik[membership==i])
    expected<-sum(freq*gene_loglik)+2*log(f$prior[9])
    stopifnot(abs(f$objective-expected)<1e-8,f$zero_pseudocount==2,
      f$n_components==sum(freq*c(2,3,0,1,4,2)))
    if(method=="Unimodal0")stopifnot(all(diff(f$prior[1:9])>=-1e-10),all(diff(f$prior[9:17])<=1e-10))
  }
}
for(method in c("NPMLE","Unimodal0")) {
  ss<-r$summary[r$summary$method==method,]
  qq<-quantile(r$weights[[method]][,9],c(.025,.975),names=FALSE)
  stopifnot(abs(sum(ss$bootstrap_mean)-1)<1e-12,abs(ss$ci_lower[9]-qq[1])<1e-12,
    abs(ss$ci_upper[9]-qq[2])<1e-12)
}
# Resume checks do not need repeated rendering; the initial run rendered all plots.
fb_plots<-function(...)invisible(NULL)
cp<-list.files(file.path(r$output_dir,"checkpoints"),full.names=TRUE)
mtime<-file.info(cp)$mtime;real_fit<-fc_fit
fc_fit<-function(...)stop("Accepted checkpoints must not be refitted")
r2<-do.call(bootstrap_frozen_all_genes,args)
stopifnot(identical(r$weights,r2$weights),identical(mtime,file.info(cp)$mtime))
# A partial paired checkpoint must retain the successful method and fit only the missing one.
z<-readRDS(cp[1]);saved_npmle<-z$methods$NPMLE;z$methods$Unimodal0<-NULL;saveRDS(z,cp[1])
calls<-0L;fc_fit<-function(...){calls<<-calls+1L;real_fit(...)}
r3<-do.call(bootstrap_frozen_all_genes,args)
stopifnot(r3$complete,calls==1L,identical(readRDS(cp[1])$methods$NPMLE,saved_npmle))
bad<-args;bad$seed<-1L
stopifnot(inherits(try(do.call(bootstrap_frozen_all_genes,bad),silent=TRUE),"try-error"))
# A failed method is recorded, other draws continue, and resume retries the same draw.
args$output_dir<-file.path(root,"failure_recovery");calls<-0L
fc_fit<-function(...){calls<<-calls+1L;if(calls==4L)stop("Injected bootstrap failure");real_fit(...)}
failed<-do.call(bootstrap_frozen_all_genes,args)
stopifnot(!failed$complete,sum(failed$counts$failed)==1L,all(failed$counts$attempted==4L),
  !file.exists(file.path(args$output_dir,"COMPLETE.txt")))
old_draw<-readRDS(file.path(args$output_dir,"checkpoints/bootstrap_000001.rds"))$draw
calls<-0L;fc_fit<-function(...){calls<<-calls+1L;real_fit(...)}
recovered<-do.call(bootstrap_frozen_all_genes,args)
stopifnot(recovered$complete,calls==1L,
  identical(readRDS(file.path(args$output_dir,"checkpoints/bootstrap_000001.rds"))$draw,old_draw))
cat("PASS: gene-cluster weighted likelihood, paired draws, fixed pseudocounts, pointwise intervals, RNG preservation, checkpoint resume and same-draw failure recovery.\n")
cat("Fixture output:",r$output_dir,"\n")
