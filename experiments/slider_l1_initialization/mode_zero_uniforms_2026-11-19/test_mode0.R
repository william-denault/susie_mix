# Meaningful local checks: the basis geometry, actual mixsqp recovery, saved-data
# filtering, numerical underflow, output shapes and comparison plots.
repo <- normalizePath(".", winslash="/", mustWork=TRUE)
folder <- file.path(repo,"experiments/slider_l1_initialization/mode_zero_uniforms_2026-11-19")
expr <- parse(file.path(folder,"compare_prior_densities_mode0.R"))
eval(expr[-length(expr)],globalenv())
base <- file.path(repo,"experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19")
helper <- new.env();source(file.path(base,"fit_mixsqp.R"),local=helper)
grid <- seq(-1,1,length.out=17);b <- slider_zero_uniform_basis()
stopifnot(identical(dim(b$B),c(17L,17L)),max(abs(colSums(b$B)-1))<1e-12,
  all(b$B>=0),identical(which(b$kernels$component=="point_mass_at_zero"),9L))
for(k in 1:17)stopifnot(slider_is_mode_zero(b$B[,k]),b$B[9,k]>0)
set.seed(523)
for(k in 1:100) {
  w <- rexp(17);w <- w/sum(w);p <- drop(b$B%*%w)
  stopifnot(slider_is_mode_zero(p),abs(sum(p)-1)<1e-12,p[9]>=p[8]+p[10]-1e-12)
  for(blend in c(.1,.2,.5,1)) {
    start <- (1-blend)*p+blend/17
    stopifnot(slider_is_mode_zero(start),abs(sum(start)-1)<1e-12,all(start>=blend/17-1e-12))
  }
}
# Smooth basis remains numerically identical to the previous script.
old <- new.env();expr0 <- parse(file.path(repo,"experiments/slider_l1_initialization/density_comparison_2026-11-19/compare_prior_densities.R"))
eval(expr0[-length(expr0)],old)
fine <- seq(-1,1,length.out=801);kernels <- data.frame(mode=seq(-1,1,length.out=33),left=.15,right=.15)
stopifnot(isTRUE(all.equal(slider_basis(grid,fine,kernels),old$slider_basis(grid,fine,kernels))))
L <- matrix(runif(17*50),50,17);w <- rep(1/17,17)
stopifnot(max(abs((L%*%b$B)%*%w-L%*%(b$B%*%w)))<1e-14)

# Categorical likelihoods have a known optimum in this discrete-uniform family.
counts <- 4*c(1:8,18,8:1);truth <- counts/sum(counts)
logL <- matrix(-1000,sum(counts),17)
logL[cbind(seq_len(nrow(logL)),rep(1:17,counts))] <- 0
logM <- slider_log_basis(logL,b$B)
stopifnot(all(is.finite(logM)),min(logM) < -900)
a <- helper$l1_mixsqp_fit(logM)
stopifnot(a$accepted,max(abs(drop(b$B%*%a$fit$x)-truth))<2e-5)
# No false claim that this is the full cone of zero-mode pmfs.
stopifnot(slider_is_mode_zero(rep(1/17,17)),1/17<2/17)

work <- tempfile("mode0_validation_",file.path(repo,"tmp"));dir.create(work)
root <- file.path(work,"fixture_run");res <- file.path(root,"reports/full/likelihoods")
dir.create(res,recursive=TRUE);dir.create(file.path(root,"code"))
file.copy(file.path(base,"fit_mixsqp.R"),file.path(root,"code"))
file.copy(file.path(base,"likelihood_helpers.R"),res)
writeLines('{"fixture_only":true}',file.path(root,"full_DONE.json"))
make <- function(tissue,mu,p=1e-8) {
  logbf <- -outer(mu,grid,"-")^2/(2*.16^2)
  ids <- paste0(tissue,"_",seq_along(mu));rownames(logbf) <- ids
  list(tissue=tissue,delta_grid=grid,log_L=logbf,log_BF=logbf,L=exp(logbf),
    log_scale=rep(0,length(ids)),log_null=rep(0,length(ids)),
    row_metadata=data.frame(row_id=ids,gene=ids,tissue=tissue,min_p_additive=p,
      neg_log10_min_p_additive=-log10(p),V=1))
}
xs <- list(make("Asymmetric",c(rnorm(200,0,.08),rexp(150,8))),
           make("Broad",rnorm(500,0,.3)),make("Filtered",rnorm(12),p=.2),make("Flat",rep(0,20)))
xs[[4]]$log_L[,] <- xs[[4]]$log_BF[,] <- 0;xs[[4]]$L[,] <- 1
index <- data.frame(tissue=vapply(xs,`[[`,character(1),"tissue"),rds=paste0("tissue_",seq_along(xs),".rds"))
write.csv(index,file.path(res,"tissue_index.csv"),row.names=FALSE)
for(i in seq_along(xs))saveRDS(xs[[i]],file.path(res,index$rds[i]))
source_files <- list.files(root,recursive=TRUE,full.names=TRUE);before <- tools::md5sum(source_files)
pdf(file.path(work,"printed.pdf"))
result <- suppressWarnings(compare_slider_densities(root,p_cutoff=.01,outdir=file.path(work,"comparison")))
stopifnot(all(result$diagnostics$accepted[result$diagnostics$tissue%in%c("Asymmetric","Broad")]),
  !any(result$diagnostics$accepted[result$diagnostics$tissue%in%c("Flat","Filtered")]),
  all(result$diagnostics$n_genes[result$diagnostics$tissue=="Filtered"]==0L),
  all(result$mode_profile$mode==0),all(result$weights$starting_weight>=.2/17-1e-12),
  all(abs(tapply(result$weights$starting_weight,interaction(result$weights$tissue,result$weights$model),sum)-1)<1e-12),
  identical(before,tools::md5sum(source_files)))
for(tissue in c("Asymmetric","Broad")) {
  z <- result$weights[result$weights$tissue==tissue & result$weights$model=="Unimodal",]
  stopifnot(slider_is_mode_zero(z$fitted_mass),slider_is_mode_zero(z$starting_weight))
}
for(m in c("smooth","unimodal")) {
  tab <- read.csv(file.path(result$outdir,paste0("starting_prior_",m,".csv")))
  stopifnot(identical(names(tab),c("tissue",sprintf("w_%02d",1:17))),
    max(abs(rowSums(tab[,-1])-1))<1e-12)
}
stopifnot(inherits(try(compare_slider_densities(root,outdir=result$outdir),silent=TRUE),"try-error"))

# Reuse a previously saved small gene-level likelihood fixture, without refitting.
fixture <- file.path(repo,"tmp/l1_workflow_b494312d3c77/run/reports/smoke/likelihoods")
native <- file.path(work,"saved_fixture");dir.create(file.path(native,"reports/full"),recursive=TRUE)
dir.create(file.path(native,"code"));file.copy(fixture,file.path(native,"reports/full"),recursive=TRUE)
file.copy(file.path(base,"fit_mixsqp.R"),file.path(native,"code"))
writeLines('{"fixture_only":true}',file.path(native,"full_DONE.json"))
real <- compare_slider_densities(native,p_cutoff=NULL,outdir=file.path(work,"saved_fixture_comparison"))
stopifnot(all(real$diagnostics$accepted),all(real$diagnostics$n_genes==3L))
dev.off()
cat("PASS: same Smooth basis; mode-0 discrete uniforms; known mixture optimum; stable likelihoods; filtering; fixed mode; normalized positive exports; input preservation; saved likelihood fixture; plots.\n")
cat("Artifacts:",work,"\n")
