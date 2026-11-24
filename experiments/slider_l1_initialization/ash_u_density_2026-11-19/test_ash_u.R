repo <- normalizePath(".",winslash="/")
folder <- file.path(repo,"experiments/slider_l1_initialization/ash_u_density_2026-11-19")
ex <- parse(file.path(folder,"fit_ash_u_density.R"));eval(ex[-length(ex)],globalenv())
base <- file.path(repo,"experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19")
helper <- new.env();source(file.path(base,"fit_mixsqp.R"),local=helper)
grid <- seq(-1,1,length.out=17)
b <- ash_u_basis(grid,seq(.125,1,.125))
stopifnot(identical(dim(b$B),c(17L,9L)),max(abs(colSums(b$B)-1))<1e-12,
  max(abs(b$B[,9]-c(1/32,rep(1/16,15),1/32)))<1e-12,
  identical(which(b$B[,1]==1),9L))
# Continuous uniforms put interval-overlap mass in cells; they do not count zero twice.
stopifnot(max(abs(b$B[,2]-c(rep(0,7),.25,.5,.25,rep(0,7))))<1e-12)
set.seed(608)
for(k in 1:50) {
  coef <- rexp(9);coef <- coef/sum(coef);s <- ash_u_segments(b$components,coef)
  stopifnot(abs(sum((s$right-s$left)*s$density)+coef[1]-1)<1e-12,
    max(abs(s$density-rev(s$density)))<1e-12,
    all(diff(s$density[s$left>=0])<=1e-12))
}
s <- ash_u_segments(b$components,c(1,rep(0,8)))
stopifnot(all(s$density==0))
stopifnot(inherits(try(ash_u_basis(grid,.0625),silent=TRUE),"try-error"))

# Known optimum for an identifiable three-component mixture.
small <- ash_u_basis(grid,c(.25,1));truth <- c(.2,.3,.5)
p <- drop(small$B%*%truth);counts <- round(1600*p)
stopifnot(max(abs(counts/1600-p))<1e-12)
logL <- matrix(-1000,sum(counts),17)
logL[cbind(seq_len(nrow(logL)),rep(1:17,counts))] <- 0
logM <- ash_u_log_components(logL,small$B)
ans <- helper$l1_mixsqp_fit(logM)
stopifnot(all(is.finite(logM)),ans$accepted,max(abs(ans$fit$x-truth))<2e-5)

# Test the complete file/report path using a small saved-data fixture.
work <- tempfile("ash_u_validation_",file.path(repo,"tmp"));dir.create(work)
root <- file.path(work,"run");res <- file.path(root,"reports/full/likelihoods")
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
xs <- list(make("Narrow",rnorm(400,0,.2)),make("Broad",runif(700,-.8,.8)),
  make("Filtered",rnorm(8),p=.2),make("Flat",rep(0,8)),make("Odd likelihood",rep(0,8)))
xs[[4]]$log_L[,] <- xs[[4]]$log_BF[,] <- 0;xs[[4]]$L[,] <- 1
xs[[5]]$log_L[,] <- xs[[5]]$log_BF[,] <- matrix(log(1+.5*grid),8,17,byrow=TRUE)
xs[[5]]$L[,] <- exp(xs[[5]]$log_BF)
index <- data.frame(tissue=vapply(xs,`[[`,character(1),"tissue"),rds=paste0("tissue_",seq_along(xs),".rds"))
write.csv(index,file.path(res,"tissue_index.csv"),row.names=FALSE)
for(i in seq_along(xs))saveRDS(xs[[i]],file.path(res,index$rds[i]))
sourcefiles <- list.files(root,recursive=TRUE,full.names=TRUE);before <- tools::md5sum(sourcefiles)
pdf(file.path(work,"printed.pdf"))
f <- suppressWarnings(fit_slider_ash_u(root,outdir=file.path(work,"with_spike")))
annotations <- ggplot2::ggplot_build(f$density_plot)$data[[4]]
stopifnot(nrow(annotations)==3L,all(is.finite(annotations$y)),all(annotations$label=="Fit unavailable"))
stopifnot(all(f$diagnostics$accepted[1:2]),!any(f$diagnostics$accepted[3:5]),
  all(f$weights$starting_weight>=1/85-1e-12),
  max(abs(tapply(f$weights$starting_weight,f$weights$tissue,sum)-1))<1e-12)
for(t in c("Narrow","Broad")) {
  s <- f$segments[f$segments$tissue==t,];d <- f$diagnostics[f$diagnostics$tissue==t,]
  stopifnot(abs(sum((s$right-s$left)*s$density)+d$p_zero-1)<1e-12)
}
g <- fit_slider_ash_u(root,include_zero=FALSE,tissues=c("Narrow","Broad"),floor_divisor=2,outdir=file.path(work,"no_spike"))
stopifnot(all(g$diagnostics$accepted),all(g$diagnostics$p_zero==0),
  all(abs(g$diagnostics$continuous_mass-1)<1e-12),all(g$weights$starting_weight>=1/34-1e-12))
tab <- read.csv(file.path(g$outdir,"starting_prior_ash_u.csv"))
stopifnot(identical(names(tab),c("tissue",sprintf("w_%02d",1:17))),max(abs(rowSums(tab[,-1])-1))<1e-12,
  identical(before,tools::md5sum(sourcefiles)))

# Previously saved small gene-level likelihoods; no new SuSiE fitting.
fixture <- file.path(repo,"tmp/l1_workflow_b494312d3c77/run/reports/smoke/likelihoods")
saved <- file.path(work,"saved_run");dir.create(file.path(saved,"reports/full"),recursive=TRUE)
dir.create(file.path(saved,"code"));file.copy(fixture,file.path(saved,"reports/full"),recursive=TRUE)
file.copy(file.path(base,"fit_mixsqp.R"),file.path(saved,"code"))
writeLines('{"fixture_only":true}',file.path(saved,"full_DONE.json"))
h <- fit_slider_ash_u(saved,p_cutoff=NULL,outdir=file.path(work,"saved_fit"))
stopifnot(all(h$diagnostics$accepted),all(h$diagnostics$n_genes==3))
dev.off()
cat("PASS: continuous interval integrals; symmetry and unimodality; point mass separated; known mixture optimum; underflow; filtering; symmetric-model identifiability; density area; positive normalized exports; saved likelihoods; input preservation.\n")
cat("Artifacts:",work,"\n")
