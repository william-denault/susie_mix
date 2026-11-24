# Local validation only: synthetic likelihoods and the existing tiny native fixture.
args <- commandArgs(TRUE)
repo <- normalizePath(if (length(args)) args[1] else ".", winslash = "/", mustWork = TRUE)
script <- file.path(repo, "experiments/slider_l1_initialization/density_comparison_2026-11-19/compare_prior_densities.R")
expr <- parse(script)
eval(expr[-length(expr)], envir = globalenv())
library(mixsqp)
library(ggplot2)
grid <- seq(-1, 1, length.out = 17)
fine <- seq(-1, 1, length.out = 10001)
set.seed(438)
shapes <- expand.grid(left = c(.125,.3,.75), right = c(.125,.3,.75))
for (mode in c(-1, -.1875, 0, .25, 1)) {
  b <- slider_basis(grid, fine, data.frame(mode = mode, shapes))
  integral <- colSums((b$D[-1, ] + b$D[-nrow(b$D), ])/2) * diff(fine)[1]
  stopifnot(max(abs(integral-1)) < 1e-6, max(abs(colSums(b$B)-1)) < 1e-12)
  w <- rexp(ncol(b$B)); w <- w/sum(w)
  d <- drop(b$D %*% w)
  stopifnot(all(diff(d[fine <= mode]) >= -1e-12),
            all(diff(d[fine >= mode]) <= 1e-12))
  L <- matrix(runif(17*50), 50, 17)
  stopifnot(max(abs((L %*% b$B) %*% w - L %*% (b$B %*% w))) < 1e-14)
}
smooth <- slider_basis(grid, fine, data.frame(mode = seq(-1,1,length.out=33), left=.2, right=.2))
stopifnot(max(abs(colSums((smooth$D[-1,]+smooth$D[-nrow(smooth$D),])/2)*diff(fine)[1]-1)) < 1e-6)

base <- file.path(repo, "experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19")
work <- tempfile("density_validation_", file.path(repo,"tmp")); dir.create(work, recursive=TRUE)
root <- file.path(work, "synthetic_run")
res <- file.path(root, "reports/full/likelihoods")
dir.create(res, recursive=TRUE); dir.create(file.path(root,"code"))
file.copy(file.path(base,"fit_mixsqp.R"), file.path(root,"code"))
file.copy(file.path(base,"likelihood_helpers.R"), res)
writeLines('{"fixture_only": true}', file.path(root,"full_DONE.json"))
make <- function(tissue, delta_hat, sd=.16, p=1e-8) {
  logbf <- -outer(delta_hat, grid, "-")^2/(2*sd^2)
  ids <- paste0(tissue, "_", seq_along(delta_hat))
  rownames(logbf) <- ids
  list(tissue=tissue,delta_grid=grid,log_L=logbf,log_BF=logbf,
    L=exp(logbf),log_scale=rep(0,length(ids)),log_null=rep(0,length(ids)),
    row_metadata=data.frame(row_id=ids,gene=ids,tissue=tissue,
       min_p_additive=p,neg_log10_min_p_additive=-log10(p),V=1))
}
xs <- list(
  make("Asymmetric", c(rnorm(220,-.2,.09), rnorm(480,.24,.13))),
  make("Unimodal", rnorm(500,.125,.12)),
  make("Filtered", rnorm(12,0,.15), p=.2),
  make("Flat", rep(0,20)))
xs[[4]]$log_L[,] <- xs[[4]]$log_BF[,] <- 0
xs[[4]]$L[,] <- 1
index <- data.frame(tissue=vapply(xs,`[[`,character(1),"tissue"),rds=paste0("tissue_",seq_along(xs),".rds"))
write.csv(index,file.path(res,"tissue_index.csv"),row.names=FALSE)
for (i in seq_along(xs)) saveRDS(xs[[i]],file.path(res,index$rds[i]))
pdf(file.path(work,"printed_plots.pdf"))
a <- suppressWarnings(compare_slider_densities(root,p_cutoff=1e-6,outdir=file.path(work,"synthetic_comparison")))
stopifnot(all(a$diagnostics$accepted[a$diagnostics$tissue %in% c("Asymmetric","Unimodal")]),
          !any(a$diagnostics$accepted[a$diagnostics$tissue %in% c("Filtered","Flat")]),
          all(a$diagnostics$profile_complete[a$diagnostics$accepted]),
          all(a$weights$starting_weight > 0),
          max(abs(tapply(a$weights$starting_weight, interaction(a$weights$tissue,a$weights$model), sum)-1)) < 1e-10,
          all(a$diagnostics$n_genes[a$diagnostics$tissue=="Filtered"]==0))
annotation <- ggplot_build(a$density_plot)$data[[3]]
stopifnot(nrow(annotation)==2L, all(is.finite(annotation$y)),
          all(grepl("Unavailable",annotation$label)))
for (m in c("smooth","unimodal")) {
  z <- read.csv(file.path(a$outdir,paste0("starting_prior_",m,".csv")))
  stopifnot(identical(names(z), c("tissue",sprintf("w_%02d",1:17))),
            max(abs(rowSums(z[,-1])-1)) < 1e-10,
            max(abs(as.matrix(z[z$tissue %in% c("Flat","Filtered"),-1])-1/17)) < 1e-12)
}
# The production reader's strict threshold and stable -log10 p handling.
h <- new.env(); source(file.path(res,"likelihood_helpers.R"),local=h)
stopifnot(nrow(h$read_l1_likelihoods(res,"Filtered",NULL)$L)==12L,
          nrow(h$read_l1_likelihoods(res,"Asymmetric",1e-8)$L)==0L)
for (model in c("Smooth","Unimodal")) for(tissue in c("Asymmetric","Unimodal")) {
  d <- a$densities[a$densities$model==model & a$densities$tissue==tissue,]
  stopifnot(abs(sum((head(d$density,-1)+tail(d$density,-1))/2*diff(d$delta))-1)<1e-4)
}
# Existing actual native L=1 test fits, not RCC/GTEx production data.
fixture <- file.path(repo,"tmp/l1_workflow_b494312d3c77/run/reports/smoke/likelihoods")
native <- file.path(work,"native_fixture_run")
dir.create(file.path(native,"reports/full"),recursive=TRUE)
dir.create(file.path(native,"code"))
file.copy(fixture,file.path(native,"reports/full"),recursive=TRUE)
file.copy(file.path(base,"fit_mixsqp.R"),file.path(native,"code"))
writeLines('{"fixture_only": true}',file.path(native,"full_DONE.json"))
b <- compare_slider_densities(native,p_cutoff=NULL,outdir=file.path(work,"native_comparison"))
stopifnot(all(b$diagnostics$accepted),all(b$diagnostics$n_genes==3L),
          all(b$diagnostics$profile_complete))
dev.off()
cat("PASS: normalized densities, unimodality, basis/likelihood identity, actual mixsqp fits, empty/flat handling, filtering, positive 17-point exports, native fixture and plots.\n")
cat("Test artifacts:",work,"\n")
