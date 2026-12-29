# Rscript --vanilla weak_gtex/tests/test_fit.R, from the susie_mix project root.
file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
folder <- dirname(dirname(normalizePath(file,mustWork=TRUE)))
engine <- if (file.exists(file.path(folder,"fit_models.R"))) folder else "script/simulation_slider_small_delta"
source(file.path(engine,"fit_models.R"))
source(file.path(folder,"fit.R"))
if (!nzchar(Sys.getenv("SUSIER_LIBRARY")) && dir.exists("tmp/test_small_delta_engine_0.14.2/lib"))
  Sys.setenv(SUSIER_LIBRARY=normalizePath("tmp/test_small_delta_engine_0.14.2/lib"))
print(wg_load_models(bundle=folder))
runtime <- "slider_fit_npmle_unimod/runtime/scan"
source(file.path(runtime,"fit_helpers.R"))
source(file.path(runtime,"slide_prior_em_utils.R"))

# A disposable manifest exercises both archived numerical regimes and ensures
# that the saved full-precision vectors are used, even if the CSV rounded.
fixture <- tempfile("weak_scan_")
dir.create(file.path(fixture,"current/npmle"),recursive=TRUE)
dir.create(file.path(fixture,"runtime/scan"),recursive=TRUE)
stopifnot(file.copy(file.path(runtime,"fit_helpers.R"),file.path(fixture,"runtime/scan")))
current <- file.path(fixture,"current")
set.seed(81)
weights <- matrix(rexp(27*17),27L)
weights <- weights / rowSums(weights)
colnames(weights) <- sprintf("w_%02d",1:17)
tissues <- c("Kidney","Ovary","Prostate","Testis","Uterus","Vagina",paste0("t",1:21))
priors <- data.frame(tissue=tissues,weights)
genes <- data.frame(index=seq_len(18263),gene=paste0("g",seq_len(18263)))
profile <- spe_settings()
profile$max_iter <- 100L
profile$tol <- 1e-4
m <- list(run_id="test",environment=list(slider="0.3.0"),genes=genes,tissues=tissues,
          code=setNames(unname(tools::md5sum(file.path(runtime,"fit_helpers.R"))),"scan/fit_helpers.R"),
          settings=profile,priors=list(npmle=priors))
saveRDS(m,file.path(current,"manifest.rds"))
saveRDS(list(complete=TRUE,run_id="test"),file.path(current,"SCAN_COMPLETE.rds"))
write.csv(priors,file.path(current,"npmle/priors.csv"),row.names=FALSE)
audit <- transform(genes,method="npmle",fit_max_iter=ifelse(index<100,1000L,100L),
                   fit_tol=ifelse(index<100,1e-5,1e-4))
write.csv(audit[nrow(audit):1,],file.path(current,"fit_provenance.csv"),row.names=FALSE)
p <- wg_scan_profile(fixture)
stopifnot(identical(dim(p$priors),c(21L,17L)),all(p$priors==weights[7:27,]),
          identical(p$genes$gene,genes$gene),all(p$genes$fit_max_iter==audit$fit_max_iter))
audit$fit_tol[1] <- .001
write.csv(audit,file.path(current,"fit_provenance.csv"),row.names=FALSE)
stopifnot(inherits(try(wg_scan_profile(fixture),silent=TRUE),"try-error"))

# Compare each arm to its direct deployed call. Force a low-count genotype
# class at a noncausal variant. Preserve the caller's simulation RNG.
X <- matrix(rbinom(150*90,2,.35),150,90,dimnames=list(NULL,paste0("s",1:90)))
storage.mode(X) <- "double"
X[,4] <- rep(c(0,1),c(100,50))
w <- as.numeric(p$priors[1,])
for (cap in c(100L,1000L)) {
  s <- wg_fit_settings(cap,if(cap==100L) 1e-4 else 1e-5)
  y <- rnorm(nrow(X)) + if(cap==100L) X[,1]+.5*(X[,1]==1) else 0
  state <- .Random.seed
  fits <- suppressWarnings(suppressMessages(wg_fit(X,y,w,s)))
  stopifnot(identical(.Random.seed,state),identical(names(fits),c("additive","zero","npmle")))
  set.seed(1)
  invisible(sample(y))
  add <- suppressWarnings(susieR::susie(X,y,L=10,standardize=FALSE,
                    estimate_prior_method="EM",min_abs_corr=0,verbose=FALSE))
  check <- function(x,y) {
    for(n in c("alpha","pip","elbo","sets","delta","alpha_delta","niter"))
      stopifnot(isTRUE(all.equal(x[[n]],y[[n]],tolerance=1e-12)))
  }
  check(add,fits$additive)
  for (arm in c("npmle","zero")) {
    set.seed(1)
    prior <- if(arm=="npmle") w else as.numeric(seq_len(17)==9)
    ref <- suppressWarnings(suppressMessages(em_fit(X,y,prior,s,warm=NULL)))
    check(ref,fits[[arm]])
    stopifnot(fits[[arm]]$delta_forced[4],fits[[arm]]$niter<=cap)
  }
  stopifnot(all(fits$zero$delta==0),all(fits$zero$alpha_delta[,,-9]==0))
}
message("GTEx profile and direct three-arm fits passed under both scan budgets.")
