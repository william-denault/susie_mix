# Clean extraction with REFIT_SCAN set to the verified scan implementation.
source("cyp_stability_v1/run.R")
sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
scan <- Sys.getenv("REFIT_SCAN","slider_fit_npmle_unimod/runtime/scan")
impl <- new.env(parent=globalenv())
for(k in c("scan_core.R","slide_prior_em_utils.R","fit_helpers.R"))
  sys.source(file.path(scan,k),envir=impl)
prev <- list(fits=reference("fits"),components=reference("components"))
stopifnot(nrow(prev$fits)==32)
for(i in seq_len(nrow(prev$fits))) {
  b <- prev$fits[i,]
  sub <- lapply(prev,pick,t=b$tissue,m=b$prior,nm=b$model)
  stopifnot(compare_saved(sub,prev,b$tissue,b$prior,b$model)==0)
}
set.seed(10)
s <- impl$spe_settings()
s$max_iter <- 100L
s$tol <- 1e-4
prior <- rep(1/17,17)
X <- matrix(as.numeric(rbinom(240*30,2,.35)),240)
colnames(X) <- c(unname(tags),"chr19_15935840_C_A_b38_C",paste0("s",6:30))
rownames(X) <- paste0("d",seq_len(nrow(X)))
X[,3] <- X[,2]
y <- 1.5*(X[,1]+.65*(X[,1]==1))+X[,2]+.90*X[,4]+rnorm(240,sd=.4)
d <- list(X=X,y=y)
set.seed(s$seed)
old <- impl$em_fit(X,y,prior,s)
rows <- list()
for(t in focus) {
  for(m in methods_cyp) {
    seed <- run_tissue(t,m,d,old,prior,s,impl)
    base <- pair(d,t,m,old,s,prior,impl,"replay",seed)
    ext <- pair(d,t,m,old,s,prior,impl,"extended",limit=110L)
    stopifnot(all(vapply(ext,function(a) a$fits$cap==110,TRUE)))
    rows <- c(rows,base,ext)
    if(m=="npmle") {
      bad <- seed
      bad$fits$secondary_pip[1] <- -.1
      stopifnot(inherits(try(compare_saved(base[[1]],bad,t,m,"full"),silent=TRUE),"try-error"))
    }
  }
  rows <- c(rows,additive_checks(d,t,old,verify=FALSE))
}
out <- collect_rows(rows)
stopifnot(nrow(out$fits)==72,nrow(out$filters)==288,nrow(out$tags)==432,
          sum(!is.na(out$fits$max_replay_error))==32,all(out$fits$max_replay_error[which(out$fits$stage=="replay")]<1e-6),
          sum(out$fits$prior=="standalone")==8,all(is.na(out$tags$pip[out$tags$tag=="proxy2"])))
dir <- "cyp_stability_v1_1234"
stopifnot(dir.create(dir))
out$inputs <- data.frame(source="synthetic",md5="fixture")
for (k in names(out)) write.csv(out[[k]],file.path(dir,paste0(k,".csv")),row.names=FALSE)
writeLines("fixture",file.path(dir,"provenance.txt"))
writeLines("1234",file.path(dir,"COMPLETE"))
message("All 72 synthetic comparisons passed.")
