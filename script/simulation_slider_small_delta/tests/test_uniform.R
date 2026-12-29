# Base R checks for pairing, priors and the extended design. No Slurm or donor data.
file <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(file)))
for (f in c("design","genotypes","uniform")) source(file.path(root,paste0(f,".R")))

s <- sd_settings("full","uniform")
previous <- sd_settings("full","previous")
d <- sd_design(s)
d0 <- sd_design(previous)
stopifnot(identical(s[names(previous)[!names(previous) %in% c("profile","magnitudes")]],
                    previous[!names(previous) %in% c("profile","magnitudes")]),
          identical(d0,d[1:92,]), nrow(d)==124L, s$n_rep*nrow(d)==49600L,
          all(sd_uniform_prior()==1/17),ncol(sd_uniform_prior())==17,
          identical(sort(unique(na.omit(d$magnitude)))[1:7],c(.05,.10,.20,.35,.50,.75,1)),
          all(table(d$k,d$pve,d$magnitude)==1L),sum(is.na(d$magnitude))==12L,
          all(d$cell==seq_len(nrow(d))), all(d$magnitude[93:124] %in% c(.75,1)),
          all(d$magnitude[!is.na(d$magnitude)]>0))
set.seed(342)
g <- list(eligible=1:10, X=matrix(rbinom(s$n*10,2,.31),s$n,10))
for (i in seq_len(s$n_rep)) {
  a <- sd_draw(g,i,s)
  stopifnot(identical(a,sd_draw(g,i,previous)))
  if (i%%2L==0L) stopifnot(all(a$signs==-b$signs), identical(a$mix,b$mix))
  b <- a
}
for (i in 1:2) {
  a <- sd_draw(g,i,s)
  b <- sd_draw(g,i,previous)
  for (j in seq_len(nrow(d))) {
    x <- d[j,]
    z <- sd_simulate(g$X,a,x)
    stopifnot(all(z$delta!=0),length(z$truth)==x$k,
              abs(var(z$y-sqrt(1-x$pve)*a$noise)-x$pve)<1e-9)
    if (j<=92L) stopifnot(identical(z,sd_simulate(g$X,b,d0[j,])))
    if (isTRUE(x$magnitude==1)) {
      G <- g$X[,z$truth,drop=FALSE]
      predictors <- G + sweep(1*(G==1),2,z$delta,"*")
      for (k in seq_len(x$k)) {
        expected <- if (z$delta[k]==1) 2*(G[,k]>=1) else 2*(G[,k]==2)
        stopifnot(all(predictors[,k]==expected))
      }
    }
  }
}
# Check the actual archived plan and prior-run seeds if available.
path <- "output/slider_small_delta/previous_full"
if (file.exists(file.path(path,"summary","replicates.rds"))) {
  p <- readRDS(file.path(path,"plan.rds"))
  p$settings <- s
  p$loci <- sd_locus_plan(p$source,s$n_rep,s$seed)
  p$loci$prior_tissue <- "uniform"
  p$design <- d
  ref <- sd_uniform_reference(p,path)
  for (i in seq_len(s$n_rep)) {
    u <- ref$truth[ref$truth$rep_id==i,]
    z <- sd_draw(list(eligible=seq_len(ref$qc$n_eligible[i]),X=g$X),i,s)
    stopifnot(all(z$b==u$beta_sign),all(z$signs*z$mix==u$delta))
  }
}
message("Uniform design and paired draws passed, including both signs at 0.75 and 1.00.")
