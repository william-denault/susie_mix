# From the project root in the simulation R environment:
# Rscript --vanilla script/simulation_slider_small_delta/paired/test_purity.R
base <- "script/simulation_slider_small_delta"
for (f in c("metrics","design","fit_models","paired/purity"))
  source(file.path(base,paste0(f,".R")))
sd_load_models()

# Real model fits on synthetic hard calls. Test exact purities above 100 SNPs.
set.seed(13)
X <- matrix(rbinom(500*120,2,.3),500)
colnames(X) <- paste0("s",seq_len(ncol(X)))
X[,1:111] <- X[,1]
Y <- X[,1]+X[,112]+X[,114]*.2+rnorm(500)
truth <- list(truth=c(1,112),delta=c(0,0),beta_sign=c(1,1),maf=c(.3,.3))
prior <- sd_priors(file.path(base,"npmle.csv"))["Brain",]
f <- suppressMessages(sd_fit_models(X,Y,prior,list(L=5)))
f$uniform <- suppressMessages(sd_fit_models(X,Y,rep(1/17,17),list(L=5,mix=FALSE)))$slider
set.seed(50)
before <- .Random.seed
z <- sd_purity_audit(f,X,truth)
stopifnot(identical(before,.Random.seed), all(z$native_size_sum>100))
for (i in 1:3) {
  m <- z$method[i]
  s <- sd_score(f[[m]],if(m=="uniform") "slider" else m,truth)$performance
  stopifnot(s$n_cs==z$native_n_cs[i],s$covered==z$native_covered[i],
            s$recovered==z$native_recovered[i],s$size_sum==z$native_size_sum[i])
}

# Hand-built active sets. G1 and G2 disagree in dose but share carrier
# status, so their native coding can pass when common raw purity fails.
X <- cbind(rep(c(0,1,2,1,2),20),rep(c(0,2,1,2,1),20),
           matrix(rbinom(100*4,2,.35),100))
fake <- function(cs,keep,purity) {
  alpha <- t(vapply(cs,function(ids) {
    q <- numeric(ncol(X))
    q[ids] <- 1/length(ids)
    q
  },numeric(ncol(X))))
  list(alpha=alpha,V=rep(1,nrow(alpha)),null_index=0,
       sets=list(cs=cs[keep],cs_index=keep,purity=data.frame(min.abs.corr=purity)))
}
ad <- fake(list(1:2,3:4,5L),3L,1)
sl <- fake(list(1:2,3L,5L,6L),1:4,rep(1,4))
sl$delta <- matrix(0,4,6)
sl$delta[1,1:2] <- 1
sl$delta_grid <- c(0,1)
sl$alpha_delta <- array(c(sl$alpha*(1-sl$delta),sl$alpha*sl$delta),c(4,6,2))
b <- sd_purity_audit(list(additive=ad,slider=sl,uniform=sl),X,list(truth=c(1,3)))
stopifnot(with(b[2,], overlap_high==1L && overlap_low_only==2L && disjoint==1L &&
               low_subset==1L && low_identical==1L && low_pass_raw==1L &&
               low_covered==2L && low_called05==1L && low_uncalled05_covered==1L &&
               native_only==1L && raw_n_cs==3L && native_n_cs==4L))
for (m in c("ad","sl")) {
  g <- get(m)
  g$V[] <- 0
  g$sets <- list()
  stopifnot(length(sd_audit_sets(g,X,m=="sl")$cs)==0)
}
out <- tempfile()
u <- sd_purity_report(rbind(cbind(rep_id=1L,block=1L,cell=125L,k=2L,pve=.1,scenario="0.00",z),
                            cbind(rep_id=2L,block=1L,cell=125L,k=2L,pve=.1,scenario="0.00",b)),out)
stopifnot(with(u[u$method=="slider",], datasets==2 && low_coverage_pct==100 &&
               low_called05_pct==50 && low_pass_raw_pct==50))
message("Purity audit checks passed.")
