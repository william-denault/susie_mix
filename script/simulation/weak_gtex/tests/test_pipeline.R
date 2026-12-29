# Invoked via run.R test. Runs genuine fits on synthetic LD with temporary I/O.
wg_test <- function() {
  wg_load_models(bundle=folder,setup=TRUE)
  data.table::setDTthreads(1L)
  z <- wg_design()
  stopifnot(nrow(z)==3+36*length(wg_pve),sum(z$k)==72*length(wg_pve),nrow(wg_design(TRUE))==15,
            length(wg_groups(z))>nrow(z))
  root <- tempfile("weak_test_")
  stopifnot(dir.create(root))
  on.exit(unlink(root,recursive=TRUE))
  loci <- data.frame(rep_id=1:4,fit_max_iter=100L,fit_tol=1e-4,tissue="test")
  w <- rep(.02,17)
  w[9] <- 1-sum(w[-9])
  design <- subset(z,n==150 & (k==0 | (k==1 & pve==min(wg_pve) & magnitude==0) |
               (k==2 & pve==.1 & magnitude %in% c(0,.5))))
  plan <- list(design=design,mode="test",scale="gaussian",loci=loci,full_loci=loci,
    priors=matrix(w,1L,dimnames=list("test",NULL)))
  fake <- function(source,loc) {
    set.seed(loc$rep_id)
    X <- matrix(as.numeric(rbinom(600L*32L,2,.31)),600)
    colnames(X) <- paste0("v",seq_len(ncol(X)))
    wg_filter_genotypes(X,loc$rep_id)
  }
  groups <- fake(NULL,loci[1,])
  draw <- wg_draw(groups,1L)
  stopifnot(all(draw$signs == -wg_draw(groups,2L)$signs))
  for(i in seq_len(nrow(z))) {
    d <- z[i,]
    g <- groups[[as.character(d$n)]]
    t <- wg_phenotype(g$X,draw,d,"gaussian")
    stopifnot(length(t$truth)==d$k,all(abs(t$delta)==d$magnitude),
       isTRUE(all.equal(var(t$y-sqrt(1-d$pve)*draw$noise[seq_len(d$n)]),d$pve)))
    y <- wg_phenotype(g$X,draw,d,"rank")$y
    stopifnot(all(is.finite(y)),abs(mean(y))<1e-7)
  }
  for(i in 1:4) suppressMessages(suppressWarnings(wg_worker(plan,i,root,fake)))
  # A second attempt must not invoke PLINK or update a completed replicate.
  wg_worker(plan,1L,root,function(...) stop("read completed locus"))
  dest <- file.path(root,"summary")
  wg_collect(plan,root,dest)
  x <- read.csv(file.path(dest,"metrics.csv"))
  l <- read.csv(file.path(dest,"cs_transitions.csv"))
  idx <- function(x) x$k=="all" & x$n=="all" & x$pve=="all" & x$scenario=="all" &
    x$method=="npmle" & x$rule=="native" & x$cut==.5
  u <- x[idx(x),]
  t <- l[idx(l),]
  stopifnot(nrow(u)==1L,u$datasets==12L,u$causal==20L,u$net_cs==sum(t$net),
     sum(t$net_recovered)==u$gained-u$lost,all(is.na(x$power[x$scenario=="null"])),
     all(x$gain_pp[x$method=="additive" & x$scenario!="null"]==0),
     file.exists(file.path(dest,"COMPLETE")),file.size(file.path(dest,"purity.html"))>1000)
  message("Passed ",nrow(z)," phenotype definitions, synthetic fits, resume, counts and report.")
}
wg_test()
