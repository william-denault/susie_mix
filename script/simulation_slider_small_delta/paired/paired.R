# Paired prior experiment. No saved coefficient, fit or phenotype is used as input.
# The source of the draws is the completed uniform_full design, including its
# 12 mixed-magnitude conditions. Only the 128 common conditions enter the curves.
paired_design <- function(settings, short=FALSE) {
  d <- sd_design(settings)
  zero <- d[d$scenario=="0.05",]
  zero$magnitude <- 0
  zero$scenario <- "0.00"
  zero$cell <- 125:140
  # The zero extension used the .05 fitting seed. Keep this convention.
  d$fit_cell <- d$cell
  zero$fit_cell <- d$cell[d$scenario=="0.05"]
  d <- rbind(d,zero)
  rownames(d) <- NULL
  stopifnot(identical(d$cell,1:140),all(table(d$k,d$pve,d$magnitude)==1L))
  if (short) d <- subset(d,pve==.2 & ((k %in% c(1,4) & magnitude %in% c(0,.05,.75,1)) |
                                      (k==4 & scenario=="mixed")))
  d
}

paired_priors <- function(folder, seed, original) {
  file <- file.path(folder,"npmle_21.csv")
  d <- read.csv(file)
  w <- as.matrix(d[sprintf("w_%02d",1:17)])
  rownames(w) <- d$tissue
  stopifnot(nrow(w)==21L, !anyDuplicated(d$tissue),all(d$method=="npmle"),
            !any(d$tissue %in% c("Kidney","Ovary","Prostate","Testis","Uterus","Vagina")),
            all(is.finite(w)),all(w>=0),max(abs(rowSums(w)-1))<1e-8)
  w <- w / rowSums(w)
  # Keep the 377 valid assignments. Conditional redraws use a separate seed
  # and do not consume any of the genotype or simulation random streams.
  old <- original$loci$prior_tissue
  stopifnot(identical(original$loci$rep_id,1:400),sum(old=="Kidney")==23L,
            all(old %in% c("Kidney",rownames(w))),
            isTRUE(all.equal(w,original$priors[rownames(w),],tolerance=1e-12)))
  change <- old=="Kidney"
  tissue <- old
  tissue[change] <- sd_geno_seed(seed+51000L,sample(rownames(w),sum(change),replace=TRUE))
  stopifnot(all(tissue %in% rownames(w)),!any(tissue=="Kidney"))
  list(weights=w,tissue=tissue,reassigned=change)
}

paired_reference <- function(folder, base="output/slider_small_delta") {
  path <- function(run,name) normalizePath(file.path(base,run,name),winslash="/",mustWork=TRUE)
  u <- readRDS(path("uniform_full","plan.rds"))
  old <- readRDS(path("previous_full","plan.rds"))
  s <- sd_settings("full","uniform")
  stopifnot(identical(s,u$settings),identical(sd_design(s),u$design),
            identical(u$priors,sd_uniform_prior()),
            identical(old$design,u$design[1:92,]),
            identical(old$loci[names(old$loci)!="prior_tissue"],
                      u$loci[names(u$loci)!="prior_tissue"]))
  priors <- paired_priors(folder,s$seed,old)
  loci <- sd_locus_plan(u$source,s$n_rep,s$seed)
  stopifnot(identical(loci,u$loci[names(loci)]))
  loci$prior_tissue <- priors$tissue
  loci$reassigned <- priors$reassigned
  file <- path("uniform_full","summary/replicates.rds")
  qc <- read.csv(path("uniform_full","summary/loci_qc.csv"))
  a <- readRDS(file)
  e <- subset(a$effects,method=="additive" & k==4 & pve==.10 & scenario=="mixed")
  truth <- e[order(e$rep_id,e$causal),c("rep_id","causal","delta","beta_sign","maf")]
  stopifnot(identical(truth$rep_id,rep(1:400,each=4)),identical(qc$rep_id,loci$rep_id),
            nrow(a$performance)==148800L)
  # Replay the random stream using the saved eligibility counts. The workers
  # subsequently verify these counts and the selected SNP MAFs from the GTEx X.
  draws <- lapply(1:400,function(i) {
    sd_draw(list(eligible=seq_len(qc$n_eligible[i]),X=matrix(0,s$n,1L)),i,s)
  })
  x <- a$effects[a$effects$method=="additive",]
  idx <- cbind(x$rep_id,x$causal)
  field <- function(nm) do.call(rbind,lapply(draws,"[[",nm))[idx]
  mag <- u$design$magnitude[x$cell]
  mag[is.na(mag)] <- field("mix")[is.na(mag)]
  stopifnot(all(field("b")==x$beta_sign),all(field("signs")*mag==x$delta),
            all(x$k==u$design$k[x$cell]),all(x$pve==u$design$pve[x$cell]))
  # No donor-level data enter the plan. The genotype loader also verifies
  # file metadata on each worker. The supplied gene list can have a new path.
  src <- u$source
  j <- which(basename(src$files$path)=="genes_protein_coding.txt")
  new <- normalizePath(file.path(folder,"genes_protein_coding.txt"),winslash="/",mustWork=TRUE)
  stopifnot(length(j)==1L, file.size(new)==src$files$bytes[j],
            all(src$loci$gene %in% readLines(new,warn=FALSE)))
  src$files$path[j] <- new
  src$files$mtime[j] <- as.numeric(file.mtime(new))
  message("Verified 400 loci and 21 NPMLE priors. Reassigned ",sum(loci$reassigned),
          " prior labels. All methods will be fitted from scratch.")
  list(settings=s,source=src,loci=loci,priors=priors$weights,versions=u$versions,
       libraries=u$libraries,r_version=u$r_version,
       reference=list(file=file,md5=unname(tools::md5sum(file)),qc=qc,truth=truth))
}

paired_truth <- function(X,draw,cell) {
  if (cell$scenario!="0.00") return(sd_simulate(X,draw,cell))
  i <- seq_len(cell$k)
  j <- draw$snps[i]
  G <- X[,j,drop=FALSE]
  u <- drop(scale(G) %*% draw$b[i])
  v <- var(u)
  if (!is.finite(v) || v<1e-12) return(NULL)
  signal <- sqrt(cell$pve/v)*u
  stopifnot(abs(var(signal)-cell$pve)<1e-8)
  list(y=signal+sqrt(1-cell$pve)*draw$noise,truth=j,delta=rep(0,cell$k),
       beta_sign=draw$b[i],maf=pmin(colMeans(G)/2,1-colMeans(G)/2))
}

# The uniform three-fit call stays identical to the archived engine. The fourth
# fit changes only the fixed delta weights and uses the very same X and y.
paired_models <- function(X,y,prior,s) {
  uniform <- s
  uniform$profile <- "uniform"
  f <- sd_fit_models(X,y,rep(1/17,17),uniform)
  f$uniform <- f$slider
  common <- list(L=min(s$L,ncol(X)),standardize=s$standardize,
                 estimate_prior_method=s$estimate_prior_method,coverage=.95,
                 min_abs_corr=.5,n_purity=100L,max_iter=s$max_iter,tol=s$tol)
  grid <- seq(-1,1,length.out=17)
  fit <- do.call(susieRSlidePrior::susie,c(list(X=X,y=as.numeric(y),min_obs=s$min_obs,
                     delta_grid=grid,delta_prior=as.numeric(prior/sum(prior))),common))
  fit$call <- NULL
  stopifnot(all(fit$delta_grid==grid),all(dim(fit$alpha_delta)==c(dim(fit$alpha),17L)),
            isTRUE(all.equal(as.numeric(fit$delta_prior),as.numeric(prior),tolerance=1e-10)),
            isTRUE(all.equal(as.numeric(fit$pi),rep(1/ncol(X),ncol(X)),tolerance=1e-10)),
            all(is.finite(fit$pip)),length(fit$pip)==ncol(X))
  f$slider <- sd_check_purity(fit,X,common,slider=TRUE)
  f
}

paired_cell <- function(g,draw,row,locus,priors,s) {
  truth <- paired_truth(g$X,draw,row)
  if (is.null(truth)) return(list(skipped="zero genetic variance"))
  stopifnot(locus$prior_tissue %in% rownames(priors),locus$prior_tissue!="Kidney")
  set.seed(s$seed + locus$rep_id*1000L + row$fit_cell)
  f <- paired_models(g$X,truth$y,priors[locus$prior_tissue,],s)
  z <- lapply(names(f),function(m) {
    b <- sd_score(f[[m]],if (m=="uniform") "slider" else m,truth)
    b$performance$method <- b$effects$method <- m
    b
  })
  common <- data.frame(rep_id=locus$rep_id,block=ceiling(locus$rep_id/2),
                       prior_tissue=locus$prior_tissue,row[c("cell","k","pve","scenario")],
                       row.names=NULL)
  add <- function(a) cbind(common[rep(1,nrow(a)),,drop=FALSE],a)
  perf <- add(sd_bind(lapply(z,"[[","performance")))
  audit <- add(sd_purity_audit(f,g$X,truth))
  i <- match(audit$method,perf$method)
  stopifnot(setequal(audit$method,c("additive","slider","uniform")),
            all(audit$native_n_cs==perf$n_cs[i]),all(audit$native_recovered==perf$recovered[i]),
            all(audit$native_covered==perf$covered[i]))
  out <- list(performance=perf,effects=add(sd_bind(lapply(z,"[[","effects"))),purity=audit)
  if (isTRUE(s$mix_snp_first)) {
    extra <- sd_mix_compare(f,g$X,truth)
    out <- c(out,lapply(extra,add))
  }
  out
}

# An independent check against the previously archived fits, after refitting.
compare_archived <- function(p,perf,eff,path) {
  ref <- p$reference
  stopifnot(identical(unname(tools::md5sum(ref$file)),ref$md5))
  archive <- readRDS(ref$file)
  compare <- function(x,y,causal=FALSE) {
    x <- x[x$scenario!="0.00" & x$method!="slider",]
    x$method[x$method=="uniform"] <- "slider"
    y <- y[y$rep_id %in% p$loci$rep_id & y$cell %in% p$design$cell,]
    keys <- c("rep_id","cell","method",if (causal) "causal")
    # "method" is a column name here and a formal argument of order().
    x <- x[do.call(order,unname(as.list(x[keys]))),]
    y <- y[do.call(order,unname(as.list(y[keys]))),]
    ids <- c(keys,"block","scenario","k","pve",if (causal) c("delta","beta_sign","maf"))
    stopifnot(identical(lapply(x[ids],unname),lapply(y[ids],unname)))
    list(x=x,y=y)
  }
  a <- compare(perf,archive$performance)
  b <- compare(eff,archive$effects,TRUE)
  tab <- sd_bind(lapply(c("additive","mix","slider"),function(m) {
    i <- a$x$method==m
    j <- b$x$method==m
    data.frame(method=if (m=="slider") "uniform" else m, paired_datasets=sum(i),
               changed_cs=sum(a$x$n_cs[i]!=a$y$n_cs[i]),
               changed_covered=sum(a$x$covered[i]!=a$y$covered[i]),
               changed_recoveries=sum(b$x$recovered[j]!=b$y$recovered[j]),
               max_abs_causal_pip_change=max(abs(b$x$pip[j]-b$y$pip[j])))
  }))
  write.csv(tab,file.path(path,"archived_uniform_checks.csv"),row.names=FALSE)
  print(tab,row.names=FALSE)
  if (any(tab$changed_cs | tab$changed_recoveries | tab$changed_covered | tab$max_abs_causal_pip_change>1e-6))
    warning("Review archived_uniform_checks.csv before interpreting the replay.")
}
