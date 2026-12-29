#!/usr/bin/env Rscript
# RCC or local. Use the archived scan code on synthetic inputs, no real data.
source("primary_refit/run.R")
sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
scan <- Sys.getenv("REFIT_SCAN","slider_fit_npmle_unimod/runtime/scan")
impl <- new.env(parent=globalenv())
for(k in c("scan_core.R","slide_prior_em_utils.R","fit_helpers.R"))
  sys.source(file.path(scan,k),envir=impl)
plan <- read_plan()
for(k in names(sub_tags)) stopifnot(all(plan[plan$gene=="CYP4F11",k]==sub_tags[[k]]))
s <- impl$spe_settings()
s$L <- 2L
s$max_iter <- 100L
prior <- rep(1/17,17)
set.seed(22)
X <- matrix(rbinom(100*24,2,.37),100)
storage.mode(X) <- "double"
colnames(X) <- c(unname(sub_tags),paste0("s",5:24))
rownames(X) <- paste0("donor",seq_len(nrow(X)))
y <- 2*(X[,1]+.85*(X[,1]==1))+.3*X[,2]+rnorm(100,sd=.6)
d <- list(X=X,y=y)
set.seed(s$seed)
old <- impl$em_fit(X,y,prior,s)
base <- fit_additive(d)
toy <- plan[1,,drop=FALSE]
toy$gene <- "synthetic"
a <- paired_fits(toy,d,old,prior,s,impl,base)
print(a$fits[,c("model","primary_pip","secondary_pip","both","distinct_tags")])
stopifnot(nrow(a$fits)==8L,nrow(a$filters)==24L,a$contrasts$p_sufficient_tags,
          a$contrasts$p_required_tags,!a$contrasts$secondary_only,
          a$contrasts$gain_s_primary_only>.5,a$targets$replay_pip<1e-8,
          all(a$components$all_fixed[a$components$model=="primary_only" &
                                      a$components$secondary_tag]))
bad <- old
bad$pip[1] <- .1
stopifnot(inherits(try(check_replay(old,bad),silent=TRUE),"try-error"))
tg <- make_targets(toy,old,X)
stopifnot(!score_sets(list(c(1,2)),tg)$both,score_sets(list(2,1),tg)$both,
          !score_sets(list(),tg)$both,!score_sets(list(1,4),tg)$both)
tg$O <- 4L
stopifnot(score_sets(list(2L,4L,1L),tg)$three_distinct,
          !score_sets(list(c(4L,2L),1L),tg)$three_distinct)
tg$LD <- union(tg$LD,2L)
stopifnot(!"primary_ld_fixed" %in% names(mask_plan(tg,ncol(X))))
# Force a rare genotype even with all SNPs permitted.
X[,24] <- rep(0:1,50)
set.seed(s$seed)
f <- impl$em_fit(X,y,prior,s)
q <- run_mask(list(X=X,y=y),f,prior,s,impl,2:24)
stopifnot(all(q$delta_forced[c(1,24)]),!q$delta_forced[2])
# Exercise input reconstruction on the full sample, then nested subsamples.
set.seed(43)
g <- list(gene="CYP4F11",X=X,ia_pheno=impl$ia_pheno,
  cov=data.frame(SUBJID=rownames(X),SMTS="Thyroid",total_read_count=1000,
       SEX=rep(1:2,50),count=round(20*exp(y/2))))
s$L <- 10L
full <- make_design(g,"Thyroid",s)
set.seed(s$seed)
orig <- impl$em_fit(full$X,full$y,prior,s)
rho <- abs(cor(full$X,full$y))
v <- list(status="ok",n=100L,n_snps=24L,sample_ids=rownames(X),snps=colnames(X),
  mean_read=full$mean_read,median_read=full$median_read,fit_slide_prior=orig,
  min_pv=min(2*pt(rho*sqrt(98/(1-rho^2)),98,lower.tail=FALSE)))
z <- list(gene=g$gene,method="npmle",settings=s,complete=TRUE,tissues=list(Thyroid=v))
pri <- data.frame(tissue="Thyroid",as.list(setNames(prior,impl$spe_columns())))
shared <- list(impl=impl,m=list(priors=list(npmle=pri,unimodal=pri)))
b <- sub_run(g,z,shared,reps=2L,n=c(67L,84L))
stopifnot(nrow(b$subsample_draws)==32L,all(b$subsample_summary$paired==2L))
# Exercise tissue loop, paired baseline, labelling, and the no-partner case.
g$gene <- "TSKS"
row <- plan[1,,drop=FALSE]
row$gene <- g$gene
row$other <- row$partner <- NA_character_
one <- process_gene(g,list(npmle=z,unimodal=z),shared,row)
stopifnot(length(one)==2L,all(is.na(one[[1]]$fits$partner_pip)),
          nrow(one[[1]]$tags)==16L)
# A third retained thyroid signal and identical primary proxies.
set.seed(77)
X3 <- matrix(as.numeric(rbinom(240*40,2,.37)),240)
colnames(X3) <- c(unname(sub_tags),paste0("s",5:40))
X3[,5] <- X3[,1]
d3 <- list(X=X3,y=1.8*(X3[,1]+.6*(X3[,1]==1))+.85*X3[,2]+1.2*X3[,4]+rnorm(240,sd=.5))
s$L <- 3L
set.seed(s$seed)
f3 <- impl$em_fit(X3,d3$y,prior,s)
res3 <- paired_fits(plan[1,,drop=FALSE],d3,f3,prior,s,impl,fit_additive(d3))
stopifnot(res3$targets$p_size==2L,res3$targets$other_size==1L,
          res3$fits$three_distinct[res3$fits$model=="full"],
          res3$fits$p_free[res3$fits$model=="primary_fixed"]==0,
          nrow(res3$fits)==10L)
# No secondary signal present in the saved reference, as for small intestine.
s$L <- 1L
dp <- list(X=X3,y=2*X3[,1]+rnorm(240,sd=.3))
set.seed(s$seed)
fp <- impl$em_fit(X3,dp$y,prior,s)
resp <- paired_fits(plan[3,,drop=FALSE],dp,fp,prior,s,impl,fit_additive(dp))
stopifnot(is.na(resp$contrasts$strict_pattern),resp$targets$S=="thyroid_tags")
# Exercise all 27 tissue labels and the cross-sample overlap bookkeeping.
g$gene <- "CYP4F11"
tiss <- c("Thyroid","Adrenal Gland",paste0("mock",3:27))
g$cov <- do.call(rbind,lapply(tiss,function(t) transform(g$cov,SMTS=t)))
shared$m$tissues <- tiss
z$tissues <- setNames(rep(list(v),length(tiss)),tiss)
across <- process_gene(g,list(npmle=z,unimodal=z),shared,plan[FALSE,,drop=FALSE])
u <- across[[1]]$cyp_all_tissues
stopifnot(nrow(u)==216L, all(u$shared_n_thyroid==100L),
          all(u$shared_n2_adrenal==u$n2),all(u$shared_n2_thyroid==u$n2))
message("Paired refit and subsample checks passed")
