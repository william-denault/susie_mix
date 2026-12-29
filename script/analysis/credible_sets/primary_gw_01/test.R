# Run from an extracted bundle's parent, with REFIT_SCAN pointing at the frozen runtime.
source("primary_gw_01/run.R")
sd_load_models(bundle=bundle,setup=FALSE,need_data_table=TRUE)
impl <- new.env(parent=globalenv())
for(f in c("scan_core.R","slide_prior_em_utils.R","fit_helpers.R"))
  sys.source(file.path(Sys.getenv("REFIT_SCAN","slider_fit_npmle_unimod/runtime/scan"),f),envir=impl)
stopifnot(!covers(list(c(1,2)),1:2),covers(list(c(1,2),1),1:2))
S <- function(x) score(x,1L,c(2L,3L),2L,1L,c(2L,4L))
stopifnot(S(list(1,2))["positive"]==1,S(list(1,3))["negative"]==0,
          S(list(c(1,2)))["merged"]==1,S(list(4,1))["proxy"]==1,
          S(list(1,4))["negative"]==1,S(list(3,2,1))["positive"]==0,
          S(list(c(1,6),c(2,6)))["positive"]==0,S(list(2))["distinct"]==0)
set.seed(10)
X <- matrix(as.numeric(rbinom(240*30,2,.35)),240)
colnames(X) <- paste0("s",1:30);rownames(X) <- paste0("d",1:240)
X[,30] <- 0; X[1:6,30] <- 1
y <- 1.5*(X[,1]+.65*(X[,1]==1))+X[,2]+rnorm(240,sd=.4)
s <- impl$spe_settings();s$max_iter <- 100L;s$tol <- 1e-4
prior <- rep(1/17,17);set.seed(s$seed)
old <- impl$em_fit(X,y,prior,s)
inputs <- list(npmle=list(old=old,settings=s,prior=prior))
inputs$unimodal <- inputs$npmle
d <- list(X=X,y=y)
e <- engine(d,old,prior,s,impl,1L)
stopifnot(old$delta_forced[30],!old$delta_forced[1],length(e$full$native)>=2L,
  identical(e$free(1L),e$free(c(1L,30L))),length(arms(e,1L,1:30))==4L)
u <- test_region(d,inputs,impl,1L,1L,list(1L),native_sets(old),pilot=TRUE)
print(u$region)
stopifnot(u$region$status=="tested",nrow(u$events)>=1L,
   all(core_names %in% u$traces$arm),all(c("standalone","no_null_check") %in% u$traces$arm))
# Replay corruption must fail, including a change too small to alter the CS.
fake <- old;fake$pip[1] <- .85
stopifnot(inherits(try(check_replay(old,fake),silent=TRUE),"try-error"))
# A broad unfiltered set containing both cannot veto a separate retained target.
obj <- e$full
fake <- obj
fake$native <- list(1L);fake$before <- list(1L,1:30)
fake$dosage <- fake$loose <- fake$strict <- fake$native
tbl <- sem_bind(lapply(seq_along(core_names),function(i)
   track(if(i %in% c(2,3)) fake else obj,core_names[i],1L,2L,2L,1L,2L,colnames(X))))
stopifnot(readout(tbl)["reciprocal"]==1,!tbl$before_distinct_overlap[2])
tbl$native_negative[2] <- 0
stopifnot(readout(tbl)["reciprocal"]==0)
message("Synthetic refit, matching, convergence, forced-SNP and control checks passed.")
# Exercise actual region validation, a cached checkpoint and the CSV receipt.
r0 <- list(id=123L,gene="SIM",tissue="Skin",n=nrow(X),p=ncol(X),a_n=1L,a_raw=1L,
           s_n=length(native_sets(old)),s_raw=nrow(sem_cs(old)),u_n=length(native_sets(old)),a_leads="s1",
           a_converged=TRUE,s_converged=isTRUE(old$converged),primary="s1",a_pip=old$pip[1],
           a_tie=FALSE,mode="screen")
r0$s_leads <- paste(colnames(X)[with(sem_cs(old),lead_index[purity>.5])],collapse=";")
a <- old
a$sets <- list(cs=list(L1=1L),purity=data.frame(min.abs.corr=1,row.names="L1"),cs_index=1L)
a$converged <- TRUE
d$mean_read <- 1;d$median_read <- 1
stat <- abs(cor(X,y))*sqrt((nrow(X)-2)/(1-cor(X,y)^2))
v <- list(n=nrow(X),n_snps=ncol(X),snps=colnames(X),sample_ids=rownames(X),status="iteration_cap",
          min_pv=min(2*pt(stat,nrow(X)-2,lower.tail=FALSE)),mean_read=1,median_read=1,fit_slide_prior=old)
m0 <- list(tissues=list(Skin=v),settings=s,method="npmle")
z <- list(data=list(additive=list(Skin=list(susie_add=a,n_ind=nrow(X))),npmle=m0,unimodal=m0),
          hash=c(input="synthetic",npmle="synthetic"),design=function(...)d)
z$data$unimodal$method <- "unimodal"
impl$spe_prior <- function(...)prior
shared <- list(impl=impl)
r <- data.frame(r0,task=1L)
tmp <- tempfile();dir.create(tmp);dir.create(file.path(tmp,"done"))
load_gene <- function(shared,gene) {
  z$paths <- c(input="primary_gw_01/test.R");z$hash <- fingerprint(z$paths);z
}
worker(r,tmp,1,shared)
load_gene <- function(...)stop("Checkpoint was not restored")
worker(r,tmp,1,shared)
stopifnot(file.exists(file.path(tmp,"done","1.ok")),
          readtab(file.path(tmp,"parts","1","regions.csv"))$status=="tested")
message("Worker replay and restart checks passed.")
