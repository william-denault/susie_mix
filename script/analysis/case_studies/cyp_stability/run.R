#!/usr/bin/env Rscript
bundle <- "cyp_stability_v1"
methods_cyp <- c("npmle","unimodal")
for (f in c("helpers.R","slider_em_utils.R","models.R","score.R","contrast.R","inputs.R"))
  source(file.path(bundle,f),local=TRUE)

# The original workhorse and the same workhorse using Slider's stopping controls.
standalone <- function(d,cap,tol,threshold) {
  if (cap==100L && tol==.001) return(fit_additive(d))
  set.seed(1L)
  invisible(sample(d$y))
  susieR::susie(d$X,d$y,L=10,standardize=FALSE,estimate_prior_method="EM",
                min_abs_corr=0,coverage=.95,max_iter=cap,tol=tol,n_purity=100,
                check_null_threshold=threshold,verbose=FALSE)
}
reference <- function(k) read.csv(file.path(bundle,paste0("reference_",k,".csv")),stringsAsFactors=FALSE)
pick <- function(x,t,m,nm) x[x$tissue==t & x$prior==m & x$model==nm,,drop=FALSE]
compare_saved <- function(out,prev,t,m,nm) {
  a <- pick(prev$fits,t,m,nm)
  b <- pick(prev$components,t,m,nm)
  cols <- c("n","markers","n_cs","iterations","primary_pip","secondary_pip","partner_pip",
            "elbo","ell","s_cs_lbf","s_cs_tag_mass","s_cs_purity","max_free_primary_proxy_pip")
  x <- as.numeric(a[1,cols])
  y <- as.numeric(out$fits[1,cols])
  stopifnot(nrow(a)==1L,identical(is.na(x),is.na(y)),nrow(b)==a$n_cs,
            identical(a$s_status,out$fits$s_status),isTRUE(a$converged==out$fits$converged))
  err <- max(abs(x-y),na.rm=TRUE)
  key <- function(tab) sort(paste(tab$cs,tab$lead,tab$members))
  if(!is.finite(err) || err>=1e-6 || !identical(key(b),key(out$components)))
    stop("Job 66213724 did not replay for ",t," / ",m," / ",nm)
  err
}

# Proxy calls use the same tissue's observed dosage r-squared, including below 0.8.
summarize_one <- function(d,g,f,t,m,nm,stage,cap,tol,prev=NULL) {
  slider <- m!="standalone"
  a <- evaluate(f,d,g,nm,slider)
  err <- if(!is.null(prev)) compare_saved(a,prev,t,m,nm) else NA_real_
  a$fits$max_replay_error <- err
  a$fits$residual_variance <- f$sigma2
  a$fits$n_active <- sum(f$V>1e-9)
  cc <- a$components
  if(nrow(cc)) {
    tab <- sem_cs(f)
    cc$lead_r2_primary <- as.vector(cor(d$X[,tab$lead_index,drop=FALSE],d$X[,g$P])^2)
    cc$prior_variance <- f$V[tab$component]
    a$components <- cc
  }
  # Compare PIPs and coding for the primary, its two observed replacements and S.
  trace <- c(tags,proxy1="chr19_15935840_C_A_b38_C",proxy2="chr19_15958833_G_A_b38_G")
  a$tags <- data.frame(model=nm,tag_summary(f,d$X,trace,slider))
  lapply(a,function(v)if(nrow(v)) data.frame(tissue=t,prior=m,stage=stage,cap=cap,tol=tol,v,row.names=NULL) else v)
}

pair <- function(d,t,m,old,s,prior,impl,stage,prev=NULL,limit=1000L) {
  stopifnot(s$max_iter==100L,s$tol==1e-4,s$L==10,!s$standardize,s$min_abs_corr==.5,
            s$estimate_prior_method=="EM",s$min_obs==5,s$min_n_rec==5)
  g <- target(t,d$X,old)
  plan <- plans(t,g,ncol(d$X))
  if(stage=="replay") {
    stopifnot(!is.null(prev))
  } else {
    stopifnot(stage=="extended",limit>100L)
    s$max_iter <- limit
  }
  stopifnot("primary_ld_fixed" %in% names(plan))
  lapply(names(plan),function(nm) {
    f <- run_mask(d,old,prior,s,impl,plan[[nm]])
    if(nm=="full" && stage=="replay") check_replay(old,f)
    if(nm=="primary_fixed") stopifnot(identical(unname(which(old$delta_forced!=f$delta_forced)),g$P))
    summarize_one(d,g,f,t,m,nm,stage,s$max_iter,s$tol,prev)
  })
}

# The comparator is fitted once per tissue. The reference masks for the
# secondary and third sets use NPMLE definitions in the standalone rows.
additive_checks <- function(d,t,old,limit=1000L,verify=TRUE) {
  g <- target(t,d$X,old)
  lapply(c("workhorse","matched","extended","no_null_check"),function(stage) {
    cap <- if(stage %in% c("extended","no_null_check")) limit else 100L
    tol <- if(stage=="workhorse") .001 else .0001
    threshold <- if(stage=="no_null_check") -Inf else 0
    f <- standalone(d,cap,tol,threshold)
    stopifnot(identical(sem_snps(f),colnames(d$X)),all(is.finite(f$elbo)))
    a <- summarize_one(d,g,f,t,"standalone","susie_1_0",stage,cap,tol)
    if(verify && stage=="workhorse") {
      b <- reference("workhorse")
      b <- b[b$tissue==t,,drop=FALSE]
      cols <- c("iterations","primary_pip","secondary_pip","partner_pip","ell","elbo")
      err <- max(abs(as.numeric(b[1,cols])-as.numeric(a$fits[1,cols])))
      stopifnot(nrow(b)==1L,b$n==a$fits$n_cs,err<1e-6)
      a$fits$workhorse_replay_error <- err
    }
    a
  })
}
collect_rows <- function(rows) {
  keys <- names(rows[[1]])
  setNames(lapply(keys,function(k) sem_bind(lapply(rows,"[[",k))),keys)
}

main <- function() {
  a <- read_frozen()
  h <- reference("inputs")
  use <- h$source!="release"
  stopifnot(identical(unname(a$hashes[h$source[use]]),h$md5[use]))
  prev <- list(fits=reference("fits"),components=reference("components"))
  rows <- list()
  # Check all 32 archived fits before running any longer comparison.
  for(stage in c("replay","extended")) for(t in focus) {
    for(m in methods_cyp) {
      message(t," / ",m," / ",stage)
      z <- a$zz[[m]]
      d <- make_design(a$g,t,z$settings)
      if(m=="npmle") first <- d else stopifnot(identical(first,d))
      old <- check_slider(z$tissues[[t]],d)
      prior <- a$shared$impl$spe_prior(a$shared$m$priors[[m]],t)
      stopifnot(isTRUE(all.equal(as.numeric(old$delta_prior),prior,tolerance=1e-10)))
      rows <- c(rows,pair(d,t,m,old,z$settings,prior,a$shared$impl,stage,
                         if(stage=="replay")prev else NULL))
    }
    if(stage=="extended") rows <- c(rows,additive_checks(first,t,a$zz$npmle$tissues[[t]]$fit_slide_prior))
  }
  tables <- collect_rows(rows)
  stopifnot(nrow(tables$fits)==72L,sum(!is.na(tables$fits$max_replay_error))==32L,
            sum(!is.na(tables$fits$workhorse_replay_error))==2L,
            nrow(tables$tags)==432L,nrow(tables$filters)==288L,
            !anyDuplicated(tables$fits[c("tissue","model","prior","stage")]),
            identical(unname(a$hashes),unname(tools::md5sum(a$files))))
  tables$inputs <- data.frame(source=names(a$files),md5=unname(a$hashes))
  for(k in names(tables)) write.csv(tables[[k]],file.path(a$out,paste0(k,".csv")),row.names=FALSE,na="")
  writeLines(c(paste("RCC",a$id,"compares cyp27_v1_66213724 and 1,000-iteration cold fits."),
    capture.output(sessionInfo())),file.path(a$out,"provenance.txt"))
  writeLines(a$id,file.path(a$out,"COMPLETE"))
}
if(sys.nframe()==0L) main()
