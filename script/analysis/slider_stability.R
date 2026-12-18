#!/usr/bin/env Rscript
# Read-only audit of completed fixed-prior Slider scans on RCC.
# From /project2/mstephens/wdenault/susie_mix:
#   module load R/4.2.0
#   Rscript --vanilla script/analysis/slider_stability.R submit
# Or in an RCC R console at the project root, source this script or paste
# it once, then run main("pilot"). After checking the pilot, run main("submit").
# Other commands: pilot (small replay test), elbo (saved fits only),
# basis (sample counts only), report (rebuild the full run's tables).
# Repeating submit reuses validated gene checkpoints in the same audit version.
# Optional shell settings: SLIDER_SHARDS=240 SLIDER_PARALLEL=24 SLIDER_MEMORY=24
# Leave script and scan inputs in place while jobs are active.
#
# One job prepares targets from the full fit audit and delta summaries.
# Array jobs process the two priors together per gene. A final job writes
# the tables even if a worker was interrupted. No individual records are saved.
options(stringsAsFactors=FALSE)
Sys.umask("0077")
home <- "slider_fit_npmle_unimod"
current <- file.path(home,"current")
runtime <- file.path(home,"runtime")
window <- 10L                         # compare T-10,...,T (10 increments)
pip_cut <- 0.01                       # descriptive, not the convergence rule
replay_eps <- 1e-6                    # absolute, for ELBO and marginal PIP
check <- function(x,msg) if (!isTRUE(x)) stop(msg,call.=FALSE)
read_obj <- function(f) {
  check(file.exists(f),paste("Missing",f))
  readRDS(f)
}
k2 <- function(x) paste(x$gene,x$tissue,sep="\r")
k3 <- function(x) paste(x$method,k2(x),sep="\r")
bind <- function(x) {
  x <- Filter(function(z) is.data.frame(z) && nrow(z)>0,x)
  if (!length(x)) return(data.frame())
  fields <- unique(unlist(lapply(x,names)))
  z <- do.call(rbind,lapply(x,function(a) {
    for (v in setdiff(fields,names(a))) a[[v]] <- NA
    a[fields]
  }))
  rownames(z) <- NULL
  z
}
write_atomic <- function(path,writer) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  f <- tempfile("pending-",tmpdir=dirname(path))
  on.exit(unlink(f),add=TRUE)
  writer(f)
  check(file.rename(f,path),paste("Could not publish",path))
}
csv <- function(df,out,name) {
  write_atomic(file.path(out,paste0(name,".csv")),function(f)
    write.csv(df,f,row.names=FALSE,na=""))
}
rds <- function(obj,path) write_atomic(path,function(f)saveRDS(obj,f))
summaries <- function() file.path(home,"summaries",c("unimodal","npmle"),"delta_summary.rds")
audit_file <- file.path(current,"fit_audit.csv")
manifest_file <- file.path(current,"manifest.rds")
gate_file <- file.path(current,"SCAN_COMPLETE.rds")
scan_manifest <- function() {
  m <- read_obj(manifest_file)
  gate <- read_obj(gate_file)
  check(isTRUE(gate$complete) && identical(gate$run_id,m$run_id) &&
        nrow(m$genes)==gate$n_genes,"The completion gate and scan manifest disagree.")
  m
}

# The reused files can have different controls from current/manifest.rds.
# Get the actual cap, tolerance and run identifier per method, gene and tissue.
prepare <- function(out,mode,nshards,version) {
  m <- scan_manifest()
  a <- read.csv(audit_file,check.names=FALSE)
  fields <- c("method","index","gene","tissue","status","n","n_snps","niter",
              "fit_max_iter","fit_tol","source_run_id","converged","elbo")
  check(all(fields %in% names(a)),"The current fit audit lacks iteration controls or identifiers.")
  a <- a[a$status %in% c("ok","iteration_cap"),fields]
  check(!anyDuplicated(k3(a)) && setequal(a$method,c("npmle","unimodal")) &&
        all(a$converged==(a$status=="ok")) && all(a$fit_max_iter %in% c(100,1000)) &&
        all(a$niter<=a$fit_max_iter) && all(a$niter[!a$converged]==a$fit_max_iter[!a$converged]) &&
        all(a$gene==m$genes$gene[match(a$index,m$genes$index)]),
        "Missing or inconsistent fit status, gene identity or iteration limit.")
  a$n_cs <- a$n_hp <- a$n_positive <- 0L
  for (path in summaries()) {
    method <- basename(dirname(path))
    s <- read_obj(path)
    check(isTRUE(s$metadata$progress$complete) && !NROW(s$errors),
          paste(method,"delta summary is incomplete or has errors."))
    b <- as.data.frame(s$audit)
    b <- b[b$status=="ok",]
    d <- as.data.frame(s$results)
    ii <- which(a$method==method)
    v <- a[ii,]
    j <- match(k2(v),k2(b))
    check(!anyNA(j) && !anyDuplicated(k2(b)) && nrow(v)==nrow(b) &&
          all(v$converged==b$converged[j]),paste(method,"fit audit and delta summary disagree."))
    id <- match(k2(d),k2(v))
    check(!anyNA(id) && !anyDuplicated(paste(id,d$cs)) &&
          all(tabulate(id,nrow(v))==b$n_cs[j]) && all(d$converged==v$converged[id]) &&
          all(is.finite(d$purity)) && all(is.finite(d$cs_lfsr[d$purity>.50])),
          paste(method,"incomplete CS membership or delta scores."))
    a$n_cs[ii] <- b$n_cs[j]
    a$n_hp[ii] <- tabulate(id[d$purity>.50],nrow(v))
    a$n_positive[ii] <- tabulate(id[d$purity>.50 & d$cs_lfsr<.05],nrow(v))
    rm(s,b,d,v)
  }
  # All denominators below count gene-tissue pairs. Use a strict purity cutoff
  # only for the expression analysis. Replay every reported CS regardless of purity.
  split_key <- function(x) interaction(x$method,x$fit_max_iter,x$fit_tol,drop=TRUE)
  basis <- bind(lapply(split(a,split_key(a)),function(v) {
    cv <- v$converged
    hp <- v$n_hp>0
    pos <- v$n_positive>0
    data.frame(method=v$method[1],cap=v$fit_max_iter[1],tol=v$fit_tol[1],
      fitted=nrow(v),converged=sum(cv),capped=sum(!cv),
      converged_by_100=sum(cv & v$niter<=100),converged_after_100=sum(cv & v$niter>100),
      converged_any_cs=sum(cv & v$n_cs>0),capped_any_cs=sum(!cv & v$n_cs>0),
      primary_denominator=sum(cv & hp),primary_positive=sum(cv & pos),
      primary_after_100=sum(cv & hp & v$niter>100),
      primary_positive_after_100=sum(cv & pos & v$niter>100),
      capped_hp=sum(!cv & hp),capped_positive=sum(!cv & pos),
      all_hp=sum(hp),all_hp_positive=sum(pos))
  }))
  csv(basis,out,"plot_basis")
  print(basis,row.names=FALSE)
  if (mode=="basis") return(invisible(basis))
  target <- a[!a$converged & a$n_cs>0,]
  check(nrow(target)>0,"No capped fits with reported credible sets.")
  if (mode=="pilot") {
    # Keep up to two inexpensive fits per nonempty method / cap / tolerance.
    target <- bind(lapply(split(target,split_key(target)),function(v)
      head(v[order(v$n_snps*v$n,v$index,v$tissue),],2)))
  }
  target <- target[order(target$index,target$method,target$tissue),]
  rownames(target) <- NULL
  # Balance by approximate arithmetic cost. Never split a gene across workers.
  cost <- tapply(as.double(target$n)*target$n_snps*target$niter,target$index,sum)
  order_gene <- names(sort(cost,decreasing=TRUE))
  seqid <- seq_along(order_gene)-1L
  lane <- seqid %% nshards+1L
  flip <- (seqid %/% nshards) %% 2L==1L
  lane[flip] <- nshards+1L-lane[flip]
  target$shard <- lane[match(as.character(target$index),order_gene)]
  csv(target,out,"targets")
  inputs <- c(manifest_file,gate_file,audit_file,summaries())
  stamp <- paste(version,m$run_id,mode,window,paste(tools::md5sum(inputs),collapse="_"),sep="_")
  stamp <- gsub("[^A-Za-z0-9_-]","_",stamp)
  rds(list(target=target,basis=basis,stamp=stamp,run=m$run_id,mode=mode,nshards=nshards),
      file.path(out,"plan.rds"))
  message("Selected ",nrow(target)," fits from ",length(order_gene)," genes.")
}


# A normal scan stores the whole ELBO vector but only the final marginal PIPs.
# Observe the exact model state at the START of sweep j (= end of j-1).
# Rebind two local function copies. No edits to package namespaces or scan code.
monitored_fitter <- function(T,history) {
  ns <- asNamespace("susieRSlidePrior")
  original <- get("track_ibss_fit",ns)
  getpip <- get("susie_get_pip",ns)
  work <- get("susie_workhorse",ns)
  fit <- get("susie",ns)
  hook <- function(data,params,model,tracking,iter,...) {
    if (iter>1L && iter-1L>=T-window) {
      history[[as.character(iter-1L)]] <- as.numeric(getpip(model,
        prior_tol=params$prior_tol,prune_by_cs=FALSE))
    }
    original(data,params,model,tracking,iter,...)
  }
  environment(work) <- list2env(list(track_ibss_fit=hook),parent=environment(work))
  environment(fit) <- list2env(list(susie_workhorse=work),parent=environment(fit))
  fit
}

# Use the original numerical controls on the saved gene file, even for reused fits.
replay <- function(X,y,prior,settings,old) {
  T <- as.integer(old$niter)
  history <- new.env(parent=emptyenv())
  fun <- monitored_fitter(T,history)
  set.seed(settings$seed)
  replayed <- withCallingHandlers(
    em_fit(X,y,prior,settings,warm=NULL,fit_fun=fun),
    warning=function(w) {
      # A cap warning is expected. Keep all other warnings in the job log.
      if (grepl("IBSS algorithm did not converge|ELBO decreased by",conditionMessage(w)))
        invokeRestart("muffleWarning")
    })
  check(identical(colnames(replayed$alpha),colnames(old$alpha)) &&
        length(replayed$pip)==length(old$pip),"Replay SNP identity mismatch")
  same_iter <- isTRUE(replayed$niter==T && !replayed$converged)
  e <- if (length(replayed$elbo)==length(old$elbo))
    max(abs(replayed$elbo-old$elbo)) else Inf
  p <- max(abs(as.numeric(replayed$pip)-as.numeric(old$pip)))
  verified <- isTRUE(same_iter && is.finite(e) && is.finite(p) &&
                     e<=replay_eps && p<=replay_eps)
  audit <- data.frame(replay_niter=replayed$niter,replay_elbo_max_error=e,
                      replay_pip_max_error=p)
  if (!verified) return(list(audit=audit,P=NULL))
  history[[as.character(T)]] <- as.numeric(replayed$pip)
  P <- vapply(as.character((T-window):T),function(k) history[[k]],
              numeric(length(old$pip)))
  dim(P) <- c(length(old$pip),window+1L)
  check(all(is.finite(P)) && all(P>=0 & P<=1+1e-9),"Invalid marginal PIPs")
  list(audit=audit,P=P)
}

elbo_stats <- function(fit,r) {
  e <- as.numeric(fit$elbo)
  check(length(e)==r$niter && fit$niter==r$niter && all(is.finite(e)) &&
        !isTRUE(fit$converged) && length(fit$sets$cs)==r$n_cs &&
        abs(tail(e,1)-r$elbo)<1e-6,"Saved fit differs from audit")
  last <- tail(e,window+1L)
  D <- diff(last)
  x <- tail(D,1)
  list(summary=data.frame(last_elbo_delta=x,abs_last_over_tol=abs(x)/r$fit_tol,
      elbo_net_change=tail(last,1)-last[1],max_abs_elbo_step=max(abs(D)),
      negative_steps=sum(D<0),negative_last=x<0,
      tiny_negative_last=x<0 && abs(x)<r$fit_tol,
      would_meet_rule=x>=0 && x<r$fit_tol),
    steps=data.frame(iteration=seq.int(r$niter-window+1L,r$niter),
                     elbo=last[-1],elbo_delta=D))
}
pip_stats <- function(P,fit) {
  target <- P[,ncol(P)]
  movement <- abs(P[,-1,drop=FALSE]-P[,-ncol(P),drop=FALSE])
  from_end <- abs(P-target)
  span <- apply(P,1,function(x) max(x)-min(x))
  at <- which.max(span)
  top <- apply(P,2,which.max)
  snps <- colnames(fit$alpha)
  members <- fit$sets$cs
  components <- fit$sets$cs_index
  check(length(components)==length(members),"CS component index is missing")
  by_cs <- bind(lapply(seq_along(members),function(i) {
    ids <- members[[i]]
    lead <- ids[which.max(fit$alpha[components[i],ids])]
    data.frame(component=components[i],size=length(ids),lead_snp=snps[lead],
      lead_pip=target[lead],lead_min=min(P[lead,]),lead_max=max(P[lead,]),
      lead_range=span[lead],max_member_range=max(span[ids]))
  }))
  list(summary=data.frame(pip_last_max_change=max(movement[,ncol(movement)]),
       pip_max_step=max(movement),pip_max_from_start=max(from_end[,1]),
       pip_max_from_final=max(from_end),pip_max_range=max(span),
       snp_largest_range=snps[at],max_cs_member_range=max(by_cs$max_member_range),
       max_cs_lead_range=max(by_cs$lead_range),final_top_snp=snps[tail(top,1)],
       final_top_pip=max(target),top_snp_changed=length(unique(top))>1L,
       pip_range_lt_001=max(span)<pip_cut,pip_range_lt_005=max(span)<.05),
    steps=data.frame(max_pip_step=apply(movement,2,max),
       max_pip_from_final=apply(from_end[,-1,drop=FALSE],2,max),
       top_snp=snps[top[-1]],top_pip=apply(P[,-1,drop=FALSE],2,max)),
    cs=by_cs)
}
# Process one gene at a time and reuse its PLINK extraction across priors.
get_inputs <- function(m,rows,cov) {
  file <- file.path(m$cache,"inputs","genes",sprintf("gene_%06d.rds",rows$index[1]))
  x <- read_obj(file)
  check(x$metadata$index==rows$index[1] && x$metadata$gene==rows$gene[1] &&
        identical(as.character(cov$SAMPID),x$sample_ids) && nrow(cov)==length(x$count),
        "Expression input mismatch")
  cov$count <- x$count
  g <- em_extract(x$metadata,m$ready,m$settings,tempdir())$X
  list(cov=cov,geno=g,md5=ns_md5(file))
}
one_replay <- function(input,z,v,m,r) {
  if (inherits(input,"error")) stop(conditionMessage(input))
  check(identical(unname(z$input_md5),unname(input$md5)),"Input hash mismatch")
  s <- z$settings
  t <- r$tissue
  cov <- input$cov
  ph <- ia_pheno(cov[cov$SMTS==t,,drop=FALSE],rownames(input$geno),s$min_samples)
  check(ph$status=="ok" && identical(ph$ids,as.character(v$sample_ids)) &&
        length(ph$ids)==r$n,"Tissue sample mismatch")
  X <- input$geno[ph$ids,,drop=FALSE]
  sx <- colSums(X)
  keep <- sx>=s$min_n_rec & colSums(X*X)-sx*sx/nrow(X)>0
  X <- X[,keep,drop=FALSE]
  fit <- v$fit_slide_prior
  check(identical(colnames(X),v$snps) && identical(colnames(X),colnames(fit$alpha)) &&
        ncol(X)==r$n_snps,"SNP order or count mismatch")
  cnt <- cbind(colSums(X==0),colSums(X==1),colSums(X==2))
  check(isTRUE(all.equal(cnt,fit$genotype_counts[,as.character(0:2),drop=FALSE],
                         check.attributes=FALSE)),"Genotype counts mismatch")
  prior <- spe_prior(m$priors[[r$method]],t)
  check(isTRUE(all.equal(as.numeric(fit$delta_prior),prior,tolerance=1e-10)),
        "Fixed tissue prior mismatch")
  replay(X,ph$y,prior,s,fit)
}

diagnose <- function(z,m,r,input,elbo_only) {
  if (inherits(z,"error")) stop(conditionMessage(z))
  check(isTRUE(z$complete) && z$gene==r$gene && z$method==r$method &&
        z$index==r$index && z$run_id==r$source_run_id &&
        z$settings$max_iter==r$fit_max_iter && z$settings$tol==r$fit_tol,
        "Checkpoint identity or numerical settings mismatch")
  v <- z$tissues[[r$tissue]]
  check(v$status=="iteration_cap","Checkpoint was not capped")
  f <- v$fit_slide_prior
  e <- elbo_stats(f,r)
  r <- cbind(r,e$summary)
  ids <- r[c("method","gene","tissue","fit_max_iter","fit_tol")]
  steps <- cbind(ids[rep(1L,window),],e$steps)
  finish <- function(status,reason="",extra=NULL,pip=NULL) {
    a <- data.frame(r,diagnostic=status,reason=reason)
    if (!is.null(extra)) a <- cbind(a,extra)
    cs <- NULL
    if (!is.null(pip)) {
      a <- cbind(a,pip$summary)
      steps <- cbind(steps,pip$steps)
      cs <- cbind(ids[rep(1L,nrow(pip$cs)),],pip$cs)
    }
    list(results=a,steps=steps,cs=cs)
  }
  if (elbo_only) return(finish("elbo_only"))
  tryCatch({
    u <- one_replay(input,z,v,m,r)
    if (is.null(u$P)) return(finish("replay_mismatch","Endpoint or ELBO path mismatch",u$audit))
    finish("verified","",u$audit,pip_stats(u$P,f))
  },error=function(err) finish("replay_error",conditionMessage(err)))
}


load_runtime <- function() {
  for (n in c("common.R","scan_core.R","slide_prior_em_utils.R","fit_helpers.R"))
    sys.source(file.path(runtime,"scan",n),envir=environment(load_runtime))
}
setup_worker <- function(m) {
  load_runtime()
  check(identical(ns_load_environment(m$config),m$environment),
        "Use the same Slider, R and data.table environment as the scan.")
  cp <- file.path(m$cache,"inputs","covariates.rds")
  check(identical(ns_md5(cp),m$proof$covariates),"Changed covariate input")
  read_obj(cp)
}
read_part <- function(out,plan,idx) {
  f <- file.path(out,"genes",sprintf("gene_%06d.rds",idx))
  if (!file.exists(f)) return(NULL)
  x <- tryCatch(readRDS(f),error=function(e) NULL)
  if (is.null(x) || !identical(x$stamp,plan$stamp)) return(NULL)
  x
}
process_gene <- function(rows,m,cov,elbo_only) {
  input <- if (!elbo_only) tryCatch(get_inputs(m,rows,cov),error=identity)
  pieces <- list()
  for (method in unique(rows$method)) {
    z <- tryCatch(read_obj(file.path(current,method,"iteration_001","results",
                         sprintf("gene_%06d.rds",rows$index[1]))),error=identity)
    for (j in which(rows$method==method)) {
      r <- rows[j,]
      pieces[[as.character(j)]] <- tryCatch(diagnose(z,m,r,input,elbo_only),
        error=function(e) list(results=data.frame(r,diagnostic="saved_fit_error",
                                                   reason=conditionMessage(e))))
    }
    rm(z)
  }
  list(results=bind(lapply(pieces,"[[","results")),
       steps=bind(lapply(pieces,"[[","steps")),cs=bind(lapply(pieces,"[[","cs")))
}
worker <- function(out,shard,setup=setup_worker) {
  plan <- read_obj(file.path(out,"plan.rds"))
  m <- scan_manifest()
  check(identical(plan$run,m$run_id) && shard %in% seq_len(plan$nshards),"Invalid plan or shard")
  rows <- plan$target[plan$target$shard==shard,]
  if (!nrow(rows)) return(invisible(NULL))
  elbo_only <- plan$mode=="elbo"
  # If PLINK or the R installation is unavailable, diagnostics from the
  # saved ELBO remain possible using 'elbo' (no model library required).
  cov <- if (!elbo_only) setup(m)
  failures <- 0L
  for (rr in split(rows,rows$index)) {
    idx <- rr$index[1]
    prev <- read_part(out,plan,idx)
    if (!is.null(prev) && setequal(k3(prev$results),k3(rr)) &&
        all(prev$results$diagnostic %in% c("verified","elbo_only"))) next
    x <- process_gene(rr,m,cov,elbo_only)
    x$stamp <- plan$stamp
    rds(x,file.path(out,"genes",sprintf("gene_%06d.rds",idx)))
    bad <- !x$results$diagnostic %in% c("verified","elbo_only")
    failures <- failures+sum(bad)
    message("Gene ",idx,". ",nrow(rr)," fits. ",sum(bad)," problems.")
    if (any(bad)) message(paste(unique(x$results$reason[bad]),collapse="\n"))
    rm(x)
    invisible(gc(FALSE))
  }
  if (failures>0) stop(failures," fits failed validation. The report retains their status.")
}

report <- function(out) {
  plan <- read_obj(file.path(out,"plan.rds"))
  a <- plan$target
  parts <- lapply(unique(a$index),function(i) read_part(out,plan,i))
  d <- bind(lapply(parts,"[[","results"))
  if (nrow(d)) {
    check(!anyDuplicated(k3(d)) && all(k3(d) %in% k3(a)),"Unexpected result identity")
    ii <- match(k3(a),k3(d))
    for (field in setdiff(names(d),names(a))) a[[field]] <- d[[field]][ii]
    a$diagnostic[is.na(ii)] <- "missing"
  } else a$diagnostic <- "missing"
  step <- bind(lapply(parts,"[[","steps"))
  cs <- bind(lapply(parts,"[[","cs"))
  verified <- a$diagnostic=="verified"
  valid <- a$diagnostic %in% c("verified","elbo_only","replay_error","replay_mismatch")
  check(nrow(step)==window*sum(valid) && nrow(cs)==sum(a$n_cs[verified]),
        "Incomplete per-iteration or per-CS table.")
  csv(a,out,"fits")
  csv(step,out,"last_increments")
  if (!ncol(cs)) cs <- data.frame(method=character(),gene=character(),tissue=character(),
        fit_max_iter=integer(),fit_tol=numeric(),component=integer(),size=integer(),
        lead_snp=character(),lead_pip=numeric(),lead_min=numeric(),lead_max=numeric(),
        lead_range=numeric(),max_member_range=numeric())
  csv(cs,out,"cs_leads")
  csv(a[!a$diagnostic %in% c("verified","elbo_only"),],out,"issues")
  basis <- plan$basis
  strata <- list()
  value <- function(x,k) if(nrow(x) && k %in% names(x)) x[[k]] else numeric()
  stat <- function(x,k,f) {
    u <- value(x,k)
    if (!length(u)) return(NA_real_)
    as.numeric(f(u))
  }
  q95 <- function(x) quantile(x,.95,names=FALSE)
  for (i in seq_len(nrow(basis))) {
    b <- basis[i,]
    sel <- a$method==b$method & a$fit_max_iter==b$cap & a$fit_tol==b$tol
    for (group in c("any_CS","positive_CS")) {
      keep <- sel & (group=="any_CS" | a$n_positive>0)
      e <- a[keep & valid,]
      p <- a[keep & verified,]
      strata[[length(strata)+1L]] <- data.frame(
        method=b$method,cap=b$cap,tol=b$tol,subset=group,
        eligible=if (group=="any_CS") b$capped_any_cs else b$capped_positive,
        selected=sum(keep),elbo_read=nrow(e),pip_verified=nrow(p),
        issues=sum(keep & !a$diagnostic %in% c("verified","elbo_only")),
        median_signed_last=stat(e,"last_elbo_delta",median),
        median_abs_last=stat(e,"last_elbo_delta",function(x) median(abs(x))),
        p95_abs_last=stat(e,"last_elbo_delta",function(x) q95(abs(x))),
        median_abs_last_over_tol=stat(e,"abs_last_over_tol",median),
        frac_negative_last=stat(e,"negative_last",mean),
        frac_tiny_negative_last=stat(e,"tiny_negative_last",mean),
        frac_meeting_rule=stat(e,"would_meet_rule",mean),
        median_max_abs_elbo_step=stat(e,"max_abs_elbo_step",median),
        median_max_pip_range=stat(p,"pip_max_range",median),
        p95_max_pip_range=stat(p,"pip_max_range",q95),
        median_max_pip_step=stat(p,"pip_max_step",median),
        p95_max_pip_step=stat(p,"pip_max_step",q95),
        p95_cs_lead_range=stat(p,"max_cs_lead_range",q95),
        frac_pip_range_lt_001=stat(p,"pip_range_lt_001",mean),
        frac_pip_range_lt_005=stat(p,"pip_range_lt_005",mean),
        frac_top_snp_changed=stat(p,"top_snp_changed",mean))
    }
  }
  res <- bind(strata)
  csv(res,out,"summary")
  print(res[c("method","cap","subset","eligible","selected","elbo_read","pip_verified",
              "issues","median_abs_last","frac_pip_range_lt_001")],row.names=FALSE)
  info <- c(paste("Mode",plan$mode),paste("Source scan",plan$run),
    paste(nrow(a),"target fits,",sum(valid),"with saved ELBO,",sum(verified),"verified replays."),
    "plot_basis.csv gives full gene-tissue counts by original numerical controls, including both convergence statuses.",
    "primary_denominator and primary_positive reconstruct the top-left expression panel.",
    "The after_100 columns use actual iteration counts and the original tolerance of each fit.",
    "any_CS includes every capped fit reporting a set. positive_CS is its subset with at least one",
    "CS of minimum |r| > 0.50 and CS-level delta lfsr < 0.05 at the saved endpoint.",
    "last_increments.csv uses the saved signed ELBO difference at t versus t-1.",
    "The stopping rule for finite ELBO is a nonnegative increment strictly below fit_tol.",
    "PIP diagnostics require a cold replay with matching SNPs, iteration count, nonconvergence,",
    paste("full ELBO trajectory and final marginal PIPs within",replay_eps,"absolute error."),
    paste("The window has",window,"steps ending at the original cap, hence",window+1,"PIP vectors."),
    "pip_max_range is the largest single SNP's max-minus-min over the window, across all SNPs.",
    "pip_max_step uses adjacent iterations. pip_max_from_start compares endpoints.",
    "cs_leads.csv tracks the fixed final component lead of each reported CS using marginal PIP.",
    "Stability thresholds <0.01 and <0.05 refer to absolute probabilities, not convergence.",
    "A small late change does not establish stability beyond the cap or stability of delta lfsr.",
    "Blank estimates have no usable observations. Fractions use elbo_read or pip_verified.",
    "Check issues.csv for missing outputs, replay mismatches and read errors before interpretation.",
    "The 100 and 1000 settings apply to different sets of genes and use different tolerances.")
  writeLines(info,file.path(out,"README.txt"))
  if (any(res$issues>0)) stop("Partial results written. Inspect issues.csv, correct errors and repeat the submission.")
  message("Complete: ",normalizePath(out))
  invisible(res)
}


# Slurm launch with a frozen copy of this script. Only the audit output tree
# is written. Workers use the original PLINK memory contract.
launch <- function(mode,script,out) {
  check(nzchar(Sys.which("sbatch")),"Run on RCC with Slurm available.")
  check(file.exists(audit_file) && all(file.exists(summaries())),
        "Run from the susie_mix root after both complete delta summaries are available.")
  value <- function(name,default,maxval) {
    x <- as.integer(Sys.getenv(name,as.character(default)))
    check(is.finite(x) && x>=1 && x<=maxval,paste("Invalid",name))
    x
  }
  shards <- if(mode=="pilot") 4L else value("SLIDER_SHARDS",240L,900L)
  maxjobs <- min(shards,value("SLIDER_PARALLEL",24L,300L))
  memory <- value("SLIDER_MEMORY",24L,48L)
  check(memory %in% c(24L,48L),"SLIDER_MEMORY must be 24 or 48.")
  logdir <- file.path(out,"logs")
  dir.create(logdir,recursive=TRUE,showWarnings=FALSE)
  jobdir <- tempfile("submission-",tmpdir=out)
  dir.create(jobdir)
  copy <- file.path(jobdir,"audit.R")
  check(file.copy(script,copy),"Could not freeze the audit script")
  runner <- file.path(jobdir,"run.sh")
  writeLines(c("#!/usr/bin/env bash","set -eo pipefail",
    "module load R/4.2.0","module load gsl",
    "unset R_LIBS R_LIBS_USER","export R_LIBS_USER=/nonexistent/slider_fixed_prior_library",
    "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1",
    "export OMP_THREAD_LIMIT=1 RCPP_PARALLEL_NUM_THREADS=1",
    'if [[ -n "$SLURM_TMPDIR" ]]; then export TMPDIR="$SLURM_TMPDIR"; fi',
    'export SCAN_JOB_MEMORY_MIB="$SLURM_MEM_PER_NODE"',
    'export SCAN_PLINK_MEMORY_MIB=$((SLURM_MEM_PER_NODE * 3 / 4))',
    'export SUSIE_MIX_PROJECT_DIR="$PWD"',"umask 077",
    paste("exec Rscript --vanilla",shQuote(normalizePath(copy)),'"$1"',shQuote(mode),shards)
    ),runner)
  job <- function(stage,resources=character(),hours=23L) {
    args <- c("--parsable","--account=pi-dfreedman","--partition=caslake","--qos=caslake",
              "--cpus-per-task=1",paste0("--mem=",memory,"G"),sprintf("--time=%02d:00:00",hours),
              paste0("--job-name=sld_",stage),paste0("--chdir=",getwd()),
              paste0("--output=",logdir,"/",stage,"_%A_%a.log"),resources,runner,stage)
    reply <- system2("sbatch",shQuote(args),stdout=TRUE)
    id <- sub(";.*","",tail(reply,1))
    check(is.null(attr(reply,"status")) && length(id)==1 && grepl("^[0-9]+$",id),
          paste("Slurm submission failed:",paste(reply,collapse=" ")))
    message(stage," job ",id)
    id
  }
  prep <- job("prepare",hours=2L)
  if(mode!="basis") {
    array <- job("worker",c(paste0("--dependency=afterok:",prep),
                  "--kill-on-invalid-dep=yes",sprintf("--array=1-%d%%%d",shards,maxjobs)))
    job("collect",paste0("--dependency=afterany:",array),hours=3L)
  }
  message("Output: ",normalizePath(out))
}

# A pasted R session has no --file. Freeze only the audit definitions so
# workers do not inherit data, credentials or extra objects from the workspace.
slider_submit <- function(mode=c("pilot","full","basis","elbo")) {
  mode <- match.arg(mode)
  nm <- scan(text="home current runtime window pip_cut replay_eps check read_obj k2 k3
    bind write_atomic csv rds summaries audit_file manifest_file gate_file scan_manifest
    prepare monitored_fitter replay elbo_stats pip_stats get_inputs one_replay diagnose
    load_runtime setup_worker read_part process_gene worker report launch main slider_submit",what="",quiet=TRUE)
  env <- environment(main)
  stopifnot(all(nm %in% ls(env,all.names=TRUE)))
  f <- tempfile(fileext=".R")
  on.exit(unlink(f))
  writeLines(c("options(stringsAsFactors=FALSE)",'Sys.umask("0077")'),f)
  dump(nm,file=f,append=TRUE,envir=env)
  cat("\nif (sys.nframe()==0L) main(commandArgs(TRUE))\n",file=f,append=TRUE)
  invisible(parse(file=f))
  launch(mode,f,file.path("output","slider_stability",mode))
}

main <- function(args=character(),cli=FALSE) {
  help <- paste("Commands: submit | pilot | elbo | basis | report [pilot|elbo|full]",
                'In R, run main("pilot") to test, then main("submit") for the full audit.',
                'No jobs submitted by this help message.',sep="\n")
  if (!length(args) || args[1] %in% c("--help","-h")) {
    message(help)
    return(invisible(NULL))
  }
  stage <- args[1]
  script_path <- function() {
    arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
    check(length(arg)==1L,"Expected the path of the Rscript job.")
    normalizePath(sub("^--file=","",arg),mustWork=TRUE)
  }
  outdir <- function(mode) file.path("output","slider_stability",mode)
  if (stage %in% c("submit","pilot","elbo","basis")) {
    check(length(args)==1L,help)
    mode <- if(stage=="submit") "full" else stage
    if (!cli) return(slider_submit(mode))
    return(launch(mode,script_path(),outdir(mode)))
  }
  if (stage=="report") {
    mode <- if (length(args)==2L) args[2] else "full"
    check(mode %in% c("full","pilot","elbo"),help)
    return(report(outdir(mode)))
  }
  check(length(args)==3L && args[2] %in% c("full","pilot","elbo","basis"),help)
  mode <- args[2]
  out <- outdir(mode)
  switch(stage,
         prepare=prepare(out,mode,as.integer(args[3]),unname(tools::md5sum(script_path()))),
         worker=worker(out,as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))),
         collect=report(out),
         stop(help))
}
if (sys.nframe()==0L) {
  if (interactive()) main() else main(commandArgs(TRUE),cli=TRUE)
}
