# A single SNP, not its whole CS, is the intervention. The fixed mask is
# the intersection with original genotype-count eligibility in run_mask.
engine <- function(d,old,prior,s,impl,p,limit=1000L) {
  stopifnot(s$seed==1,s$max_iter==100L,s$tol==.0001,s$L==10,!s$standardize,
    s$estimate_prior_method=="EM",s$min_abs_corr==.5,s$min_obs==5,s$min_n_rec==5,
    isTRUE(all.equal(as.numeric(old$delta_prior),as.numeric(prior),tolerance=1e-10)))
  all <- seq_len(ncol(d$X))
  # Confirm the full 100-iteration replay, then extend only if capped.
  replay <- run_mask(d,old,prior,s,impl,all)
  err <- max(check_replay(old,replay))
  stopifnot(identical(isTRUE(replay$converged),isTRUE(old$converged)))
  s$max_iter <- as.integer(limit)
  cache <- new.env(parent=emptyenv())
  free <- function(allow) {
    allow <- sort(unique(allow))
    eff <- allow[!old$delta_forced[allow]]
    # Small key for masks with many free positions. Compare vectors on a cache hit.
    id <- paste(length(eff),sum(eff),sum(as.double(eff)^2),sep="_")
    if(exists(id,envir=cache,inherits=FALSE) && identical(cache[[id]]$idx,eff))
      return(cache[[id]]$profile)
    f <- if(length(allow)==length(all) && replay$converged) replay else
         run_mask(d,old,prior,s,impl,allow)
    z <- profile_fit(f,d)
    cache[[id]] <- list(idx=eff,profile=z)
    z
  }
  list(free=free,full=free(all),replay=err)
}
arms <- function(e,p,all) list(full=e$full,primary_fixed=e$free(setdiff(all,p)),
                                    all_fixed=e$free(integer()),primary_only=e$free(p))
# Use only NPMLE to define targets. In both priors evaluate these same variants.
test_region <- function(d,inputs,impl,p,anchors,A,old_sets,pilot=FALSE,limit=1000L,
                        add_reported=A) {
  X <- d$X; ids <- colnames(X); all <- seq_along(ids)
  make_engine <- function(z) engine(d,z$old,z$prior,z$settings,impl,p,limit)
  first <- make_engine(inputs$npmle)
  F <- first$full
  summary <- list(status="complete",ext_n=length(F$native),full_ok=F$converged,
      replay_error=first$replay,ext_iterations=F$iter,p_pip=F$pip[p],
      p_retained=any(hits(F$native,p)),p_is_lead=p %in% F$lead$j,
      p_delta=NA_real_,p_lfsr=NA_real_,p_tie=NA,targets=0L,uncertain=!F$converged)
  lead <- which(F$lead$j==p)
  if(length(lead)) {
    summary$p_delta <- F$lead$delta[lead[1]];summary$p_lfsr <- F$lead$lfsr[lead[1]]
    summary$p_tie <- F$lead$tied[lead[1]]
  }
  events <- traces <- list()
  done <- function(status) {
    summary$status <- status
    list(region=as.data.frame(summary),events=sem_bind(events),traces=sem_bind(traces))
  }
  if(!F$converged) return(done("full_cap"))
  if(length(F$native)<2L) return(done("below_two"))
  if(!summary$p_retained) return(done("primary_displaced"))
  # Do not count a primary fragment, a merged set or a pre-existing signal.
  ix <- which(!hits(F$native,p))
  ix <- ix[vapply(ix,function(i) !any(F$native[[i]] %in% flatten(A)),logical(1))]
  if(!length(ix)) return(done("no_new_target"))
  if(anyDuplicated(anchors)) return(done("ambiguous_anchors"))
  if(!covers(F$native,anchors)) return(done("background_displaced"))
  C <- arms(first,p,all)
  if(!all(vapply(C,function(a) a$converged,logical(1)))) summary$uncertain <- TRUE
  rp <- as.numeric(cor(X,X[,p])^2)
  block <- which(rp>=.8); stopifnot(p %in% block)
  U <- second <- standalone_fits <- NULL
  for(i in ix) {
    T <- F$native[[i]]; s <- F$lead$j[i];stopifnot(s %in% T)
    near <- which(as.numeric(cor(X,X[,s])^2)>=.8)
    one <- function(group) sem_bind(lapply(names(group),function(nm)
        track(group[[nm]],nm,p,T,s,anchors,near,ids)))
    z <- one(C)
    y <- readout(z); raw <- readout(z,"dosage")
    ok <- all(z$ok)
    # A second prior and the more expensive specificity controls are required
    # for every reciprocal hit. In the pilot also run them on negative targets.
    verify <- pilot || (ok && y[["reciprocal"]]==1)
    m <- list(i=i,secondary=ids[s],s_size=length(T),s_tie=F$lead$tied[i],
      s_delta=F$lead$delta[i],s_lfsr=F$lead$lfsr[i],s_cs_lfsr=F$lead$cs_lfsr[i],
      s_forced=inputs$npmle$old$delta_forced[s],
      s_all_forced=all(inputs$npmle$old$delta_forced[T]),p_ld_n=length(block),
      ps_r2=rp[s],max_ps_r2=max(rp[T]),original_overlap=any(hits(old_sets,T)),
      original_s=any(hits(old_sets,s)),
      original_separate=as.logical(score(old_sets,p,T,s,anchors,near)[["positive"]]),
      add_any_overlap=any(hits(add_reported,T)),add_any_lead=any(hits(add_reported,s)),core_ok=ok,necessary=y[["necessary"]],
      sufficient=y[["sufficient"]],reciprocal=y[["reciprocal"]],
      dosage=raw[["reciprocal"]],loose=readout(z,"loose")[["reciprocal"]],
      strict=readout(z,"strict")[["reciprocal"]],
      standalone_ok=NA,standalone_explains=NA,standalone_any_S=NA,secondary_ok=NA,secondary_specific=NA,
      ld_ok=NA,ld_loss=NA,u_ok=NA,u_reciprocal=NA,u_dosage=NA,
      preexisting_separate=any(z$before_distinct_overlap[c(2,3)]>0),
      merged_control=any(z$native_merged[c(2,3)]>0),
      survives_proxy_check=!any(z$native_proxy[c(2,3)]>0),
      pip_full=z$s_pip[1],pip_primary_fixed=z$s_pip[2],pip_all_fixed=z$s_pip[3],
      pip_primary_only=z$s_pip[4],reverse_drop=z$s_pip[1]-z$s_pip[2],
      forward_gain=z$s_pip[4]-z$s_pip[3],p_lost_fixed=!as.logical(z$native_P[2]),
      retained_fixed=as.logical(z$native_distinct_overlap[2]),
      retained_all_fixed=as.logical(z$native_distinct_overlap[3]))
    z$prior <- "npmle"
    if(verify) {
      # If S is already forced, these two rows are computational identities.
      groups <- list(secondary_fixed=first$free(setdiff(all,T)),secondary_only=first$free(T))
      if(!any(block %in% T)) groups$primary_ld_fixed <- first$free(setdiff(all,block))
      h <- one(groups);h$prior <- "npmle"
      m$secondary_ok <- all(h$ok[1:2])
      m$secondary_specific <- h$native_positive[1]==1 && h$native_negative[2]==1
      if(nrow(h)==3) {
        m$ld_ok <- h$ok[3];m$ld_loss <- h$native_negative[3]==1 && h$native_n[3]<length(F$native)
      }
      if(is.null(second)) {
        second <- make_engine(inputs$unimodal)
        U <- arms(second,p,all)
        summary$unimodal_replay_error <- second$replay
      }
      u <- one(U);u$prior <- "unimodal"
      m$u_ok <- all(u$ok);m$u_reciprocal <- readout(u)[["reciprocal"]]
      m$u_dosage <- readout(u,"dosage")[["reciprocal"]]
      if(is.null(standalone_fits)) standalone_fits <- list(standalone=standalone(d,0,limit),
                                            no_null_check=standalone(d,-Inf,limit))
      a <- one(standalone_fits);a$prior <- "standalone"
      m$standalone_ok <- all(a$ok)
      m$standalone_explains <- any(a$native_distinct_overlap==1 | a$dosage_distinct_overlap==1)
      m$standalone_any_S <- any(a$native_overlap==1 | a$dosage_overlap==1)
      z <- rbind(z,h,u,a)
    }
    z$i <- i;z$secondary <- ids[s]
    events[[length(events)+1]] <- as.data.frame(m,stringsAsFactors=FALSE)
    traces[[length(traces)+1]] <- z
  }
  summary$targets <- length(events)
  done(if(summary$uncertain) "restricted_cap" else "tested")
}
