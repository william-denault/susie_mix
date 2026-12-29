# Indices below always refer to THIS tissue's frozen genotype column order.
# A target T is an extended full NPMLE set. s is the physical lead of T.
hits <- function(sets,v) vapply(sets,function(u) any(u %in% v),logical(1))
flatten <- function(x) unlist(x,use.names=FALSE)
key <- function(i) paste(sort(i),collapse=",")
native_sets <- function(f) {
  t <- sem_cs(f)
  stopifnot(all(is.finite(t$purity)))
  unname(lapply(f$sets$cs[which(t$purity>.5)],as.integer))
}
# An injective assignment prevents one broad set from counting for two anchors.
covers <- function(sets,anchors) {
  if(!length(anchors)) return(TRUE)
  if(anyDuplicated(anchors) || length(sets)<length(anchors)) return(FALSE)
  h <- which(hits(sets,anchors[1]))
  any(vapply(h,function(i) covers(sets[-i],anchors[-1]),logical(1)))
}
score <- function(sets,p,T,s,anchors,proxies) {
  hp <- hits(sets,p); ht <- hits(sets,T); hs <- hits(sets,s)
  separate <- function(idx) {
    any(vapply(which(idx & !hp),function(i)
      any(vapply(sets[hp & !ht],function(u) !any(u %in% sets[[i]]),logical(1))),logical(1)))
  }
  ss <- separate(hs)
  # Match prior leads to sets untouched by T. Reject merged and ambiguous targets.
  keep <- covers(sets[!ht],anchors)
  success <- ss && sum(ht)==1L && keep && !any(hp & ht)
  absent <- any(hp) && !any(ht) && keep
  c(n=length(sets),P=any(hp),S=any(hs),overlap=any(ht),merged=any(hp & ht),
    distinct=ss,distinct_overlap=separate(ht),background=keep,positive=success,
    negative=absent,proxy=any(hits(sets,proxies)),
    s_size=if(any(hs)) min(lengths(sets[hs])) else NA_real_)
}
# Keep the raw 95% set for detecting purity-only transitions. For a large
# failing set it suffices to find one pair below the cutoff. All passing
# dosage sets are checked exhaustively with a common correlation definition.
profile_fit <- function(f,d,slider=TRUE) {
  sets <- native_sets(f)
  unfiltered <- sd_unfiltered_sets(f,slider)
  stopifnot(all(vapply(sets,key,"") %in% vapply(unfiltered,key,"")))
  minima <- vapply(unfiltered,function(j) sd_exact_min(d$X,j,threshold=.49),0.0)
  stopifnot(all(is.finite(minima)),all(is.finite(f$elbo)))
  tab <- sem_cs(f); hi <- which(tab$purity>.5)
  j <- tab$lead_index[hi]
  tied <- vapply(hi,function(i) {
    a <- f$alpha[tab$component[i],f$sets$cs[[i]]]
    sum(abs(a-max(a))<=1e-12)>1L
  },logical(1))
  lead <- data.frame(j=as.integer(j),tied=tied,purity=as.numeric(tab$purity[hi]))
  if(slider && length(hi)) {
    z <- sem_cs_rows(f,NULL,"","",list(high_purity=.5))[hi,,drop=FALSE]
    lead$delta <- z$lead_delta_mean; lead$lfsr <- z$lead_lfsr
    lead$cs_lfsr <- z$cs_lfsr
  }
  list(native=sets,dosage=unfiltered[minima>.5],loose=unfiltered[minima>.49],
       strict=unfiltered[minima>.7],before=unfiltered,lead=lead,pip=sem_pip(f),
       var=f$sigma2,converged=isTRUE(f$converged),iter=length(f$elbo),elbo=tail(f$elbo,1))
}
filters <- c("native","dosage","loose","strict","before")
track <- function(obj,arm,p,T,s,anchors,proxy,ids) {
  z <- lapply(filters,function(nm) {
    a <- score(obj[[nm]],p,T,s,anchors,proxy)
    setNames(as.list(a),paste0(nm,"_",names(a)))
  })
  data.frame(arm=arm,ok=obj$converged,iter=obj$iter,p_pip=obj$pip[p],s_pip=obj$pip[s],
      s_max=max(obj$pip[T]),sigma2=obj$var,elbo=obj$elbo,
      native_leads=paste(ids[obj$lead$j],collapse=";"),
      native_sizes=paste(lengths(obj$native),collapse=";"),
      native_members=paste(vapply(obj$native,function(v) paste(ids[v],collapse=";"),""),collapse="|"),
      as.data.frame(do.call(c,z)),row.names=NULL)
}
core_names <- c("full","primary_fixed","all_fixed","primary_only")
readout <- function(tbl,filter="native") {
  r <- tbl[match(core_names,tbl$arm),,drop=FALSE]
  stopifnot(identical(r$arm,core_names))
  getv <- function(name) r[[paste0(filter,"_",name)]]
  n <- getv("n"); plus <- getv("positive"); minus <- getv("negative")
  # First two arms test necessity, last two test sufficiency.
  need <- plus[1] && minus[2] && n[1]>n[2]
  enough <- minus[3] && plus[4] && n[4]>n[3]
  c(necessary=need,sufficient=enough,reciprocal=need && enough)
}
# cold-start standalone comparison, changing only the null threshold
standalone <- function(d,threshold,limit=1000L) {
  set.seed(1L); invisible(sample(d$y))
  f <- susieR::susie(d$X,d$y,L=10,standardize=FALSE,estimate_prior_method="EM",
             coverage=.95,min_abs_corr=0,max_iter=limit,tol=.0001,n_purity=100,
             check_null_threshold=threshold,verbose=FALSE)
  stopifnot(identical(sem_snps(f),colnames(d$X)))
  profile_fit(f,d,FALSE)
}

