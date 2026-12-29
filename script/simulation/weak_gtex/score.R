# Historical GTEx purity uses the package's reported minimum, which can
# be sampled for large sets. Check all SNP pairs in two sensitivity analyses.
# The no-filter row reconstructs active 95% sets directly from alpha.

wg_score_grid <- function() {
  data.frame(rule=c(rep("native",8L),"exact_native","dosage"),
             cut=c(0,.50,.60,.70,.80,.90,.95,.99,.50,.50))
}

# A single weakly correlated pair proves failure. Every pair must pass
# before accepting a set. Bound matrix dimensions for diffuse null loci.
wg_pass_ld <- function(X, ids, delta=NULL, block=128L) {
  if (length(ids)==1L) return(TRUE)
  columns <- function(idx) {
    G <- X[,idx,drop=FALSE]
    if (is.null(delta)) G else G + sweep(1*(G==1),2L,delta[idx],"*")
  }
  pass <- function(A,B=A) {
    r <- stats::cor(A,B)
    if (any(!is.finite(r))) stop("Undefined correlation within an active CS.")
    min(abs(r))>.50
  }
  if (length(ids)>16L && !pass(columns(ids[1:16]))) return(FALSE)
  if (length(ids)<=block) return(pass(columns(ids)))
  parts <- split(ids,ceiling(seq_along(ids)/block))
  for (i in seq_along(parts)) {
    A <- columns(parts[[i]])
    if (!pass(A)) return(FALSE)
    for (j in seq_len(i-1L)) if (!pass(A,columns(parts[[j]]))) return(FALSE)
  }
  TRUE
}

# Same definition as the frozen scan's sem_delta, normalized within
# the component and its CS. Mass at zero counts against either sign.
wg_cs_lfsr <- function(f, l, ids) {
  grid <- f$delta_grid
  tab <- matrix(f$alpha_delta[l,ids,,drop=FALSE],nrow=length(ids))
  w <- colSums(tab)
  stopifnot(length(grid)==length(w),all(is.finite(w)),all(w>=0),sum(w)>0)
  p <- w/sum(w)
  sum(p[grid==0]) + min(sum(p[grid<0]),sum(p[grid>0]))
}

wg_components <- function(f,X,method) {
  p <- ncol(X)
  L <- nrow(f$alpha)
  stopifnot(ncol(f$alpha)==p,length(f$V)==L,all(is.finite(f$V)),
            all(is.finite(f$alpha)),all(f$alpha>=0),
            all(abs(rowSums(f$alpha)-1)<1e-6),!isTRUE(f$null_index>0))
  if (method=="npmle") {
    stopifnot(identical(dim(f$delta),dim(f$alpha)),
              identical(dim(f$alpha_delta),c(dim(f$alpha),length(f$delta_grid))))
  }
  if (method=="zero") stopifnot(all(f$delta==0))
  slider <- method=="npmle" && any(f$delta!=0)
  cs <- lapply(seq_len(L),function(l) {
    a <- f$alpha[l,]
    j <- order(a,decreasing=TRUE)
    end <- match(TRUE,cumsum(a[j])>=.95,nomatch=p)
    sort.int(j[seq_len(end)])
  })
  # Ordinary SuSiE and the all-zero Slider branch deduplicate before
  # excluding inactive components. The flexible branch checks duplicates
  # *after* purity screening, so keep candidate components until then.
  active <- f$V>1e-9
  if (!slider) active <- active & !duplicated(cs)
  unfiltered <- which(active)
  unfiltered <- unfiltered[!duplicated(cs[unfiltered])]
  s <- f$sets
  reported <- numeric(L)
  if (length(s$cs)) {
    component <- s$cs_index
    pu <- s$purity
    if (!is.null(names(s$cs)) && all(names(s$cs) %in% rownames(pu)))
      pu <- pu[names(s$cs),,drop=FALSE]
    r <- pu[,"min.abs.corr"]
    stopifnot(length(component)==length(s$cs),!anyDuplicated(component),
              length(r)==length(s$cs),all(is.finite(r)),all(active[component]))
    for (i in seq_along(component)) {
      if (!identical(cs[[component[i]]],sort.int(as.integer(s$cs[[i]]))))
        stop("Reported CS differs from the alpha reconstruction for ",method)
    }
    reported[component] <- r
  }

  dosage <- exact <- logical(L)
  for (l in which(active)) {
    dosage[l] <- wg_pass_ld(X,cs[[l]])
    exact[l] <- if (slider) wg_pass_ld(X,cs[[l]],f$delta[l,]) else dosage[l]
  }
  passed <- which(exact)
  passed <- passed[!duplicated(cs[passed])]
  lfsr <- rep(1,L)
  if (method=="npmle") {
    for (l in which(active)) lfsr[l] <- wg_cs_lfsr(f,l,cs[[l]])
  }
  grid <- wg_score_grid()
  sets <- lapply(seq_len(nrow(grid)),function(i) {
    if (grid$cut[i]==0) return(unfiltered)
    if (grid$rule[i]=="exact_native") return(passed)
    if (grid$rule[i]=="dosage") return(unfiltered[dosage[unfiltered]])
    which(reported>grid$cut[i])
  })
  stopifnot(all(vapply(sets,function(x) !anyDuplicated(cs[x]),TRUE)))
  list(cs=cs,lfsr=lfsr,sets=sets,dosage=dosage)
}

# A high-purity overlap takes precedence. For the remaining sets, select
# the largest Jaccard overlap, breaking ties by additive component order.
wg_cs_overlap <- function(a,b,row,truth,compute) {
  counts <- c(overlap_high=0L,overlap_low_only=0L,disjoint=0L,low_covered=0L,
              low_subset=0L,low_smaller=0L,low_called05=0L,
              low_uncalled05_covered=0L,low_pass_raw=0L)
  if (!compute) {
    counts[] <- NA_integer_
    return(counts)
  }
  high <- a$cs[a$sets[[row]]]
  low <- a$cs[setdiff(a$sets[[1L]],a$sets[[row]])]
  for (l in b$sets[[row]]) {
    j <- b$cs[[l]]
    if (any(vapply(high,function(h) any(j %in% h),TRUE))) {
      counts["overlap_high"] <- counts["overlap_high"]+1L
      next
    }
    n <- vapply(low,function(h) sum(j %in% h),integer(1))
    if (!any(n>0L)) {
      counts["disjoint"] <- counts["disjoint"]+1L
      next
    }
    best <- which.max(n/(lengths(low)+length(j)-n))
    smaller <- length(j)<length(low[[best]])
    covered <- any(truth %in% j)
    called <- b$lfsr[l]<.05
    add <- c(overlap_low_only=1L,low_covered=covered,
             low_subset=smaller && n[best]==length(j),low_smaller=smaller,
             low_called05=called,low_uncalled05_covered=covered && !called,
             low_pass_raw=b$dosage[l])
    counts[names(add)] <- counts[names(add)]+add
  }
  stopifnot(sum(counts[1:3])==length(b$sets[[row]]))
  counts
}

# Recovery uses the union of true SNPs. Coverage counts each set separately.
# For a newly recovered true SNP, "no call" means none of its containing
# retained sets passed the lfsr cutoff. A whole fit is uncalled if called05=0.
wg_score <- function(fits,X,truth) {
  methods <- c("additive","zero","npmle")
  stopifnot(all(methods %in% names(fits)),is.matrix(X),length(truth)<=3L,
            !anyDuplicated(truth),all(truth %in% seq_len(ncol(X))))
  profiles <- setNames(lapply(methods,function(m) wg_components(fits[[m]],X,m)),methods)
  grid <- wg_score_grid()
  a <- profiles$additive
  hits <- function(cs) truth %in% unlist(cs,use.names=FALSE)
  baseline <- lapply(a$sets,function(i) hits(a$cs[i]))
  rows <- lapply(methods,function(m) {
    b <- profiles[[m]]
    values <- lapply(seq_len(nrow(grid)),function(row) {
      idx <- b$sets[[row]]
      cs <- b$cs[idx]
      found <- hits(cs)
      gained <- found & !baseline[[row]]
      called <- b$lfsr[idx]<.05
      c(n_cs=length(cs),covered=sum(vapply(cs,function(j) any(truth %in% j),TRUE)),
        recovered=sum(found),gained=sum(gained),lost=sum(!found & baseline[[row]]),
        size_sum=sum(lengths(cs)),called05=sum(called),called10=sum(b$lfsr[idx]<.10),
        gained_no_call05=sum(gained & !hits(cs[called])),
        wg_cs_overlap(a,b,row,truth,grid$cut[row]==.50))
    })
    data.frame(method=m,grid,do.call(rbind,values),row.names=NULL)
  })
  x <- do.call(rbind,rows)
  stopifnot(all(x$covered<=x$n_cs),all(x$recovered<=length(truth)),
            all(x$called05<=x$called10 & x$called10<=x$n_cs),
            all(x$gained-x$lost==x$recovered-rep(rows[[1]]$recovered,length(methods))))
  x
}
