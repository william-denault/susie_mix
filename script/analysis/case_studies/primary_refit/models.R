# Paired perturbations of the prior on delta. Keep every genotype column.
make_design <- function(g, t, s) {
  ph <- g$ia_pheno(g$cov[g$cov$SMTS==t,,drop=FALSE],rownames(g$X),s$min_samples)
  stopifnot(ph$status=="ok",!anyDuplicated(ph$ids),all(is.finite(ph$y)))
  X <- g$X[ph$ids,,drop=FALSE]
  sx <- colSums(X)
  keep <- sx >= s$min_n_rec & colSums(X*X)-sx*sx/nrow(X)>0
  X <- X[,keep,drop=FALSE]
  stopifnot(nrow(X)==length(ph$y),all(X %in% 0:2),ncol(X)>0L,!anyDuplicated(colnames(X)))
  list(X=X,y=ph$y,mean_read=ph$mean_read,median_read=ph$median_read)
}

# The primary is the focal replicated signal, even when it is labelled L2.
# The secondary is defined by the saved CS, never by the order in a refit.
make_targets <- function(row, old, X) {
  ids <- colnames(X)
  tags <- unlist(row[1,c("primary","secondary","partner","other")],use.names=TRUE)
  tags <- tags[!is.na(tags) & nzchar(tags)]
  j <- setNames(match(tags,ids),names(tags))
  saved <- sem_cs(old)
  hp <- setNames(old$sets$cs,saved$cs)[which(saved$purity>.5)]
  hits <- function(indices) which(vapply(hp,function(x)any(x %in% indices),logical(1)))
  i <- hits(j["primary"])
  b <- j[intersect(c("secondary","partner"),names(j))]
  k <- hits(b)
  stopifnot(length(i)==1L,length(k)<=1L,!is.na(j["primary"]))
  if (row$role=="purity") stopifnot(length(k)==0L) else stopifnot(length(k)==1L)
  if (row$role=="main") stopifnot(j["secondary"] %in% hp[[k]])
  P <- as.integer(hp[[i]])
  S <- if (length(k)) as.integer(hp[[k]]) else unname(b[!is.na(b)])
  stopifnot(!length(intersect(P,S)))
  O <- integer()
  if (row$gene=="CYP4F11" && row$tissue=="Thyroid") {
    # The other pre-existing association is thyroid L1 in the archived fit.
    third <- hits(j["other"])
    stopifnot(length(third)==1L, !third %in% c(i,k))
    O <- as.integer(hp[[third]])
    stopifnot(!length(intersect(O,c(P,S))))
  }
  # Mask any potential substitute with dosage r^2 >= .8 to a primary member.
  # Skip this sensitivity if it would constrain even one secondary member.
  R <- cor(X,X[,P,drop=FALSE])
  LD <- which(rowSums(R^2>=.8)>0)
  stopifnot(all(P %in% LD))
  list(P=P,S=S,O=O,LD=LD,tags=tags,j=j,p0=names(hp)[i],s0=if(length(k)) names(hp)[k] else "thyroid_tags",
       max_r2=if(length(S)) max(R[S,,drop=FALSE]^2) else NA_real_)
}

mask_plan <- function(target, p) {
  all <- seq_len(p)
  m <- list(full=all,primary_fixed=setdiff(all,target$P),
            all_fixed=integer(),primary_only=target$P,
            secondary_only=target$S,secondary_fixed=setdiff(all,target$S))
  if(length(target$O)) {
    m$other_only <- target$O
    m$other_fixed <- setdiff(all,target$O)
  }
  if (!length(intersect(target$LD,c(target$S,target$O))))
    m$primary_ld_fixed <- setdiff(all,target$LD)
  m
}

check_replay <- function(old,f) {
  signature <- function(f) {
    d <- sem_cs(f)
    sort(vapply(seq_len(nrow(d)),function(i)
      paste(d$component[i],paste(sort(f$sets$cs[[i]]),collapse=","),sep="/"),""))
  }
  err <- c(pip=max(abs(sem_pip(old)-sem_pip(f))),
           elbo=abs(tail(old$elbo,1)-tail(f$elbo,1)),
           alpha=max(abs(old$alpha-f$alpha)), delta=max(abs(old$delta-f$delta)))
  if (!all(is.finite(err)) || any(err>=1e-6) ||
      !identical(signature(old),signature(f)) ||
      !isTRUE(all.equal(sem_cs(old)$purity,sem_cs(f)$purity,tolerance=1e-6)))
    stop("Unrestricted replay disagrees with saved fit. Max errors: ",
         paste(names(err),format(err),collapse=", "))
  err
}

run_mask <- function(d,old,prior,s,impl,allow) {
  ids <- colnames(d$X)
  set.seed(s$seed)
  f <- impl$em_fit(d$X,d$y,prior,s,warm=NULL,fit_fun=sr_fitter(ids[allow]))
  forced <- old$delta_forced | !(seq_along(ids) %in% allow)
  stopifnot(identical(sem_validate_slider(f),ids),all(f$delta_forced==forced),
            all(f$delta[,forced,drop=FALSE]==0),
            all(f$alpha_delta[,forced,f$delta_grid!=0,drop=FALSE]==0),
            isTRUE(all.equal(as.numeric(f$delta_prior),prior,tolerance=1e-10)),
            all(is.finite(f$elbo)))
  f
}

# Distinguish a broad set touching both regions from two distinct signals.
# A stricter call requires clean separation and both pre-specified SNPs.
score_sets <- function(sets,tg) {
  hit <- function(x) vapply(sets,function(y) length(intersect(x,y))>0L,logical(1))
  p <- hit(tg$P)
  s <- hit(tg$S)
  a <- hit(tg$j["primary"])
  b <- hit(tg$j["secondary"])
  ctag <- hit(tg$j["partner"])
  o <- hit(tg$O)
  data.frame(n=length(sets),p=any(p),s=if(length(tg$S))any(s) else NA,
    both=any(p & !s) && any(s & !p),merged=any(p & s),
    other=if(length(tg$O))any(o) else NA,
    three_distinct=if(length(tg$O))any(p & !s & !o) && any(s & !p & !o) && any(o & !p & !s) else NA,
    primary_tag=any(a),secondary_tag=if(is.na(tg$j["secondary"])) NA else any(b),
    distinct_tags=if(is.na(tg$j["secondary"])) NA else any(a & !s & !b) && any(b & !p & !a),
    distinct_partner=if(is.na(tg$j["partner"])) NA else any(a & !s & !ctag) && any(ctag & !p & !a),
    pair_together=if(anyNA(tg$j[c("secondary","partner")])) NA else any(b & ctag & !p))
}

tag_summary <- function(f, X, tags, slider=TRUE) {
  tab <- sem_cs(f)
  ids <- colnames(X)
  j <- match(tags,ids)
  main <- j[1]
  sem_bind(lapply(seq_along(j),function(i) {
    k <- j[i]
    r <- data.frame(tag=names(tags)[i],snp=unname(tags[i]),available=!is.na(k))
    if (is.na(k)) return(r)
    cs <- which(vapply(f$sets$cs,function(u)k %in% u,logical(1)))
    out <- data.frame(r,n0=sum(X[,k]==0),n1=sum(X[,k]==1),n2=sum(X[,k]==2),
        primary_r2=if(is.na(main)) NA_real_ else cor(X[,k],X[,main])^2,
        pip=sem_pip(f)[k],cs=paste(tab$cs[cs],collapse=";"),
        high_purity=any(tab$purity[cs]>.5),lead=k %in% tab$lead_index,
        forced=if(slider) f$delta_forced[k] else NA,row.names=NULL)
    if (slider && length(cs) && !f$delta_forced[k]) {
      l <- tab$component[sem_selected_cs(f,k)]
      out$component <- l
      q <- sem_delta(f$alpha_delta[l,k,],f$delta_grid)
      out$delta <- q$delta_mean
      out$lfsr <- q$lfsr
    }
    out
  }))
}
