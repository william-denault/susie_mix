# The fitted objects stay in memory. Save no individual-level data.
sd_delta_score <- function(w, grid) {
  stopifnot(length(w)==length(grid), all(is.finite(w)), all(w>=0), sum(w)>0)
  p <- w/sum(w)
  neg <- sum(p[grid<0])
  pos <- sum(p[grid>0])
  c(lfsr=max(0,1-max(neg,pos)), direction=sign(pos-neg), mean=sum(p*grid))
}

sd_score <- function(f, method, truth) {
  j <- truth$truth
  K <- length(j)
  is_slider <- method=="slider"
  members <- f$sets$cs
  n <- length(members)
  components <- f$sets$cs_index
  pu <- f$sets$purity
  purity <- if (n) as.numeric(pu[,"min.abs.corr"]) else numeric()
  if (n && !is.null(names(members)) && all(names(members) %in% rownames(pu)))
    purity <- as.numeric(pu[names(members),"min.abs.corr"])
  stopifnot(length(purity)==n, all(is.finite(purity)), length(components)==n)
  # The GTEx comparison uses the strict > .5 rule.
  keep <- which(purity>.5)
  members <- members[keep]
  components <- components[keep]
  purity <- purity[keep]
  n <- length(keep)
  if (is_slider) stopifnot(!any(f$delta_forced[j]))
  cover <- vapply(members, function(z) any(z %in% j), logical(1))
  in_cs <- if (n) matrix(unlist(lapply(members, function(z) j %in% z),use.names=FALSE),
                        nrow=K, ncol=n) else matrix(FALSE,K,0)
  power <- rowSums(in_cs)>0
  pip <- as.numeric(f$pip)
  score <- data.frame(method, n_cs=n, covered=sum(cover), recovered=sum(power),
                      n_truth=K, size_sum=sum(lengths(members)),
                      purity_sum=sum(purity), pip80=sum(pip>=.8), tp80=sum(pip[j]>=.8))
  # Re-apply stricter purity cutoffs to the SAME fitted sets.
  for (t in c(.6,.7,.8,.9,.95,.99)) {
    b <- purity>t
    suffix <- as.character(round(100*t))
    score[[paste0("n_cs",suffix)]] <- sum(b)
    score[[paste0("covered",suffix)]] <- sum(cover[b])
    score[[paste0("recovered",suffix)]] <- sum(rowSums(in_cs[,b,drop=FALSE])>0)
  }
  detail <- data.frame(method, causal=seq_len(K), delta=truth$delta, beta_sign=truth$beta_sign,
    maf=truth$maf, pip=pip[j], recovered=power, cs_lfsr=NA_real_, cs_sign=NA_real_,
    cs_n_truth=NA_integer_, snp_lfsr=NA_real_, snp_sign=NA_real_, delta_hat=NA_real_)
  if (is_slider) for (i in which(power)) {
    # Count each causal SNP once. If recovered more than once, take the
    # strongest containing component by alpha at this SNP, without using lfsr.
    b <- which(in_cs[i,])
    b <- b[which.max(f$alpha[components[b], j[i]])]
    component <- components[b]
    ids <- members[[b]]
    grid <- f$delta_grid
    tab <- matrix(f$alpha_delta[component,ids,,drop=FALSE], nrow=length(ids))
    cs <- sd_delta_score(colSums(tab),grid)
    snp <- sd_delta_score(f$alpha_delta[component,j[i],],grid)
    detail$cs_n_truth[i] <- sum(in_cs[,b])
    detail$cs_lfsr[i] <- cs[1]
    detail$cs_sign[i] <- cs[2]
    detail$snp_lfsr[i] <- snp[1]
    detail$snp_sign[i] <- snp[2]
    detail$delta_hat[i] <- snp[3]
  }
  list(performance=score,effects=detail)
}

sd_bind <- function(rows) {
  d <- do.call(rbind,rows)
  rownames(d) <- NULL
  d
}

sd_cell <- function(g, draw, row, locus, w, s) {
  truth <- sd_simulate(g$X,draw,row)
  if (is.null(truth)) return(list(skipped="zero genetic variance"))
  prior <- w[locus$prior_tissue,]
  set.seed(s$seed + locus$rep_id*1000L + row$cell)
  fits <- sd_fit_models(g$X,truth$y,prior,s)
  z <- lapply(names(fits),function(name) sd_score(fits[[name]],name,truth))
  common <- data.frame(rep_id=locus$rep_id, block=ceiling(locus$rep_id/2),
                       prior_tissue=locus$prior_tissue, row[c("cell","k","pve","scenario")],
                       row.names=NULL)
  add <- function(nm) {
    a <- sd_bind(lapply(z,"[[",nm))
    cbind(common[rep(1,nrow(a)),,drop=FALSE],a)
  }
  list(performance=add("performance"),effects=add("effects"))
}
