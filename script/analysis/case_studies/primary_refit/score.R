# Compare original target sets and fixed alleles, never refit component labels.
# Raw dosage is a second, common purity definition applied before native filtering.
set_audit <- function(f,X,slider,tg) {
  sets <- sd_unfiltered_sets(f,slider)
  if (!length(sets)) return(list(table=data.frame(),sets=sets,raw=sets))
  tab <- sem_cs(f)
  keys <- function(x) unname(vapply(x,function(u)paste(sort(u),collapse=","),""))
  native <- which(tab$purity>.5)
  idx <- match(keys(sets),keys(f$sets$cs[native]))
  # A discrepancy in the pre-filter reconstruction must be investigated.
  stopifnot(all(keys(f$sets$cs[native]) %in% keys(sets)))
  a <- sem_bind(lapply(seq_along(sets),function(i) {
    u <- sets[[i]]
    # For large rejected sets return a failing upper bound to avoid quadratic work.
    value <- sd_exact_min(X,u,threshold=if(length(u)>300) .5 else 0)
    data.frame(rank_in_unfiltered_list=i,size=length(u),native_pass=!is.na(idx[i]),
      raw_pass=value>.5, raw_min_or_bound=value, possible_bound=length(u)>300 && value<.5,
      n_primary=length(intersect(u,tg$P)),n_secondary=length(intersect(u,tg$S)),n_other=length(intersect(u,tg$O)),
      primary_tag=tg$j["primary"] %in% u,secondary_tag=tg$j["secondary"] %in% u,
      partner=tg$j["partner"] %in% u,other_tag=tg$j["other"] %in% u,
      row.names=NULL)
  }))
  list(table=a,sets=sets,raw=sets[a$raw_pass])
}

cs_detail <- function(f,X,slider,tg) {
  tab <- sem_cs(f)
  if (!nrow(tab)) return(data.frame())
  if (slider) meta <- sem_cs_rows(f,NULL,"","",list(high_purity=.5))
  sem_bind(lapply(seq_len(nrow(tab)),function(i) {
    k <- tab$lead_index[i]
    l <- tab$component[i]
    u <- f$sets$cs[[i]]
    bf <- component_bf(f,l,k,if(slider)"slider" else "additive")
    overlap <- function(s) length(intersect(s,u))
    jac <- function(s) if(length(s)) overlap(s)/length(union(s,u)) else NA_real_
    mass <- function(s) sum(f$alpha[l,intersect(u,s)])
    fixed <- if(slider) f$delta_forced else rep(TRUE,ncol(X))
    ans <- data.frame(cs=tab$cs[i],size=length(u),purity=tab$purity[i],
      hp=tab$purity[i]>.5,lead=colnames(X)[k],pip=sem_pip(f)[k],
      tied=sum(abs(f$alpha[l,u]-f$alpha[l,k])<1e-12)>1,bf,
      p_overlap=overlap(tg$P),s_overlap=overlap(tg$S),other_overlap=overlap(tg$O),p_jaccard=jac(tg$P),s_jaccard=jac(tg$S),
      alpha_on_P=mass(tg$P),alpha_on_S=mass(tg$S),
      primary_tag=tg$j["primary"] %in% u,secondary_tag=tg$j["secondary"] %in% u,
      partner=tg$j["partner"] %in% u,other_tag=tg$j["other"] %in% u,
      alpha_on_free_P_proxies=mass(setdiff(tg$LD[!fixed[tg$LD]],tg$P)),
      all_fixed=all(fixed[u]),members=paste(colnames(X)[u],collapse=";"),
      row.names=NULL)
    if(slider) ans <- cbind(ans,meta[i,c("cs_delta_mean","cs_lfsr","cs_forced_mass",
                                     "lead_delta_mean","lead_lfsr","lead_delta_forced")])
    ans
  }))
}

describe <- function(f,model,d,tg) {
  slider <- model!="susie_1_0"
  X <- d$X
  tab <- sem_cs(f)
  stopifnot(identical(sem_snps(f),colnames(X)),all(is.finite(tab$purity)))
  hp <- f$sets$cs[which(tab$purity>.5)]
  audit <- set_audit(f,X,slider,tg)
  cs <- cs_detail(f,X,slider,tg)
  summaries <- sem_bind(list(
    data.frame(filter="native",score_sets(hp,tg)),
    data.frame(filter="dosage",score_sets(audit$raw,tg)),
    data.frame(filter="before_purity",score_sets(audit$sets,tg))))
  free <- if(slider) !f$delta_forced else rep(FALSE,ncol(X))
  m <- sem_pip(f)
  best <- function(u) if(length(u))max(m[u]) else NA_real_
  result <- data.frame(model=model,n_donors=nrow(X),n_snps=ncol(X),
    p_free=sum(free[tg$P]),s_free=sum(free[tg$S]),other_free=sum(free[-c(tg$P,tg$S)]),
    p_proxy_free=sum(free[setdiff(tg$LD,tg$P)]),
    primary_pip=m[tg$j["primary"]],secondary_pip=m[tg$j["secondary"]],
    partner_pip=m[tg$j["partner"]],other_pip=m[tg$j["other"]],
    strongest_p=best(tg$P),strongest_s=best(tg$S),
    ell=ell(f),elbo=tail(f$elbo,1L),iterations=length(f$elbo),
    last_step=tail(diff(c(NA_real_,f$elbo)),1L),row.names=NULL)
  label <- function(a) if(nrow(a)) data.frame(model=model,a) else data.frame()
  list(fits=cbind(result,summaries[1,-1,drop=FALSE]),filters=label(summaries),
    components=label(cs),unfiltered=label(audit$table),tags=label(tag_summary(f,X,tg$tags,slider)))
}

summarize_masks <- function(fits) {
  x <- fits
  rownames(x) <- x$model
  gain <- function(name) x[name,"secondary_pip"]-x["all_fixed","secondary_pip"]
  # Report both tests separately, even if the within-engine additive control
  # already finds the secondary or if blocking the primary removes both sets.
  test <- function(both,present) {
    b <- setNames(x[[both]],x$model)
    has <- setNames(x[[present]],x$model)
    c(baseline_pair=b["all_fixed"], full_pair=b["full"],
      P_sufficient=has["all_fixed"] && !b["all_fixed"] && b["primary_only"],
      P_required=b["full"] && has["primary_fixed"] && !b["primary_fixed"],
      S_only_pair=b["secondary_only"],pair_S_blocked=b["secondary_fixed"])
  }
  h <- test("both","p")
  a <- test("distinct_tags","primary_tag")
  # A stronger pattern excludes a shared broad set, primary loss, and
  # disappearance of the distinct pre-existing thyroid association.
  has_other <- !is.na(x["full","three_distinct"])
  strong <- x["full","p_free"]>0 && x["full","distinct_tags"] &&
    x["all_fixed","primary_tag"] && !x["all_fixed","s"] &&
    x["primary_only","distinct_tags"] && x["primary_fixed","primary_tag"] &&
    !x["primary_fixed","s"] && !x["secondary_only","both"] &&
    x["secondary_fixed","distinct_tags"] &&
    (!has_other || (x["primary_only","three_distinct"] && x["full","three_distinct"]))
  data.frame(additive_susie=x["susie_1_0","both"],all_fixed=h[1],full=h[2],
    primary_only=x["primary_only","both"],primary_fixed=x["primary_fixed","both"],
    primary_retained_when_fixed=x["primary_fixed","p"],
    secondary_only=h[5],secondary_fixed=h[6],
    primary_ld_fixed=if("primary_ld_fixed" %in% x$model) x["primary_ld_fixed","both"] else NA,
    three_primary_only=x["primary_only","three_distinct"],
    three_other_only=if(has_other) x["other_only","three_distinct"] else NA,
    three_other_fixed=if(has_other) x["other_fixed","three_distinct"] else NA,
    strict_pattern=strong,s_eligible=x["full","s_free"],p_eligible=x["full","p_free"],
    p_sufficient_overlap=h[3],p_required_overlap=h[4],
    p_sufficient_tags=a[3],p_required_tags=a[4],
    pip_s_all_fixed=x["all_fixed","secondary_pip"],pip_s_full=x["full","secondary_pip"],
    pip_s_primary_only=x["primary_only","secondary_pip"],
    pip_s_primary_fixed=x["primary_fixed","secondary_pip"],
    gain_s_primary_only=gain("primary_only"),
    loss_s_primary_fixed=x["full","secondary_pip"]-x["primary_fixed","secondary_pip"],
    twice_ell_full_minus_primary_fixed=2*(x["full","ell"]-x["primary_fixed","ell"]),
    twice_ell_primary_only_minus_all_fixed=2*(x["primary_only","ell"]-x["all_fixed","ell"]),
    row.names=NULL)
}

paired_fits <- function(row,d,old,prior,s,impl,base) {
  X <- d$X
  tg <- make_targets(row,old,X)
  masks <- mask_plan(tg,ncol(X))
  results <- list(susie_1_0=describe(base,"susie_1_0",d,tg))
  for (nm in names(masks)) {
    message("    ",nm)
    f <- run_mask(d,old,prior,s,impl,masks[[nm]])
    if (nm=="full") err <- check_replay(old,f)
    results[[nm]] <- describe(f,nm,d,tg)
  }
  ans <- lapply(names(results[[1]]),function(k) sem_bind(lapply(results,"[[",k)))
  names(ans) <- names(results[[1]])
  h <- ans$fits
  h$twice_ell_vs_susie <- 2*(h$ell-h$ell[h$model=="susie_1_0"])
  h$twice_ell_vs_all_fixed <- 2*(h$ell-h$ell[h$model=="all_fixed"])
  ans$fits <- h
  ans$contrasts <- summarize_masks(h)
  if(row$role!="main") {
    for(nm in c("p_sufficient_overlap","p_required_overlap","p_sufficient_tags","p_required_tags","strict_pattern"))
      ans$contrasts[[nm]] <- NA
  }
  ans$targets <- data.frame(P=tg$p0,S=tg$s0,p_size=length(tg$P),s_size=length(tg$S),
      p_ld_size=length(tg$LD),ld_hits_S=length(intersect(tg$LD,tg$S)),max_p_s_r2=tg$max_r2,
      other_size=length(tg$O),ld_hits_other=length(intersect(tg$LD,tg$O)),seed=s$seed,max_iter=s$max_iter,tol=s$tol,
      replay_pip=err[1],replay_elbo=err[2],replay_alpha=err[3],replay_delta=err[4],
      P_ids=paste(colnames(X)[tg$P],collapse=";"),S_ids=paste(colnames(X)[tg$S],collapse=";"),
      other_ids=paste(colnames(X)[tg$O],collapse=";"),P_LD_ids=paste(colnames(X)[tg$LD],collapse=";"),row.names=NULL)
  ans
}
