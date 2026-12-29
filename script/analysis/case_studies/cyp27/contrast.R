# Hold the tested columns fixed. A primary set can contain many variants, but
# the intervention here always changes the prior at exactly one column.
tags <- c(primary="chr19_15934939_G_A_b38_G",secondary="chr19_15917047_A_T_b38_A",
          partner="chr19_15941423_C_T_b38_C",other="chr19_15923904_A_G_b38_A")
focus <- c("Thyroid","Adrenal Gland")
controls <- c(focus,"Skin","Lung","Nerve","Small Intestine")
hp_sets <- function(f) f$sets$cs[which(sem_cs(f)$purity>.5)]
touch <- function(sets,x) vapply(sets,function(v) any(v %in% x),logical(1))
members <- function(sets,x) as.integer(unique(unlist(sets[touch(sets,x)],use.names=FALSE)))
indices <- function(x) as.integer(x[!is.na(x)])
target <- function(t,X,old) {
  hp <- hp_sets(old)
  j <- setNames(match(tags,colnames(X)),names(tags))
  P <- indices(j["primary"])
  B <- indices(j[c("secondary","partner")])
  local <- members(hp,B)
  S <- if(length(local)) local else B
  O <- if(t=="Thyroid") members(hp,indices(j["other"])) else integer()
  ld <- function(ix) if(length(ix)) which(rowSums(cor(X,X[,ix,drop=FALSE])^2>=.80)>0) else integer()
  LD <- ld(P)
  if(t %in% focus) {
    stopifnot(length(P)==1,!old$delta_forced[P],length(B)==2,
              identical(members(hp,P),P),length(local)>0,all(B %in% local),
              sum(touch(hp,B))==1,!length(intersect(P,local)),
              t!="Thyroid" || (length(O)>0 && !length(intersect(O,c(P,S)))))
  }
  list(P=P,S=S,O=O,LD=LD,j=j,tags=tags,B=B,local=local,SLD=ld(B),
       Pset=members(hp,P),overlap=length(intersect(LD,c(S,O)))>0)
}
plans <- function(t,tg,p) {
  all <- seq_len(p)
  out <- list(full=all)
  if(length(tg$P)) out$primary_fixed <- setdiff(all,tg$P)
  out$all_fixed <- integer()
  if(length(tg$P)) out$primary_only <- tg$P
  if(t %in% controls && length(tg$S)) {
    out$secondary_fixed <- setdiff(all,tg$S)
    out$secondary_only <- tg$S
    if(length(tg$P) && !tg$overlap)
      out$primary_ld_fixed <- setdiff(all,tg$LD)
  }
  if(length(tg$O)) {
    out$other_fixed <- setdiff(all,tg$O)
    out$other_only <- tg$O
  }
  out
}

# Check the exact secondary tag, its partner, the local reference CS and
# possible proxies separately. A disappearing primary is a different outcome.
classify <- function(sets,g) {
  p <- touch(sets,g$P)
  s <- touch(sets,g$S)
  o <- touch(sets,g$O)
  b <- touch(sets,g$B)
  a <- touch(sets,indices(g$j["secondary"]))
  h <- touch(sets,indices(g$j["partner"]))
  clean <- !p & !o
  hit <- if(!length(g$B)) "unavailable" else if(any(clean & a & h)) "both tags" else
    if(any(clean & a) && any(clean & h)) "tags split" else
    if(any(clean & a)) "index SNP only" else if(any(clean & h)) "partner only" else
    if(any(b & p)) "merged with primary" else if(any(b & o)) "merged with thyroid L1" else
    if(any(clean & s)) "other local CS member" else
    if(any(clean & touch(sets,setdiff(g$SLD,g$LD)))) "possible LD substitute" else "no target"
  data.frame(n_cs=length(sets),p=if(length(g$P)) any(p) else NA,
    primary_proxy=any(touch(sets,setdiff(g$LD,g$P)) & !p),
    s_tag=if(!is.na(g$j["secondary"])) any(a) else NA,
    partner_tag=if(!is.na(g$j["partner"])) any(h) else NA,
    s_status=hit,local_separate=if(length(g$local)) any(s & clean) else NA,
    distinct_tags=if(anyNA(g$j[c("primary","secondary")])) NA else
      any(p & !s & !b & !o) && any(a & clean),
    distinct_local=if(!length(g$P) || !length(g$local)) NA else
      any(p & !s & !o) && any(s & clean),
    other_retained=if(length(g$O)) any(o & !p & !s & !b) else NA,
    three_distinct=if(length(g$O)) any(p & !s & !o & !b) && any(a & clean) && any(o & !p & !s & !b) else NA)
}

evaluate <- function(f,d,g,model) {
  X <- d$X
  tab <- sem_cs(f)
  native <- hp_sets(f)
  audit <- set_audit(f,X,TRUE,g)
  cs <- cs_detail(f,X,TRUE,g)
  checked <- logical(nrow(tab))
  if(nrow(cs)) {
    k <- tab$component
    checked <- vapply(seq_len(nrow(tab)),function(i)
      sd_exact_min(X,f$sets$cs[[i]],delta=f$delta[k[i],],threshold=0),0.0)
    cs$checked_purity <- checked
    cs$all_alpha_on_local <- if(length(g$local)) rowSums(f$alpha[k,g$local,drop=FALSE]) else NA_real_
    cs$all_alpha_on_tags <- if(length(g$B)) rowSums(f$alpha[k,g$B,drop=FALSE]) else NA_real_
    cs$all_alpha_on_primary_proxies <- rowSums(f$alpha[k,setdiff(g$LD,g$P),drop=FALSE])
    cs$lead_r2_to_tags <- if(length(g$B)) apply(cor(X[,tab$lead_index,drop=FALSE],X[,g$B,drop=FALSE])^2,1,max) else NA_real_
  }
  sets <- list(native=native,common_dosage=audit$raw,before_purity=audit$sets,
               checked_native=f$sets$cs[which(checked>.5)])
  filters <- sem_bind(lapply(names(sets),function(nm) data.frame(filter=nm,classify(sets[[nm]],g))))
  m <- sem_pip(f)
  aa <- tag_summary(f,X,g$tags)
  # A variant can stay in the component yet stop leading it. Record ties too.
  candidate <- if(nrow(cs)) which(cs$hp & cs$secondary_tag & !cs$primary_tag &
                                  cs$other_overlap==0) else integer()
  chosen <- if(length(candidate)) candidate[which.max(cs$all_alpha_on_tags[candidate])] else NA_integer_
  get_cs <- function(field,blank=NA_real_) if(is.na(chosen)) blank else cs[[field]][chosen]
  maxpip <- function(ix) if(length(ix)) max(m[ix]) else NA_real_
  free <- !f$delta_forced
  info <- data.frame(n=nrow(X),markers=ncol(X),primary_free=if(length(g$P)) free[g$P] else NA,
    secondary_pip=m[g$j["secondary"]],partner_pip=m[g$j["partner"]],primary_pip=m[g$j["primary"]],
    s_cs_lead=get_cs("lead",NA_character_),s_lead_tied=get_cs("tied",NA),
    s_cs_size=get_cs("size"),s_cs_lbf=get_cs("component_lbf"),s_cs_tag_mass=get_cs("all_alpha_on_tags"),
    s_cs_purity=get_cs("purity"),
    best_local_pip=maxpip(g$local),other_pip=m[g$j["other"]],
    max_free_primary_proxy_pip=maxpip(setdiff(g$LD[free[g$LD]],g$P)),
    free_in_S=sum(free[g$S]),ell=ell(f),iterations=length(f$elbo),converged=isTRUE(f$converged),
    elbo=tail(f$elbo,1),last_step=tail(diff(c(NA_real_,f$elbo)),1),
    before=filters$s_status[3],dosage=filters$s_status[2],checked=filters$s_status[4],
    filters[1,-1,drop=FALSE],row.names=NULL)
  label <- function(x) if(nrow(x)) data.frame(model=model,x,row.names=NULL) else data.frame()
  lapply(list(fits=info,tags=aa,components=cs,filters=filters,unfiltered=audit$table),label)
}
combine <- function(parts) {
  keys <- unique(unlist(lapply(parts,names)))
  setNames(lapply(keys,function(k)sem_bind(lapply(parts,"[[",k))),keys)
}
decision <- function(h) {
  at <- function(m,k) h[[k]][match(m,h$model)]
  have <- function(m) isTRUE(at(m,"distinct_tags"))
  a <- "primary_fixed"
  if(is.na(at("full","primary_free"))) return("primary SNP unavailable")
  if(!at("full","primary_free")) return("already constrained")
  if(!have("full")) {
    if(isTRUE(at("full","distinct_local"))) {
      if(isTRUE(at(a,"distinct_local"))) return("local set retained, index SNP absent in full")
      return("inspect local signal and partner")
    }
    if(have(a)) return("distinct tags only after constraint")
    return("no distinct primary and index SNPs in full fit")
  }
  if(!isTRUE(at(a,"p"))) return("primary tag lost, inspect proxies")
  if(have(a)) {
    if(isFALSE(at(a,"other_retained"))) return("secondary persists, thyroid L1 changed")
    if(isTRUE(at(a,"s_lead_tied"))) return("secondary SNP retained, lead tied")
    if(!identical(at(a,"s_cs_lead"),unname(tags["secondary"]))) return("secondary SNP retained as member")
    return("secondary SNP leads distinct CS")
  }
  if(at(a,"s_status")!="no target") return(at(a,"s_status"))
  if(at(a,"before")!="no target") return("no retained target, inspect before purity")
  if(isFALSE(at(a,"other_retained"))) return("secondary and thyroid L1 affected")
  "no target even before purity"
}
compare <- function(h) {
  rownames(h) <- h$model
  val <- function(m,k) h[m,k]
  p <- "primary_fixed"
  data.frame(result=decision(h),full_sets=h["full","n_cs"],fixed_sets=val(p,"n_cs"),
    p_in_fixed=val(p,"p"),full_status=h["full","s_status"],fixed_status=val(p,"s_status"),
    fixed_unfiltered=val(p,"before"),fixed_dosage=val(p,"dosage"),fixed_exact=val(p,"checked"),
    full_s=h["full","secondary_pip"],fixed_s=val(p,"secondary_pip"),
    full_s_lead=h["full","s_cs_lead"],fixed_s_lead=val(p,"s_cs_lead"),
    full_s_size=h["full","s_cs_size"],fixed_s_size=val(p,"s_cs_size"),
    full_s_lbf=h["full","s_cs_lbf"],fixed_s_lbf=val(p,"s_cs_lbf"),
    full_s_mass=h["full","s_cs_tag_mass"],fixed_s_mass=val(p,"s_cs_tag_mass"),
    full_partner=h["full","partner_pip"],fixed_partner=val(p,"partner_pip"),
    full_p=h["full","primary_pip"],fixed_p=val(p,"primary_pip"),
    fixed_proxy=val(p,"max_free_primary_proxy_pip"),
    primary_only=val("primary_only","s_status"),all_fixed=val("all_fixed","s_status"),
    two_tags_full=h["full","distinct_tags"],two_tags_fixed=val(p,"distinct_tags"),
    two_tags_primary_only=val("primary_only","distinct_tags"),
    two_tags_all_fixed=val("all_fixed","distinct_tags"),
    two_tags_s_fixed=val("secondary_fixed","distinct_tags"),
    two_tags_s_only=val("secondary_only","distinct_tags"),
    two_tags_ld_fixed=val("primary_ld_fixed","distinct_tags"),
    local_full=h["full","distinct_local"],local_fixed=val(p,"distinct_local"),
    third_fixed=val(p,"other_retained"),three_primary_only=val("primary_only","three_distinct"),
    twice_ell_diff=2*(h["full","ell"]-val(p,"ell")),row.names=NULL)
}

run_tissue <- function(t,method,d,old,prior,s,impl) {
  X <- d$X
  g <- target(t,X,old)
  masks <- plans(t,g,ncol(X))
  to_id <- function(ix) paste(colnames(X)[ix],collapse=";")
  results <- list()
  for(nm in names(masks)) {
    f <- run_mask(d,old,prior,s,impl,masks[[nm]])
    if(nm=="full") err <- check_replay(old,f)
    if(nm=="primary_fixed") {
      changed <- which(old$delta_forced!=f$delta_forced)
      stopifnot(setequal(changed,g$P[!old$delta_forced[g$P]]))
    }
    results[[nm]] <- evaluate(f,d,g,nm)
  }
  w <- combine(results)
  w$contrasts <- compare(w$fits)
  w$reference <- data.frame(p_set=to_id(g$Pset),secondary_set=to_id(g$local),
    thyroid_l1=to_id(g$O),primary_ld=to_id(g$LD),ld_touches_other_target=g$overlap,
    replay_pip=err[1],replay_elbo=err[2],replay_alpha=err[3],replay_delta=err[4],
    seed=s$seed,max_iter=s$max_iter,tol=s$tol,row.names=NULL)
  message(t," / ",method,"   ",w$contrasts$result)
  lapply(w,function(x)if(nrow(x))data.frame(tissue=t,prior=method,x,row.names=NULL) else data.frame())
}
