# Base R. Load on RCC or locally from the susie_mix root.
# source("script/analysis/slider_sign_consistency.R")
# g <- gtex_sign_consistency(lead_effects, prior="unimodal")  # from an active session
# g <- gtex_sign_consistency(prior="npmle")                  # reads home RDS cache
# g$pooled
# s <- simulated_sign_consistency()                          # local paired trials
# s$association
# s$paired
#
# Signs refer to the two fitted posterior means, as in the lead-SNP scatterplot.
# A cutoff is applied to the SNP-level delta lfsr only. A cutoff of .50 is
# permissive and is included to examine sensitivity to selection.

sign_percent <- function(n,d) ifelse(d>0,100*n/d,NA_real_)

# First letter = beta, second = delta. For example pn means beta+ delta-.
sign_table <- function(nn,pn,np,pp) {
  pminus <- sign_percent(nn,nn+pn)
  pplus <- sign_percent(np,np+pp)
  data.frame(n_signed=nn+pn+np+pp,nn,pn,np,pp,
             pct_beta_neg_if_delta_neg=pminus,pct_beta_neg_if_delta_pos=pplus,
             gap_pp=pminus-pplus, pct_same=sign_percent(nn+pp,nn+pn+np+pp))
}

sign_counts <- function(b,d,keep) {
  ok <- keep & is.finite(b) & is.finite(d) & b!=0 & d!=0
  stopifnot(!anyNA(ok))
  sign_table(sum(ok & b<0 & d<0),sum(ok & b>0 & d<0),
             sum(ok & b<0 & d>0),sum(ok & b>0 & d>0))
}

save_sign_tables <- function(tables,out) {
  if (!is.null(out)) {
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    for (name in names(tables))
      write.csv(tables[[name]],file.path(out,paste0(name,".csv")),row.names=FALSE)
  }
  invisible(tables)
}

gtex_sign_consistency <- function(data=NULL,prior=c("unimodal","npmle"),
    cutoffs=c(.05,.10,.50),out=file.path("output","slider_sign_consistency",prior)) {
  prior <- match.arg(prior)
  if (is.null(data)) {
    file <- file.path(path.expand("~"),paste0("slider_lead_effects_",prior,".rds"))
    if (!file.exists(file)) stop("Missing ",file,". Supply the matching lead_effects data frame.")
    data <- readRDS(file)$data
  }
  fields <- c("tissue","beta","lead_delta_mean","lead_delta_forced","lead_lfsr")
  d <- as.data.frame(data)[fields]
  stopifnot(nrow(d)>0,!anyNA(d$lead_delta_forced),!anyNA(d$tissue),
            all(cutoffs>0 & cutoffs<=1),!anyDuplicated(cutoffs))
  d <- d[!d$lead_delta_forced,]
  if (!nrow(d) || !all(is.finite(d$beta)) || !all(is.finite(d$lead_delta_mean)) ||
      !all(is.finite(d$lead_lfsr))) stop("The lead cache is incomplete.")
  four <- c("Ovary","Prostate","Uterus","Vagina")
  groups <- list(All=seq_len(nrow(d)), Four=which(d$tissue %in% four),
    Other=which(!d$tissue %in% four), Excluding_five=which(!d$tissue %in% c(four,"Testis")))
  tab <- function(parts) {
    ans <- do.call(rbind,lapply(names(parts),function(nm) {
      v <- d[parts[[nm]],]
      do.call(rbind,lapply(cutoffs,function(cut) {
        k <- v$lead_lfsr<cut
        data.frame(prior,group=nm,cutoff=cut,leads=nrow(v),calls=sum(k),
                   sign_counts(v$beta,v$lead_delta_mean,k))
      }))
    }))
    rownames(ans) <- NULL
    ans
  }
  save_sign_tables(list(pooled=tab(groups),by_tissue=tab(split(seq_len(nrow(d)),d$tissue))),out)
}

simulated_sign_consistency <- function(
    data="output/single_snp_partial/trials.csv",cutoffs=c(.05,.10,.50),
    out="output/slider_sign_consistency/simulation") {
  x <- if (is.character(data)) read.csv(data) else as.data.frame(data)
  # Exclude the beta-zero null, for which delta is unidentified. Keep the
  # additive controls with beta != 0 as a separate group.
  x <- x[x$beta!=0,]
  stopifnot(!anyNA(x[c("prior","arm","rep","beta","truth","cs")]),
            all(cutoffs>0 & cutoffs<=1),!anyDuplicated(cutoffs))
  for (field in c("n","tissue","q","maf","phi","variance_method"))
    if (length(unique(x[[field]]))>1) stop("Analyze one setting at a time.")
  key <- function(d) paste(d$prior,d$rep,d$beta,d$truth,sep="/")
  a <- x[x$arm=="gtex",]
  b <- x[x$arm=="raw",]
  stopifnot(nrow(a)>0,!anyDuplicated(key(a)),!anyDuplicated(key(b)),setequal(key(a),key(b)))
  b <- b[match(key(a),key(b)),]
  for (nm in c("zeros","n0","n1","n2")) stopifnot(identical(a[[nm]],b[[nm]]))
  signed <- function(z) with(z,cs & is.finite(V) & V>0 & is.finite(dhat) & dhat!=0 &
                                 is.finite(bhat) & bhat!=0 & is.finite(lfsr))
  # Prevent stale 0.05 flags in trials.csv from being used for other cutoffs.
  a$ok <- signed(a)
  b$ok <- signed(b)
  analyse <- function(i,cut,pool) {
    g <- a[i,]
    r <- b[i,]
    meta <- data.frame(prior=g$prior[1],abs_delta=abs(g$truth[1]),
      abs_beta=if(pool) NA_real_ else abs(g$beta[1]),cutoff=cut,n_trials=nrow(g))
    use_g <- g$ok & g$lfsr<cut
    use_r <- r$ok & r$lfsr<cut
    count <- function(z,k,arm)
      data.frame(meta,arm,sign_counts(z$bhat,z$dhat,k))
    assoc <- rbind(count(r,use_r,"raw"),count(g,use_g,"gtex"),
                   count(r,use_g & r$ok,"raw_on_gtex_calls"))
    # Anchor on the normalized calls. The unranked fit need not pass
    # the lfsr threshold to assess both signs on the same simulated trial.
    paired <- use_g & r$ok
    retained <- paired & g$bhat*r$bhat>0 & g$dhat*r$dhat>0
    both <- use_g & use_r
    nn <- use_g & g$bhat<0 & g$dhat<0
    known <- meta$abs_delta>0
    truth_correct <- g$bhat*g$beta>0 & g$dhat*g$truth>0
    # An unranked estimate on the same data shares sampling noise. As a
    # control, compare each selected normalized (-,-) with unranked fits
    # from every OTHER replicate at the same true signed beta and delta.
    # Give every selected trial equal weight. The comparisons overlap.
    # They are not independent replications for uncertainty calculations.
    other_rate <- function(event) {
      grp <- interaction(g$beta,g$truth,drop=TRUE)
      others <- function(z) ave(as.numeric(z),grp,FUN=sum)-as.numeric(z)
      n <- others(r$ok)
      k <- nn & n>0
      if (!any(k)) return(NA_real_)
      100*mean(others(r$ok & event)[k]/n[k])
    }
    rnn <- r$ok & r$bhat<0 & r$dhat<0
    per <- data.frame(meta,gtex_calls=sum(use_g),raw_calls=sum(use_r),
      comparable=sum(paired),same_pair=sum(retained),
      pct_same_pair=sign_percent(sum(retained),sum(paired)),
      both_pass=sum(both),same_pair_both_pass=sum(retained & both),
      gtex_nn=sum(nn),nn_comparable=sum(nn & r$ok),
      raw_nn=sum(nn & retained),raw_nn_also_pass=sum(nn & retained & use_r),
      pct_nn_same_draw=sign_percent(sum(nn & retained),sum(nn & r$ok)),
      pct_nn_other_draw=other_rate(rnn),
      pct_nn_other_draw_also_pass=other_rate(rnn & use_r),
      both_signs_correct=if(known) sum(use_g & truth_correct) else NA_integer_,
      true_nn_in_gtex_nn=if(known) sum(nn & truth_correct) else NA_integer_)
    list(association=assoc,paired=per)
  }
  collect <- function(pool) {
    cols <- data.frame(prior=a$prior,delta=abs(a$truth))
    if (!pool) cols$beta <- abs(a$beta)
    groups <- split(seq_len(nrow(a)),cols,drop=TRUE)
    jobs <- do.call(c,unname(lapply(cutoffs,function(t) lapply(groups,analyse,cut=t,pool=pool))))
    bind <- function(nm) {
      d <- do.call(rbind,lapply(jobs,"[[",nm))
      d <- d[order(d$prior,d$abs_delta,d$abs_beta,d$cutoff),]
      if (pool) d$abs_beta <- NULL
      rownames(d) <- NULL
      d
    }
    list(association=bind("association"),paired=bind("paired"))
  }
  agg <- collect(TRUE)
  by_beta <- collect(FALSE)
  save_sign_tables(c(agg,setNames(by_beta,paste0(names(by_beta),"_by_beta"))),out)
}
