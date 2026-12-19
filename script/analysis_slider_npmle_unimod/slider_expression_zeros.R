#!/usr/bin/env Rscript
# Run from /project2/mstephens/wdenault/susie_mix with base R >= 4.2.
#   source("script/analysis/slider_expression_zeros.R")
#   z <- slider_expression_zeros()
#   z <- slider_expression_zeros(cutoffs = c(.01,.05,.10))
# Or Rscript --vanilla script/analysis/slider_expression_zeros.R [--all-lfsr]
#
# No fitting, donor removal, or genotype access. Filter entire gene-tissue
# pairs on their fraction of fitted donors with zero raw counts. The .05
# analysis uses the high-purity counts previously saved by slider_expression.R.
# Only additional lfsr thresholds require the full delta_summary.rds files.

zero_key <- function(x) paste(x$gene, x$tissue, sep="\r")
zero_read <- function(path, fields) {
  if (!file.exists(path)) stop("Missing ",path,call.=FALSE)
  h <- names(read.csv(path,nrows=1L))
  missing <- setdiff(names(fields),h)
  if (length(missing)) stop(path," lacks ",paste(missing,collapse=", "))
  cls <- rep("NULL",length(h))
  cls[match(names(fields),h)] <- fields
  read.csv(path,colClasses=cls,stringsAsFactors=FALSE)
}

zero_input <- function(root, method, cutoffs, elbo=NULL) {
  f <- file.path(root,method,"gene_tissue.csv")
  types <- c(gene="character",tissue="character",index="integer",n_cs="integer",
             converged="logical",n_hp="integer",n_positive="integer",
             mean_cpm="numeric",zero_fraction="numeric")
  h <- names(read.csv(f,nrows=1L))
  for (nm in intersect(h,c("last_elbo_delta","eligible_fit"))) {
    types[nm] <- if (nm=="eligible_fit") "logical" else "numeric"
  }
  a <- zero_read(f,types)
  stopifnot(!anyNA(a[c("gene","tissue","converged","n_hp","n_positive")]),
            all(a$n_positive>=0 & a$n_positive<=a$n_hp & a$n_hp<=a$n_cs))
  # Only pairs with a high-purity set can enter either denominator.
  a <- a[a$n_hp>0,]
  key <- zero_key(a)
  stopifnot(nrow(a)>0, !anyDuplicated(key), all(is.finite(a$mean_cpm) & a$mean_cpm>=0),
            all(is.finite(a$zero_fraction) & a$zero_fraction>=0 & a$zero_fraction<=1))
  cap <- which(!a$converged)
  if (!"last_elbo_delta" %in% names(a)) {
    e <- elbo[elbo$method==method & elbo$n_cs>0,]
    j <- match(key[cap],zero_key(e))
    stopifnot(!anyNA(j), !anyDuplicated(zero_key(e)),
              all(a$index[cap]==e$index[j]), all(a$n_cs[cap]==e$n_cs[j]))
    a$last_elbo_delta <- NA_real_
    a$last_elbo_delta[cap] <- e$last_elbo_delta[j]
  }
  stopifnot(all(is.finite(a$last_elbo_delta[cap])))
  keep <- a$converged | abs(a$last_elbo_delta)<1e-3
  if ("eligible_fit" %in% names(a)) stopifnot(all(keep==a$eligible_fit))
  a$hit05 <- a$n_positive
  if (any(cutoffs!=.05)) {
    src <- file.path("slider_fit_npmle_unimod","summaries",method,"delta_summary.rds")
    if (!file.exists(src)) stop("Missing ",src,". Run with cutoffs=.05 for the CSV-only analysis.")
    obj <- readRDS(src)
    stopifnot(isTRUE(obj$metadata$progress$complete), !NROW(obj$errors))
    d <- as.data.frame(obj$results)
    stopifnot(all(is.finite(d$purity)))
    d <- d[d$purity>.50,]
    id <- match(zero_key(d),key)
    stopifnot(!anyNA(id), !anyNA(d$cs), !anyDuplicated(paste(id,d$cs)),
              all(a$converged[id]==d$converged), all(tabulate(id,nrow(a))==a$n_hp),
              all(is.finite(d$cs_lfsr) & d$cs_lfsr>=0 & d$cs_lfsr<=1))
    n_below <- function(t) tabulate(id[d$cs_lfsr<t],nrow(a))
    stopifnot(all(n_below(.05)==a$n_positive))
    a$hit01 <- n_below(.01)
    a$hit10 <- n_below(.10)
  }
  message(method,": ",sum(keep)," eligible pairs, ",sum(a$n_hp[keep])," high-purity CSs, ",
          sum(a$hit05[keep])," CSs with delta lfsr < 0.05")
  a[keep,]
}

# Ties stay together. For the CS analysis all CSs of a pair inherit the
# same expression value, zero fraction and rank, exactly as in the dashboard.
zero_bin <- function(x,tissue) {
  if (!length(x)) return(integer())
  as.integer(ave(x,tissue,FUN=function(z)
    1L+floor(20*(rank(z,ties.method="average")-.5)/length(z))))
}

zero_rates <- function(bin, tissue, hit, tissues) {
  id <- (match(tissue,tissues)-1L)*20L+bin
  tally <- function(i) {
    m <- matrix(tabulate(i,20L*length(tissues)),nrow=20)
    c(rowSums(m),m)
  }
  n <- tally(id)
  y <- tally(id[hit])
  data.frame(tissue=rep(c("All",tissues),each=20),bin=1:20,total=n,
             positive=y,percent=ifelse(n>0,100*y/n,NA_real_))
}

# Compare the same two percentile bands within each tissue. The pooled
# fractions are descriptive. The MH rate ratio uses the SAME tissue weights
# n_low*n_high/(n_low+n_high) for both rates. A tissue missing either group
# gets no weight. The log-ratio sandwich clusters all rows from one gene,
# with bin memberships and denominators held fixed. No pseudocounts.
zero_contrast <- function(d, bin, hit, tissues, low_bins, high_bins) {
  lo <- bin %in% low_bins
  hi <- bin %in% high_bins
  t <- match(d$tissue,tissues)
  tally <- function(mask) tabulate(t[mask],length(tissues))
  nl <- tally(lo)
  nh <- tally(hi)
  yl <- tally(lo & hit)
  yh <- tally(hi & hit)
  ok <- nl>0 & nh>0
  pl <- yl/pmax(nl,1)
  ph <- yh/pmax(nh,1)
  w <- nl*nh/pmax(nl+nh,1)
  A <- sum(w*pl)
  B <- sum(w*ph)
  rr <- if (B>0) A/B else NA_real_
  ci <- c(NA_real_,NA_real_)
  use <- (lo | hi) & ok[t]
  ng <- length(unique(d$gene[use]))
  # Suppress asymptotic limits when there are too few contributing genes
  # in either group. The rates and sample sizes are still reported.
  nlo <- length(unique(d$gene[lo & ok[t]]))
  nhi <- length(unique(d$gene[hi & ok[t]]))
  if (A>0 && B>0 && min(nlo,nhi)>=10L) {
    u <- w[t]*(lo*(hit-pl[t])/(pmax(nl[t],1)*A) -
               hi*(hit-ph[t])/(pmax(nh[t],1)*B))
    cluster <- rowsum(u[use],d$gene[use],reorder=FALSE)
    se <- sqrt(sum(cluster^2)*ng/(ng-1))
    ci <- exp(log(rr)+c(-1,1)*qnorm(.975)*se)
  }
  pct <- function(y,n) if (sum(n)) 100*sum(y)/sum(n) else NA_real_
  data.frame(retained=nrow(d),retained_calls=sum(hit),
             low_calls=sum(yl),low_n=sum(nl),low_pct=pct(yl,nl),
             high_calls=sum(yh),high_n=sum(nh),high_pct=pct(yh,nh),
             tissues_higher=sum(ok & pl>ph),tissues_tied=sum(ok & pl==ph),
             tissues_compared=sum(ok),genes_compared=ng,genes_low=nlo,genes_high=nhi,
             adjusted_RR=rr,lo95=ci[1],hi95=ci[2])
}

zero_sweep <- function(a, method, cutoffs, limits) {
  tissues <- sort(unique(a$tissue))
  summary <- rates <- list()
  for (unit in c("CS","pair")) {
    times <- if (unit=="CS") a$n_hp else rep(1L,nrow(a))
    i <- rep(seq_len(nrow(a)),times)
    within <- sequence(times)
    x <- a[i,c("gene","tissue","mean_cpm","zero_fraction")]
    base_bin <- zero_bin(x$mean_cpm,x$tissue)
    for (limit in limits) {
      keep <- x$zero_fraction<=limit
      z <- x[keep,]
      # Fixed preserves the original CPM groups. Reranked asks whether a
      # gradient remains relative to other genes passing this same filter.
      bins <- list(fixed=base_bin[keep],reranked=zero_bin(z$mean_cpm,z$tissue))
      for (rule in names(bins)) for (cut in cutoffs) {
        bin <- bins[[rule]]
        # Only the number of passing CSs matters because a pair is never split.
        hit <- within[keep]<=a[[sprintf("hit%02d",round(100*cut))]][i[keep]]
        meta <- data.frame(method,unit,lfsr=cut,max_zero=limit,ranking=rule)
        b <- zero_rates(bin,z$tissue,hit,tissues)
        half <- zero_contrast(z,bin,hit,tissues,1:10,11:20)
        stopifnot(half$low_n+half$high_n==nrow(z),
                  sum(b$positive[b$tissue=="All"])==sum(hit))
        tail <- zero_contrast(z,bin,hit,tissues,3:6,17:20)
        summary[[length(summary)+1L]] <- data.frame(
          meta[rep(1L,2),],contrast=c("lower_vs_upper_half","p10_30_vs_p80_100"),
          rbind(half,tail))
        rates[[length(rates)+1L]] <- data.frame(meta[rep(1L,nrow(b)),],b)
      }
    }
  }
  list(summary=do.call(rbind,summary),bins=do.call(rbind,rates))
}

# Counts by tissue for the same within-tissue low and high halves.
zero_tissue_table <- function(bins) {
  b <- bins[bins$tissue!="All",]
  keys <- c("method","unit","lfsr","max_zero","ranking","tissue")
  id <- do.call(paste,c(b[keys],sep="\r"))
  g <- match(id,unique(id))
  total <- function(v) as.vector(rowsum(as.numeric(v),g,reorder=FALSE))
  d <- b[!duplicated(g),keys]
  d$low_n <- total(b$total*(b$bin<=10))
  d$low_calls <- total(b$positive*(b$bin<=10))
  d$high_n <- total(b$total*(b$bin>10))
  d$high_calls <- total(b$positive*(b$bin>10))
  d$low_pct <- ifelse(d$low_n>0,100*d$low_calls/d$low_n,NA_real_)
  d$high_pct <- ifelse(d$high_n>0,100*d$high_calls/d$high_n,NA_real_)
  d$difference_pp <- d$low_pct-d$high_pct
  d
}

# Each page compares both priors at one lfsr and one ranking rule.
# Hide noisy, sparsely occupied bins in the PDF only. Every observation
# still contributes to the two contrasts and all bins are saved in the CSV.
zero_pdf <- function(bins, path, min_bin=30L) {
  pdf(path,width=10,height=7.4,pointsize=10,useDingbats=FALSE)
  on.exit(dev.off())
  d <- subset(bins,unit=="CS" & tissue=="All")
  d$percent[d$total<min_bin] <- NA_real_
  colours <- c(npmle="#046B75",unimodal="#B44617")
  limits <- unique(d$max_zero)
  for (cut in unique(d$lfsr)) for (rank_rule in c("fixed","reranked")) {
    page <- d[d$lfsr==cut & d$ranking==rank_rule,]
    ymax <- max(1,page$percent,na.rm=TRUE)
    ticks <- pretty(c(0,ymax),n=5)
    par(mfrow=c(2,3),oma=c(4,3,4.5,.5),mar=c(2.5,2.4,3,.65),
        mgp=c(1.8,.5,0),las=1,tcl=-.22,cex=1,fg="#324D5D",col.axis="#324D5D")
    for (lim in limits) {
      v <- page[page$max_zero==lim,]
      plot(NA,xlim=c(0,100),ylim=range(ticks),axes=FALSE,xlab="",ylab="",yaxs="i")
      abline(h=ticks,col="#DFE7EC",lwd=.8)
      axis(1,seq(0,100,20),cex.axis=.88)
      axis(2,ticks,cex.axis=.88)
      n <- integer()
      for (m in names(colours)) {
        s <- v[v$method==m,]
        lines(s$bin*5-2.5,s$percent,type="o",pch=if(m=="npmle")16 else 2,
              cex=.7,col=colours[m],lwd=1.4)
        n[m] <- sum(s$total)
      }
      title <- if (lim==1) "No filter" else if (lim==0) "No zero counts" else
        sprintf("At most %g%% zeros",100*lim)
      mtext(title,side=3,line=1.45,font=2,cex=1)
      mtext(sprintf("CSs retained   %d / %d",n[1],n[2]),side=3,line=.28,cex=.82)
    }
    desc <- if(rank_rule=="fixed") "Original within-tissue ranks" else
      "Within-tissue ranks recomputed after filtering"
    mtext(sprintf("%s   |   CS lfsr < %.2f",desc,cut),3,outer=TRUE,line=2.35,font=2,cex=1.15)
    mtext("NPMLE (circles)",3,outer=TRUE,line=.7,at=.39,col=colours[1],font=2)
    mtext("Unimodal (triangles)",3,outer=TRUE,line=.7,at=.62,col=colours[2],font=2)
    mtext("Mean CPM percentile within tissue",1,outer=TRUE,line=.45)
    mtext(sprintf("Bins with fewer than %d CSs are hidden here and retained in the tables.",min_bin),
          side=1,outer=TRUE,line=2.05,cex=.88,col="#445F70")
    mtext("High-purity CSs below threshold (%)",2,outer=TRUE,line=.7,las=0)
  }
}

slider_expression_zeros <- function(cutoffs=.05,root=NULL,out="output/slider_expression_zeros",
                                    limits=c(1,.50,.20,.10,.05,0)) {
  start <- proc.time()
  methods <- c("npmle","unimodal")
  stopifnot(length(cutoffs)>0,!anyDuplicated(cutoffs),all(cutoffs %in% c(.01,.05,.10)),
            length(limits)==6L,all(is.finite(limits)),all(diff(limits)<0),
            limits[1]==1,limits[6]==0)
  if (is.null(root)) {
    roots <- c("output/slider_expression_elbo","output/slider_expression")
    found <- vapply(roots,function(x) all(file.exists(file.path(x,methods,"gene_tissue.csv"))),
                    logical(1))
    if (!any(found)) stop("Need both gene_tissue.csv files from slider_expression.R. Check getwd().")
    root <- roots[which(found)[1]]
  }
  paths <- file.path(root,methods,"gene_tissue.csv")
  message("Using ",root)
  elbo <- NULL
  if (any(vapply(paths,function(p) !"last_elbo_delta" %in% names(read.csv(p,nrows=1L)),logical(1)))) {
    message("Joining the legacy files to the saved ELBO increments")
    elbo <- zero_read("output/slider_elbo_all/elbo_increments.csv",
                      c(method="character",gene="character",tissue="character",
                        index="integer",n_cs="integer",last_elbo_delta="numeric"))
  }
  results <- lapply(methods,function(m) zero_sweep(zero_input(root,m,cutoffs,elbo),m,cutoffs,limits))
  tab <- do.call(rbind,lapply(results,"[[","summary"))
  bins <- do.call(rbind,lapply(results,"[[","bins"))
  tissues <- zero_tissue_table(bins)
  main_cut <- if (.05 %in% cutoffs) .05 else cutoffs[1]
  primary <- subset(tab,unit=="CS" & contrast=="lower_vs_upper_half" &
                         ranking=="fixed" & lfsr==main_cut)
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  write.csv(tab,file.path(out,"contrasts.csv"),row.names=FALSE)
  write.csv(bins,file.path(out,"bins.csv"),row.names=FALSE)
  write.csv(primary,file.path(out,"primary.csv"),row.names=FALSE)
  write.csv(tissues,file.path(out,"by_tissue.csv"),row.names=FALSE)
  zero_pdf(bins,file.path(out,"expression_by_zeros.pdf"))
  message("CSs, original ranks, lower versus upper expression half, lfsr < ",primary$lfsr[1])
  print(primary[c("method","max_zero","retained","low_n","low_pct","high_n","high_pct",
                  "adjusted_RR","lo95","hi95","tissues_higher","tissues_compared")],
        digits=3,row.names=FALSE)
  message("max_zero=1 means unfiltered. max_zero=0 requires expression in every fitted donor.")
  message("Adjusted RR compares the two rates using common tissue weights. Intervals cluster by gene.")
  message("Results in ",normalizePath(out),". Elapsed ",
          round((proc.time()-start)[["elapsed"]],1)," seconds.")
  invisible(list(primary=primary,contrasts=tab,bins=bins,by_tissue=tissues))
}
if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if (!all(args %in% "--all-lfsr")) stop("Only optional flag is --all-lfsr")
  slider_expression_zeros(if ("--all-lfsr" %in% args) c(.05,.01,.10) else .05)
}
