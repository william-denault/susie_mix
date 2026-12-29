# Aggregate every paired difference with equal weight. Blocks span tissues.
td_bind <- function(x) as.data.frame(data.table::rbindlist(x,use.names=TRUE))
td_group <- function(x,keys,fun) {
  k <- do.call(paste,c(x[keys],sep="\r"))
  td_bind(lapply(split(seq_len(nrow(x)),k),function(i) {
    val <- fun(x[i,,drop=FALSE])
    data.frame(x[rep(i[1],nrow(val)),keys,drop=FALSE],val,row.names=NULL)
  }))
}

td_validate <- function(x,p,tracks) {
  stopifnot(!anyDuplicated(x[c("id","mask","annotation","endpoint","adjustment")]),
            setequal(x$id,p$id),all(x$mask %in% c("all","no_segdup")),
            all(x$annotation %in% c("matched","pooled","exclusive")),
            all(x$endpoint %in% c("lead","posterior")),
            all(x$adjustment %in% c("raw","stratified","spline")))
  k <- match(x$id,p$id)
  n <- (1L+p$clean)*ifelse(p$tissue %in% names(tracks),3L,1L)*2L*
       ifelse(is.na(p$slider_dist),1L,3L)
  stopifnot(all(tabulate(k,nbins=nrow(p))==n),
            all(x$mask=="all" | p$clean[k]),all(is.finite(x$a)),all(is.finite(x$b)),
            all(x$annotation=="pooled" | p$tissue[k] %in% names(tracks)),
            all(x$adjustment=="raw" | !is.na(p$slider_dist[k])))
  sel <- x$annotation=="matched" & x$endpoint=="lead" & x$adjustment=="raw"
  obs <- lead_preview(p,tracks)
  stopifnot(all(x$a[sel]==obs$a[k[sel]]),all(x$b[sel]==obs$b[k[sel]]))
  invisible(TRUE)
}

td_reference <- function(root,z) {
  key <- function(method,mask,stratum) paste(method,mask,stratum)
  for (end in c("lead","posterior")) {
    name <- if(end=="posterior") "mass" else "lead"
    ref <- read.csv(file.path(root,paste0("reference_",name,".csv")))
    ref <- ref[ref$scope %in% c("primary","no_segdup"),]
    ref$mask <- ifelse(ref$scope=="primary","all",ref$scope)
    y <- subset(z,annotation=="pooled" & endpoint==end & adjustment=="raw")
    a <- key(ref$method,ref$mask,ref$stratum)
    b <- key(y$method,y$mask,y$stratum)
    stopifnot(!anyDuplicated(a),!anyDuplicated(b),all(a %in% b))
    y <- y[match(a,b),]
    if(end=="lead") {
      stopifnot(nrow(ref)==20L,all(y$pairs==ref$pairs),
        max(abs(y$delta_pp-ref$delta_pp),abs(y$lo-ref$lo),abs(y$hi-ref$hi),
            abs(y$additive_pct-100*ref$additive/ref$pairs),
            abs(y$slider_pct-100*ref$slider/ref$pairs))<1e-5)
    } else {
      stopifnot(nrow(ref)==16L,all(y$pairs==ref$sets),
        max(abs(y$delta_pp-ref$estimate_pp),abs(y$lo-ref$low95_pp),
            abs(y$hi-ref$high95_pp),abs(y$additive_pct-100*ref$mean_baseline),
            abs(y$slider_pct-100*ref$mean_slider))<1e-5)
    }
  }
  invisible(TRUE)
}

td_support <- function(x) {
  td_bind(lapply(c("all","lfsr05"),function(s) {
    q <- x[strata(x)[[s]],,drop=FALSE]
    if(!nrow(q)) return(NULL)
    data.frame(stratum=s,pairs=nrow(q),mean_snps=mean(q$n_snps),
       a_in_bins_lt5=mean(q$a_sparse),b_in_bins_lt5=mean(q$b_sparse),
       a_singleton=mean(q$a_singleton),b_singleton=mean(q$b_singleton),
       min_retained_a=min(q$retained_a),min_retained_b=min(q$retained_b))
  }))
}
td_influence <- function(x) {
  # Leave out each 1-Mb block and each tissue in turn. No re-selection of pairs.
  td_bind(lapply(c("locus","tissue"),function(k) {
    groups <- unique(x[[k]])
    td_bind(lapply(groups,function(g) {
      j <- x[[k]]!=g
      data.frame(excluding=k,value=g,pairs=sum(j),
        delta_pp=if(any(j)) 100*mean(x$b[j]-x$a[j]) else NA_real_)
    }))
  }))
}

td_report <- function(x,p,tracks,root,out,plan) {
  td_validate(x,p,tracks)
  keep <- c("method","gene","tissue","locus","cs_lfsr","additive_cs","slider_cs",
            "additive_lead","slider_lead","additive_dist","slider_dist","clean")
  x <- cbind(x,p[match(x$id,p$id),keep,drop=FALSE],row.names=NULL)
  p$covered <- p$tissue %in% names(tracks)
  coverage <- td_group(p,c("method","tissue"),function(q)
    data.frame(covered=q$covered[1],switches=nrow(q),clean=sum(q$clean),
               lfsr05=sum(q$cs_lfsr<.05),lfsr05_clean=sum(q$cs_lfsr<.05 & q$clean),
               missing_tss=sum(is.na(q$slider_dist))))
  # Pooled annotation on exactly the tissues used by the matched analysis.
  control <- x[x$annotation=="pooled" & x$tissue %in% names(tracks),]
  control$annotation <- "pooled_same_tissues"
  z <- rbind(x,control)
  comparable <- z[z$adjustment=="raw" & !is.na(z$tss),]
  comparable$adjustment <- "raw_known_tss"
  z <- rbind(z,comparable)
  keys <- c("method","mask","annotation","endpoint","adjustment")
  result <- td_group(z,keys,summary_rows)
  td_reference(root,result)
  primary <- subset(result,annotation=="matched" & stratum=="lfsr05")
  by_tissue <- td_group(subset(z,annotation=="matched"),c(keys,"tissue"),summary_rows)
  interaction <- td_group(z,keys,contrast_rows)
  support <- td_group(subset(x,annotation=="matched" & adjustment=="stratified"),
                      c("method","mask","endpoint"),td_support)
  influence <- td_group(subset(x,annotation=="matched" & endpoint=="posterior" &
          adjustment=="stratified" & cs_lfsr<.05),c("method","mask"),td_influence)
  outputs <- list(primary=primary,summary=result,by_tissue=by_tissue,
    interaction=interaction,support=support,leave_one_out=influence,coverage=coverage,pairs=x)
  for (nm in names(outputs)) {
    v <- outputs[[nm]]
    v$maf_basis <- plan$basis
    data.table::fwrite(v,file.path(out,paste0(nm,".csv")),na="")
  }
  plot_dnase_switches(transform(result,maf_basis=plan$basis),file.path(out,"tissue_dnase.pdf"))
  writeLines(c(paste("Run",basename(out)),paste("MAF",plan$basis),
      paste("Bundle index MD5",plan$bundle),paste("Scan ID",plan$run_id),
      paste(names(plan$files),plan$files),capture.output(sessionInfo())),
      file.path(out,"provenance.txt"))
  print(subset(primary,endpoint=="posterior",
        select=c(method,mask,adjustment,pairs,blocks,delta_pp,lo,hi)),row.names=FALSE)
  writeLines("All 1740 pairs checked against the frozen cohort, 36 pooled estimates checked.",
             file.path(out,"COMPLETE"))
  invisible(result)
}
