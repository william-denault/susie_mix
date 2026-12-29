# Audit 95% sets before and after filtering, without saving individual data.
# Requires fit_models.R and metrics.R. MIX sets on expanded coding columns
# cannot be reconstructed from the collapsed biological-SNP alpha matrix.

sd_unfiltered_sets <- function(fit, slider) {
  if (!slider || all(fit$delta == 0)) {
    # The no-X path returns active, deduplicated sets without an LD matrix.
    cs <- susieR::susie_get_cs(fit, coverage=.95, use_rfast=FALSE)$cs
    return(lapply(cs, as.integer))
  }
  # Mirror get_cs.slide_individual in susieRSlidePrior 0.3.0. Only rank
  # active components. The native fitter checks duplicate membership after
  # rejecting low-purity components, so compare by SNP set, not component ID.
  cs <- lapply(which(fit$V > 1e-9), function(l) {
    a <- fit$alpha[l,]
    j <- order(a, decreasing=TRUE)
    n <- match(TRUE, cumsum(a[j]) >= .95, nomatch=length(j))
    sort(j[seq_len(n)])
  })
  if (isTRUE(fit$null_index > 0))
    cs <- Filter(function(x) !(fit$null_index %in% x), cs)
  cs[!duplicated(cs)]
}

sd_audit_sets <- function(fit, X, slider) {
  cs <- sd_unfiltered_sets(fit, slider)
  # A failing pair proves failure. For a passing set check every pair, using
  # the same bounded-memory block code as the original native purity audit.
  raw <- vapply(cs, function(j) {
    if (length(j)==1L) return(TRUE)
    if (length(j)>16L && sd_exact_min(X,j[1:16]) <= .5) return(FALSE)
    sd_exact_min(X,j) > .5
  }, TRUE)
  # sd_fit_models has already checked every surviving native set exactly.
  # Align the purity rows as in sd_score, then match sets by sorted members.
  s <- fit$sets
  pass <- integer()
  if (length(s$cs)) {
    p <- s$purity
    if (!is.null(names(s$cs)) && all(names(s$cs) %in% rownames(p)))
      p <- p[names(s$cs),,drop=FALSE]
    pass <- which(p[,"min.abs.corr"] > .5)
  }
  native <- rep(FALSE,length(cs))
  component <- rep(NA_integer_,length(cs))
  for (i in pass) {
    j <- sort(as.integer(s$cs[[i]]))
    at <- which(vapply(cs, identical, TRUE, j))
    stopifnot(length(at)==1L, !native[at])
    native[at] <- TRUE
    component[at] <- s$cs_index[i]
  }
  stopifnot(sum(native)==length(pass))
  list(cs=cs, native=native, raw=raw, component=component)
}

sd_purity_audit <- function(fits, X, truth) {
  stopifnot(all(c("additive","slider","uniform") %in% names(fits)))
  a <- sd_audit_sets(fits$additive,X,FALSE)
  high <- a$cs[a$native]
  low <- a$cs[!a$native]
  j <- truth$truth
  count <- function(cs, prefix) {
    z <- c(n_cs=length(cs), covered=sum(vapply(cs,function(x) any(j %in% x),TRUE)),
           recovered=sum(j %in% unlist(cs,use.names=FALSE)), size_sum=sum(lengths(cs)))
    setNames(z,paste0(prefix,"_",names(z)))
  }
  row <- function(method) {
    fit <- fits[[method]]
    slider <- method!="additive"
    b <- if (slider) sd_audit_sets(fit,X,TRUE) else a
    totals <- c(n_truth=length(j),count(b$cs,"all"),count(b$cs[b$raw],"raw"),
                count(b$cs[b$native],"native"),native_only=sum(b$native & !b$raw),
                raw_only=sum(!b$native & b$raw))
    # Each native Slider CS is counted once. High-purity overlap takes
    # priority. For low-only overlap, compare with the largest Jaccard
    # match, breaking ties by the original additive component order.
    v <- c(overlap_high=0L,overlap_low_only=0L,disjoint=0L,low_subset=0L,
           low_identical=0L,low_smaller=0L,low_pass_raw=0L,low_covered=0L,
           low_called05=0L,low_called10=0L,low_uncalled05_covered=0L,
           high_called05=0L,disjoint_called05=0L)
    if (!slider) v[] <- NA_integer_
    if (slider) for (i in which(b$native)) {
      x <- b$cs[[i]]
      tab <- matrix(fit$alpha_delta[b$component[i],x,,drop=FALSE],nrow=length(x))
      lfsr <- unname(sd_delta_score(colSums(tab),fit$delta_grid)[1])
      if (any(vapply(high,function(h) any(x %in% h),TRUE))) {
        v["overlap_high"] <- v["overlap_high"]+1L
        v["high_called05"] <- v["high_called05"]+(lfsr < .05)
        next
      }
      shared <- vapply(low,function(h) sum(x %in% h),integer(1))
      if (!any(shared>0L)) {
        v["disjoint"] <- v["disjoint"]+1L
        v["disjoint_called05"] <- v["disjoint_called05"]+(lfsr < .05)
        next
      }
      best <- which.max(shared/(length(x)+lengths(low)-shared))
      smaller <- length(x)<length(low[[best]])
      covered <- any(j %in% x)
      inc <- c(overlap_low_only=1L, low_subset=smaller && shared[best]==length(x),
               low_identical=identical(x,low[[best]]),low_smaller=smaller,
               low_pass_raw=b$raw[i], low_covered=covered, low_called05=lfsr<.05,
               low_called10=lfsr<.10, low_uncalled05_covered=covered && lfsr>=.05)
      v[names(inc)] <- v[names(inc)] + inc
    }
    if (slider) stopifnot(sum(v[1:3])==sum(b$native))
    data.frame(method,as.list(c(totals,v)),row.names=NULL)
  }
  sd_bind(lapply(c("additive","slider","uniform"),row))
}

sd_purity_report <- function(d, output) {
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  stopifnot(!anyDuplicated(d[c("rep_id","cell","method")]),
            setequal(d$method,c("additive","slider","uniform")))
  fields <- names(d)[match("n_truth",names(d)):match("disjoint_called05",names(d))]
  pct <- function(a,b) ifelse(b>0,100*a/b,NA_real_)
  summarize <- function(keys,file) {
    id <- interaction(d[keys],drop=TRUE)
    z <- cbind(d[!duplicated(id),keys,drop=FALSE],
               rowsum(cbind(datasets=1L,d[fields]),id,reorder=FALSE))
    for (s in c("all","raw","native")) {
      n <- z[[paste0(s,"_n_cs")]]
      z[[paste0(s,"_coverage_pct")]] <- pct(z[[paste0(s,"_covered")]],n)
      z[[paste0(s,"_power_pct")]] <- pct(z[[paste0(s,"_recovered")]],z$n_truth)
    }
    z$low_coverage_pct <- pct(z$low_covered,z$overlap_low_only)
    z$low_pass_raw_pct <- pct(z$low_pass_raw,z$overlap_low_only)
    z$low_called05_pct <- pct(z$low_called05,z$overlap_low_only)
    z$low_uncalled05_coverage_pct <- pct(z$low_uncalled05_covered,z$overlap_low_only-z$low_called05)
    z <- z[do.call(order,unname(as.list(z[keys]))),]
    write.csv(z,file.path(output,file),row.names=FALSE)
    z
  }
  pooled <- summarize(c("scenario","method"),"purity_pooled.csv")
  summarize(c("scenario","k","pve","method"),"purity_by_k_pve.csv")
  # Exact count identity. Separate differences before any filtering, the
  # extra retained sets under the SAME dosage LD rule, and the further
  # change from measuring purity in each method's own encoding.
  base <- d[d$method=="additive",]
  ids <- function(x) paste(x$rep_id,x$cell)
  contrasts <- lapply(c("slider","uniform"),function(m) {
    x <- d[d$method==m,]
    a <- base[match(ids(x),ids(base)),]
    stopifnot(identical(ids(x),ids(a)), all(a$n_truth==x$n_truth))
    summarize_gain <- function(i) {
      counts <- function(field) sum(x[[field]][i]-a[[field]][i])
      before <- counts("all_n_cs")
      raw <- counts("raw_n_cs")
      native <- counts("native_n_cs")
      change <- x$native_n_cs[i]-a$native_n_cs[i]
      gain <- pmax(change,0)
      loss <- -pmin(change,0)
      called <- (x$high_called05[i]+x$low_called05[i]+x$disjoint_called05[i])>0
      recovered <- function(field) 100*counts(field)/sum(x$n_truth[i])
      stopifnot(sum(gain)-sum(loss)==native)
      data.frame(method=m,scenario=x$scenario[i[1]],datasets=length(i),
                 susie_native_cs=sum(a$native_n_cs[i]), slider_native_cs=sum(x$native_n_cs[i]),
                 gross_gain=sum(gain),gross_loss=sum(loss),net_native_cs=native,
                 gross_gain_without_any_call05=sum(gain[!called]),
                 pct_gross_gain_without_any_call05=pct(sum(gain[!called]),sum(gain)),
                 net_before_filter=before,net_common_ld=raw,
                 filter_contribution=raw-before,coding_contribution=native-raw,
                 power_before_filter_pp=recovered("all_recovered"),
                 power_common_ld_pp=recovered("raw_recovered"),
                 power_native_pp=recovered("native_recovered"))
    }
    sd_bind(lapply(split(seq_len(nrow(x)),x$scenario),summarize_gain))
  })
  write.csv(sd_bind(contrasts),file.path(output,"purity_accounting.csv"),row.names=FALSE)
  invisible(pooled)
}
