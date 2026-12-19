#!/usr/bin/env Rscript
# Base R >= 4.2. Start from /project2/mstephens/wdenault/susie_mix
#   source("script/analysis/slider_expression_zeros_interactive.R")
#   zero_explorer(z)                         # check against the existing R result
#   zero_explorer()                          # or use the previously saved bins.csv
#   zero_explorer(z, fine=FALSE)             # only the exported filter settings
#   zero_explorer(converged_only=TRUE)       # separate sensitivity analysis
#   Rscript --vanilla script/analysis/slider_expression_zeros_interactive.R
#
# The default adds whole-percentage filters 0--100, 10/20/40 bins and, if the
# two full delta_summary.rds files exist, lfsr .01/.05/.10. If only the binned
# summaries exist, the available controls follow the data. No model refitting.
# Only aggregate counts and, if available, pooled contrast summaries enter HTML.
# Existing expression.html, bins.csv and other results are left intact.

# Read the same paired measurements as slider_expression_zeros.R. These helpers
# are private to this standalone script and never mask the analysis functions.
ze_key <- function(x) paste(x$gene, x$tissue, sep="\r")
ze_read <- function(path, fields) {
  if (!file.exists(path)) stop("Missing ",path,call.=FALSE)
  h <- names(read.csv(path,nrows=1L))
  missing <- setdiff(names(fields),h)
  if (length(missing)) stop(path," lacks ",paste(missing,collapse=", "))
  cls <- rep("NULL",length(h))
  cls[match(names(fields),h)] <- fields
  read.csv(path,colClasses=cls,stringsAsFactors=FALSE)
}

ze_input <- function(root, method, cutoffs, elbo=NULL, converged_only=FALSE) {
  f <- file.path(root,method,"gene_tissue.csv")
  types <- c(gene="character",tissue="character",index="integer",n_cs="integer",
             converged="logical",n_hp="integer",n_positive="integer",
             mean_cpm="numeric",zero_fraction="numeric")
  h <- names(read.csv(f,nrows=1L))
  for (nm in intersect(h,c("last_elbo_delta","eligible_fit"))) {
    types[nm] <- if (nm=="eligible_fit") "logical" else "numeric"
  }
  a <- ze_read(f,types)
  stopifnot(!anyNA(a[c("gene","tissue","converged","n_hp","n_positive")]),
            all(a$n_positive>=0 & a$n_positive<=a$n_hp & a$n_hp<=a$n_cs))
  # Only pairs with a high-purity set can enter either denominator.
  a <- a[a$n_hp>0,]
  key <- ze_key(a)
  stopifnot(nrow(a)>0, !anyDuplicated(key), all(is.finite(a$mean_cpm) & a$mean_cpm>=0),
            all(is.finite(a$zero_fraction) & a$zero_fraction>=0 & a$zero_fraction<=1))
  cap <- which(!a$converged)
  if (!converged_only && !"last_elbo_delta" %in% names(a)) {
    if (is.null(elbo)) stop("Need output/slider_expression_elbo or the ELBO increments for capped fits.")
    e <- elbo[elbo$method==method & elbo$n_cs>0,]
    j <- match(key[cap],ze_key(e))
    stopifnot(!anyNA(j), !anyDuplicated(ze_key(e)),
              all(a$index[cap]==e$index[j]), all(a$n_cs[cap]==e$n_cs[j]))
    a$last_elbo_delta <- NA_real_
    a$last_elbo_delta[cap] <- e$last_elbo_delta[j]
  }
  keep <- a$converged
  if (!converged_only) {
    stopifnot(all(is.finite(a$last_elbo_delta[cap])))
    keep <- a$converged | abs(a$last_elbo_delta)<1e-3
    if ("eligible_fit" %in% names(a)) stopifnot(all(keep==a$eligible_fit))
  }
  a$hit05 <- a$n_positive
  if (any(cutoffs!=.05) && !(.10 %in% cutoffs) &&
      !file.exists(file.path("slider_fit_npmle_unimod","summaries",method,"delta_summary.rds"))) {
    # A complete .05-only export also identifies all calls below .01.
    f <- file.path("slider_fit_npmle_unimod/summaries",method,
                   "vs_susie1.0/plot/slider_cs_lfsr_lt_0.05/selected_cs.csv")
    d <- read.csv(f,stringsAsFactors=FALSE)
    id <- match(ze_key(d),key)
    stopifnot(!anyNA(id), !anyDuplicated(paste(id,d$cs)), all(a$converged[id]==d$converged),
              all(d$purity>.50 & d$cs_lfsr>=0 & d$cs_lfsr<.05),
              all(tabulate(id,nrow(a))==a$n_positive))
    a$hit01 <- tabulate(id[d$cs_lfsr<.01],nrow(a))
  } else if (any(cutoffs!=.05)) {
    src <- file.path("slider_fit_npmle_unimod","summaries",method,"delta_summary.rds")
    if (!file.exists(src)) stop("Missing ",src,". Run with cutoffs=.05 for the CSV-only analysis.")
    obj <- readRDS(src)
    stopifnot(isTRUE(obj$metadata$progress$complete), !NROW(obj$errors))
    d <- as.data.frame(obj$results)
    stopifnot(all(is.finite(d$purity)))
    d <- d[d$purity>.50,]
    id <- match(ze_key(d),key)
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


ze_methods <- c("unimodal","npmle")
ze_units <- c("CS","pair")
ze_ranks <- c("fixed","reranked")

# Make one compact vector per prior, unit, zero limit and ranking rule.
# The first block holds totals for every tissue and bin, subsequent blocks
# count positives at each lfsr cutoff. The pooled series is their exact sum.
ze_tag <- function(m,u,rule,p) paste(m,u,rule,p,sep="/")
ze_pack <- function(x) paste0("[",paste(x,collapse=","),"]")
ze_quote <- function(s) gsub("<","\\u003c",encodeString(enc2utf8(s), quote='"'),fixed=TRUE)
ze_checks <- function(b) {
  stopifnot(all(c("method","unit","ranking","max_zero","lfsr","tissue","bin","total","positive") %in% names(b)),
            !anyNA(b[c("method","unit","ranking","max_zero","lfsr","tissue","bin","total","positive")]),
            setequal(unique(b$method),ze_methods),setequal(unique(b$unit),ze_units),
            setequal(unique(b$ranking),ze_ranks),all(b$lfsr %in% c(.01,.05,.10)),
            all(b$max_zero>=0 & b$max_zero<=1), all(b$bin %in% 1:20),
            all(b$positive>=0 & b$positive<=b$total),all(b$total==floor(b$total)),
            all(b$positive==floor(b$positive)), "All" %in% b$tissue)
}

ze_from_bins <- function(b) {
  ze_checks(b)
  tissues <- sort(setdiff(unique(b$tissue),"All"))
  cuts <- sort(unique(b$lfsr))
  p <- round(100*b$max_zero,8)
  limits <- sort(unique(p))
  n <- length(tissues)*20
  stopifnot(n>0, nrow(b)==8L*length(limits)*length(cuts)*(n+20))
  blocks <- split(seq_len(nrow(b)),ze_tag(b$method,b$unit,b$ranking,p))
  stopifnot(length(blocks)==8L*length(limits))
  counts <- lapply(blocks,function(idx) {
    x <- b[idx,]
    a <- matrix(0L,n,1+length(cuts))
    for (i in seq_along(cuts)) {
      v <- x[x$lfsr==cuts[i],]
      pool <- v[v$tissue=="All",]
      v <- v[v$tissue!="All",]
      j <- (match(v$tissue,tissues)-1L)*20L+v$bin
      stopifnot(setequal(j,seq_len(n)),!anyDuplicated(j),identical(sort(as.integer(pool$bin)),1:20))
      if (i==1) a[j,1] <- v$total
      stopifnot(all(a[j,1]==v$total))
      a[j,i+1L] <- v$positive
      check_pool <- function(k,y) all(rowSums(matrix(a[,k],20))[pool$bin]==y)
      stopifnot(check_pool(1,pool$total), check_pool(i+1L,pool$positive))
    }
    as.vector(a)
  })
  for (m in ze_methods) for (u in ze_units) for (lim in limits) {
    v <- lapply(ze_ranks,function(rule) matrix(counts[[ze_tag(m,u,rule,lim)]],20))
    stopifnot(all(colSums(v[[1]])==colSums(v[[2]])))
    if (lim==100) stopifnot(all(v[[1]]==v[[2]]))
  }
  list(tissues=tissues,limits=limits,cuts=cuts,k=20,counts=counts)
}

ze_fine <- function(root, cuts, ref=NULL, resolution=40L, converged_only=FALSE) {
  paths <- file.path(root,ze_methods,"gene_tissue.csv")
  elbo <- NULL
  if (!converged_only && any(vapply(paths,function(f) !"last_elbo_delta" %in% names(read.csv(f,nrows=1)),logical(1)))) {
    elbo <- ze_read("output/slider_elbo_all/elbo_increments.csv",
                    c(method="character",gene="character",tissue="character",index="integer",
                      n_cs="integer",last_elbo_delta="numeric"))
  }
  a <- setNames(lapply(ze_methods,function(m) ze_input(root,m,cuts,elbo,converged_only)),ze_methods)
  tissues <- sort(unique(unlist(lapply(a,function(d) d$tissue))))
  if (!is.null(ref)) {
    stopifnot(setequal(tissues,ref$tissues),all(ref$cuts %in% cuts))
    tissues <- ref$tissues
  }
  limits <- sort(unique(c(0:100,ref$limits)))
  counts <- list()
  for (m in ze_methods) for (u in ze_units) {
    message("Binning ",m," / ",u," at ",length(limits)," zero thresholds")
    x <- a[[m]]
    times <- if (u=="CS") x$n_hp else rep(1L,nrow(x))
    i <- rep(seq_len(nrow(x)),times)
    within <- sequence(times)
    t <- match(x$tissue[i],tissues)
    cpm <- x$mean_cpm[i]
    zeros <- x$zero_fraction[i]
    hits <- lapply(cuts,function(cut) within<=x[[sprintf("hit%02d",round(100*cut))]][i])
    K <- resolution
    N <- length(tissues)*K
    bin_id <- function(keep) {
      if (!length(keep)) return(integer())
      offset <- (t[keep]-1L)*K
      rank_bin <- function(y) 1L+floor(K*(rank(y,ties.method="average")-.5)/length(y))
      offset+as.integer(ave(cpm[keep],t[keep],FUN=rank_bin))
    }
    base <- bin_id(seq_along(i))
    last <- -1L
    for (lim in limits) {
      keep <- which(zeros<=lim/100)
      if (length(keep)!=last) {
        ids <- list(fixed=base[keep],reranked=if(length(keep)==length(i)) base else bin_id(keep))
        last <- length(keep)
      }
      for (rule in ze_ranks) {
        tag <- ze_tag(m,u,rule,lim)
        b <- ids[[rule]]
        vec <- c(tabulate(b,N),unlist(lapply(hits,function(hit) tabulate(b[hit[keep]],N)),use.names=FALSE))
        if (!is.null(ref) && lim %in% ref$limits) {
          # Every cell at each saved threshold must reproduce the original run.
          q <- matrix(colSums(matrix(vec,K/20L)),N*20L/K)
          q <- as.vector(q[,c(1L,1L+match(ref$cuts,cuts)),drop=FALSE])
          if (!all(ref$counts[[tag]]==q)) stop("Saved bins disagree with gene_tissue.csv for ",tag)
        }
        counts[[tag]] <- vec
      }
    }
  }
  list(tissues=tissues,limits=limits,cuts=cuts,k=resolution,counts=counts,strict=converged_only)
}

ze_data <- function(x,intervals=NULL,preview=NULL) {
  key <- names(x$counts)
  lines <- paste0(ze_quote(key),":",vapply(x$counts,ze_pack,character(1)))
  ci <- "{}"
  if (NROW(intervals)) {
    d <- subset(intervals, contrast=="lower_vs_upper_half" & is.finite(lo95) & is.finite(hi95))
    if (nrow(d)) {
      k <- paste(ze_tag(d$method,d$unit,d$ranking,round(100*d$max_zero,8)),round(100*d$lfsr),sep="/")
      ci <- paste0("{",paste(sprintf('%s:[%.12g,%.12g,%.12g]',ze_quote(k),d$adjusted_RR,d$lo95,d$hi95),collapse=","),"}")
    }
  }
  c(paste0('{"tissues":',ze_pack(ze_quote(x$tissues)),',"limits":',ze_pack(x$limits),
           ',"cuts":',ze_pack(round(x$cuts*100)),',"k":',x$k,',"ci":',ci,
           ',"strict":',if(isTRUE(x$strict)) "true" else "false",
           ',"preview":',if(is.null(preview)) "null" else preview,',"series":{'),
    paste0(lines,ifelse(seq_along(lines)<length(lines),",","")), "}}")
}

zero_explorer <- function(z=NULL, fine=TRUE, all_lfsr=TRUE,
                          out="output/slider_expression_zeros", root=NULL,
                          converged_only=FALSE) {
  start <- proc.time()[3]
  if (converged_only) {
    if (!is.null(z) || !fine) stop("Use zero_explorer(converged_only=TRUE) without z or fine=FALSE.")
    if (missing(out)) out <- "output/slider_expression_zeros_converged"
  }
  b <- z$bins
  path <- file.path(out,"bins.csv")
  if (is.null(b) && !converged_only && file.exists(path)) {
    b <- read.csv(path,stringsAsFactors=FALSE)
    cf <- file.path(out,"contrasts.csv")
    if (file.exists(cf)) z <- list(contrasts=read.csv(cf))
  }
  ref <- if (!is.null(b)) ze_from_bins(b) else NULL
  if (is.null(root)) {
    roots <- c("output/slider_expression_elbo","output/slider_expression")
    available <- vapply(roots,function(p) all(file.exists(file.path(p,ze_methods,"gene_tissue.csv"))),logical(1))
    if (any(available)) root <- roots[which(available)[1]]
  }
  if (!is.null(root) && !is.null(ref) && !file.exists("output/slider_elbo_all/elbo_increments.csv")) {
    has_delta <- vapply(file.path(root,ze_methods,"gene_tissue.csv"),
                        function(f) "last_elbo_delta" %in% names(read.csv(f,nrows=1L)),logical(1))
    if (!all(has_delta)) fine <- FALSE
  }
  if (fine && !is.null(root)) {
    scores <- file.path("slider_fit_npmle_unimod/summaries",ze_methods,"delta_summary.rds")
    full <- all(file.exists(scores))
    selected <- file.path("slider_fit_npmle_unimod/summaries",ze_methods,
                          "vs_susie1.0/plot/slider_cs_lfsr_lt_0.05/selected_cs.csv")
    can01 <- all(file.exists(selected) | file.exists(scores))
    if (!full && (.10 %in% ref$cuts || (.01 %in% ref$cuts && !can01))) {
      message("Preserving all saved cutoffs using binned data only because full CS files are absent.")
      x <- ref
    } else {
      cuts <- if (full && all_lfsr) c(.01,.05,.10) else sort(unique(c(.05,ref$cuts,if(can01 && all_lfsr) .01)))
      x <- ze_fine(root,cuts,ref,converged_only=converged_only)
    }
  } else x <- ref
  if (is.null(x)) stop("Need z from slider_expression_zeros(), bins.csv, or both gene_tissue.csv files.")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  dest <- file.path(out,if (converged_only) "expression_zeros_converged.html" else "expression_zeros.html")
  writeLines(c(ze_head(),ze_data(x,z$contrasts),ze_body()),dest,useBytes=TRUE)
  message("Saved ",normalizePath(dest)," (",length(x$limits)," zero settings, ",
          length(x$tissues)," tissues, ",length(x$cuts)," lfsr cutoffs, ",
          round(proc.time()[3]-start,1)," seconds).")
  invisible(dest)
}

ze_head <- function() r"---(<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Slider &middot; Zero counts and non-additivity</title>
<style>
:root{color-scheme:light;--paper:#f4f7f9;--bg:#fff;--ink:#142f42;--muted:#526878;--line:#dbe3ea;--tint:#edf6f6;--u:#036c78;--n:#b84a18;--note:#fff4df;--noteink:#82410d}
@media(prefers-color-scheme:dark){:root{color-scheme:dark;--paper:#0e1820;--bg:#152630;--ink:#e8f2fa;--muted:#acc2d0;--line:#314955;--tint:#1b3842;--u:#56d7d7;--n:#ffa574;--note:#423221;--noteink:#ffcb89}}
*{box-sizing:border-box}body{margin:0;background:var(--paper);color:var(--ink);font:15px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1240px;margin:auto;padding:26px 32px 40px}h1,h2,h3,p{margin:0}
h1{font-size:clamp(25px,3vw,35px);line-height:1.16;letter-spacing:-.035em;margin:6px 0 9px}
h2{font-size:21px;line-height:1.3;letter-spacing:-.02em}
.top,.row,.legend,.counter,.binhead,.switch,.actions{display:flex;align-items:center;gap:12px}
.row,.top,.counter,.binhead{justify-content:space-between}
.top,.row,.legend,.actions{flex-wrap:wrap}
.brand{color:var(--u);font-size:12px;letter-spacing:.14em;font-weight:750;display:flex;align-items:center;gap:10px}
.brand i{display:block;width:29px;height:18px;background:linear-gradient(90deg,var(--u) 0 16%,transparent 16% 28%,var(--u) 28% 44%,transparent 44% 56%,var(--u) 56% 72%,transparent 72% 84%,var(--n) 84%);clip-path:polygon(0% 70%,20% 70%,20% 34%,50% 34%,50% 0,79% 0,79% 47%,100% 47%,100% 100%,0 100%)}
.sub,small,footer,figcaption{color:var(--muted)}.sub{font-size:14px}
#preview{color:var(--noteink);background:var(--note);padding:10px 14px;margin-top:16px;border-radius:7px;font-size:13px}
button,select{font:inherit;font-size:14px;font-weight:550;color:inherit;background:var(--bg);border:1px solid var(--line);border-radius:7px;min-height:38px;padding:7px 12px;cursor:pointer}
button:hover,select:hover{border-color:var(--u);color:var(--u)}
button:disabled{opacity:.4;cursor:default}
:focus-visible{outline:3px solid var(--u);outline-offset:3px}
label,fieldset{min-width:0}label>span,legend,.caption{display:block;color:var(--muted);font-size:12px;font-weight:650;margin-bottom:5px}
select{width:100%;text-overflow:ellipsis}fieldset{padding:0;margin:0;border:0}legend{padding:0}
.controls{display:grid;grid-template-columns:1fr 1fr auto auto;gap:16px;align-items:end;margin:20px 0 18px}
.switch{gap:0}.switch button{border-radius:0;min-width:48px;margin-left:-1px}.switch button:first-child{border-radius:7px 0 0 7px;margin-left:0}.switch button:last-child{border-radius:0 7px 7px 0}
.switch [aria-pressed=true]{background:var(--ink);color:var(--bg);border-color:var(--ink)}
figure{margin:0;padding:22px 24px 16px;background:var(--bg);border:1px solid var(--line);border-radius:14px}
.legend{gap:10px 22px;font-size:13px}
.key{display:inline-flex;align-items:center;gap:7px;font-weight:650}
.u{color:var(--u)}.n{color:var(--n)}.key span{font-weight:500;color:var(--muted)}
.frame{display:grid;grid-template-columns:minmax(0,1fr) 237px;gap:26px;align-items:center;margin:16px 0}
#plot{position:relative;min-width:0;touch-action:pan-y;cursor:crosshair}
svg{display:block;max-width:100%}aside{background:var(--paper);border-radius:11px;padding:16px}
.binhead{gap:6px}.binhead strong{font-size:18px}.binhead button{min-height:32px;padding:1px 9px;font-size:19px;line-height:1}
#binNumber{font-size:12px;color:var(--muted);text-align:center;margin:2px 0 9px}
article{border-top:1px solid var(--line);padding:11px 0}article:last-child{padding-bottom:0}
.counter{font-size:14px;font-weight:650;gap:6px}.counter strong{font-size:21px;letter-spacing:-.03em}
.detail{font-size:13px;color:var(--muted)}.detail + .detail{margin-top:3px}
figcaption{font-size:13px;border-top:1px solid var(--line);padding-top:12px}
.tissues{margin:28px 0 14px}.tissues label{display:flex;align-items:center;gap:6px;cursor:pointer;font-size:14px}
input{accent-color:var(--u)}#grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px}
.mini{padding:14px 16px 10px;text-align:left;min-width:0;border-radius:10px;font-weight:400;position:relative}
.mini[aria-pressed=true]{border-color:var(--u);box-shadow:inset 0 0 0 1px var(--u)}
.mini h3{font-size:15px;font-weight:650;line-height:1.35;overflow-wrap:anywhere}
.mini .key{font-size:12px;gap:3px;font-weight:500}
.mini .row{gap:4px 12px}.mini .legend{gap:12px}
footer{margin:18px 0;font-size:13px}footer p{margin:4px 0}
[hidden]{display:none!important}
@media(max-width:1070px){#grid{grid-template-columns:repeat(2,minmax(0,1fr))}.frame{gap:14px;grid-template-columns:minmax(0,1fr) 213px}main{padding:20px}}
@media(max-width:820px){.controls{grid-template-columns:1fr 1fr;gap:12px}.switch button{flex:1}}
@media(max-width:760px){.frame{display:block}aside{margin-top:12px;display:grid;grid-template-columns:1fr 1fr;gap:0 16px;padding:12px}.binhead,#binNumber{grid-column:1/-1}.binhead{max-width:250px;width:100%;justify-self:center}article{padding:8px 0 0}.counter{flex-wrap:wrap;gap:0 6px}.counter strong{font-size:18px}figure{padding:16px}.legend{gap:6px 14px}h1{margin-top:12px}}
@media(max-width:570px){main{padding:16px 12px}.actions{gap:6px}.actions button{font-size:12px;padding:6px 9px}#grid{grid-template-columns:1fr}.legend{font-size:12px}.controls{grid-template-columns:1fr 1fr;gap:10px}.controls>label,.controls>fieldset{grid-column:1/-1}.controls>label:nth-child(-n+2){grid-column:span 1}.switch button{min-width:0;padding:7px 4px}select{font-size:13px;padding:7px 4px}figure{padding:14px 10px}}
@media(max-width:385px){.controls{grid-template-columns:1fr}.counter .key{font-size:12px}.counter{display:block}.counter strong{display:block}.detail{font-size:12px}}
@media print{body{background:white}.actions,.binhead button{display:none}main{padding:0}.mini,figure{break-inside:avoid}}
#across{font-size:12px;text-align:right;width:100%;border-collapse:collapse;color:var(--muted);margin-top:5px}
#across th{font-weight:600}#across th:first-child,#across td:first-child{text-align:left}
#across td,#across th{padding:4px}#across .active{background:var(--tint);font-weight:650;color:var(--ink)}
@media(max-width:760px){#across{grid-column:1/-1}}

body{font-variant-numeric:tabular-nums}
#filters{display:grid;grid-template-columns:1.25fr 1fr;align-items:start;gap:24px;margin-top:22px;background:var(--bg);border:1px solid var(--line);border-radius:12px;padding:15px 20px 14px}
#filters h3,#filters legend{font-size:14px;color:var(--ink);font-weight:650;margin:0}
#filters p{font-size:13px;color:var(--muted);margin-top:5px}
#limit{width:100%;margin:6px 0 3px;cursor:pointer;display:block;height:18px}
#value{font-weight:750;font-size:18px;color:var(--u)}
#presets{display:flex;flex-wrap:wrap;gap:4px}
#presets button{font-size:12px;min-height:26px;padding:3px 9px;border:1px solid transparent;color:var(--muted);background:var(--paper)}
#presets button[aria-pressed=true]{background:var(--tint);color:var(--u);border-color:var(--u)}
#ranks{margin-top:7px}#ranks button{flex:1}.controls{margin:16px 0}
#message{background:var(--note);color:var(--noteink);font-size:13px;padding:10px 14px;margin-top:12px;border-radius:7px}
#message button{color:var(--noteink);background:transparent;min-height:20px;font-size:13px;text-decoration:underline;border:0;padding:0 4px}
#halves{margin:14px 0 2px;display:grid;grid-template-columns:1fr 1fr;gap:10px}
.half{background:var(--paper);padding:11px 15px;border-radius:9px}
.half .row{font-size:13px;gap:6px}
.half .row strong{font-size:16px}.half .row .detail{font-size:12px}
.half small{display:block;margin:3px 0 0 0;font-size:12px}
.half .bars{display:grid;grid-template-columns:92px 1fr 65px;gap:7px 10px;align-items:center;margin:16px 0;font-size:13px;color:var(--muted)}
.bars div{height:14px;border-radius:3px;background:var(--line)}
.bars i{height:100%;display:block;background:currentColor;border-radius:3px}
.cap{color:var(--muted);font-size:12px}.cap span{font-weight:600}
#note{margin-top:12px}
#notice{font-size:13px;line-height:1.4;color:var(--muted);margin-top:8px}
#notice.error{color:var(--n)}
#more{margin-left:auto}#file{display:none}
#rankText{min-height:2.6em}
@media(max-width:850px){#filters{grid-template-columns:1fr;gap:14px}#rankText{min-height:0}#halves{grid-template-columns:1fr}.actions{gap:6px}.actions button{font-size:13px;padding:6px 9px}}
@media(max-width:520px){#filters{padding:12px;gap:10px;margin-top:14px}#presets button{padding:3px 6px}#filters legend,#filters h3{font-size:13px}#halves .row strong{font-size:15px}#ranks button{font-size:13px}#halves{gap:6px}.half{padding:9px}.controls{gap:10px}.key span{font-size:12px}.half .bars{grid-template-columns:75px 1fr 54px}}
</style></head>
<body><main>
<div class="top"><div class="brand"><i></i>SLIDER &nbsp;/&nbsp; GTEx</div>
<div class="actions">
<input type="file" id="file" accept=".csv,text/csv" multiple>
<button id="load">Open bins.csv</button>
<button id="save" hidden>Save HTML</button>
<button id="csv">Download CSV</button><button id="svg">Save chart</button>
</div></div>
<h1>Non-additivity after filtering zero counts</h1>
<p id="subtitle" class="sub"></p>
<div id="notice" role="status" hidden></div>
<div id="message" hidden></div>
<section id="filters" aria-label="Zero filter and expression ranking">
<div>
<div class="row"><h3><label for="limit">Maximum fraction of donors with zero reads</label></h3><output id="value" for="limit"></output></div>
<input type="range" id="limit" min="0" max="100" step="1" value="100">
<div id="presets" aria-label="Zero percentage shortcuts"></div>
</div>
<fieldset><legend>Expression ranks</legend>
<div class="switch" id="ranks"><button data-rank="fixed" aria-pressed="true">Fixed</button><button data-rank="reranked" aria-pressed="false">Recomputed</button></div>
<p id="rankText"></p>
</fieldset>
</section>
<section class="controls" aria-label="Plot settings">
<label><span>Tissue</span><select id="tissue"></select></label>
<label><span>Count by</span><select id="unit"><option value="CS">Credible sets</option><option value="pair">Gene&ndash;tissue pairs</option></select></label>
<fieldset><legend>CS delta lfsr below</legend><div id="cuts" class="switch"></div></fieldset>
<fieldset><legend>Quantile bins</legend><div id="bins" class="switch"></div></fieldset>
</section>
<figure id="figure">
<div class="row" aria-live="polite"><h2 id="scope"></h2><div id="totals" class="legend"></div></div>
<div id="halves"></div>
<div class="frame" id="frame">
<div id="plot"></div>
<aside aria-label="Selected expression bin">
<div class="binhead"><button id="prev" aria-label="Previous bin">&lsaquo;</button><strong id="interval"></strong><button id="next" aria-label="Next bin">&rsaquo;</button></div>
<div id="binNumber"></div><div id="details" style="display:contents"></div>
<table id="across" aria-label="Selected bin rates by lfsr cutoff"></table></aside>
</div>
<figcaption id="note"></figcaption>
</figure>
<div id="compare" class="row tissues"><div><h2>Compare tissues</h2><p class="sub">Select a tissue to inspect its bins above. Counts show the denominator after filtering for each prior.</p></div>
<label><input id="same" type="checkbox" checked> Shared y-axis</label></div>
<section id="grid" aria-label="All tissue charts"></section>
<footer><p id="definition"></p><p id="method"></p></footer>
</main>
<script id="data" type="application/json">)---"

ze_body <- function() r"---(</script>
<script>
"use strict";
const el=id=>document.getElementById(id);
const methods=['unimodal','npmle'], names=['Unimodal','NPMLE'];
let fitDescription='';
const metric='mean CPM';
let db, tissues, cuts, limits, active=0, K=20, bin=3, rows=[], layout=null;
let cut='0.05', rule='fixed', lim=100;
const fmt=n=>n.toLocaleString('en-US');
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const scopeName=i=>i===0?'All tissues pooled':tissues[i];
const pct=r=>r[1]>0?100*r[0]/r[1]:null;
const rate=r=>r[1]?pct(r).toFixed(2)+'%':'\u2014';
const count=r=>fmt(r[0])+' / '+fmt(r[1]);
const rankLabel=()=>rule==='fixed'?'Fixed ranks':'Recomputed ranks';
const unitLabel=()=>el('unit').value==='CS'?'credible sets':'gene\u2013tissue pairs';
const zeroLabel=()=>lim===100?'No filter':lim===0?'No zeros':lim+'% max';
const key=(m,u,r,p)=>[m,u,r,p].join('/');
const showError=s=>{el('notice').hidden=false;el('notice').className='error';el('notice').textContent=s};
const entry=m=>key(m,el('unit').value,rule,lim);
const fair=(v,d=2)=>Number.isFinite(v)?v.toFixed(d):'\u2014';
function dataRows(){
  const n=db.tissues.length, N=db.k*n, step=db.k/K, slot=cuts.indexOf(cut);
  const out=Array.from({length:n+1},()=>methods.map(()=>Array.from({length:K},()=>Array(2+cuts.length).fill(0))));
  methods.forEach((m,j)=>{
    const b=db.series[entry(m)];
    if(!b) throw new Error('No matching bins for '+entry(m));
    for(let t=1;t<=n;t++)for(let k=0;k<K;k++){
      const a=out[t][j][k],u=out[0][j][k];
      for(let i=0;i<step;i++){
        const p=(t-1)*db.k+k*step+i;
        a[1]+=b[p];
        for(let c=0;c<cuts.length;c++) a[2+c]+=b[(1+c)*N+p];
      }
      a[0]=a[2+slot];
      for(let c=0;c<a.length;c++) u[c]+=a[c];
    }
  });
  return out;
}
function total(seq){return seq.reduce((t,r)=>[t[0]+r[0],t[1]+r[1]],[0,0])}
function axisTop(data){
  const max=data.reduce((a,s)=>Math.max(a,...s.map(r=>pct(r)||0)),0);
  return [1,2,4,6,8,10,12,16,20,24,30,40,50,60,80,100].find(v=>v>=Math.min(100,max*1.06))||100;
}
function label(i,s){
  return '<span class="key '+(i?'n':'u')+'">'+(i?'&#9670;':'&#9679;')+' '+names[i]+(s?' <span>'+s+'</span>':'')+'</span>';
}
function chart(data,w,h,small,top,exporting=false){
  const l=small?39:49,r=w-(small?12:16),b=h-(small?23:53),t=small?14:27;
  const dx=(r-l)/K;
  const ink=exporting?'#142f42':'var(--ink)',muted=exporting?'#526878':'var(--muted)',
        rule=exporting?'#dbe3ea':'var(--line)',paper=exporting?'#ffffff':'var(--bg)';
  const colors=exporting?['#036c78','#b84a18']:['var(--u)','var(--n)'];
  const x=j=>l+dx*(j+.5),y=v=>b-(b-t)*v/top;
  const txt=(xx,yy,s,anchor='middle',size=small?10.5:12,color=muted)=>
    '<text x="'+xx+'" y="'+yy+'" font-size="'+size+'" text-anchor="'+anchor+'" fill="'+color+'">'+esc(s)+'</text>';
  let g='';
  if(!small&&!exporting){
    layout={l,dx};g+='<rect id="band" x="'+(l+bin*dx)+'" y="'+t+'" width="'+dx+'" height="'+(b-t)+'" rx="3" fill="var(--tint)"/>';
  }
  if(!small) g+=txt(l,13,'Detection rate','start',12,ink);
  const ticks=small?2:4;
  for(let k=0;k<=ticks;k++){
    const v=top*k/ticks;
    g+='<line x1="'+l+'" x2="'+r+'" y1="'+y(v)+'" y2="'+y(v)+'" stroke="'+rule+'" stroke-width="'+(k===0?1.5:1)+'"/>';
    g+=txt(l-7,y(v)+4,v+'%','end');
  }
  if(small){
    g+=txt(l,h-5,'Low','start')+txt(r,h-5,'High','end');
  }else{
    const n=w>540?10:4;
    for(let i=0;i<=n;i++)g+=txt(l+i*(r-l)/n,b+19,100*i/n+'%');
    g+=txt((l+r)/2,h-5,'Expression percentile','middle',12,ink);
  }
  if(!small&&!exporting) g+='<line id="guide" x1="'+x(bin)+'" x2="'+x(bin)+'" y1="'+t+'" y2="'+b+'" stroke="'+muted+'" stroke-opacity=".5" stroke-dasharray="3 4"/>';
  data.forEach((seq,i)=>{
    const color=colors[i],rad=small?(K>20?1.5:2.2):(K>20?3.2:4.2);
    let path='',dots='',start=true;
    seq.forEach((v,j)=>{
      if(!v[1]){start=true;return}
      const xx=x(j),yy=y(pct(v));
      path+=(start?'M':' L')+xx+' '+yy;start=false;
      if(i===0) dots+='<circle cx="'+xx+'" cy="'+yy+'" r="'+rad+'" fill="'+color+'" stroke="'+paper+'" stroke-width=".85"/>';
      else dots+='<rect x="'+(xx-rad*.78)+'" y="'+(yy-rad*.78)+'" height="'+(rad*1.56)+'" width="'+(rad*1.56)+'" transform="rotate(45 '+xx+' '+yy+')" fill="'+paper+'" stroke="'+color+'" stroke-width="'+(small?1.1:1.7)+'"/>';
    });
    if(path)g+='<path d="'+path+'" stroke="'+color+'" stroke-width="'+(small?1.5:2.5)+'" fill="none" stroke-linejoin="round" '+(i?'stroke-dasharray="'+(small?'4 3':'7 4')+'"':'')+'/>'+dots;
  });
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+w+'" height="'+h+'" font-family="Segoe UI,Arial,sans-serif" aria-hidden="true">'+g+'</svg>';
}
function inspect(j){
  bin=Math.max(0,Math.min(K-1,j));
  const mid=layout.l+(bin+.5)*layout.dx;
  el('band').setAttribute('x',mid-layout.dx/2);
  el('guide').setAttribute('x1',mid); el('guide').setAttribute('x2',mid);
  el('prev').disabled=bin===0;el('next').disabled=bin===K-1;
  el('interval').textContent=(bin*100/K)+'\u2013'+((bin+1)*100/K)+'%';
  el('binNumber').textContent='Percentile bin '+(bin+1)+' of '+K;
  const values=rows[active].map(d=>d[bin]);
  el('details').innerHTML=values.map((r,i)=>
    '<article><div class="counter">'+label(i)+'<strong class="'+(i?'n':'u')+'">'+rate(r)+'</strong></div><div class="detail">'+
    (r[1]?count(r)+' detected'+(r[1]<30?' &middot; small bin':''):'Empty bin')+'</div></article>').join('');
  el('across').hidden=cuts.length<2;
  el('across').innerHTML='<thead><tr><th>lfsr &lt;</th><th>Unimodal</th><th>NPMLE</th></tr></thead><tbody>'+
    cuts.map((c,k)=>'<tr class="'+(c===cut?'active':'')+'"><td>'+c+'</td>'+
    values.map(r=>'<td>'+rate([r[k+2],r[1]])+'</td>').join('')+'</tr>').join('')+'</tbody>';
}
const halves=s=>[total(s.slice(0,K/2)),total(s.slice(K/2))];
function drawHalves(){
  el('halves').innerHTML=rows[active].map((s,i)=>{
    const [l,h]=halves(s);
    let desc='';
    if(active===0){
      let high=0,both=0,A=0,B=0;
      for(const r of rows.slice(1)){
        const [lo,hi]=halves(r[i]);
        if(lo[1] && hi[1]){
          both++;
          if(pct(lo)>pct(hi))high++;
          A+=lo[0]*hi[1]/(lo[1]+hi[1]); B+=hi[0]*lo[1]/(lo[1]+hi[1]);
        }
      }
      const ci=db.ci[entry(methods[i])+'/'+Math.round(100*Number(cut))];
      desc='Adjusted RR '+(B>0?fair(A/B):'\u2014');
      if(ci && B>0 && Math.abs(ci[0]-A/B)<1e-6)desc+=' (95% CI '+fair(ci[1])+'\u2013'+fair(ci[2])+')';
      desc+=' &middot; Higher in '+high+' of '+both+' comparable tissues';
    }else{
      desc='Lower half '+count(l)+' &middot; Upper half '+count(h);
      if(l[1] && h[0]) desc+=' &middot; RR '+fair(pct(l)/pct(h));
    }
    return '<div class="half"><div class="row">'+label(i)+' <span class="detail">Lower <strong>'+rate(l)+'</strong> &nbsp; Upper <strong>'+rate(h)+'</strong></span></div><small>'+desc+'</small></div>';
  }).join('');
}
function drawMain(){
  if(previewHalves())return drawPartial();
  const d=rows[active],w=el('plot').clientWidth;
  el('scope').textContent=scopeName(active);
  el('totals').innerHTML=d.map((s,i)=>label(i,count(total(s))+' &middot; '+rate(total(s)))).join('');
  el('plot').innerHTML=chart(d,w,w<500?286:350,false,axisTop(d));
  inspect(bin);drawHalves();
  document.querySelectorAll('.mini').forEach((e,i)=>e.setAttribute('aria-pressed',i+1===active));
}
function choose(i,scroll){
  active=i;el('tissue').value=String(i);
  drawMain();
  if(scroll)el('tissue').scrollIntoView({block:'start'});
}
function drawGrid(){
  const grid=el('grid');
  const top=axisTop(rows.slice(1).flat());
  if(!grid.children.length){
    for(let i=1;i<tissues.length;i++){
      const card=document.createElement('button');
      card.className='mini';card.type='button';
      card.addEventListener('click',()=>choose(i,true));
      grid.append(card);
    }
  }
  Array.from(grid.children).forEach((card,j)=>{
    const d=rows[j+1];
    const w=card.clientWidth-32;
    card.setAttribute('aria-pressed',j+1===active);
    card.innerHTML='<div class="row"><h3>'+esc(tissues[j+1])+'</h3><div class="legend">'+
      d.map((s,i)=>'<span class="key '+(i?'n':'u')+'" aria-label="'+names[i]+' '+fmt(total(s)[1])+'">'+(i?'&#9670;':'&#9679;')+' '+fmt(total(s)[1])+'</span>').join('')+
      '</div></div>'+chart(d,w,117,true,el('same').checked?top:axisTop(d));
  });
}

function previewHalves(){return !!db.preview && lim!==100}
function drawPartial(){
  el('scope').textContent='Pooled expression halves';
  el('totals').textContent='';
  el('halves').innerHTML=methods.map((m,i)=>{
    const [n,nl,pl,nh,ph,rr,lo,hi,nt]=db.preview[m][lim];
    return '<div class="half"><div class="row">'+label(i)+'<b>'+fmt(n)+' sets</b></div>'+
      '<div class="bars">'+[pl,ph].map((v,j)=>'<span>'+(j?'Upper':'Lower')+' half</span><div><i class="'+(i?'n':'u')+'" style="width:'+10*v+'%"></i></div><b>'+v.toFixed(2)+'%</b>').join('')+
      '</div><small>Adjusted RR '+fair(rr)+' (95% CI '+fair(lo)+'\u2013'+fair(hi)+') &middot; Higher in '+nt+' of 27 tissues</small>'+
      '<small>Lower half n = '+fmt(nl)+' &middot; Upper half n = '+fmt(nh)+'</small></div>';
  }).join('');
}
function buttons(group,list,selected,fn){
  const area=el(group);area.replaceChildren();
  for(const x of list){
    const b=document.createElement('button');
    b.textContent=group==='presets'?(x===100?'No filter':x+'%'):x;
    b.dataset.value=x;
    b.setAttribute('aria-pressed',String(x===selected));
    b.onclick=()=>fn(x);
    area.append(b);
  }
}
function syncedControls(){
  el('limit').value=limits.indexOf(lim);
  el('limit').setAttribute('aria-valuetext',zeroLabel());
  el('value').textContent=lim===100?'100% \u00b7 All':lim+'%';
  el('rankText').textContent=rule==='fixed'?
   'Keep the original CPM percentiles and remove pairs above the zero limit.':
   'Filter first, then rank the remaining observations by mean CPM within each tissue and prior.';
  for(const b of el('ranks').children)b.setAttribute('aria-pressed',String(b.dataset.rank===rule));
  for(const [group,val] of [['presets',lim],['cuts',cut],['bins',K]])
    for(const b of el(group).children)b.setAttribute('aria-pressed',String(b.dataset.value===String(val)));
  el('tissue').value=active;
  const partial=previewHalves();
  el('message').hidden=!db.preview && !db.strict;
  if(db.strict) el('message').textContent='Converged fits only. This sensitivity analysis excludes every fit that reached the iteration limit. Open the RCC bins.csv to display the main analysis.';
  if(db.preview) el('message').innerHTML=partial?
    'Only the two pooled halves were reported for this filter. Open bins.csv for tissue curves and recomputed ranks. <button id="unfiltered">Restore unfiltered curves</button>':
    'The unfiltered curves use the saved GTEx results. Filtered views show the reported pooled halves at lfsr &lt; 0.05. Open bins.csv for all filtered tissue curves.';
  if(el('unfiltered'))el('unfiltered').onclick=()=>setLimit(100);
  for(const id of ['frame','compare','grid','csv','svg'])el(id).hidden=partial;
  el('subtitle').textContent=(el('unit').value==='CS'?'Share of high-purity credible sets':'Share of eligible gene\u2013tissue pairs with a high-purity set')+
      ' with CS \u03b4 lfsr < '+cut+'. Each pair is filtered using the fraction of donors with zero raw counts.';
  el('definition').textContent=fitDescription+' High purity requires minimum |r| > 0.50. A pair qualifies if at least one high-purity CS passes the lfsr cutoff.';
  el('method').textContent='Ranks use mean CPM before normalization. Ties stay together. Pooled rates combine counts. Adjusted rate ratios compare lower and upper halves using common tissue weights. Where shown, 95% intervals cluster observations by gene.';
}
function update(){
  syncedControls();
  if(previewHalves()){
    drawPartial();
    el('note').textContent='Fixed within-tissue ranks for the lower and upper 50% of expression. Selecting another view restores the unfiltered data.';
    return;
  }
  rows=dataRows();
  el('note').textContent=K+' bins of '+100/K+' percentile points each. '+rankLabel()+'. '+(lim===100?'All eligible observations.':'At most '+lim+'% zeros.')+
    ' Empty bins leave gaps. Small bins can have unstable rates. Use the pointer or arrow keys to inspect counts.';
  drawMain();drawGrid();
}
function setLimit(v){
  lim=v;
  if(previewHalves()){rule='fixed';active=0;el('unit').value='CS';cut='0.05'}
  update();
}
function install(data){
  fitDescription=data.strict?'Formally converged fits only.':'Fits converged or reached the iteration cap with absolute final ELBO change < 0.001.';
  db=data;tissues=['All',...db.tissues];
  cuts=db.cuts.map(x=>(x/100).toFixed(2));limits=db.limits;
  active=0;K=20;bin=3;lim=limits.at(-1);rule='fixed';cut=cuts.includes('0.05')?'0.05':cuts[0];
  el('limit').max=limits.length-1;el('limit').disabled=limits.length===1;
  el('grid').replaceChildren();el('tissue').replaceChildren();
  el('unit').value='CS';
  tissues.forEach((t,i)=>el('tissue').add(new Option(scopeName(i),i)));
  buttons('presets',limits.length>8?[0,5,10,20,50,100].filter(x=>limits.includes(x)):limits,lim,setLimit);
  buttons('cuts',cuts,cut,c=>{if(db.preview)lim=100;cut=c;update()});
  buttons('bins',[10,20,40].filter(k=>db.k%k===0),K,k=>{
    if(db.preview)lim=100;bin=Math.floor((bin+.5)*k/K);K=k;update();
  });
  update();
}
function point(e){
  if(layout)inspect(Math.floor((e.clientX-el('plot').getBoundingClientRect().left-layout.l)/layout.dx));
}
el('plot').addEventListener('pointermove',point);
el('plot').addEventListener('pointerdown',point);
el('prev').onclick=()=>inspect(bin-1);el('next').onclick=()=>inspect(bin+1);
el('tissue').onchange=e=>{if(db.preview)lim=100;active=Number(e.target.value);update()};
el('unit').onchange=()=>{if(db.preview)lim=100;update()};
el('same').onchange=drawGrid;
for(const b of el('ranks').children)b.onclick=()=>{
  rule=b.dataset.rank;
  if(db.preview && rule==='reranked')lim=100;
  update();
};
let dragging;
el('limit').oninput=e=>{
  const v=limits[Number(e.target.value)];
  cancelAnimationFrame(dragging);dragging=requestAnimationFrame(()=>setLimit(v));
};
document.addEventListener('keydown',e=>{
  if(previewHalves()||e.altKey||e.ctrlKey||e.metaKey||['SELECT','INPUT'].includes(e.target.tagName))return;
  if(['ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();inspect(bin+(e.key==='ArrowRight'?1:-1))}
});
let frame;
window.addEventListener('resize',()=>{
  cancelAnimationFrame(frame);
  frame=requestAnimationFrame(()=>{drawMain();if(!previewHalves())drawGrid()});
});
function saveFile(text,name,type){
  const link=document.createElement('a');
  link.href=URL.createObjectURL(new Blob([text],{type:type}));
  link.download=name;
  document.body.append(link);link.click();link.remove();
  setTimeout(()=>URL.revokeObjectURL(link.href),10000);
}

function filename(){
  return 'slider_'+tissues[active].replace(/[^a-z0-9]+/ig,'_')+'_'+el('unit').value+'_'+rule+'_zeros'+lim+'pct_'+K+'bins_'+cut;
}
el('csv').onclick=()=>{
  const lines=['tissue,method,unit,max_zero,ranking,lfsr,bin,percentile_low,percentile_high,positive,total,percent'];
  rows[active].forEach((s,i)=>s.forEach((r,j)=>{
    const t='"'+tissues[active].replaceAll('"','""')+'"';
    lines.push([t,methods[i],el('unit').value,lim/100,rule,cut,j+1,j*100/K,(j+1)*100/K,r[0],r[1],pct(r)].join(','));
  }));
  saveFile(lines.join('\r\n'),filename()+'.csv','text/csv;charset=utf-8');
};
el('svg').onclick=()=>{
  const d=rows[active];
  const text=(x,y,str,size,color,weight=400)=>'<text x="'+x+'" y="'+y+'" font-size="'+size+'" font-weight="'+weight+'" fill="'+color+'">'+esc(str)+'</text>';
  const heading='Non-additive detections by expression  /  '+scopeName(active);
  let v='<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="640" viewBox="0 0 1120 640" font-family="Segoe UI,Arial,sans-serif"><rect width="1120" height="640" fill="white"/>';
  v+=text(40,39,heading,23,'#142f42',700)+text(40,68,rankLabel()+'  /  '+zeroLabel()+'  /  '+unitLabel()+'  /  CS delta lfsr < '+cut,15,'#526878');
  d.forEach((s,i)=>{
    const color=i?'#b84a18':'#036c78',x=40+i*430;
    v+='<path d="M'+x+' 98 h38" stroke="'+color+'" stroke-width="3" '+(i?'stroke-dasharray="7 4"':'')+'/>';
    v+=text(x+48,103,names[i]+'    '+count(total(s))+'    '+rate(total(s)),16,color,600);
  });
  v+='<g transform="translate(40,128)">'+chart(d,1040,390,false,axisTop(d),true)+'</g>';
  v+=text(40,552,K+' bins ranked by '+metric+' within each tissue and prior. High purity requires minimum |r| > 0.50.',15,'#526878');
  v+=text(40,580,fitDescription,15,'#526878');
  v+=text(40,608,'SLIDER  /  GTEx   /   Counts per million before normalization',14,'#036c78',600)+'</svg>';
  saveFile(v,filename()+'.svg','image/svg+xml;charset=utf-8');
};

// Parse aggregate exports only. No file is sent to a server.
function csvTable(text){
  const lines=text.replace(/^\uFEFF/,'').trim().split(/\r?\n/);
  const parse=line=>{
    const v=[];let col='',q=false;
    for(let i=0;i<line.length;i++){
      if(line[i]==='"'){
        if(q&&line[i+1]==='"'){col+='"';i++}else q=!q;
      }else if(!q&&line[i]===','){v.push(col);col=''}else col+=line[i];
    }
    if(q)throw Error('Incomplete CSV field');
    v.push(col);return v;
  };
  const hdr=parse(lines.shift());
  return lines.map(l=>{
    const vals=parse(l);
    if(vals.length!==hdr.length)throw Error('The CSV has an incomplete row.');
    return Object.fromEntries(hdr.map((h,i)=>[h,vals[i]]));
  });
}
function fromCSV(a,intervals){
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const unique=v=>Array.from(new Set(v));
  const limit=x=>Math.round(Number(x)*1e10)/1e8;
  const sorted=v=>unique(v).sort((a,b)=>a-b);
  check(a.length>0 && ['lfsr','max_zero','ranking','bin','method','unit','positive','total','tissue'].every(h=>h in a[0]),
        'Select bins.csv from output/slider_expression_zeros.');
  const ts=unique(a.map(r=>r.tissue)).filter(t=>t!=='All').sort();
  const levels=sorted(a.map(r=>limit(r.max_zero)));
  const thresholds=sorted(a.map(r=>Math.round(100*Number(r.lfsr))));
  check(thresholds.every(x=>[1,5,10].includes(x)) && ts.length && levels.every(l=>l>=0&&l<=100),'Invalid filters or tissue list.');
  const size=(ts.length+1)*20, raw={}, ci={}, series={};
  check(a.length===8*levels.length*thresholds.length*size,'Expected complete sets of 20 bins for both priors, ranks and units.');
  for(const r of a){
    const m=r.method,u=r.unit,f=r.ranking,k=key(m,u,f,limit(r.max_zero));
    const n=Number(r.total),y=Number(r.positive),j=Number(r.bin)-1;
    check(methods.includes(m)&&['CS','pair'].includes(u)&&['fixed','reranked'].includes(f)&&Number.isInteger(j)&&j>=0&&j<20&&
          Number.isSafeInteger(n)&&Number.isSafeInteger(y)&&n>=y&&y>=0&&r.total!==''&&r.positive!==''&&r.max_zero!==''&&r.tissue!=='',
          'Invalid level, bin or detection count.');
    const off=(r.tissue==='All'?ts.length:ts.indexOf(r.tissue))*20+j;
    const pos=off+(1+thresholds.indexOf(Math.round(Number(r.lfsr)*100)))*size;
    if(!raw[k])raw[k]=Array((1+thresholds.length)*size).fill(-1);
    check((raw[k][off]===-1||raw[k][off]===n)&&raw[k][pos]===-1,'Duplicate bin or inconsistent denominator.');
    raw[k][off]=n;raw[k][pos]=y;
  }
  for(const [k,values] of Object.entries(raw)){
    check(!values.includes(-1),'Some summaries are missing.');
    const b=[];
    for(let i=0;i<=thresholds.length;i++){
      const v=values.slice(i*size,(i+1)*size);
      for(let j=0;j<20;j++){
        let s=0; for(let t=0;t<ts.length;t++)s+=v[t*20+j];
        check(s===v[ts.length*20+j],'Pooled counts disagree with tissue counts.');
      }
      b.push(...v.slice(0,-20));
    }
    series[k]=b;
  }
  for(const m of methods)for(const u of ['CS','pair'])for(const p of levels){
    const a=series[key(m,u,'fixed',p)],b=series[key(m,u,'reranked',p)];
    for(let start=0;start<a.length;start+=20){
      let diff=0;
      for(let i=start;i<start+20;i++){diff+=a[i]-b[i];if(p===100)check(a[i]===b[i],'Unfiltered ranks disagree.')}
      check(diff===0,'The two rank settings have different totals.');
    }
  }
  for(const r of intervals){
    if(r.contrast!=='lower_vs_upper_half')continue;
    const vals=[r.adjusted_RR,r.lo95,r.hi95].map(Number);
    if(vals.every(Number.isFinite))ci[key(r.method,r.unit,r.ranking,limit(r.max_zero))+'/'+Math.round(100*Number(r.lfsr))]=vals;
  }
  return {tissues:ts,cuts:thresholds,limits:levels,k:20,series,ci,preview:null};
}
el('load').onclick=()=>el('file').click();
el('load').title='Select bins.csv and optionally contrasts.csv for confidence intervals';
async function loadFiles(files){
  if(!files.length)return;
  try{
    let b=[],c=[];
    for(const f of files){
      if(f.size>4e7)throw Error('Choose the aggregate bins.csv file, not the gene-level files.');
      const r=csvTable(await f.text());
      if(r.length&&'bin' in r[0])b=r;else if(r.length&&'contrast' in r[0])c=r;
    }
    const dataset=fromCSV(b,c);
    install(dataset);el('save').hidden=false;
    el('notice').hidden=false;el('notice').className='';
    el('notice').textContent='Loaded '+dataset.tissues.length+' tissues and '+limits.length+' zero settings locally. Save HTML to keep this view offline.';
  }catch(e){showError(e.message)}
  el('file').value='';
}
el('file').onchange=e=>loadFiles(Array.from(e.target.files));
document.addEventListener('dragover',e=>e.preventDefault());
document.addEventListener('drop',e=>{e.preventDefault();loadFiles(Array.from(e.dataTransfer.files))});
el('save').onclick=()=>{
  const doc=document.documentElement.cloneNode(true);
  doc.querySelector('#data').textContent=JSON.stringify(db).replaceAll('<','\\u003c');
  for(const id of ['save','notice','message'])doc.querySelector('#'+id).hidden=true;
  for(const id of ['notice','message','grid','plot','halves','details','tissue'])doc.querySelector('#'+id).replaceChildren();
  saveFile('<!doctype html>\n'+doc.outerHTML,'expression_zeros.html','text/html;charset=utf-8');
};
install(JSON.parse(el('data').textContent));
</script></body></html>)---"

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(all(args %in% c("--bins-only","--only-05")))
  zero_explorer(fine=!"--bins-only" %in% args,all_lfsr=!"--only-05" %in% args)
}
