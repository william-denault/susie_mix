#!/usr/bin/env Rscript
# Base R >= 4.2. Run at /project2/mstephens/wdenault/susie_mix.
#   source("script/analysis/slider_expression_interactive.R")
#   explore_expression()
# or Rscript --vanilla script/analysis/slider_expression_interactive.R
# Open output/slider_expression_20bins/expression.html in any modern browser.
# The HTML is portable and contains only bin summaries. No server is needed.
# The explorer includes converged fits and caps with abs(last_elbo_delta) < 0.001.
# The converged-only sensitivity analysis is retained as a separate CSV.
# The two expression_bins*.csv files contain 20-bin counts at all three
# strict CS delta lfsr cutoffs. Changing the cutoff leaves the bins fixed.
# The separate --preview-reads mode is for the older, matched raw-read subset.

expr_check <- function(ok,msg) if (!isTRUE(ok)) stop(msg,call.=FALSE)
expr_key <- function(x) paste(x$gene,x$tissue,sep="\r")
expr_cols <- function(path,types) {
  expr_check(file.exists(path),paste("Missing",path))
  header <- names(read.csv(path,nrows=0L))
  missing <- setdiff(names(types),header)
  expr_check(!length(missing),paste(path,"lacks",paste(missing,collapse=", ")))
  fields <- rep("NULL",length(header))
  fields[match(names(types),header)] <- types
  read.csv(path,colClasses=fields,stringsAsFactors=FALSE)
}

# Use the pair-level files, never the old five-bin rates. Match ELBO values by
# method, gene and tissue before restricting to high-purity pairs.
expression_inputs <- function(preview=FALSE) {
  methods <- c("unimodal","npmle")
  keys <- c(gene="character",tissue="character")
  if (preview) {
    return(setNames(lapply(methods,function(m) {
      a <- read.csv(file.path("output/slider_expression_read_counts",m,"eligible_pairs.csv"))
      s <- read.csv(file.path("slider_fit_npmle_unimod/summaries",m,"vs_susie1.0",
                              "plot/slider_cs_lfsr_lt_0.05/selected_cs.csv"))
      s <- s[s$converged & s$purity>.50 & s$cs_lfsr<.05,]
      id <- match(expr_key(s),expr_key(a))
      a$n_positive <- tabulate(id,nrow(a))
      a$n01 <- tabulate(id[s$cs_lfsr<.01],nrow(a))
      expr_check(!anyDuplicated(expr_key(a)) && all((a$n_positive>0)==a$hit) &&
                   all(a$n_positive<=a$n_hp),"Raw-read preview counts disagree.")
      data.frame(gene=a$gene,tissue=a$tissue,expression=a$mean_reads,n_hp=a$n_hp,
                 n01=a$n01,n_positive=a$n_positive,n10=NA_integer_,converged=TRUE,eligible=TRUE)
    }),methods))
  }

  roots <- c("output/slider_expression_elbo","output/slider_expression")
  found <- vapply(roots,function(x) all(file.exists(file.path(x,methods,"gene_tissue.csv"))),logical(1))
  expr_check(any(found),"Need both gene_tissue.csv files from slider_expression.R. Run that analysis once first.")
  root <- roots[which(found)[1]]
  message("Reading pair-level expression and credible set counts from ",root)
  files <- file.path(root,methods,"gene_tissue.csv")
  included <- vapply(files,function(f) "last_elbo_delta" %in% names(read.csv(f,nrows=0L)),logical(1))
  if (!all(included)) {
    path <- "output/slider_elbo_all/elbo_increments.csv"
    message("Matching capped fits to ",path)
    delta <- expr_cols(path,c(keys,method="character",index="integer",n_cs="integer",
                             last_elbo_delta="numeric"))
  }
  inputs <- setNames(vector("list",2L),methods)
  for (j in seq_along(methods)) {
    m <- methods[j]
    types <- c(keys,index="integer",n_cs="integer",converged="logical",
               mean_cpm="numeric",n_hp="integer",n_positive="integer")
    if (included[j]) types <- c(types,last_elbo_delta="numeric")
    a <- expr_cols(files[j],types)
    expr_check(!anyDuplicated(expr_key(a)) && !anyNA(a$converged) &&
                 all(a$n_positive>=0 & a$n_positive<=a$n_hp & a$n_hp<=a$n_cs),
               paste("Invalid gene-tissue counts for",m))
    caps <- which(!a$converged)
    if (!included[j]) {
      x <- delta[delta$method==m,]
      k <- match(expr_key(a)[caps],expr_key(x))
      expr_check(nrow(x)==length(caps) && !anyNA(k) && !anyDuplicated(k) &&
                   all(a$index[caps]==x$index[k]) && all(a$n_cs[caps]==x$n_cs[k]),
                 paste("ELBO and expression rows disagree for",m))
      a$last_elbo_delta <- NA_real_
      a$last_elbo_delta[caps] <- x$last_elbo_delta[k]
    }
    expr_check(all(is.finite(a$last_elbo_delta[caps])),paste("Incomplete ELBO data for",m))
    a <- a[a$n_hp>0L,]
    # The saved pair-level counts refer to 0.05. Re-read scores for every CS
    # so that the looser cutoff includes sets missed by a 0.05-only export.
    src <- file.path("slider_fit_npmle_unimod","summaries",m,"delta_summary.rds")
    expr_check(file.exists(src),paste("Missing full CS scores in",src))
    s <- readRDS(src)
    expr_check(isTRUE(s$metadata$progress$complete) && !NROW(s$errors),
               paste("Incomplete delta summary for",m))
    d <- as.data.frame(s$results)
    expr_check(all(is.finite(d$purity)),paste("Missing CS purity for",m))
    d <- d[d$purity>.50,c("gene","tissue","cs","converged","cs_lfsr")]
    id <- match(expr_key(d),expr_key(a))
    expr_check(!anyNA(id) && !anyDuplicated(paste(id,d$cs)) &&
                 all(a$converged[id]==d$converged) && all(tabulate(id,nrow(a))==a$n_hp) &&
                 all(is.finite(d$cs_lfsr) & d$cs_lfsr>=0 & d$cs_lfsr<=1),
               paste("High-purity sets or scores disagree with the fitted grid for",m))
    count <- function(cutoff) tabulate(id[d$cs_lfsr<cutoff],nrow(a))
    expr_check(all(count(.05)==a$n_positive),paste("Original 0.05 counts disagree for",m))
    a$n01 <- count(.01)
    a$n10 <- count(.10)
    rm(s,d)
    inputs[[m]] <- data.frame(gene=a$gene,tissue=a$tissue,expression=a$mean_cpm,
        n_hp=a$n_hp,n01=a$n01,n_positive=a$n_positive,n10=a$n10,converged=a$converged,
        eligible=a$converged | abs(a$last_elbo_delta)<1e-3)
  }
  inputs
}

# Each CS inherits its pair's expression. Midranks keep all tied values in
# the same bin, including multiple sets in a pair. Empty bins have no rate.
expression_bins <- function(a,method,tissues,analysis,rule,K=20L) {
  keep <- if (rule=="converged") a$converged else a$eligible
  z <- a[keep,]
  if (analysis=="per_CS" && nrow(z)) {
    idx <- rep(seq_len(nrow(z)),z$n_hp)
    # Only the count passing each threshold is needed. Within a pair all
    # sets share a rank, so their order cannot change a bin's numerator.
    within_pair <- sequence(z$n_hp)
    z <- z[idx,]
  } else within_pair <- 1L
  yes <- within_pair<=z$n_positive
  expr_check(all(is.finite(z$expression) & z$expression>=0),"Invalid expression measurements.")
  rank_bin <- function(x) 1L+floor(K*(rank(x,ties.method="average")-.5)/length(x))
  q <- if(nrow(z)) ave(z$expression,z$tissue,FUN=rank_bin) else integer()
  id <- (match(z$tissue,tissues)-1L)*K+q
  n <- length(tissues)*K
  tally <- function(ids) {
    v <- tabulate(ids,n)
    c(rowSums(matrix(v,nrow=K)),v)
  }
  total <- tally(id)
  positive <- tally(id[yes])
  # Absolute expression ranges are meaningful only within one tissue.
  hit01 <- tally(id[within_pair<=z$n01])
  hit10 <- if (all(is.na(a$n10))) rep(NA_integer_,length(total)) else tally(id[within_pair<=z$n10])
  low <- high <- rep(NA_real_,n+K)
  if (length(id)) {
    x <- split(z$expression,id)
    ii <- K+as.integer(names(x))
    low[ii] <- vapply(x,min,numeric(1))
    high[ii] <- vapply(x,max,numeric(1))
  }
  b <- seq_len(K)
  expr_check(sum(total[b])==nrow(z) && sum(positive[b])==sum(yes),
             "Pooled totals differ from the selected observations.")
  data.frame(method=method,analysis=analysis,rule=rule,tissue=rep(c("All",tissues),each=K),
    bin=b,percentile_low=(b-1)*100/K,percentile_high=b*100/K,positive=positive,total=total,
    hit01=hit01,hit10=hit10,expression_min=low,expression_max=high)
}

# A compact array of numerical summaries keeps the explorer self-contained.
expression_payload <- function(d,tissues,preview) {
  number <- function(v) ifelse(is.na(v),"null",sprintf("%.7g",v))
  rows <- paste0("[",d$positive,",",d$total,",",number(d$expression_min),",",number(d$expression_max),",",
                 d$hit01,",",ifelse(is.na(d$hit10),"null",d$hit10),"]")
  group <- paste(d$bins,d$rule,d$analysis,d$method,match(d$tissue,c("All",tissues)),sep="/")
  blocks <- split(rows,group)
  lines <- vapply(blocks,function(v) paste0("[",paste(v,collapse=","),"]"),character(1))
  strings <- encodeString(c("All",tissues),quote='"')
  strings <- gsub("<","\\u003c",strings,fixed=TRUE)
  c(paste0("const preview=",if(preview) "true" else "false",";"),
    paste0("const tissues=[",paste(strings,collapse=","),"];"),
    "const series={",paste0('"',names(lines),'":',lines,","),
    "};")
}

explore_expression <- function(preview=FALSE, out=if(preview) "output/slider_expression_20bins_preview" else "output/slider_expression_20bins") {
  a <- expression_inputs(preview)
  tissues <- sort(unique(unlist(lapply(a,function(x) as.character(x$tissue)))))
  expr_check(length(tissues)>0 && !"All" %in% tissues && !anyNA(tissues),"Invalid tissue names.")
  variants <- expand.grid(bins=c(20L,10L,40L),method=names(a),
    analysis=c("primary","per_CS"),rule=if(preview) "converged" else c("eligible","converged"),
    stringsAsFactors=FALSE)
  bins <- do.call(rbind,lapply(seq_len(nrow(variants)),function(i) {
    v <- variants[i,]
    data.frame(bins=v$bins,expression_unit=if(preview) "mean_reads" else "mean_cpm",
      expression_bins(a[[v$method]],v$method,tissues,v$analysis,v$rule,v$bins))
  }))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  save20 <- function(rule,file) {
    x <- bins[bins$bins==20 & bins$rule==rule,]
    hits <- c("hit01","positive","hit10")[seq_len(if(preview) 2L else 3L)]
    long <- do.call(rbind,lapply(seq_along(hits),function(i) {
      z <- x
      z$lfsr_cutoff <- c(.01,.05,.10)[i]
      z$positive <- z[[hits[i]]]
      z$percent <- ifelse(z$total>0,100*z$positive/z$total,NA_real_)
      z$hit01 <- z$hit10 <- NULL
      z
    }))
    write.csv(long,file.path(out,file),row.names=FALSE,na="")
  }
  displayed <- if(preview) "converged" else "eligible"
  save20(displayed,"expression_bins.csv")
  if (!preview) save20("converged","expression_bins_converged.csv")
  bins <- bins[bins$rule==displayed,]
  dest <- file.path(out,"expression.html")
  writeLines(c(explorer_head(),expression_payload(bins,tissues,preview),explorer_body()),dest,useBytes=TRUE)
  message(if(preview) "Matched raw-read preview saved in " else "Interactive CPM results saved in ",normalizePath(dest))
  invisible(dest)
}


explorer_head <- function() r"---(<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Slider &middot; Expression and non-additivity</title>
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
</style>
</head>
<body><main>
<div class="top">
<div class="brand"><i></i>SLIDER &nbsp;/&nbsp; GTEx</div>
<div class="actions"><button id="csv">Download CSV</button><button id="svg">Save chart</button></div>
</div>
<h1>Non-additive detections by expression</h1>
<p class="sub" id="subtitle"></p>
<p id="preview" hidden><b>Raw-read preview.</b> Converged fits matched to earlier mean read counts by gene, tissue and sample size. Library-size adjustment and the ELBO extension are unavailable in this preview. Local scores cover cutoffs through 0.05.</p>
<section class="controls" aria-label="Plot settings">
<label><span>Tissue</span><select id="tissue"></select></label>
<label><span>Count by</span><select id="unit"><option value="primary">Gene&ndash;tissue pairs</option><option value="per_CS">Credible sets</option></select></label>
<fieldset><legend>CS delta lfsr below</legend><div id="cuts" class="switch"><button aria-pressed="false">0.01</button><button aria-pressed="true">0.05</button><button aria-pressed="false">0.10</button></div></fieldset>
<fieldset><legend>Quantile bins</legend><div id="bins" class="switch"><button aria-pressed="false">10</button><button aria-pressed="true">20</button><button aria-pressed="false">40</button></div></fieldset>
</section>
<figure id="figure">
<div class="row" aria-live="polite"><h2 id="scope"></h2><div id="totals" class="legend"></div></div>
<div class="frame">
<div id="plot"></div>
<aside aria-label="Selected expression bin">
<div class="binhead"><button id="prev" aria-label="Previous bin">&lsaquo;</button><strong id="interval"></strong><button id="next" aria-label="Next bin">&rsaquo;</button></div>
<div id="binNumber"></div><div id="details" style="display:contents"></div>
<table id="across" aria-label="Selected bin rates by lfsr cutoff"></table></aside>
</div>
<figcaption id="note"></figcaption>
</figure>
<div class="row tissues"><div><h2>Compare tissues</h2><p class="sub">Select a tissue to inspect its bins above. Counts show the full denominator for each prior.</p></div>
<label><input id="same" type="checkbox" checked> Shared y-axis</label></div>
<section id="grid" aria-label="All tissue charts"></section>
<footer><p id="definition"></p><p id="method"></p></footer>
</main>
<script>
"use strict";
)---"


explorer_body <- function() r"---(
const el=id=>document.getElementById(id);
const methods=['unimodal','npmle'], names=['Unimodal','NPMLE'];
const fitRule=preview?'converged':'eligible';
const fitDescription=preview?'Only formally converged fits are included.':'Fits converged or reached the iteration cap with absolute final ELBO change < 0.001.';
const cutIndex={'0.01':4,'0.05':0,'0.10':5};
const cuts=preview?['0.01','0.05']:Object.keys(cutIndex);
const fmt=n=>n.toLocaleString('en-US');
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const scopeName=i=>i===0?'All tissues pooled':tissues[i];
const pct=r=>r[1]>0?100*r[0]/r[1]:null;
const rate=r=>r[1]?pct(r).toFixed(2)+'%':'\u2014';
const count=r=>fmt(r[0])+' / '+fmt(r[1]);
const metric=preview?'mean reads':'mean CPM';
const fmtX=x=>Number(x.toPrecision(3)).toLocaleString('en-US',{maximumSignificantDigits:3});
let K=20,cut='0.05',active=0,bin=0,rows=[],layout=null;
function values(i){
  return methods.map(m=>series[[K,fitRule,el('unit').value,m,i+1].join('/')].map(
    r=>[r[cutIndex[cut]],r[1],r[2],r[3],r[4],r[5],r[0]]));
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
  el('details').innerHTML=values.map((r,i)=>{
    const range=r[2]===null?'':('<div class="detail">'+fmtX(r[2])+' \u2013 '+fmtX(r[3])+' '+metric+'</div>');
    return '<article><div class="counter">'+label(i)+'<strong class="'+(i?'n':'u')+'">'+rate(r)+'</strong></div><div class="detail">'+(r[1]?count(r)+' detected':'Empty bin')+'</div>'+range+'</article>';
  }).join('');
  el('across').innerHTML='<thead><tr><th>lfsr &lt;</th><th>Unimodal</th><th>NPMLE</th></tr></thead><tbody>'+
    cuts.map(c=>'<tr class="'+(c===cut?'active':'')+'"><td>'+c+'</td>'+
    values.map(r=>'<td>'+rate([r[c==='0.05'?6:cutIndex[c]],r[1]])+'</td>').join('')+'</tr>').join('')+'</tbody>';
}
function drawMain(){
  const d=rows[active],w=el('plot').clientWidth;
  el('scope').textContent=scopeName(active);
  el('totals').innerHTML=d.map((s,i)=>label(i,count(total(s))+' &middot; '+rate(total(s)))).join('');
  el('plot').innerHTML=chart(d,w,w<500?286:350,false,axisTop(d));
  inspect(bin);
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
function update(){
  rows=tissues.map((_,i)=>values(i));
  const pair=el('unit').value==='primary';
  el('subtitle').textContent=(pair?'Share of gene\u2013tissue pairs with at least one high-purity credible set passing':'Share of high-purity credible sets passing')+' CS-level delta lfsr < '+cut+'.';
  el('note').textContent=K+' bins of '+100/K+' percentile points each, ranked by '+metric+' within each tissue and prior. Point to a bin or use the arrows to inspect counts. Gaps mark empty bins.';
  el('definition').textContent=fitDescription+
    ' High purity requires minimum |r| > 0.50.'+(pair?' Each eligible pair with a high-purity set counts once.':' Each high-purity set counts once and inherits its pair\u2019s expression.');
  el('method').textContent='Tied expression values stay together. The pooled view sums counts across tissues within each bin. Rates in bins with few observations can vary sharply.';
  drawMain();drawGrid();
}


function saveFile(text,name,type){
  const link=document.createElement('a');
  link.href=URL.createObjectURL(new Blob([text],{type:type}));
  link.download=name;
  document.body.append(link);link.click();link.remove();
  setTimeout(()=>URL.revokeObjectURL(link.href),10000);
}
function filename(){
  return 'slider_'+tissues[active].replace(/[^a-z0-9]+/ig,'_')+'_'+el('unit').value+'_'+fitRule+'_'+K+'bins_'+cut+(preview?'_raw_preview':'');
}
el('csv').onclick=()=>{
  const lines=['tissue,method,unit,fit_rule,expression,lfsr_cutoff,percentile_low,percentile_high,positive,total,percent,expression_min,expression_max'];
  rows[active].forEach((s,i)=>s.forEach((r,j)=>{
    const t='"'+tissues[active].replaceAll('"','""')+'"';
    lines.push([t,methods[i],el('unit').value,fitRule,metric,cut,j*100/K,(j+1)*100/K,r[0],r[1],pct(r),r[2],r[3]].join(','));
  }));
  saveFile(lines.join('\r\n'),filename()+'.csv','text/csv;charset=utf-8');
};
el('svg').onclick=()=>{
  const d=rows[active];
  const text=(x,y,str,size,color,weight=400)=>'<text x="'+x+'" y="'+y+'" font-size="'+size+'" font-weight="'+weight+'" fill="'+color+'">'+esc(str)+'</text>';
  const heading='Non-additive detections by expression  /  '+scopeName(active);
  let v='<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="640" viewBox="0 0 1120 640" font-family="Segoe UI,Arial,sans-serif"><rect width="1120" height="640" fill="white"/>';
  v+=text(40,39,heading,23,'#142f42',700)+text(40,68,el('subtitle').textContent,15,'#526878');
  d.forEach((s,i)=>{
    const color=i?'#b84a18':'#036c78',x=40+i*430;
    v+='<path d="M'+x+' 98 h38" stroke="'+color+'" stroke-width="3" '+(i?'stroke-dasharray="7 4"':'')+'/>';
    v+=text(x+48,103,names[i]+'    '+count(total(s))+'    '+rate(total(s)),16,color,600);
  });
  v+='<g transform="translate(40,128)">'+chart(d,1040,390,false,axisTop(d),true)+'</g>';
  v+=text(40,552,K+' bins ranked by '+metric+' within each tissue and prior. High purity requires minimum |r| > 0.50.',15,'#526878');
  v+=text(40,580,fitDescription,15,'#526878');
  v+=text(40,608,preview?'RAW-READ PREVIEW  /  Matched subset without library-size adjustment':'SLIDER  /  GTEx   /   Counts per million before normalization',14,preview?'#914107':'#036c78',600)+'</svg>';
  saveFile(v,filename()+'.svg','image/svg+xml;charset=utf-8');
};
el('preview').hidden=!preview;
if(preview){
  const unavailable=el('cuts').lastElementChild;
  unavailable.disabled=true;unavailable.setAttribute('aria-label','0.10 requires full CS scores from RCC');
}
tissues.forEach((t,i)=>el('tissue').add(new Option(scopeName(i),i)));
el('tissue').onchange=e=>choose(Number(e.target.value),false);
el('unit').onchange=update;
el('same').onchange=drawGrid;
el('prev').onclick=()=>inspect(bin-1);
el('next').onclick=()=>inspect(bin+1);
function point(e){
  const xx=e.clientX-el('plot').getBoundingClientRect().left;
  inspect(Math.floor((xx-layout.l)/layout.dx));
}
el('plot').addEventListener('pointermove',point);
el('plot').addEventListener('pointerdown',point);
document.addEventListener('keydown',e=>{
  if(e.altKey||e.ctrlKey||e.metaKey||['SELECT','INPUT'].includes(e.target.tagName))return;
  if(['ArrowLeft','ArrowRight'].includes(e.key)){
    e.preventDefault();inspect(bin+(e.key==='ArrowRight'?1:-1));
  }
});
for(const group of ['bins','cuts']){
  const buttons=Array.from(el(group).querySelectorAll('button'));
  buttons.forEach(b=>b.onclick=()=>{
    buttons.forEach(p=>p.setAttribute('aria-pressed',p===b));
    if(group==='bins'){
      bin=Math.floor((bin+.5)*Number(b.textContent)/K);
      K=Number(b.textContent);
    }else cut=b.textContent;
    update();
  });
}
update();
let frame;
window.addEventListener('resize',()=>{
  cancelAnimationFrame(frame);
  frame=requestAnimationFrame(()=>{drawMain();drawGrid()});
});
</script></body></html>)---"

if (sys.nframe()==0L) {
  args <- if (interactive()) character() else commandArgs(TRUE)
  expr_check(all(args %in% "--preview-reads"),"Optional flag is --preview-reads.")
  explore_expression(preview="--preview-reads" %in% args)
}
