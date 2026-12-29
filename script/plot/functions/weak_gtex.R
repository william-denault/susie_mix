# Plain HTML with vector plots. No browser dependencies or graphics device.
wg_labels <- c(additive="SuSiE 1.0",zero="Slider, point mass at zero",
  npmle="Slider, NPMLE",uniform="Slider, uniform",
  mix="MIX, coding first",mix_snp="MIX, SNP first (dosage LD)")
wg_palette <- c(additive="#274969",zero="#b15a14",npmle="#00786d",
  uniform="#315eb4",mix="#bc4c12",mix_snp="#774c95")
wg_number <- function(x) ifelse(is.finite(x),sprintf("%.2f",x),"&mdash;")
wg_lines <- function(d) {
  x <- subset(d,method!="additive" & is.finite(gain_pp))
  if(!nrow(x)) return("<p>Power is undefined in null simulations.</p>")
  ticks <- pretty(range(c(0,x$gain_pp,x$gain_pp_lo,x$gain_pp_hi),na.rm=TRUE),5)
  if(diff(range(ticks))==0) ticks <- c(-.1,0,.1)
  ys <- function(y) 244-210*(y-min(ticks))/diff(range(ticks))
  cuts <- sort(unique(x$cut))
  xs <- function(t) seq(80,746,length.out=length(cuts))[match(t,cuts)]
  elements <- c('<svg viewBox="0 0 810 300" role="img" aria-label="Paired power difference in percentage points by purity cutoff">',
    sprintf('<path d="M54 %f H778" stroke="%s" %s/><text text-anchor="end" x="46" y="%f">%g</text>',
      ys(ticks),ifelse(ticks==0,"#526780","#dfe6ed"),ifelse(ticks==0,'stroke-dasharray="4 4"',''),
      ys(ticks)+4,ticks),
    sprintf('<text text-anchor="middle" x="%f" y="267">%s</text>',xs(cuts),ifelse(cuts==0,"None",sprintf("%.2f",cuts))),
    '<text x="54" y="16">Power difference (percentage points)</text>',
    '<text x="416" y="294" text-anchor="middle">Minimum absolute correlation (strict cutoff)</text>')
  methods <- unique(x$method)
  for(m in methods) {
    u <- x[x$method==m,]
    u <- u[order(u$cut),]
    stopifnot(!anyDuplicated(u$cut))
    X <- xs(u$cut)+6*(match(m,methods)-(length(methods)+1)/2)
    Y <- ys(u$gain_pp)
    color <- wg_palette[[m]]
    ok <- is.finite(u$gain_pp_lo+u$gain_pp_hi)
    elements <- c(elements,sprintf('<polyline points="%s" fill="none" stroke="%s" stroke-width="2.5"/>',
      paste(sprintf("%.2f,%.2f",X,Y),collapse=" "),color),
      sprintf('<path d="M%f %f V%f" stroke="%s" stroke-width="1.4"/>',X[ok],
              ys(u$gain_pp_lo[ok]),ys(u$gain_pp_hi[ok]),color),
      sprintf('<circle cx="%f" cy="%f" r="4.2" fill="%s"><title>%s, %+.3f pp</title></circle>',
              X,Y,color,wg_labels[[m]],u$gain_pp))
  }
  paste(c(elements,"</svg>"),collapse="\n")
}
wg_plot <- function(metrics,path,title,archive=FALSE) {
  d <- subset(metrics,rule=="native" & n=="all" & (k=="all" | scenario=="null") & (pve=="all" | scenario=="null"))
  labels <- if(archive) c(nonzero="Original 49,600",full="Extended 56,000",
    overlap="Shared weak-design cells",additive="Additive truth") else
    c(all="All non-null cells","0.00"="Additive truth","0.10"="|&delta;| = 0.10",
      "0.25"="|&delta;| = 0.25","0.50"="|&delta;| = 0.50",null="Null loci")
  labels <- labels[names(labels) %in% d$scenario]
  stopifnot(length(labels)>0)
  intro <- if(archive) paste("Matched RCC run 65717571 &middot; 500 donors per draw. Each historical method uses its own coding.",
    "SNP-first MIX combines coding probabilities before forming sets and uses dosage LD.",
    "Shared cells use PVE 10%, K = 1&ndash;3 and |&delta;| = 0, 0.10 or 0.50. These use the previous fitting settings.") else
    paste("The point-mass control fixes &delta; at zero in the Slider engine. The NPMLE model uses the frozen GTEx tissue priors.",
          "The pooled power curve excludes the null cells. Separate tables in the summary folder report recovery and CS transitions by sample size, PVE and causal count.")
  page <- c('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
    '<title>Fine-mapping power by purity</title><style>',
    'body{font:16px/1.5 system-ui,sans-serif;color:#193350;margin:0;background:#f6f8fb}main{max-width:970px;margin:25px auto;padding:0 20px}h1,h2{line-height:1.15;letter-spacing:-.025em;margin:12px 0}p{color:#435b71}small{font-weight:650;color:#00786d}section{background:white;border:1px solid #dae3eb;padding:20px;margin:20px 0;border-radius:12px;scroll-margin:10px}nav,header{display:flex;flex-wrap:wrap;gap:8px 16px}a{color:#075e74;font-weight:600}svg{width:100%;display:block;margin:10px auto}svg text{font:13px system-ui;fill:#29435a}table{font-size:14px;font-variant-numeric:tabular-nums;border-collapse:collapse;width:100%;white-space:nowrap}th,td{padding:6px 8px;text-align:right;border-bottom:1px solid #e4ebef}td:nth-child(2),th:nth-child(2){text-align:left}th{background:#eff4f7}div{overflow:auto}header{font-size:14px;font-weight:650}details{margin-top:16px}summary{cursor:pointer;color:#006759;font-weight:650}@media print{section{break-inside:avoid}nav{display:none}}</style><main id="top">',
    paste0("<small>",title,"</small><h1>Fine-mapping power across purity thresholds</h1>"),
    paste0("<p>",intro,"</p>"),
    if(grepl("pilot|test",title)) '<strong>Timing and validation only. Do not interpret these pilot estimates as study results.</strong>',
    '<p>Each causal SNP counts once per phenotype. Error bars show paired 95% Monte Carlo intervals for power differences versus SuSiE 1.0. Coverage counts retained sets containing a true SNP.</p>',
    '<nav>',sprintf('<a href="#s%s">%s</a>',names(labels),labels),'</nav>')
  for(key in names(labels)) {
    u <- d[d$scenario==key,]
    u <- u[order(u$cut,match(u$method,names(wg_labels))),]
    methods <- setdiff(unique(u$method),"additive")
    table_rows <- function(v) sprintf('<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>',
      ifelse(v$cut==0,"None",sprintf("%.2f",v$cut)),wg_labels[v$method],
      wg_number(v$power),wg_number(v$gain_pp),format(v$sets,big.mark=",",trim=TRUE),
      wg_number(v$coverage),wg_number(v$any_cs_pct))
    tab <- function(v) c('<div><table><tr><th>Cutoff</th><th>Method</th><th>Power %</th><th>Gain pp</th><th>CSs</th><th>Coverage %</th><th>Any CS %</th></tr>',table_rows(v),'</table></div>')
    page <- c(page,paste0('<section id="s',key,'"><h2>',labels[[key]],'</h2>'),
      sprintf('<p>%s phenotypes &middot; %s causal SNP occurrences</p>',format(u$datasets[1],big.mark=","),format(u$causal[1],big.mark=",")),
      '<header>',sprintf('<span style="color:%s">&#9679; %s</span>',wg_palette[methods],wg_labels[methods]),'</header>',
      wg_lines(u),tab(subset(u,cut %in% c(.5,.9))),
      '<details><summary>All thresholds</summary>',tab(u),'</details><a href="#top">Back to top</a></section>')
  }
  writeLines(c(page,'<p>Any CS % is the percentage of phenotypes returning at least one retained set. Under the null it measures false detections. A dash denotes an undefined or unavailable metric.</p></main></html>'),path)
}
