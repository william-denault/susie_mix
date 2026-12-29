er_escape <- function(x) {
  x <- gsub("&","&amp;",x,fixed=TRUE)
  x <- gsub("<","&lt;",x,fixed=TRUE)
  gsub(">","&gt;",x,fixed=TRUE)
}

er_key_table <- function(d,m) {
  e <- d$effect[d$effect$method==m & d$effect$tissue=="All tissues" & d$effect$binary, ]
  if (!nrow(e)) return("")
  questions <- c(additional_background="Additional vs local",additional_vs_shared="Additional vs shared",
                 paired_shared="Shared pairs", paired_changed_lead="Changed lead",
                 changed_minus_same="Changed minus same",lead_change="Lead annotation")
  rows <- vapply(er_order(unique(e$annotation)),function(a) {
    z <- e[e$annotation==a,]
    cells <- vapply(names(questions), function(q) {
      row <- z[z$question==q,]
      if (!nrow(row) || !is.finite(row$estimate)) return("<td class='missing'>Unavailable</td>")
      ci <- if(is.finite(row$low) && is.finite(row$high))
        paste0("[",er_num(row$display_low),", ",er_num(row$display_high),"]") else "No interval"
      colour <- if(row$estimate<0) "neg" else if(row$estimate>0) "pos" else ""
      paste0("<td><b class='",colour,"'>",er_num(row$display_estimate),"</b><small>",ci,"</small></td>")
    }, "")
    paste0("<tr><th>",er_escape(er_name(a)),"</th>",paste(cells,collapse=""),"</tr>")
  }, "")
  paste0("<div class='scroll'><table><thead><tr><th>Annotation</th>",
         paste0("<th>",questions,"</th>",collapse=""),"</tr></thead><tbody>",
         paste(rows,collapse=""),"</tbody></table></div>")
}

er_index <- function(dest,ds,pages,totals,key) {
  h <- c("<!doctype html><html lang='en'><head><meta charset='utf-8'>",
   "<meta name='viewport' content='width=device-width,initial-scale=1'><title>GTEx functional enrichment</title>",
   "<style>body{margin:0;color:#152f43;font:16px/1.55 system-ui,sans-serif;background:#f4f7f8}
    main{max-width:1190px;margin:auto;padding:0 3% 4em}header{background:#132f43;color:white;padding:36px 4%;border-bottom:6px solid #139788}
    h1,h2{line-height:1.18;letter-spacing:-.03em}h1{font-size:clamp(2em,5vw,3.4em);margin:12px 0}
    header>div{max-width:1190px;margin:auto}header a{color:white;margin-right:1.5em}
    .tag{color:#8ee0cf;font-weight:bold;letter-spacing:.09em;font-size:.84em}
    h2{margin:1.7em 0 .5em;font-size:1.8em}a{color:#066961;text-underline-offset:.2em}
    table{border-collapse:collapse;background:white;width:100%;font-size:.88em;font-variant-numeric:tabular-nums}
    .scroll{overflow:auto}td,th{padding:10px 7px;text-align:center;border-bottom:1px solid #dbe5eb;white-space:nowrap}
    th:first-child{text-align:left;padding-left:13px}thead{background:#dfebed}
    small{display:block;color:#466278}td b{font-size:1.06em}.pos{color:#006e65}.neg{color:#a7471e}
    .missing{color:#6a7c8b;font-size:.85em}summary{cursor:pointer;font-size:1.08em;font-weight:bold}
    details{margin:.9em 0;background:white;border:1px solid #d9e2e8;border-radius:6px;padding:16px}
    figure{margin:24px 0;border-top:1px solid #d9e2e8;padding-top:15px}
    figcaption{margin-bottom:12px}img{display:block;width:100%;height:auto}nav a{margin:0 1.1em 0 0}
    .note{padding:14px 20px;background:#fff3e4;border-left:4px solid #ad4f25}code{overflow-wrap:anywhere}</style></head><body>",
   "<header><div><div class='tag'>GTEx &nbsp; / &nbsp; FUNCTIONAL ENRICHMENT</div>",
   "<h1>SuSiE Slider and SuSiE 1.0</h1>",
   "<p>Primary comparison with Slider NPMLE. The unimodal prior and the stricter purity filter are sensitivity analyses.</p>",
   "<a href='enrichment_report.pdf'>Full PDF</a><a href='tables/pooled_effects.csv'>Pooled estimates</a><a href='tables/run_summary.csv'>Run summary</a><a href='#figures'>Figures</a></div></header><main>")
  if (identical(Sys.getenv("ER_DEMO"),"1")) h <- c(h,"<p class='note'>Synthetic example for testing the report. These values are simulated.</p>")
  h <- c(h, "<h2>All reported credible sets</h2>",
    paste0("<p>Slider NPMLE across ",er_n(totals$genes[totals$scope=="all_reported"])," genes. Values are differences in percentage points with pointwise 95% locus-bootstrap intervals. A positive value means more annotation in the first group.</p>"),
    er_key_table(ds[[1]],"npmle"),
    "<p>Additional sets are unmatched Slider sets in regions with more Slider sets than additive sets. The first column compares their posterior score with local background. The second compares this excess with that of shared Slider sets.</p>",
    "<p>Shared pairs and changed leads show Slider minus SuSiE 1.0 using the full posterior. Changed minus same compares the shifts in the two lead groups. Lead annotation compares the two lead SNPs among changed pairs with both leads measured.</p>",
    "<p>Missing MPRA measurements remain unknown. Check distinct-variant hit rates separately below. Segmental duplications can reflect structural variation or mapping difficulty. Higher membership alone does not demonstrate functional improvement.</p>")
  if (any(totals$invalid_fit_regions>0) || any(totals$pip_missing>0))
    h <- c(h,"<p class='note'>The source run reports excluded fits or missing marginal PIPs. Review the run summary and fit counts before interpreting these results.</p>")
  if (!all(vapply(ds,function(d)d$paired,logical(1))))
    h <- c(h,"<p class='note'>One or more scopes lack matched pair data. The direct comparison of lead strata is unavailable for those scopes.</p>")
  h <- c(h, "<h2 id='figures'>Figures and tables</h2><p>Open a section to view its figures. Use the individual PDFs for scalable graphics.</p>")
  for (m in names(er_methods)) for (d in ds) {
    if (!m %in% d$methods) next
    ix <- which(vapply(pages,function(p)p$m==m && p$scope==d$scope,logical(1)))
    if (!length(ix)) next
    h <- c(h,paste0("<details",if (ix[1]==1) " open" else "","><summary>",er_methods[m]," vs SuSiE 1.0 &nbsp; / &nbsp; ",
      er_escape(er_scopes[d$scope])," &nbsp; &middot; &nbsp; ",length(ix)," figures</summary>"))
    if (ix[1]!=1) h <- c(h, "<p>Percentage-point differences with pointwise 95% intervals</p>",er_key_table(d,m))
    path <- paste0("tables/",d$scope,"/")
    items <- c(enrichment_summary="CS scores",enrichment_contrasts="CS contrasts",changed_minus_same="Lead strata",
        lead_gains_and_losses="Lead gains and losses",tissue_effects="Tissue estimates",pip_contrasts="PIP contrasts",
        mpra_hit_rates="MPRA rates",signal_counts="CS counts",fit_counts="Fit counts")
    items <- items[file.exists(file.path(dest,paste0(path,names(items),".csv")))]
    h <- c(h,"<p>Tables include both priors. Filter the method column before combining any counts.</p><nav>",
           paste0("<a href='",path,names(items),".csv'>",items,"</a>",collapse=" "),"</nav>")
    for(i in ix) {
      p <- pages[[i]]
      title <- er_escape(p$title)
      ref <- paste0("figures/",p$file)
      h <- c(h,paste0("<figure><figcaption><b>",i," &nbsp; ",title,"</b> &nbsp; <a href='",ref,".pdf'>PDF</a>"))
      if(file.exists(file.path(dest,paste0(ref,".png"))))
        h <- c(h,paste0("<a href='",ref,".png'>PNG</a></figcaption><img loading='lazy' alt='",gsub("'","&#39;",title,fixed=TRUE),"' src='",ref,".png'>"))
      else h <- c(h,"</figcaption>")
      h <- c(h,"</figure>")
    }
    h <- c(h,"</details>")
  }
  h <- c(h,"<h2>Interpretation</h2>",
    paste0("<p>Intervals resample genomic loci with ",ds[[1]]$settings$bootstrap," draws. These are exploratory estimates across correlated annotations. Intervals are pointwise and tissue results are descriptive. Missing intervals are not evidence of no effect.</p>"),
    "<p>The full posterior requires annotation for every tested SNP. Conditional scores use only measured mass and a minimum coverage threshold. See <a href='code/README.md'>the analysis notes</a> and <a href='tables/settings.csv'>source settings</a> for definitions.</p>",
    paste0("<p>Verified run &nbsp; <code>",er_escape(key),"</code></p></main></body></html>"))
  writeLines(enc2utf8(h),file.path(dest,"index.html"),useBytes=TRUE)
}
