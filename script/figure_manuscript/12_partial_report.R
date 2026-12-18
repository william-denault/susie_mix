# One offline HTML file. Radio controls choose from pre-rendered panels.
# Requires base64enc only when building the report. No network or JS is used.
write_partial_report <- function(ans,out) {
  stopifnot(requireNamespace("base64enc",quietly=TRUE))
  raw <- ans$by_beta
  image <- function(file,alt) {
    url <- base64enc::dataURI(file=file.path(out,file),mime="image/png")
    paste0('<img alt="',alt,'" src="',url,'">')
  }
  controls <- function(id,names) paste(vapply(seq_along(names), function(i)
    paste0('<input type="radio" id="',id,i,'" name="',id,'"',
           if(i==1)' checked' else '', '><label for="',id,i,'">',names[i],'</label>'),
    character(1)),collapse="\n")
  pct <- function(rate) ifelse(is.finite(rate),sprintf("%.1f%%",rate),"&mdash;")
  value <- function(k,n) ifelse(n>0,paste0(k,"/",n),"&mdash;")
  panel <- function(prior,mag) {
    d <- raw[raw$prior==prior & raw$abs_delta==mag,]
    bs <- sort(unique(d$abs_beta))
    p <- ans$paired
    p <- p[p$prior==prior & p$abs_delta==mag,]
    one <- function(b) {
      e <- d[d$abs_beta==b,]
      u <- e[match(c("raw","gtex"),e$arm),]
      v <- p[p$abs_beta==b,]
      stopifnot(nrow(v)==1,nrow(e)==2)
      cells <- function(s) paste0('<td>',s,'</td>',collapse="")
      delta <- ifelse(is.na(v$change_pp),"&mdash;",sprintf("%+.1f",v$change_pp))
      paste0('<tr><th scope="row">',b,'</th>',
        cells(paste0('<strong>',pct(u$pct_same_calls),'</strong><small>',
                     value(u$n_same_calls,u$n_signed_calls),'</small>')),
        cells(paste0('<strong>',delta,'</strong><small>',
              ifelse(is.finite(v$mcse_pp),sprintf("SE %.1f",v$mcse_pp)," " ),'</small>')),
        cells(pct(u$pct_same_all)),cells(pct(u$pct_true_same_calls)),
        cells(ifelse(u$n_signed_calls==0,"&mdash;",u$n_delta_errors)),
        '</tr>')
    }
    prior_label <- if(prior=="npmle") "NPMLE" else "Unimodal"
    label <- paste0(prior_label," prior &middot; |&delta;| = ",mag)
    plot_name <- paste0("single_snp_",prior,"_Blood_Vessel_q10",
      if (mag==1) "" else paste0("_delta",mag),".png")
    paste0('<article class="',prior,' m',as.integer(mag*100),'">',
        '<h3>',label,'</h3><div class="scroll"><table>',
        '<thead><tr><th rowspan="2">True |&beta;|</th><th colspan="2">Sign agreement in calls</th>',
        '<th rowspan="2">Change<br>(pp)</th><th colspan="2">All signed fits</th>',
        '<th colspan="2">True agreement in calls</th><th colspan="2">Wrong &delta; sign</th></tr><tr>',
        strrep('<th class="r">Before</th><th class="g">After</th>',4),
        '</tr></thead><tbody>',paste(vapply(bs,one,character(1)),collapse=""),
        '</tbody></table></div><p class="note">Before ranking, counts are adjusted for depth and sex. ',
        'After ranking, the same counts pass through the GTEx normalization pipeline. ',
        'The paired change and its Monte Carlo standard error are in percentage points. ',
        'A dash indicates an undefined rate or no signed calls. ',
        'Sign errors compare with the simulated count-scale effect.</p>',
        image(plot_name,paste0("Detection and accuracy plot, ",prior_label,", absolute delta ",mag)),
        '</article>')
  }
  css <- '
  *{box-sizing:border-box}
  body{margin:0;background:#f1f6f6;color:#142f41;font:16px/1.55 "Segoe UI",Arial,sans-serif}
  main{max-width:1140px;margin:auto;padding:26px}
  header{padding:10px 8px 4px}
  h1,h2,h3{line-height:1.2;margin:0 0 .5em}
  h1{font-size:clamp(24px,4vw,39px);letter-spacing:-1px}
  header span{font-weight:700;letter-spacing:1px;font-size:13px;color:#046b75}
  p{margin:8px 0 16px;max-width:980px}
  section{background:#fff;border:1px solid #d9e4e9;border-radius:12px;padding:24px;margin:20px 0}
  input{position:absolute;opacity:0;width:1px;height:1px}
  label{display:inline-block;cursor:pointer;font-weight:600;padding:6px 14px;margin:4px 5px 6px 0;
        border:1px solid #cddde1;border-radius:7px;font-size:15px}
  input:checked+label{background:#075e67;color:white;border-color:#075e67}
  input:focus-visible+label{outline:3px solid #da8631;outline-offset:2px}
  img{display:block;width:100%;height:auto;margin:12px auto 0}
  article{padding-top:20px}
  #v1:checked ~ .all,#v2:checked ~ .calls,
  #x1:checked ~ .fitted,#x2:checked ~ .simulated,
  #p1:checked ~ .npmle,#p2:checked ~ .unimodal,
  #m1:checked ~ article:not(.m25),#m2:checked ~ article:not(.m50),#m3:checked ~ article:not(.m100){display:none}
  .note{font-size:14px;color:#50697b}
  .scroll{overflow-x:auto}
  table{font-size:14px;border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;white-space:nowrap}
  th,td{padding:7px 10px;border-bottom:1px solid #dbe7e9;text-align:center}
  thead{background:#f1f6f6}
  .r,td:nth-child(2),td:nth-child(5),td:nth-child(7),td:nth-child(9){color:#01606b}
  .g,td:nth-child(3),td:nth-child(6),td:nth-child(8),td:nth-child(10){color:#ab4219}
  td small{display:block;font-size:12px}
  .sep{margin-left:24px}
  @media(max-width:720px){main,section{padding:10px}label{font-size:13px;padding:6px 10px}.sep{display:block;margin:4px 0}}
  @media print{main,section{padding:0;border:none}label{display:none} body{background:white}section,article{break-before:page}section:first-of-type{break-before:auto}img{max-height:78vh;object-fit:contain}}
  '
  html <- c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width, initial-scale=1">',
    '<title>Sign concordance in single-SNP simulations</title><style>',css,'</style></head><body><main>',
    '<header><span>SLIDER &nbsp; / &nbsp; SINGLE-SNP SIMULATIONS</span>',
    '<h1>Does normalization change sign agreement?</h1>',
    '<p>Each effect size starts with equal numbers of the four combinations of &beta; and &delta; signs. ',
    'Matching estimated signs place the fitted heterozygote above the midpoint of the two homozygote means.</p>',
    paste0('<p class="note">Blood Vessel priors &middot; 450 simulated donors &middot; allele frequency 0.32 ',
           '&middot; midpoint of 10 counts &middot; ',unique(ans$paired$n_reps),' paired replicates per combination</p></header>'),
    '<section><h2>Agreement by effect size</h2>',
    '<p>Use the true effect to compare matched trials. Fitted effects can change after normalization, so the same trial can move between bins. Each analysis uses its own calls at slider lfsr below 0.05.</p>',
    controls("x",c("True effect","Estimated effect")),
    '<span class="sep"></span>',
    controls("v",c("Among calls","All signed fits")),
    paste0('<div class="simulated calls">',image("concordance_calls.png","Matching signs among detected trials"),'</div>'),
    paste0('<div class="simulated all">',image("concordance_all.png","Matching signs among all signed trials"),'</div>'),
    paste0('<div class="fitted calls">',image("concordance_fitted_calls.png","Matching signs by fitted effect among detected trials"),'</div>'),
    paste0('<div class="fitted all">',image("concordance_fitted_all.png","Matching signs by fitted effect among all signed trials"),'</div></section>'),
    '<section><h2>Detection and direction</h2>',
    '<p>Compare estimated sign agreement with the fraction of calls whose true signs match. ',
    'If both rise together, preferential detection contributes to the change. A difference between them points to sign errors.</p>',
    controls("p",c("Unimodal","NPMLE")),
    '<span class="sep">True |&delta;| &nbsp;</span>',controls("m",c("0.25","0.50","1.00")),
    unlist(lapply(c("unimodal","npmle"),function(prior) lapply(c(.25,.5,1),function(m) panel(prior,m)))),
    '</section></main></body></html>')
  file <- file.path(out,"single_snp_partial.html")
  writeLines(enc2utf8(html),file,useBytes=TRUE)
  invisible(file)
}
