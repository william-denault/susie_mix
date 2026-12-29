# Offline browser of matched switches. All estimates come from the case table.
coloc_explorer <- function(cases, threshold, dest, run_id) {
  stopifnot(length(threshold) == 1L, is.finite(threshold), threshold >= 0, threshold <= 1,
            all(cases$comparison == "matched"), all(cases$switched))
  fields <- c("gene", "tissue", "trait", "signal", "method", "scope", "min_H4", "changed_lead",
              "slider_top_pp_under_additive", "additive_top_pp_under_slider", "slider_lead_tied",
              unlist(lapply(c("additive_", "slider_"), paste0,
                            c("cs", "lead", "H4", "top_snp", "top_pp", "runner_up_pp", "margin"))))
  d <- as.data.frame(cases)[, fields, drop = FALSE]
  d <- d[order(-d$min_H4, d$gene, d$tissue, d$trait, d$signal), , drop = FALSE]
  plots <- list.files(file.path(dest, "figures"), pattern = "[.]png$")
  plots <- c(intersect("primary_switches.png", plots), setdiff(plots, "primary_switches.png"))
  data <- jsonlite::toJSON(list(cases = d, cutoff = jsonlite::unbox(threshold),
                                run = jsonlite::unbox(run_id), plots = plots),
                           dataframe = "rows", na = "null", digits = NA)
  # Keep arbitrary input values inside the JSON script element.
  data <- gsub("<", "\\u003c", data, fixed = TRUE)
  writeLines(c(r"---(<!doctype html>
<html lang="en"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>GTEx | Changes in the top shared SNP</title>
<style>
:root{--ink:#152f43;--muted:#496274;--edge:#d6e1e7;--blue:#35529a;--teal:#00796f;--paper:#f4f7f9}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);font:16px/1.5 system-ui,sans-serif;color:var(--ink);font-variant-numeric:tabular-nums}
.wrap{width:min(1160px,94%);margin:auto}
header{background:var(--ink);color:white;border-top:5px solid var(--teal);padding:26px 0 24px}
header small{font-weight:700;font-size:.8rem;color:#91e2d3;letter-spacing:.1em}
h1,h2,h3,p{margin:0}
h1{font-size:clamp(1.65rem,3.5vw,2.5rem);line-height:1.15;letter-spacing:-.035em;margin:7px 0 9px}
h2{font-size:1.25rem}
header p{color:#e0edf3}
nav{display:flex;flex-wrap:wrap;gap:.6rem 1.6rem;margin-top:16px}
nav a{color:#a5ece1}
a,button{color:var(--teal);font-weight:600;text-underline-offset:3px}
:focus-visible{outline:3px solid #ce7414;outline-offset:3px}
form,article,.gallery a{background:white;border:1px solid var(--edge);border-radius:9px}
form{display:grid;grid-template-columns:repeat(5,minmax(0,1fr));gap:12px 15px;margin:22px 0 14px;padding:17px 20px;align-items:center}
label,button{font-weight:600;font-size:.87rem}
input,select,button{font:inherit;color:inherit}
input[type=search],select{display:block;width:100%;padding:8px 7px;background:white;border:1px solid #9fb3bf;border-radius:5px;margin-top:4px;font-weight:400}
input[type=checkbox]{accent-color:var(--teal);width:17px;height:17px;vertical-align:middle}
.query,.check{grid-column:span 2}
button{background:transparent;border:0;cursor:pointer;text-decoration:underline;font-size:.9rem;font-weight:650;color:var(--teal);padding:7px}
.hint,footer{font-size:.89rem;color:var(--muted)}
.bar,.identity,.head{display:flex;gap:.4rem 1rem;align-items:center;flex-wrap:wrap}
.bar,.head{justify-content:space-between}
.bar{margin-top:24px}
article{margin-top:14px;overflow:hidden;break-inside:avoid}
.head{padding:13px 20px;background:#eaf1f4}
h3{font-size:1.28rem;letter-spacing:-.03em}
.identity span{font-size:.93rem}
.flag{font-size:.84rem;font-weight:650}
.warn{background:#fff2dc;border-left:4px solid #ae5907;color:#7c3a00;padding:9px 16px;font-size:.92rem;font-weight:600}
table{width:100%;table-layout:fixed;border-collapse:collapse;font-size:.94rem;text-align:left}
td,th{padding:8px 20px;border-bottom:1px solid #e5ecef}
tr:last-child>*{border-bottom:0}
tr th:first-child{width:35%;font-weight:500}
tr th,td{overflow-wrap:anywhere}
.susie{color:var(--blue)}
.slider{color:var(--teal)}
.sep th:first-child{padding-top:13px;font-weight:650;font-size:.88rem;color:var(--muted);width:auto;border-bottom:0}
code{font-size:.9rem;font-family:Consolas,monospace}
.readout{display:flex;align-items:center;gap:8px}
.readout b{font-size:.72rem;text-transform:uppercase}
.readout span{width:4.9rem;text-align:right}
.track{flex:1;background:#eaf0f4;height:8px;display:block;border-radius:2px}
.track i{background:currentColor;display:block;height:100%;border-radius:2px}
.top{font-weight:700}
.pale{color:var(--muted);font-size:.88rem}
#more{margin:12px auto;display:block}
#more[hidden]{display:none}
#figures{margin:30px 0 10px}
.gallery{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(320px,100%),1fr));gap:16px}
.gallery a{color:var(--ink);padding:12px;font-size:.92rem}
.gallery img{width:100%;display:block;margin-bottom:9px}
footer{padding:23px 0;overflow-wrap:anywhere}
@media(max-width:900px){
 form{grid-template-columns:repeat(2,minmax(0,1fr))}
 .query{grid-column:span 1}
 td,th{padding:8px}
 .head{padding:12px}
 .track{display:none}
 .readout{gap:3px}
 .readout span{width:auto}
}
@media(max-width:560px){
 body{font-size:15px}
 form{padding:11px;gap:8px}
 .check{grid-column:span 1}
 table,code,.pale{font-size:.79rem}
 td,th{padding:7px 5px}
 .readout{flex-wrap:wrap}
}
@media print{header{background:white;color:var(--ink)}header small,header p{color:var(--ink)}form,nav,#more,.gallery,#figures{display:none}}
</style></head><body>
<header><div class="wrap">
<small>GTEx &nbsp; / &nbsp; COLOCALIZATION</small>
<h1>When the top shared SNP changes</h1>
<p>Each comparison holds the GWAS signal fixed and pairs the same eQTL signal across SuSiE 1.0 and Slider.</p>
<nav><a href="coloc_report.pdf">Full report (PDF)</a><a href="tables/matched_switches.csv">All matched switches (CSV)</a>
<a href="figures/primary_switches.png">Primary figure</a><a href="#figures">Browse figures</a></nav>
</div></header>
<main class="wrap">
<noscript>Enable JavaScript for filtering, or open the PDF report above.</noscript>
<form id="filters">
<label>Slider prior<select id="prior"><option value="npmle">NPMLE</option><option value="unimodal">Unimodal</option></select></label>
<label>Credible sets<select id="scope"><option value="all_reported">All reported</option><option value="purity_gt_0.5">Purity &gt; 0.5</option></select></label>
<label>Support for sharing<select id="support"><option value="both" id="both"></option><option value="any">All switches</option><option value="one">One above or equal</option><option value="neither">Both below</option></select></label>
<label>GWAS trait<select id="trait"><option value="">All traits</option></select></label>
<label>eQTL lead SNP<select id="lead"><option value="">All leads</option><option value="true">Changed</option><option value="false">Unchanged</option><option value="null">Tied</option></select></label>
<label class="query"><input type="search" aria-label="Search cases" id="search" placeholder="Search gene, tissue or SNP"></label>
<label class="check"><input id="match" type="checkbox"> Top Slider SNP matches its eQTL lead</label>
<button type="reset">Reset filters</button>
</form>
<p class="hint">H4 is the probability of a shared causal variant. The SNP probabilities assume H4 and cover the two winners among all common SNPs.
The margin compares each winner with its actual runner-up. A small margin means a close ranking.</p>
<div class="bar"><h2 id="total" role="status"></h2><p class="hint">Ranked by the lower of the two H4 probabilities, highest first</p></div>
<div id="results"></div><button type="button" id="more" hidden>Show more cases</button>
<p class="hint">Only matched comparisons with different, unique top shared SNPs appear here. The Slider lead match filter excludes tied Slider leads.
Filtering for purity rematches credible sets. The same signals can recur across tissues, priors and filters.</p>
<h2 id="figures">All report figures</h2>
<div class="gallery" id="plots"></div>
</main><footer class="wrap" id="source"></footer>
<script id="data" type="application/json">)---", data, r"---(</script>
<script>
'use strict';
const el = id => document.getElementById(id);
const {cases, cutoff, run, plots} = JSON.parse(el('data').textContent);
const escapeText = s => String(s ?? '\u2014').replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
const names = {ad:'Alzheimer disease and related dementias', crohn:'Crohn\u2019s disease', platelet_count:'Platelet count'};
const models = {npmle:'Slider NPMLE', unimodal:'Slider unimodal'};
const label = id => names[id] || id;
const h = cutoff.toFixed(2);
el('both').textContent = 'Both H4 \u2265 ' + h;
el('support').options[2].textContent = 'One H4 \u2265 ' + h;
el('support').options[3].textContent = 'Both H4 < ' + h;
for (const id of [...new Set(cases.map(r => r.trait))].sort()) el('trait').add(new Option(label(id),id));
el('source').textContent = 'GTEx \u00b7 GRCh38 \u00b7 Source run ' + run + ' \u00b7 All fits treated as converged.';
for (const file of plots) {
  const a = document.createElement('a');
  const img = document.createElement('img');
  const title = file.replace(/\.png$/i,'').replaceAll('_',' ').replace(/\bnpmle\b/ig,'NPMLE').replace(/\bh4\b/ig,'H4').replace(/^[a-z]/,s=>s.toUpperCase());
  a.href = 'figures/' + encodeURIComponent(file);
  img.loading = 'lazy';
  img.src = a.href;
  img.alt = '';
  a.append(img,title);
  el('plots').append(a);
}
const level = r => ['neither','one','both'][Number(r.additive_H4 >= cutoff) + Number(r.slider_H4 >= cutoff)];
const leadMatch = r => r.slider_lead_tied === false && r.slider_lead != null && r.slider_lead === r.slider_top_snp;
function number(p,unit='%') {
  if (p == null) return '\u2014';
  return (p > 0 && p < 0.00005 ? '&lt;0.005' : (100*p).toFixed(2)) + unit;
}
function probability(p,color,top) {
  const win = top ? '<b>Top</b>' : '';
  return '<td class="'+color+'"><div class="readout'+(top?' top':'')+'"><i class="track"><i style="width:'+
    (100*p)+'%"></i></i>'+win+'<span>'+number(p)+'</span></div></td>';
}
function card(r) {
  const slider = models[r.method];
  const warn = level(r)==='both' ? '' : 'H4 is below '+h+' in '+(level(r)==='one'?'one model':'both models')+'.';
  const lead = r.changed_lead == null ? 'Tied eQTL lead' : r.changed_lead ? 'eQTL lead changed' : 'Same eQTL lead';
  const snp = id => '<code>'+escapeText(id)+'</code>';
  const pair = (caption,a,b,extra='') => '<tr class="'+extra+'"><th scope="row">'+caption+'</th><td>'+a+'</td><td>'+b+'</td></tr>';
  return '<article><div class="head"><div class="identity"><h3>'+escapeText(r.gene)+'</h3><span>'+escapeText(r.tissue)+'</span><span>'+
    escapeText(label(r.trait))+' &middot; GWAS signal '+escapeText(r.signal)+'</span></div><div class="flag">'+lead+'</div></div>'+
    (warn ? '<div class="warn">'+warn+'</div>' : '')+
    '<table><thead><tr><th scope="col">Matched components</th><th class="susie" scope="col">SuSiE 1.0 &middot; '+
    escapeText(r.additive_cs)+'</th><th class="slider" scope="col">'+slider+' &middot; '+escapeText(r.slider_cs)+'</th></tr></thead><tbody>'+
    pair('Support for sharing (H4)',number(r.additive_H4),number(r.slider_H4))+
    '<tr class="sep"><th colspan="3">Shared SNP probabilities given H4 &middot; GRCh38</th></tr>'+
    '<tr><th scope="row">'+snp(r.additive_top_snp)+'</th>'+probability(r.additive_top_pp,'susie',true)+probability(r.additive_top_pp_under_slider,'slider',false)+'</tr>'+
    '<tr><th scope="row">'+snp(r.slider_top_snp)+'</th>'+probability(r.slider_top_pp_under_additive,'susie',false)+probability(r.slider_top_pp,'slider',true)+'</tr>'+
    pair('Margin over runner-up (percentage points)',number(r.additive_margin,''),number(r.slider_margin,''),'pale')+
    pair('eQTL lead SNP'+(r.changed_lead == null?' (ties possible)':''),snp(r.additive_lead),snp(r.slider_lead))+
    '</tbody></table></article>';
}
let shown = 12;
function render() {
  const q = el('search').value.trim().toLowerCase();
  const matches = cases.filter(r => r.method===el('prior').value && r.scope===el('scope').value &&
    (!el('trait').value || r.trait===el('trait').value) && (el('support').value==='any' || level(r)===el('support').value) &&
    (!el('lead').value || String(r.changed_lead)===el('lead').value) && (!el('match').checked || leadMatch(r)) &&
    (!q || [r.gene,r.tissue,r.additive_top_snp,r.slider_top_snp,r.additive_lead,r.slider_lead].join(' ').toLowerCase().includes(q)));
  const n = matches.length;
  el('total').textContent = n ? n+' matched switch'+(n===1?'':'es') : 'No switches match these filters';
  el('results').innerHTML = matches.slice(0,shown).map(card).join('');
  el('more').hidden = n<=shown;
  el('more').textContent = 'Show more cases ('+Math.min(shown,n)+' of '+n+' shown)';
}
function refresh() { shown=12; render(); }
el('filters').addEventListener('input',refresh);
el('filters').addEventListener('reset',() => setTimeout(refresh,0));
el('filters').addEventListener('submit',e => e.preventDefault());
el('more').addEventListener('click',() => { shown+=12; render(); });
render();
</script></body></html>)---"), file.path(dest, "index.html"), useBytes = TRUE)
}
