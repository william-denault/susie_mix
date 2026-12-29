# Render a standalone report for the frozen GTEx MIX 018 comparison.
suppressPackageStartupMessages(library(data.table))
source("script/plot/functions/mix18_review.R",encoding="UTF-8")
id <- commandArgs(TRUE)
stopifnot(length(id)==1L,grepl("^mix18_[a-zA-Z0-9_-]+$",id))
base <- file.path("summary/analysis",id)
out <- file.path("plot/analysis",id)
if (file.exists(out)) stop("Choose a fresh report ID.")
tab <- function(n) fread(file.path(base,paste0(n,".csv")))
models <- c("additive","mix","npmle","unimodal")
lab <- c("SuSiE 1.0","Collapsed MIX","Slider NPMLE","Slider unimodal")
colour <- c("#415978","#c56731","#007560","#458b9d")
dn <- "dnase_cluster_pooled"
cons <- "phastcons_100way_element"
pop <- c("All sets"="original","Exclude sets touching duplications"="any_member")
pri <- c(NPMLE="npmle",Unimodal="unimodal")
trait <- c(ad="Alzheimer’s disease",platelet_count="Platelet count",crohn="Crohn’s disease",all="All traits")
select <- function(label,name,opts) {
  paste0('<label>',label,' <select id="',name,'">',
         join(sprintf('<option value="%s">%s</option>',opts,esc(names(opts)))),'</select></label>')
}
views <- function(settings,fun) {
  grid <- expand.grid(settings,stringsAsFactors=FALSE)
  join(vapply(seq_len(nrow(grid)),function(i) {
    args <- as.list(grid[i,,drop=FALSE])
    spec <- paste(names(args),unlist(args),sep="=",collapse=" ")
    paste0('<div data-view="',spec,'"',if(i>1)' hidden' else '', '>',do.call(fun,args),'</div>')
  },""))
}
counts <- tab("counts")
single <- tab("singletons")[match(models,model)]
tissue <- tab("tissues")
countView <- function(rule1) {
  x <- counts[rule==rule1&cutoff==.5][match(models,model)]
  a <- x$sets
  singles <- if(rule1=="original") single$singleton else single$clean_singleton
  stopifnot(all(a[3]>a[1:2]))
  t <- tissue[rule==rule1][order(tissue)]
  g <- dcast(counts[rule==rule1],cutoff~model,value.var="sets")
  paste0(bar_rows(lab,a,paste0(nfmt(a)," CSs"),colour,27000),
    '<p class="note">NPMLE reports <b>',nfmt(a[3]-a[2]),' more sets than MIX (+',pct(a[3]/a[2]-1),
    ')</b> and ',nfmt(a[3]-a[1]),' more than SuSiE 1.0 (+',pct(a[3]/a[1]-1),
    '). It exceeds both in ',sum(t$npmle>t$mix & t$npmle>t$additive),' of 27 tissues.</p>',
    '<details><summary>Purity thresholds and singleton sets</summary>',
    tbl(rbind(data.frame(group=paste("Purity >",sprintf("%.2f",g$cutoff)),
                 lapply(g[,models,with=FALSE],nfmt)),
              data.frame(group="Singletons",as.list(setNames(nfmt(singles),models)))),
               c("Subset",lab)),
    '<p>Every singleton has purity one. Differences in singleton counts therefore also reflect differences in posterior concentration.</p></details>',
    '<details><summary>Counts in each tissue</summary>',tbl(t[,c("tissue",models),with=FALSE],c("Tissue",lab)),'</details>')
}
coding <- tab("coding")
bands <- c("small","intermediate","large")
codeView <- function(prior,scope1) {
  x <- coding[method==prior&scope==scope1]
  d <- x[match(bands,band)]
  calls <- x[band=="called"]
  other <- x[band=="other"]
  show <- function(y) paste0(nfmt(y$majority)," / ",nfmt(y$n),"  ·  ",pct(y$majority/y$n))
  paste0('<p class="small">Absolute posterior mean δ · fraction with majority non-additive MIX mass</p>',
    bar_rows(c("≤ 0.25","0.25 to 0.50¹","> 0.50"),d$majority/d$n,show(d),"#007560"),
    '<p class="small">¹ Above 0.25 through 0.50. Each bar conditions on Slider CS δ lfsr &lt; 0.05.</p>',
    '<p>Overall among calls, ',show(calls),'. Among the remaining matched sets, ',show(other),
    '. For ',calls$agree,' of ',calls$majority,' calls above the MIX threshold the more frequent coding agrees with the Slider direction.</p>')
}
en <- tab("enrichment")
adj <- tab("called_difference")
pairs <- tab("matched_enrichment")
ip <- tab("pips")
uu <- tab("unmatched_difference")
rec <- tab("recurrence")
ci <- function(x,l,h) sprintf("%+.2f pp (95%% CI %+.2f to %+.2f)",x,l,h)
enView <- function(pri2,mask2,track) {
  series <- c("called","other","slider_unmatched","mix_unmatched","precursor_no_mix_no_call")
  g <- en[method==pri2 & mask==mask2 & annotation==track]
  g <- g[match(series,g$subset)]
  label <- c("Slider δ call","Remaining Slider","Unmatched Slider","Unmatched MIX","Low-purity subset¹")
  lim <- if (track==dn) c(-2,24) else c(-2,8)
  a <- adj[method==pri2 & mask==mask2 & annotation==track]
  which_track <- track
  z <- pairs[method==pri2 & mask==mask2 & track==which_track & stratum=="all"]
  u <- uu[method==pri2 & mask==mask2 & annotation==track]
  k <- rec[method==pri2 & mask==ifelse(mask2=="all","all","no_segdup_cs") &
           annotation==track & min_pip==0 & group=="recurrent"]
  j <- ip[mask==mask2 & annotation==track][match(models,model)]
  stopifnot(nrow(z)==1L,nrow(k)==1L)
  paste0(forest(g,label,lim),
    '<p class="small">¹ Slider sets overlapping a low-purity additive set in a region with no retained additive set, no high-purity MIX match for that Slider set and CS δ lfsr ≥ 0.05. Rows can overlap.</p>',
    '<p>The difference between the unmatched groups, Slider minus MIX, is ',
    ci(u$estimate,u$lower,u$upper),'. For matched pairs with a Slider δ call, the direct difference in posterior mass is ',
    ci(z$estimate_pp,z$low_pp,z$high_pp),' across ',nfmt(z$sets),' pairs.</p>',
    '<h3>How much of the difference is related to set size?</h3>',
    tbl(data.frame(type=c("All sets","Within tissue","Within tissue and exact CS size"),
      n=nfmt(a$n),dif=ci(a$estimate,a$lower,a$upper)),c("Slider calls minus remaining sets","Informative CSs","Adjusted excess")),
    '<p class="small">A linear model compares excess above local background within strata that contain both groups. CS size is an outcome of fine-mapping, so this sensitivity analysis also changes the sample.</p>',
    '<h3>Lead variants recurring across tissues</h3>',
    '<p>For ',k$pairs,' gene–SNP pairs with an untied lead and a CS δ call in at least two tissues, ',
    k$annotated_pairs,' (',pct(k$fraction),') overlap this annotation. The corresponding fraction for other eligible pairs is ',
    pct(k$other_fraction),'. Shared donors, genes and variants limit independence.</p>',
    '<details><summary>High-PIP variants and the number of annotated hits</summary>',
    tbl(data.frame(model=lab,n=nfmt(j$selected),annot=nfmt(j$hits),frac=pct(j$fraction),fold=sprintf("%.2f×",j$fold)),
        c("Model","PIP ≥ 0.90","Annotated","Fraction","Enrichment")),
    '<p class="small">Counts are SNP–gene–tissue occurrences. Masking removes individual duplicated SNPs and changes the background. Enrichment is the annotated fraction divided by the fraction among all eligible tested occurrences.</p></details>')
}
fixed <- tab("fixed_coloc")
screen <- tab("screen_detail")
changes <- tab("screen_changes")
histogram <- tab("delta_hist")
delta <- tab("delta_summary")
stopifnot(delta[group=="new" & method=="npmle" & mask=="all",
                sets==325 & verified_fixed==172 & called05==96 & below_neg90==84],
          delta[group=="precursor" & method=="npmle" & mask=="all",sets==1631 & called05==23],
          all(changes[trait=="ad" & model=="npmle",gained==5 & lost==2]))
case <- tab("cases")
colocView <- function(mask3) {
  a <- fixed[mask==mask3]
  ord <- match(names(trait),a$trait)
  a <- a[ord]
  tbl(data.frame(name=unname(trait),n=nfmt(a$n),a[,models,with=FALSE],shared=a$shared),
      c("Trait","Assessable",lab,"All four"))
}
screenView <- function(trait2,mask4) {
  z <- screen[trait==trait2 & mask==mask4][match(models,model)]
  y <- changes[trait==trait2 & mask==mask4][match(models[-1],model)]
  paste0(tbl(data.frame(model=lab,n=nfmt(z$assessable),hits=z$supported,
             p=sprintf("%.2f%%",100*z$rate),genes=z$genes),
             c("Model","Assessable","H4 ≥ 0.80","Fraction","Distinct supported genes")),
    '<p class="small">',if(mask4=="all") 'Each method contributes all of its high-purity sets.' else
    'A set drops out if any member overlaps a duplication. This screen keeps the original H4 for retained sets.',
    ' Each comparison above threshold contributes once to the table below.</p>',
    tbl(data.frame(model=lab[-1],shared=y$shared,extra=y$gained,lost=y$lost,
                   net=sprintf("%+d",y$gained-y$lost)),
         c("Against SuSiE 1.0","Both","Model only","SuSiE only","Net difference")),
    '<p class="small">Here we compare support for the same gene, tissue, trait and GWAS component. The eQTL sets can differ. “Model only” includes cases in which SuSiE has no assessable set.</p>')
}
prob <- function(x) ifelse(is.na(x),"—",ifelse(x<.001,"<0.001",ifelse(x>.999,">0.999",sprintf("%.3f",x))))
caseTable <- function() {
  a <- data.frame(name=unname(trait[case$trait]),gene=case$gene,tissue=case$tissue,gw=case$signal,
      lapply(case[,models,with=FALSE],prob),lfsr=prob(case$cs_lfsr),snp=case$top_snp)
  tbl(a,c("Trait","Gene","Tissue","GWAS","SuSiE","MIX","NPMLE","Unimodal","δ lfsr","Top shared SNP"),'id="cases"')
}
# This narrative describes the frozen reports only.
stopifnot(identical(as.integer(single$total),c(23895L,23493L,25875L,25865L)),
          tab("matches")[method=="npmle",matched]==23040,
          nrow(case)==124, fixed[mask=="all" & trait=="ad",shared]==16L)
template <- readLines("script/plot/analysis/mix18_review.html",encoding="UTF-8")
pieces <- list(
  counts=paste0(select("Segmental duplications","rule1",pop),views(list(rule1=pop),countView)),
  delta_rows=delta_cells(histogram),
  coding=paste0('<div class="filters">',select("Slider prior","prior",pri),
         select("Matched pairs","scope1",c("All"="all","Both CSs clean"="clean","Same unique lead"="same_lead","Other 23 tissues"="other_23")),
         '</div>',views(list(prior=pri,scope1=c("all","clean","same_lead","other_23")),codeView)),
  annotations=paste0('<div class="filters">',select("Slider prior","pri2",pri),
         select("Segmental duplications","mask2",c("Include"="all","Exclude"="no_segdup")),
         select("Annotation","track",c("DNase"=dn,"phastCons"=cons)),
         '</div>',views(list(pri2=pri,mask2=c("all","no_segdup"),track=c(dn,cons)),enView)),
  fixed=paste0(select("Matched analysis","mask3",c("Original"="all","Clean sets and SNPs"="no_segdup")),
          views(list(mask3=c("all","no_segdup")),colocView)),
  screen=paste0(select("Broader screen","trait2",setNames(names(trait),trait)),
                select("Segmental duplications","mask4",c("Include"="all","Exclude whole sets"="no_segdup")),
                views(list(trait2=names(trait),mask4=c("all","no_segdup")),screenView)),
  cases=caseTable(),report_id=id)
for (key in names(pieces)) {
  idx <- which(template==paste0("{{",key,"}}"))
  stopifnot(length(idx)==1)
  template[idx] <- pieces[[key]]
}
stopifnot(!any(grepl("{{",template,fixed=TRUE)))
dir.create(out,recursive=TRUE)
writeLines(enc2utf8(template),file.path(out,"index.html"),useBytes=TRUE)
message("Report in ",out)
