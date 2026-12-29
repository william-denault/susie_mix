#!/usr/bin/env Rscript
# Rscript --vanilla script/plot/enrichment/delta_enrichment.R TABLE_DIRECTORY NEW_FOLDER
args <- commandArgs(TRUE)
if(length(args)!=2L || file.exists(args[2])) stop("Use the analysis results and a fresh destination")
code <- c("script/analysis_slider_npmle_unimod/enrichment_report/figures.R",
          "script/plot/functions/delta_enrichment.R","script/plot/enrichment/delta_enrichment.R")
for (f in code[1:2]) source(f)
tables <- file.path(args[1],c("cs_estimates.csv","member_estimates.csv"))
all <- do.call(rbind,lapply(tables,read.csv,stringsAsFactors=FALSE))
dest <- args[2]
stopifnot(dir.create(dest,recursive=TRUE),capabilities("cairo"))
labs <- c("Positive delta","Negative delta","No call")
groups <- c("positive","negative","other")
page <- function(prior,j,n) {
  fetch <- function(unit,scope="full",track="dnase_cluster_pooled",g=groups,ref=NA_character_) {
    z <- all[all$method==prior & all$analysis_unit==unit & all$population==scope &
               all$annotation==track & all$comparator %in% ref,,drop=FALSE]
    stopifnot(!anyDuplicated(z$group),all(g %in% z$group))
    z[match(g,z$group),]
  }
  top <- function(title,sub,foot) de_page(title,sub,prior,n,foot)
  if (j==1) {
    top("DNase enrichment by the sign of the slider effect",
        "Each high-purity credible set contributes one posterior-weighted score. A call assigns over 95% probability to a strict sign.",
        "The matched comparison keeps the gene and tissue fixed. The sign of delta describes heterozygote coding and does not indicate the direction of the expression effect.")
    de_panel(fetch("cs","comparable"),173,"A    Posterior mass on DNase sites above the local SNP frequency",labs,"Sets")
    de_panel(fetch("cs","matched"),475,"B    Change in posterior mass within matched signals, Slider minus SuSiE 1.0",labs,"Matched pairs")
  } else if (j==2) {
    top("Conservation and segmental duplication by sign",
        "Each score subtracts the local SNP frequency from the full posterior mass on annotated SNPs in a comparable region.",
        "Segmental duplication identifies genomic context. It can reflect structural variation or mapping difficulty.")
    de_panel(fetch("cs","comparable","phastcons_100way_element"),173,"A    phastCons 100-way conserved elements",labs,"Sets")
    de_panel(fetch("cs","comparable","segmental_duplication"),475,"B    Segmental duplications",labs,"Sets")
  } else if (j==3) {
    top("Recurrent slider calls in credible set members",
        "A call must recur for the same gene and allele-oriented SNP in at least two tissues. All eligible CS members enter, including non-leads.",
        "Pooled and sign-specific rows overlap. The comparison group contains eligible pairs with zero or one call. The full scan includes unpaired fits.")
    de_panel(fetch("gene_snp",g=c("any",groups)),173,"A    DNase overlap above local background, one observation per gene and SNP",
             c("All recurrent calls",labs[1:2],"Other eligible pairs"),"Gene-SNP pairs")
    de_panel(fetch("gene"),476,"B    DNase overlap above local background, equal weight per gene within each group",
             c(labs[1:2],"Other eligible pairs"),"Genes")
  } else if (j==4) {
    top("Do recurrently called SNPs overlap more annotations?",
        "Each SNP counts once across genes. Estimates compare recurrently called variants with other eligible variants.",
        "Panel A counts SNPs with opposite signs across genes once and uses SNP position blocks. Panel B uses gene TSS blocks and each row has its own eligible pairs.")
    contrast <- function(track) fetch("unique_snp",track=track,g="any",ref="other")
    de_panel(rbind(contrast("dnase_cluster_pooled"),contrast("phastcons_100way_element"),contrast("segmental_duplication")),
             173,"A    Difference in overlap between recurrently called SNPs and other eligible SNPs",
             c("DNase clusters","phastCons elements","Segmental duplications"),"SNPs")
    sub <- function(scope) fetch("gene_snp",scope,g="any",ref="other")
    de_panel(rbind(sub("full"),sub("comparable"),sub("lead_only"),sub("pip_ge_05")),
             471,"B    Difference in DNase enrichment above local background between recurrent and other pairs",
             c("All CS members","Comparable fits","CS leads only","PIP at least 0.5"),"Gene-SNP pairs")
  }
}
render <- function(path,kind,draw) {
  if (kind=="pdf") pdf(path,width=12.6,height=8.6,useDingbats=FALSE)
  else png(path,width=12.6,height=8.6,units="in",res=175,type="cairo")
  on.exit(dev.off())
  force(draw)
}
draw_all <- function(individual=FALSE) {
  n <- 0L
  for (prior in c("npmle","unimodal")) for (j in 1:4) {
    n <- n+1L
    if (!individual) page(prior,j,n) else {
      id <- paste(prior,c("dnase","context","recurrence","contrasts")[j],sep="_")
      for(k in c("png","pdf")) render(file.path(dest,paste(id,k,sep=".")),k,page(prior,j,n))
    }
  }
}
render(file.path(dest,"delta_enrichment.pdf"),"pdf",draw_all())
draw_all(TRUE)
writeLines(c(readLines(file.path(args[1],"provenance.txt"),n=1L),R.version.string,
             paste(tools::md5sum(c(code,tables)),c(code,tables))),file.path(dest,"figure_sources.txt"))
