# Existing verified Slider comparison, prior to including MIX. No fit reads.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
source("script/enrichment/mix18/analysis.R")
source("script/enrichment/mix18/summaries.R")
run <- readLines("slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt")[1]
stopifnot(basename(run)==e18_key)
out <- file.path("enrichment/comparison/mix18","archived_three_models")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
s <- e18_support(run)
supp <- s[,.(regions=.N,loci=uniqueN(locus),genes=uniqueN(gene),
             tested=sum(as.numeric(n_common_snps))),by=sample_check]
fwrite(supp,file.path(out,"support.csv"))
x <- e18_pip_cache(run)
old <- x[annotation %in% e18_tracks & (model=="slider" | method=="npmle")]
old[model=="slider",model:=method]
pip <- old[,.(tested=sum(tested),total_hits=sum(hits),
  selected=sum(tested[bin>=6]),hits=sum(hits[bin>=6])),by=.(model,annotation)]
pip[,background:=total_hits/tested]
pip[,fraction:=hits/selected]
pip[,fold:=fraction/background]
stopifnot(all(pip$tested==838081571),all(pip$selected>0),nrow(pip)==9)
fwrite(pip,file.path(out,"pip_ge_090.csv"))
d <- fread(file.path(run,"purity_gt_0.5","enrichment_signals.csv"),
           select=c("gene","tissue","locus","model","method","purity","annotation","full_A","lead_A","background"))
d <- d[annotation %in% e18_tracks & (model=="slider" | method=="npmle")]
d[model=="slider",model:=method]
z <- merge(d,s,by=c("gene","tissue","locus"))
cs <- z[,.(sets=.N,loci=uniqueN(locus),regions=uniqueN(paste(gene,tissue)),
           mean_full_alpha=mean(full_A),background=mean(background),lead=mean(lead_A,na.rm=TRUE)),
        by=.(model,annotation)]
cs[,fold:=mean_full_alpha/background]
stopifnot(all(cs[model=="additive",sets]==23895),all(cs[model=="npmle",sets]==25875),
          all(cs[model=="unimodal",sets]==25865))
fwrite(cs,file.path(out,"cs_alpha.csv"))
writeLines(c(paste("Source",run),
  "Historical three-model follow-up. Excludes MIX until the RCC analysis.",
  "PIP >= 0.90 uses all matched tested SNP–gene–tissue occurrences. One shared additive baseline.",
  "Mean full alpha over reported high-purity sets uses native LD filters and the entire component.",
  "The four-model report can have a different matched support. Check the relevant support.csv."),
  file.path(out,"README.txt"))
print(pip)
