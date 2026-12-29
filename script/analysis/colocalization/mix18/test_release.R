# Smoke-test the actual release against the frozen enrichment bundle and
# a synthetic eQTL/GWAS region. No access to RCC or genotype files.
stage <- tempfile("followup-stage-")
dir.create(stage)
parent <- "rcc_update_segdup.zip"
release <- "mix18_followup.zip"
paths <- unzip(parent,list=TRUE)$Name
unzip(parent,files=paths[startsWith(paths,"enrich_segdup/")],exdir=stage)
unzip(release,exdir=stage)
paths <- sub("^[a-f0-9]+  ","",readLines(file.path(stage,"mix18_followup/SHA256SUMS")))
for (rel in paths[!startsWith(paths,"mix18_followup/")]) {
  dest <- file.path(stage,rel)
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(rel,dest))
}
source("script/analysis/colocalization/mix18/test_mask.R")
home <- getwd()
setwd(stage)
source("mix18_followup/driver.R")
setwd(home)
path <- tempfile(fileext=".rds")
gw <- matrix(g$lbf,nrow=1L,dimnames=list(NULL,paste("1",1:p,"C","T",sep=":")))
saveRDS(list(analysis="GWAS_SuSiE_RSS",lbf=gw,components=1L),path)
cfg <- list(annotate=function(y) cbind(segmental_duplication=seq_along(y)==119L),
  slider=ctx,iteration_dir=tempdir())
mcs <- as.data.table(mix_snp_fit(x$weighted_fit_mix,map,m$coding,X)$cs_summary)
mcs[, ':='(gene="GENE",tissue="Brain")]
em_join_gene <- function(file,context) list(Brain=x)
meta <- list(gwas=data.table(gene="GENE",trait="ad",format="susie_rss",path=path,
 checksum=unname(tools::md5sum(path)),size=file.size(path)),
 regions=data.table(gene="GENE",tissue="Brain",n_ind=n,n_snps=p,locus="chr1_0",chromosome="1"),
 mix=mcs,settings=fc_settings(list()))
r <- mx_gene("GENE",mx_index(meta),cfg)

stopifnot(nrow(r$regions)==2L,all(r$coloc_pairs$n_common==120L),
          all(r$masked_pairs$n_common==119L),nrow(r$masked_slider)==2L)
# Archived slider results from the simulated slider fits, for matching.
sub_archive <- tempfile()
for (scop in sub_scopes) {
 path <- file.path(sub_archive,scop)
 dir.create(path,recursive=TRUE)
  ar <- rbindlist(lapply(sub_priors,function(arm) {
   reg <- ff_region("GENE","Brain",arm,x,brain$Brain,"chr1_0",if (scop=="all_reported") NULL else .5)
   fc_analyze(reg,g0)$coloc_changes
  }))
 fwrite(ar,file.path(path,"coloc_changes.csv"))
}
root <- tempfile()
dir.create(file.path(root,"cache"),recursive=TRUE)
testmeta <- list(workers=1L,ids="GENE",key=sub_key,version=unname(tools::md5sum(file.path(stage,"mix18_followup/SHA256SUMS"))),
  regions=data.table(gene="GENE",tissue="Brain",n_mix_before_purity=1L,n_mix=1L),settings=fc_settings(list()))
sub_meta <- function(root) testmeta
saveRDS(list(key=sub_key,version=testmeta$version,ids="GENE",rows=r),file.path(root,"cache/worker_001.rds"))
sets <- data.table(gene="GENE",tissue="Brain",model=e18_models,cs="L1",n_dup=0)
saveRDS(sets,file.path(root,"cache/sets.rds"))
sub_deltas <- function() data.table(gene="GENE",tissue="Brain",cs="L1",method=sub_priors,cs_delta_mean=.2,cs_lfsr=.01)
sub_report(root)
stopifnot(file.exists(file.path(root,"tables/coloc/four_model_mask_summary.csv")))
message("Packaged analysis, masked H4, four-way and output tests passed.")
