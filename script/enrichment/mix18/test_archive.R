# Real verified Slider denominator test. The synthetic duplicate of additive
# is a negative control for comparison arithmetic only. No MIX fits are used.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
engine <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(engine,"analysis.R"))
source(file.path(engine,"summaries.R"))
run <- readLines("slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt")[1]
s <- e18_support(run)
d <- s[,.(gene,tissue,n_snps=n_common_snps,n_ind=n_samples_additive)]
m <- e18_match(s, d)
stopifnot(all(m$matched),all(m$complete_locus))
drop_one <- e18_match(s,d[-1])
lost <- s[1,locus]
stopifnot(all(!drop_one[locus==lost,complete_locus]),sum(!drop_one$matched)==1)
x <- e18_pip_cache(run)
e18_pip_cache <- function(run) x
one <- s[,.(gene=gene[1],tissue=tissue[1]),by=locus]
ref <- merge(x[model=="additive" & method=="npmle"],one,by="locus")
ref[,lower:=c(0,.001,.01,.1,.5,.9,1)[bin]]
ref[,locus:=NULL]
raw <- rbind(ref,copy(ref)[,model:="mix"])
out <- tempfile()
dir.create(out)
pip <- e18_pip_comparison(run,m,raw,out)
stopifnot(nrow(pip)==84,all(pip$n_total==838081571))
p <- fread(file.path(out,"pip_ge_090.csv"))
stopifnot(all(p[model=="mix",fold_difference]==0))
print(p[annotation=="phastcons_100way_element" & model!="mix"])
z <- fread(file.path(run,"purity_gt_0.5","enrichment_signals.csv"),
    select=c("gene","tissue","model","cs","purity","n_snps","annotation","full_A","lead_A","background","method"))
z <- z[method=="npmle" & model=="additive" & annotation %in% e18_tracks]
z[,retained:=TRUE]
cs <- e18_cs_comparison(run,m,rbind(z,copy(z)[,model:="mix"]),out)
stopifnot(all(cs[model=="mix",sets]==23895),all(cs[model=="npmle",sets]==25875),
          all(cs[model=="unimodal",sets]==25865))
q <- fread(file.path(out,"cs_shared_regions.csv"))
stopifnot(all(q[model=="mix",difference_pp]==0))
print(cs[model!="mix" & annotation=="phastcons_100way_element"])
if (file.exists(file.path(engine,"segdup_report.R"))) {
  source(file.path(engine,"segdup.R"))
  source(file.path(engine,"segdup_report.R"))
  raw <- x[(model=="slider" | method=="npmle") & tested>0]
  raw[model=="slider",model:=method]
  a <- fread(file.path(out,"cs_scores.csv"))
  sd_audit(run,raw,a,m,out)
  # Verify both original and no-duplication gains from the real CS flags.
  flags <- "enrichment/comparison/mix18/segdup_local/cs_flags.csv"
  if (file.exists(flags)) {
    data <- fread(flags)
    data[,model:=method]
    data[,n_dup:=n_members_segdup]
    data[,lead_dup:=lead_segdup]
    data[,clean:=NA_integer_]
    data[,tested:=NA_integer_]
    counts <- sd_counts(data,.5)
    stopifnot(identical(counts[rule=="any_member",sets],c(18317L,0L,19833L,19827L)),
              identical(counts[rule=="original",sets],c(23895L,0L,25875L,25865L)))
  }
}
message("Real cache validation passed. Duplicate control is not a MIX result.")
