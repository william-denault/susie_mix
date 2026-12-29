# Rscript --vanilla script/enrichment/mix18/test_slider_reader.R
# No GTEx genotypes or donor metadata needed. Only temporary fixtures are written.
engine <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(engine,"slider_reader.R"))
archive <- c("slider_fit_npmle_unimod/runtime/slider_em_utils.R",
             "script/analysis_slider_npmle_unimod/followup_fits.R")
compare <- all(file.exists(archive))
if (compare) for (file in archive) source(file)
fails <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")

home <- tempfile("slider_fixture")
dir.create(home)
genes <- data.frame(index=1L,gene="GENE",chromosome="chr1",tss=2000000)
tissues <- c("Brain","Blood","Liver")
prior <- function(v) {
  a <- matrix(v,nrow=3L,ncol=17L,byrow=TRUE)
  colnames(a) <- sprintf("w_%02d",1:17)
  data.frame(tissue=tissues,a)
}
pr <- list(npmle=prior(c(rep(0,8),.8,.2,rep(0,7))),unimodal=prior(rep(1/17,17)))
saveRDS(list(genes=genes,tissues=tissues,priors=pr,run_id="current"),file.path(home,"manifest.rds"))
saveRDS(list(complete=TRUE,n_genes=1L,n_tissues=3L,run_id="current"),file.path(home,"SCAN_COMPLETE.rds"))
ctx <- e18_slider_context(home)
stopifnot(ctx$genes$locus=="chr1_1",is.null(e18_slider_gene(ctx,"ABSENT","npmle")))

snps <- c("chr1_123_A_C_b38_A","chr1_124_G_T_b38_T","chr1_125_T_G_b38_G","chr1_126_C_T_b38_T")
ord <- c(3L,1L,4L,2L)
target <- sub("^chr","",sub("_[ACGT]$","",snps[ord]))
ids <- paste0("test",seq_len(6L))
alpha <- rbind(L1=c(.45,.52,.03,0),L2=c(.01,.01,.96,.02),L3=c(.48,0,.04,.48))
colnames(alpha) <- snps
sets <- list(cs=list(L3=c(4L,1L),L1=1:2,L2=3L),cs_index=c(3L,1L,2L),
             purity=data.frame(min.abs.corr=c(.50,1,.95),row.names=c("L1","L2","L3")))
for (method in names(pr)) {
  current <- method=="npmle"
  origin <- if (current) "current" else "previous"
  f <- list(alpha=alpha,pip=c(.53,.80,.97,.59),sets=sets,
            delta_grid=seq(-1,1,length.out=17),delta_prior=ctx$priors[[method]][1,])
  tissue <- list(status="iteration_cap",n=6L,n_snps=4L,sample_ids=ids,snps=snps,fit_slide_prior=f)
  blood <- tissue
  blood$status <- "ok"
  blood$fit_slide_prior$sets <- list(cs=NULL)
  blood$fit_slide_prior$V <- rep(0,nrow(alpha))
  liver <- list(status="too_few_samples",n=2L,n_snps=0L)
  cp <- list(complete=TRUE,iteration=1L,run_id=origin,gene="GENE",index=1L,method=method,
             tissues=list(Brain=tissue,Blood=blood,Liver=liver))
  result <- file.path(home,method,"iteration_001","results","gene_000001.rds")
  rec <- file.path(home,method,"receipts","gene_000001.rds")
  dir.create(dirname(result),recursive=TRUE)
  dir.create(dirname(rec),recursive=TRUE)
  saveRDS(cp,result)
  info <- file.info(result)
  aud <- data.frame(index=1L,gene="GENE",method=method,tissue=tissues,n=c(6L,6L,2L),
                    n_snps=c(4L,4L,0L),source_run_id=origin,
                    status=c("iteration_cap","ok","too_few_samples"))
  proof <- list(complete=TRUE,run_id="current",gene="GENE",index=1L,method=method,
                size=info$size,mtime=as.numeric(info$mtime),audit=aud[3:1,])
  if (!current) proof$reused_from <- list(run_id=origin)
  saveRDS(proof,rec)

  ss <- e18_slider_gene(ctx,"GENE",method)
  b <- e18_slider_pair(ss$Brain,target,6L)
  stopifnot(b$status=="ok",b$fit_status=="iteration_cap",b$sample_check=="counts_match_ids_unavailable",
            identical(names(b$sets$cs),b$cs_summary$cs),identical(rownames(b$alpha),b$cs_summary$cs),
            identical(b$sets$cs,list(L3=c(3L,2L),L2=1L)),identical(b$sets$cs_index,c(3L,2L)),
            identical(b$cs_summary$lead,target[c(3L,1L)]),identical(b$cs_summary$lead_tied,c(TRUE,FALSE)),
            identical(b$cs_summary$purity,c(.95,1)),identical(b$cs_summary$alpha,c(.96,.96)),
            identical(b$cs_summary$lead_pip,f$pip[c(4,3)]),identical(b$pip,setNames(f$pip[ord],target)),
            identical(colnames(b$alpha),target),identical(unname(b$alpha),unname(alpha[c(3,2),ord])))
  if (compare) {
    saved <- sem_read_gene(result,list(gene_index=genes,iteration="iteration_001"))
    old <- ff_details(ff_extract(saved$Brain,"slider",.5))
    members <- vapply(b$sets$cs,function(j) paste(ff_snp_id(target[j]),collapse=";"),"")
    stopifnot(identical(sem_pip(old$fit)[ord],unname(b$pip)),identical(old$snps[ord],ff_snp_id(target)),
              identical(old$cs$cs,b$cs_summary$cs),identical(old$cs$purity,b$cs_summary$purity),
              identical(old$cs$lead_tied,b$cs_summary$lead_tied),identical(old$cs$component,b$sets$cs_index),
              identical(old$cs$lead_snp,ff_snp_id(b$cs_summary$lead)),
              identical(unname(old$cs$members),unname(members)))
  }

  zero <- e18_slider_pair(ss$Blood,snps,6L,ids)
  # A fitted region with only low-purity sets still contributes all PIPs.
  low <- f
  low$sets$purity$min.abs.corr <- .5
  low <- e18_slider_pair(e18_slider_reduce(low,snps,ids,"ok"),snps,6L)
  stopifnot(zero$status=="ok",zero$sample_check=="ids_match",!length(zero$sets$cs),
            nrow(zero$alpha)==0L,nrow(zero$cs_summary)==0L,identical(unname(zero$pip),f$pip),
            identical(low$pip,zero$pip),nrow(low$cs_summary)==0L,
            e18_slider_pair(ss$Liver,target,6L)$status=="too_few_samples",
            e18_slider_pair(ss$Other,target,6L)$status=="missing_tissue",
            e18_slider_pair(ss$Brain,target,7L)$status=="sample_mismatch",
            e18_slider_pair(ss$Brain,target,6L,rev(ids))$status=="sample_mismatch",
            e18_slider_pair(ss$Brain,sub("_A_C_","_C_A_",target),6L)$status=="snp_mismatch",
            fails(e18_slider_pair(ss$Brain,c(snps[3],target[-2]),6L)),
            fails(e18_slider_names("chr1_123_A_C_b38_G")))
  wrong <- ctx
  wrong$priors[[method]] <- ctx$priors[[if(current) "unimodal" else "npmle"]]
  stopifnot(fails(e18_slider_gene(wrong,"GENE",method)))
  if (!current) {
    copy <- proof
    copy$reused_from <- NULL
    saveRDS(copy,rec)
    stopifnot(identical(ss,e18_slider_gene(ctx,"GENE",method)))
  }
  for (field in c("size","source","status","id","reused_from")) {
    bad <- proof
    if (field=="size") bad$size <- bad$size+1
    if (field=="source") bad$audit$source_run_id <- "unverified"
    if (field=="status") bad$audit$status[3] <- "ok"
    if (field=="id") bad$run_id <- "stale"
    if (field=="reused_from") bad$reused_from <- list(run_id="unrelated")
    saveRDS(bad,rec)
    stopifnot(fails(e18_slider_gene(ctx,"GENE",method)))
  }
}
message("Both Slider reader fixtures passed. Archived sem_* and ff_* comparisons ",
        if (compare) "passed." else "skipped (frozen scripts unavailable).")

# Optional larger check from the project root. This uses only the existing
# agreement tables, including sets outside the final paired comparison.
if ("--ids" %in% commandArgs(trailingOnly=TRUE)) {
  stopifnot(compare,requireNamespace("data.table",quietly=TRUE))
  keys <- function(x) paste(x$gene,x$tissue,sep="\r")
  files <- file.path("slider_fit_npmle_unimod/summaries",names(pr),"vs_susie1.0")
  d <- do.call(rbind,lapply(files,function(path) {
    pairs <- data.table::fread(file.path(path,"agreement_high_purity_counts_by_gene_tissue.csv"),
                                select=c("gene","tissue"),data.table=FALSE)
    x <- data.table::fread(file.path(path,"agreement_cs.csv"),data.table=FALSE,
                           select=c("gene","tissue","lead_snp","members","purity"))
    x$included <- x$purity>.5 & keys(x) %in% keys(pairs)
    x
  }))
  check_ids <- function(x,expected) {
    ids <- unique(c(x$lead_snp,unlist(strsplit(x$members,";",fixed=TRUE),use.names=FALSE)))
    stopifnot(length(ids)==expected,identical(e18_slider_names(ids),ff_snp_id(ids)))
    message(length(ids)," unique identifiers agree with archived ff_snp_id().")
  }
  check_ids(d[d$included,],322555L)
  check_ids(d,3570812L)
}
