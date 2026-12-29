#!/usr/bin/env Rscript
# Run at the project root from the packaged analysis directory.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
Sys.umask("0077")
engine <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
for (s in c("run_iteration18.R","analysis.R","summaries.R")) source(file.path(engine,s))
masked <- file.exists(file.path(engine,"segdup.R"))
extensions <- c("slider_reader.R","mpra.R","segdup.R","segdup_report.R")
if (masked) for (s in extensions) source(file.path(engine,s))
args <- commandArgs(TRUE)
action <- args[1]
if (!action %in% c("preflight","pilot","run","combine")) stop("Use preflight, pilot, run worker workers, combine.")
spec <- mix18_bed_spec()
run <- trimws(readLines(spec$sources[1],warn=FALSE))
stopifnot(basename(run)==e18_key)
context <- em_analysis_context(".",18L)
manifest <- context$manifest
chunks <- sort(unique(manifest$chunk))
stopifnot(nrow(manifest)==18468L,length(chunks)==298L)
small <- c(file.path(engine,c("analysis.R","summaries.R","run.R","run_iteration18.R","phenotype.R")),
   "script/generate_summary/susie_mix/mix_snp.R","script/generate_summary/susie_mix/mix_tracks.R",
   "script/analysis/generate_summary_results.R","script/analysis/em_analysis_utils.R",
   "script/scan_tissue_attempt/em_utils.R","script/scan_tissue_attempt/get_gene_annotations.R",
   file.path(context$iteration_dir,c("manifest.csv","priors.csv")),spec$sources,
   file.path(run,"all_reported",c("summary.rds","pip_enrichment.csv")),
   file.path(run,"purity_gt_0.5","summary.rds"))
if (masked) {
  slider <- e18_slider_context()
  assays <- e18_mpra_spec(run)
  small <- unique(c(small,file.path(engine,extensions),slider$sources,assays$sources))
  support <- e18_support(run)
  data.table::setkey(support,gene)
  stopifnot(all(support$gene %in% slider$genes$gene),all(support$tissue %in% slider$tissues),
            all(support$locus==slider$genes$locus[match(support$gene,slider$genes$gene)]))
}
signature <- tools::md5sum(small)
stopifnot(!anyNA(signature))
large <- c(file.path(run,"all_reported","regions.csv"),
           file.path(run,"purity_gt_0.5","enrichment_signals.csv"),
           list.files(file.path(run,"all_reported","blocks"),"^b[0-9]+[.]rds$",full.names=TRUE))
stopifnot(length(large)==774L,all(file.size(large)>0))
stamp <- c(unname(signature),paste(large,file.size(large),as.numeric(file.mtime(large))))
f <- tempfile()
writeLines(stamp,f)
key <- unname(tools::md5sum(f))
result <- file.path("enrichment","comparison",if(masked) "mix18_segdup" else "mix18",key)
summary_dir <- file.path("summary","susie_mix","iteration_018_snp",key)
path <- function(i) file.path(summary_dir,"chunks",sprintf("chunk_%03d.rds",i))
genes <- function(i) manifest$gene[manifest$chunk==i]
datadir <- Sys.getenv("GTEX_DATA_DIR","/project2/mstephens/gtex")
message("Inputs checked. ",nrow(manifest)," genes, ",length(chunks)," chunks, ",length(spec$files)," annotation files.")
message("Results under ",result)
if (action!="combine") {
  stopifnot(requireNamespace("matrixStats",quietly=TRUE))
  expected <- file.path(datadir,c("GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz",
    "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz",
    "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz",
    "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz",
    "plink2",paste0("GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.",c("bed","bim","fam"))))
  if (!all(file.exists(expected))) stop("Missing GTEx inputs: ",paste(expected[!file.exists(expected)],collapse=", "))
  if(file.access(file.path(datadir,"plink2"),1)!=0) stop("plink2 is not executable.")
}
if (action=="preflight") {
  stopifnot(all(file.exists(file.path("results",paste0(manifest$gene,".rds")))))
  if (masked) {
    invisible(e18_mpra_reader(assays))
    ids <- sprintf("gene_%06d.rds",slider$genes$index[slider$genes$gene %in% support$gene])
    for (m in c("npmle","unimodal")) for (rel in c("receipts","iteration_001/results")) {
      home <- file.path(slider$home,m,rel)
      miss <- setdiff(ids,list.files(home))
      if(length(miss)) stop("Missing ",length(miss)," inputs under ",home," including ",miss[1])
    }
    message("Verified Slider manifests and indexed inputs. Duplicate exclusion enabled.")
  }
  message("Preflight passed. No jobs submitted.")
  quit(status=0)
}
if (action=="combine") {
  missing <- chunks[!file.exists(path(chunks))]
  if(length(missing)) stop("Incomplete chunks: ",paste(missing,collapse=", "))
  rows <- mix18_bind(lapply(chunks,function(i) {
    a <- readRDS(path(i))
    stopifnot(identical(a$stamp,stamp),identical(a$genes,genes(i)))
    a$tables
  }))
  mix18_export(if(masked) sd_base(rows) else rows,file.path(summary_dir,"tables"))
  tab <- file.path(result,"tables")
  if (masked) sd_report(run,support,rows,tab) else e18_compare(run,e18_support(run),rows,tab)
  fwrite(data.frame(path=names(signature),md5=unname(signature)),file.path(tab,"input_hashes.csv"))
  writeLines(stamp,file.path(tab,"sources.txt"))
  capture.output(sessionInfo(),file=file.path(tab,"sessionInfo.txt"))
  file.copy(file.path(engine,"README.md"),file.path(tab,"README.md"),overwrite=TRUE)
  files <- list.files(tab,full.names=TRUE)
  files <- files[!dir.exists(files)]
  report <- file.path(result,"review.zip")
  py <- 'import os,sys,zipfile; z=zipfile.ZipFile(sys.argv[1],"w",zipfile.ZIP_DEFLATED); [z.write(p,os.path.relpath(p,sys.argv[2])) for p in sys.argv[3:]]; z.close()'
  files <- c(files,file.path(tab,"mix_vs_additive",c("purity_counts.csv","totals.csv")))
  if (masked) files <- c(files,list.files(file.path(tab,c("all","no_segdup")),full.names=TRUE))
  stopifnot(system2("python3",shQuote(c("-c",py,report,tab,files)))==0L)
  message("Transfer ",report)
  quit(status=0)
}
if (action=="run") {
  worker <- as.integer(args[2])
  n <- as.integer(args[3])
  stopifnot(worker>=1,worker<=n,n<=length(chunks))
  chunks <- chunks[(seq_along(chunks)-1L)%%n==worker-1L]
  chunks <- chunks[!file.exists(path(chunks))]
  if (!length(chunks)) quit(status=0)
}
inputs <- mix18_inputs(datadir)
# Original baseline already validated by em_join_gene. Avoid its second read.
source(file.path(engine,"phenotype.R"))
ann <- mix18_bed_reader(spec)
process <- function(gene) mix18_gene(gene,inputs,context,datadir,ann,score=e18_score)
if (masked) {
  mpra <- e18_mpra_reader(assays)
  process <- function(gene) sd_gene(gene,inputs,context,datadir,ann,slider,support,mpra)
}
if (action=="pilot") {
  if (!masked) support <- e18_support(run)
  for (g in head(manifest$gene[manifest$gene %in% support$gene],50L)) {
    z <- process(g)
    if (NROW(z$regions) && sum(z$regions$n_mix)>0) {
      stopifnot(masked || NROW(z$component_scores)>0,
                sum(z$pip_bins$tested)==6*sum(z$regions$n_snps))
      if (masked) {
        if (!NROW(z$sd_sets) || !any(z$sd_sets$model=="mix") || !any(z$sd_sets$n_dup==0) ||
            !any(z$sd_regions$clean<z$sd_regions$tested)) next
        stopifnot(sum(z$sd_bins$tested)==4*sum(z$sd_regions$tested),
                  sum(z$sd_bins$clean)==4*sum(z$sd_regions$clean))
        sd_report(run,support[.(g)],z,file.path(summary_dir,"pilot_mask"),check_archive=FALSE)
      }
      mix18_export(if(masked) sd_base(z) else z,file.path(summary_dir,"pilot"))
      message("Pilot passed for ",g,". Ready for the array.")
      quit(status=0)
    }
  }
  stop("No retained MIX set in the first fifty paired genes.")
}
dir.create(dirname(path(1)),recursive=TRUE,showWarnings=FALSE)
for (i in chunks) {
  message("Processing chunk ",i)
  tables <- mix18_bind(lapply(genes(i),process))
  tmp <- tempfile(tmpdir=dirname(path(i)))
  saveRDS(list(stamp=stamp,genes=genes(i),tables=tables),tmp)
  stopifnot(!file.exists(path(i)),file.rename(tmp,path(i)))
}
message("Finished worker ",worker)
