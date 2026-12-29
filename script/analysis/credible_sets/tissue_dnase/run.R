#!/usr/bin/env Rscript
# Run from susie_mix via the launcher. No model fitting or writes to scan trees.
args <- commandArgs(TRUE)
root <- "tissue_dnase"
for (f in c("slider_reader.R","inputs.R","estimates.R","scores.R","dnase_switches.R","report.R"))
  source(file.path(root,f))
data.table::setDTthreads(1L)
save_new <- function(x,path,compress=TRUE) {
  tmp <- tempfile(tmpdir=dirname(path))
  saveRDS(x,tmp,compress=compress)
  stopifnot(!file.exists(path),file.rename(tmp,path))
}

run_stage <- function(args) {
  stage <- args[1]
  out <- args[2]
  stopifnot(stage %in% c("pilot","worker","report"),dir.exists(out))
  p <- read_pairs(root)
  bundle <- unname(tools::md5sum(file.path(root,"SHA256SUMS")))
  basis <- readLines(file.path(out,"basis.txt"))
  stopifnot(length(basis)==1,basis %in% c("fitted","global"),!is.na(bundle))
  ctx <- td_context(cohort=(basis=="global"))
  files <- tools::md5sum(c(ctx$sources,file.path("output/slider_followup_inputs/ucsc_hg38",
                    c("genomicSuperDups.bed","wgEncodeRegDnaseClustered.bed"))))
  cache <- file.path(out,"checkpoints")
  design <- file.path(out,"plan.rds")
  atlas <- file.path(out,"tracks.rds")
  genes <- sort(unique(p$gene),method="radix")
  if(stage=="pilot") {
    workers <- as.integer(args[3])
    stopifnot(workers>0L,workers<=length(genes),args[4]==basis,
              all(p$gene %in% ctx$genes$gene),all(p$tissue %in% ctx$tissues),
              all(file.exists(file.path(ctx$results,paste0(genes,".rds")))),
              !file.exists(design),dir.create(cache))
    tss <- vapply(seq_len(nrow(p)),function(i)td_tss(p[i,]),numeric(1))
    stopifnot(sum(is.na(tss))==4L)
    tracks <- read_peaks(root)
    save_new(tracks,atlas,FALSE)
    plan <- list(bundle=bundle,files=files,run_id=ctx$run_id,workers=workers,
      basis=basis,genes=genes,tracks=unname(tools::md5sum(atlas)))
    save_new(plan,design)
    pilot <- unique(c("CYP4F11",p$gene[which(p$clean & p$cs_lfsr<.05)[1]],
                      p$gene[which(!p$clean)[1]],p$gene[which(is.na(tss))[1]],
                      p$gene[which(!p$tissue %in% names(tracks))[1]]))
    tasks <- match(pilot,genes)
    stopifnot(!anyNA(tasks))
  } else {
    plan <- readRDS(design)
    stopifnot(identical(plan$genes,genes),identical(plan$bundle,bundle),
              identical(plan$files,files),identical(plan$run_id,ctx$run_id),
              identical(plan$basis,basis),identical(plan$tracks,unname(tools::md5sum(atlas))))
    tracks <- readRDS(atlas)
    if(stage=="worker") {
      j <- as.integer(args[3])
      stopifnot(j>=1L,j<=plan$workers)
      tasks <- seq.int(j,length(genes),by=plan$workers)
    } else tasks <- seq_along(genes)
  }
  signature <- unname(tools::md5sum(design))
  collect <- list()
  for(i in tasks) {
    rows <- p[p$gene==genes[i],,drop=FALSE]
    path <- file.path(cache,sprintf("%04d.rds",i))
    message(stage," ",i," / ",length(genes),"  ",genes[i],"  ",nrow(rows)," pairs")
    if(!file.exists(path)) {
      if(stage=="report") stop("Missing checkpoint ",path)
      x <- td_gene(ctx,rows)
      v <- td_bind(lapply(seq_along(x),function(j) score_window(x[[j]],rows[j,],tracks)))
      rm(x)
      td_validate(v,rows,tracks)
      save_new(list(signature=signature,gene=genes[i],ids=rows$id,v=v),path)
    }
    cp <- readRDS(path)
    stopifnot(identical(cp$signature,signature),identical(cp$gene,genes[i]),
              identical(cp$ids,rows$id),setequal(cp$v$id,rows$id))
    if(stage=="report") collect[[i]] <- cp$v
  }
  if(stage=="report") td_report(td_bind(collect),p,tracks,root,out,plan)
  message("Completed ",stage," with ",length(tasks)," genes, MAF basis ",basis)
}
if(sys.nframe()==0L) run_stage(args)
