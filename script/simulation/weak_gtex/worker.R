wg_bind <- function(rows) {
  if (!length(rows)) return(NULL)
  z <- do.call(rbind,unname(rows))
  rownames(z) <- NULL
  z
}
wg_save <- function(object,dest) {
  tmp <- tempfile(tmpdir=dirname(dest))
  on.exit(if(file.exists(tmp)) unlink(tmp))
  saveRDS(object,tmp)
  if(file.exists(dest) || !file.rename(tmp,dest)) stop("Checkpoint collision at ",dest)
}
wg_paths <- function(plan,out) file.path(out,sprintf("rep_%04d/complete.rds",plan$loci$rep_id))
wg_clock <- function() unname(proc.time()[3L])

wg_plan <- function(mode,folder,scale_mode) {
  versions <- wg_load_models(bundle=folder,setup=TRUE)
  profile <- wg_scan_profile()
  src <- wg_genotype_source(gene_file=gene_file)
  src$loci <- src$loci[src$loci$gene %in% profile$genes$gene,,drop=FALSE]
  stopifnot(nrow(src$loci)>1000L)
  loc <- wg_loci_with_settings(src,profile)
  take <- if(mode=="pilot") wg_pilot_ids(loc) else seq_len(nrow(loc))
  plan <- list(mode=mode,scale=scale_mode,loci=loc[take,,drop=FALSE],
    full_loci=loc,source=src,priors=profile$priors,settings=profile$settings,
    design=wg_design(mode=="pilot"),versions=versions,libraries=.libPaths(),
    r_version=as.character(getRversion()),proof=tools::md5sum(profile$files),
    scripts=wg_hashes(folder))
  count <- nrow(plan$design)*nrow(plan$loci)
  message(length(take)," replicates, ",nrow(plan$design)," phenotypes each, ",
          count," datasets, ",3L*count," planned fits. Scale ",scale_mode,".")
  print(table(plan$loci$fit_max_iter,plan$loci$fit_tol))
  plan
}

wg_checkpoint <- function(plan,i,loc,groups,draw) {
  d <- plan$design[i,]
  g <- groups[[as.character(d$n)]]
  start <- wg_clock()
  message("Replicate ",loc$rep_id,", cell ",d$cell,", n ",d$n,", k ",d$k,
    ", PVE ",d$pve,", delta magnitude ",d$scenario)
  z <- wg_phenotype(g$X,draw,d,plan$scale)
  timing <- data.frame(rep_id=loc$rep_id,cell=d$cell,elapsed=0,
    status=if(is.null(z)) "zero_signal_variance" else "ok")
  if(is.null(z)) return(list(timing=timing))
  controls <- wg_fit_settings(loc$fit_max_iter,loc$fit_tol)
  fits <- wg_fit(g$X,z$y,plan$priors[loc$tissue,],controls)
  score <- wg_score(fits,g$X,z$truth)
  score$rep_id <- loc$rep_id
  score$cell <- d$cell
  score$iterations <- vapply(fits,function(f) length(f$elbo),integer(1))[score$method]
  timing$elapsed <- wg_clock()-start
  list(timing=timing,score=score)
}

wg_worker <- function(plan,id,out,reader=wg_load_genotypes) {
  loc <- plan$loci[plan$loci$rep_id==id,,drop=FALSE]
  stopifnot(nrow(loc)==1L)
  dest <- file.path(out,sprintf("rep_%04d",id))
  dir.create(dest,showWarnings=FALSE)
  done <- file.path(dest,"complete.rds")
  if(file.exists(done)) return(invisible(NULL))
  t0 <- wg_clock()
  groups <- reader(plan$source,loc)
  load_time <- wg_clock()-t0
  draw <- wg_draw(groups,id)
  truth <- wg_truth(groups,draw)
  qc <- wg_bind(lapply(groups,function(g) g$qc))
  # A time limit can cost at most three unfinished cells on a restart.
  blocks <- split(seq_len(nrow(plan$design)),ceiling(seq_len(nrow(plan$design))/3))
  cells <- list()
  for(b in seq_along(blocks)) {
    destfile <- file.path(dest,sprintf("block_%02d.rds",b))
    if(!file.exists(destfile)) {
      rows <- lapply(blocks[[b]],function(i) wg_checkpoint(plan,i,loc,groups,draw))
      wg_save(list(id=id,truth=truth,qc=qc,rows=rows),destfile)
    }
    x <- readRDS(destfile)
    stopifnot(x$id==id,identical(x$truth,truth),identical(x$qc,qc))
    cells <- c(cells,x$rows)
  }
  time <- wg_bind(lapply(cells,"[[","timing"))
  stopifnot(identical(time$cell,plan$design$cell),all(time$rep_id==id))
  rows <- wg_bind(lapply(cells,"[[","score"))
  stopifnot(nrow(rows)==30L*sum(time$status=="ok"))
  wg_save(list(rep_id=id,score=rows,timing=time,qc=data.frame(rep_id=id,qc),
               truth=data.frame(rep_id=id,truth),load_time=load_time),done)
  message("Finished replicate ",id," in ",round(wg_clock()-t0,1)," seconds")
}
