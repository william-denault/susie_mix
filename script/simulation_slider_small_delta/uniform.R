# Uniform-prior rerun. Shared functions live in design.R and fit_models.R.
sd_uniform_prior <- function() {
  matrix(1/17, nrow=1L, ncol=17L, dimnames=list("uniform",sprintf("w_%02d",1:17)))
}

# If the first run is present, validate the design before submitting any jobs.
# The old tissue label must never determine the new fitting prior.
sd_uniform_reference <- function(plan, root=Sys.getenv("SD_PREVIOUS",
    "output/slider_small_delta/previous_full")) {
  if (!nzchar(root) || (!dir.exists(root) && !nzchar(Sys.getenv("SD_PREVIOUS")))) {
    message("No earlier run selected. Using the original seeded GTEx design without a paired audit.")
    return(NULL)
  }
  files <- file.path(root,c("plan.rds","summary/replicates.rds","summary/loci_qc.csv"))
  if (!all(file.exists(files)))
    stop("Incomplete earlier run. Check SD_PREVIOUS or set SD_PREVIOUS='' to run independently. Missing: ",
         paste(files[!file.exists(files)],collapse=", "))
  old <- readRDS(files[1])
  ref <- readRDS(files[2])$effects
  qc <- read.csv(files[3],stringsAsFactors=FALSE)
  s <- plan$settings
  settings <- c("seed","n","min_obs","K","pve","mixed","mix","L","max_iter","tol",
                "standardize","estimate_prior_method")
  ids <- plan$loci$rep_id
  keep <- setdiff(names(plan$loci),"prior_tissue")
  stopifnot(old$settings$profile=="previous",old$settings$mode=="full",
            identical(old$settings[settings],s[settings]),
            identical(old$settings$magnitudes,s$mix_magnitudes),
            identical(old$versions,plan$versions),
            identical(old$design,sd_design(sd_settings("full","uniform"))[seq_len(nrow(old$design)),]),
            identical(old$loci[ids,keep],plan$loci[,keep]),
            identical(qc$rep_id,old$loci$rep_id))
  # The newly unzipped gene list has a new path and mtime. The 400 locus
  # coordinates above must still agree. Check genotype and PLINK inputs.
  input <- function(x) {
    f <- x$source$files
    i <- grepl("[.](bed|bim|fam)$", f$path) | f$path==x$source$plink
    data.frame(file=basename(f$path[i]),bytes=f$bytes[i],mtime=f$mtime[i])
  }
  if (!identical(input(old),input(plan)))
    stop("GTEx or PLINK file metadata changed. Check the data source before comparing runs.")
  # K=4 contains every sampled causal variant. The full draw is reused at every PVE.
  ref <- subset(ref, method=="additive" & pve==.10 & k==4 & scenario=="mixed" & rep_id %in% ids)
  ref <- ref[order(ref$rep_id,ref$causal),c("rep_id","causal","delta","beta_sign","maf")]
  stopifnot(identical(ref$rep_id,rep(ids,each=4)), identical(ref$causal,rep(1:4,length(ids))))
  message("Paired reference checked for ",length(ids)," loci. Workers also check genotype QC, ",
          "causal MAFs and effect signs before fitting.")
  list(file=normalizePath(files[2],winslash="/"), md5=unname(tools::md5sum(files[2])),
       qc=qc[ids,], truth=ref)
}

sd_validate_draw <- function(reference,id,g,draw) {
  a <- reference$truth[reference$truth$rep_id==id,]
  q <- reference$qc[id,]
  frequency <- colMeans(g$X[,draw$snps,drop=FALSE])/2
  stopifnot(nrow(a)==4L,q$rep_id==id,
            all(vapply(names(g$qc),function(nm) isTRUE(g$qc[[nm]]==q[[nm]]),TRUE)),
            all(a$beta_sign==draw$b),all(a$delta==draw$signs*draw$mix),
            all(abs(a$maf-pmin(frequency,1-frequency))<1e-12))
  invisible(TRUE)
}

# A paired comparison on the original 92 cells only. Preserve the original
# replicate-pair blocks in both runs. The two unchanged methods are controls.
sd_uniform_comparison <- function(perf,effects,ref,output) {
  if (!identical(unname(tools::md5sum(ref$file)),ref$md5))
    stop("Earlier reference results changed since preflight.")
  old <- readRDS(ref$file)
  same <- function(new,previous,cols) {
    a <- new[new$cell %in% previous$cell,]
    stopifnot(identical(a[cols] |> lapply(unname), previous[cols] |> lapply(unname)))
    a
  }
  ids <- c("rep_id","cell","k","pve","scenario","method","block")
  a <- same(perf,old$performance,ids)
  b <- old$performance
  e <- same(effects,old$effects,c(ids,"causal","delta","beta_sign","maf"))
  stopifnot(all(a$n_truth==b$n_truth))
  rows <- lapply(split(seq_len(nrow(a)), interaction(a$method,a$scenario,drop=TRUE)),function(i) {
    method <- a$method[i[1]]
    metric <- function(name,num,den) {
      current <- sd_ratio(a[[num]][i],a[[den]][i],a$block[i])
      prior <- sd_ratio(b[[num]][i],b[[den]][i],b$block[i])
      diff <- 100*sd_interval(current,prior)
      data.frame(scenario=a$scenario[i[1]], method, metric=name,
                 earlier_pct=100*prior$value, uniform_run_pct=100*current$value,
                 difference_pp=diff[1], lo_pp=diff[3], hi_pp=diff[4],row.names=NULL)
    }
    rbind(metric("power","recovered","n_truth"),metric("coverage","covered","n_cs"))
  })
  write.csv(sd_bind(rows),file.path(output,"paired_vs_previous.csv"),row.names=FALSE)
  controls <- lapply(c("additive","mix"),function(m) {
    i <- a$method==m
    j <- e$method==m
    data.frame(method=m, data_sets=sum(i),
               altered_cs_counts=sum(a$n_cs[i]!=b$n_cs[i]),
               altered_covered_counts=sum(a$covered[i]!=b$covered[i]),
               altered_snp_recoveries=sum(e$recovered[j]!=old$effects$recovered[j]),
               max_abs_causal_pip_change=max(abs(e$pip[j]-old$effects$pip[j])))
  })
  controls <- sd_bind(controls)
  write.csv(controls,file.path(output,"control_checks.csv"),row.names=FALSE)
  print(controls,row.names=FALSE)
  if (any(controls$altered_snp_recoveries>0 | controls$altered_cs_counts>0 |
          controls$altered_covered_counts>0 | controls$max_abs_causal_pip_change>1e-6))
    warning("Review control_checks.csv before interpreting changes between runs.")
}

sd_uniform_report <- function(folder,output,plan,perf,effects) {
  if (!is.null(plan$reference)) sd_uniform_comparison(perf,effects,plan$reference,output)
  source_dir <- if (file.exists(file.path(folder,"15_small_delta.R"))) folder else
    file.path("script","figure_manuscript")
  source(file.path(source_dir,"15_small_delta.R"),local=TRUE)
  source(file.path(source_dir,"16_small_delta_by_pve.R"),local=TRUE)
  plots <- file.path(output,"figures")
  small_delta_figures(output,plots,folder)
  small_delta_by_pve(output,plots,folder)
  small_delta_by_pve(output,plots,folder,by_sign=TRUE)
  small_delta_by_pve(output,plots,folder,causal_count=1)
}
