# Pinned verified studies
sub_home <- "slider_fit_npmle_unimod/summaries"
sub_priors <- c("npmle","unimodal")
sub_archive <- file.path(sub_home,"followup/both/94cfcce881b98d68571164dbf11a29c1")
sub_run <- file.path(sub_home,"followup/enrichment/8f79c76c10da0bff72ac3bb867abdb24")
sub_key <- Sys.getenv("MIX18_KEY","775a3f3063e2bd32a134ce74390bf8ff")
stopifnot(grepl("^[a-f0-9]{32}$",sub_key))
sub_parent <- file.path("enrichment/comparison/mix18_segdup",sub_key)
sub_tab <- file.path(sub_parent,"tables")
sub_summary <- file.path("summary/susie_mix/iteration_018_snp",sub_key)
sub_mix <- file.path(sub_summary,"tables")
sub_agreement <- setNames(file.path(sub_home,sub_priors,"vs_susie1.0","agreement_cs.csv"),sub_priors)
sub_delta <- setNames(file.path(sub_home,sub_priors,"delta_summary.rds"),sub_priors)
sub_scopes <- c("all_reported","purity_gt_0.5")
sub_static <- function() {
  c(sub_agreement,sub_delta,member_files(),
    file.path(sub_run,sub_scopes,"enrichment_signals.csv"),
    file.path(sub_run,"annotations.csv"),
    file.path(sub_archive,c("gwas.csv","inputs.csv","settings.csv","all_reported/regions.csv")),
    file.path(sub_archive,sub_scopes,"coloc_changes.csv"),
    file.path("results_em/iteration_018",c("manifest.csv","priors.csv")),
    "slider_fit_npmle_unimod/current/manifest.rds","slider_fit_npmle_unimod/current/SCAN_COMPLETE.rds")
}
sub_paths <- function() c(file.path(sub_parent,"review.zip"),
  file.path(sub_tab,c("cs_mask.csv","mpra_background.csv","sources.txt","input_hashes.csv",
                      "cs_counts.csv","all/cs_scores.csv","no_segdup/cs_scores.csv")),
  file.path(sub_mix,c("regions.csv","mix_cs.csv","members.csv")))
sub_require <- function(paths) {
  bad <- which(!file.exists(paths) | file.size(paths)<=0)
  if (length(bad)) stop("Missing or empty input: ",paths[bad[1]])
}
sub_deltas <- function() {
  fields <- c("gene","tissue","cs","component","n_snps","purity","lead_snp","cs_delta_mean",
              "cs_lfsr","cs_p_dominant_like","cs_p_recessive_like","lead_lfsr","lead_pip")
  rbindlist(lapply(sub_priors,function(m) {
    x <- readRDS(sub_delta[[m]])$results
    stopifnot(is.data.frame(x),nrow(x)>0,all(fields %in% names(x)))
    if ("method" %in% names(x)) stopifnot(all(x$method==m))
    z <- as.data.table(x)[is.finite(purity) & purity>.5,..fields]
    stopifnot(!anyDuplicated(z,by=c("gene","tissue","cs")),
              all(is.finite(z$cs_lfsr)),any(z$cs_lfsr>=.10),any(z$cs_lfsr<.05))
    z[,method:=m]
  }))
}
sub_preflight <- function() {
  sub_require(sub_static())
  for (p in c(sub_run,sub_archive))
    stopifnot(identical(trimws(readLines(file.path(dirname(p),"latest_verified.txt"),warn=FALSE)),p))
  bed <- mix18_bed_spec()
  mp <- e18_mpra_spec(sub_run)
  g <- mx_gwas(sub_archive)
  print(g[,.(files=.N),by=trait])
  print(sub_deltas()[,.(high_purity=.N,called_05=sum(cs_lfsr<.05)),by=method])
  message("GWAS files are checked against recorded hashes as used.")
  if (all(file.exists(sub_paths()))) message("Four-model tables found. Ready for start.")
  else message("Waiting for the four-model enrichment report under ",sub_parent,
               ". Use start with its Slurm report job ID, or wait until it finishes.")
}

# Recover masked backgrounds for SNP-only sensitivity even in rejected sets.
sub_sets <- function() {
  z <- cs_read_sets(sub_tab)
  stopifnot(setequal(unique(z$model),e18_models))
  stamp <- readLines(file.path(sub_tab,"sources.txt"),warn=FALSE)
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(stamp,tmp)
  stopifnot(unname(tools::md5sum(tmp))==sub_key)
  man <- fread("results_em/iteration_018/manifest.csv")
  chunks <- sort(unique(man$chunk))
  stopifnot(nrow(man)==18468L,length(chunks)==298L)
  bg <- paste0("bg_clean_",sd_tracks)
  seen <- logical(nrow(z))
  for (k in chunks) {
    a <- readRDS(file.path(sub_summary,"chunks",sprintf("chunk_%03d.rds",k)))
    stopifnot(identical(unname(a$stamp),stamp),identical(as.character(a$genes),man[chunk==k,gene]))
    r <- as.data.table(a$tables$sd_sets)
    if (!nrow(r)) next
    i <- z[r,on=.(gene,tissue,model,cs),which=TRUE]
    stopifnot(!anyNA(i),!anyDuplicated(i),!any(seen[i]),all(z$n_dup[i]==r$n_dup),
              all(z$n_snps[i]==r$n_snps),all(z$lead[i]==r$lead))
    seen[i] <- TRUE
    for (b in bg) {
      old <- z[[b]][i]
      stopifnot(all(is.na(old) | abs(old-r[[b]])<1e-8))
      set(z,i,b,r[[b]])
    }
  }
  stopifnot(all(seen))
  for (b in bg) stopifnot(all(is.finite(z[[b]][z$clean>0])))
  z
}
sub_coloc_plan <- function(out) {
  g <- mx_gwas(sub_archive)
  a <- fread(file.path(sub_archive,"all_reported","regions.csv"),
             select=c("gene","tissue","method","status","n_additive","locus","n_common_snps","n_samples_additive"))
  a <- a[method=="npmle" & status=="comparable" & gene %chin% g$gene]
  ctx <- e18_slider_context()
  a[,chromosome:=ctx$genes$chromosome[match(gene,ctx$genes$gene)]]
  z <- fread(file.path(sub_mix,"regions.csv"),select=c("gene","tissue","n_ind","n_snps","n_mix_before_purity","n_mix"))
  r <- merge(a,z,by=c("gene","tissue"),all.x=TRUE)
  stopifnot(nrow(r)==nrow(a),!anyDuplicated(r,by=c("gene","tissue")),!anyNA(r$chromosome))
  r[,selection:=fcase(is.na(n_ind),"no_mix",
     n_ind!=n_samples_additive | n_snps!=n_common_snps,"mismatch",
     n_additive==0 & n_mix_before_purity==0,"no_sets",default="compare")]
  fwrite(r[,.(regions=.N,genes=uniqueN(gene)),by=.(tissue,selection)],
         file.path(out,"coloc_eligibility.csv"))
  r <- r[selection=="compare"]
  mix <- fread(file.path(sub_mix,"mix_cs.csv"),na.strings=c("","NA"))
  mix <- merge(mix,r[,.(gene,tissue)],by=c("gene","tissue"))
  stopifnot(nrow(r)>0L,nrow(mix)==sum(r$n_mix_before_purity),all(mix$purity[mix$retained]>.5),
            sum(mix$retained)==sum(r$n_mix),!anyDuplicated(mix,by=c("gene","tissue","cs")))
  ids <- sort(unique(r$gene))
  fwrite(g[,.(gene,trait,in_analysis=gene %chin% ids)],file.path(out,"gwas_coverage.csv"))
  cfg <- as.list(read.csv(file.path(sub_archive,"settings.csv"))[1,,drop=FALSE])
  stopifnot(isTRUE(all.equal(fc_settings(cfg),fc_settings(list()))))
  list(gwas=g[gene %chin% ids],regions=r,mix=mix,settings=cfg,ids=ids)
}
