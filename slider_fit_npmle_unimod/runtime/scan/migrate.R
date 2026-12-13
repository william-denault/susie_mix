# Run only through recovery.py, which holds the old scheduler locks and checks Slurm.
ns_repair_native_receipt <- function(s,m,method,index) {
  path<-ns_fit_path(s,method,index)
  if(!file.exists(path))return("missing")
  z<-readRDS(path)
  stopifnot(identical(z$run_id,m$run_id),identical(z$method,method),z$index==index,
    identical(z$gene,m$genes$gene[match(index,m$genes$index)]),
    identical(z$settings,m$settings),identical(z$fit_policy,"fixed_bootstrap_mean_cold_start"),
    identical(z$input_md5,ns_md5(file.path(m$cache,"inputs/genes",sprintf("gene_%06d.rds",index)))),
    identical(z$prior_md5,ns_md5(file.path(s$output_root,method,"priors.csv"))))
  if(!isTRUE(z$complete))return("partial")
  stopifnot(!anyDuplicated(names(z$tissues)),setequal(names(z$tissues),m$tissues))
  allowed<-c("too_few_samples","zero_phenotype_variance","no_snps_after_global_qc",
    "no_snps_after_tissue_qc","expression_missing","annotation_missing","ambiguous_recovery_annotation")
  for(tissue in m$tissues) {
    v<-z$tissues[[tissue]];f<-v$fit_slide_prior
    if(v$status%in%c("ok","iteration_cap")) {
      stopifnot(!is.null(f),identical(isTRUE(f$converged),v$status=="ok"),
        length(f$niter)==1L,is.finite(f$niter),f$niter>=1,f$niter<=z$settings$max_iter,
        length(v$sample_ids)==v$n,!anyDuplicated(v$sample_ids),length(v$snps)==v$n_snps,!anyDuplicated(v$snps))
      ns_validate_fit(f,spe_prior(m$priors[[method]],tissue),v$snps)
    } else stopifnot(v$status%in%allowed,is.null(f))
  }
  fi<-file.info(path)
  ns_save(list(run_id=m$run_id,index=as.integer(index),gene=z$gene,method=method,complete=TRUE,
    md5=ns_md5(path),size=unname(fi$size),mtime=unname(as.numeric(fi$mtime)),
    audit=ns_gene_audit(z,m),recovered_receipt=TRUE),ns_receipt_path(s,method,index))
  "receipt_repaired"
}

ns_tree_inventory <- function(root,entries) {
  files<-unlist(lapply(entries,function(entry) {
    path<-file.path(root,entry)
    if(dir.exists(path))list.files(path,recursive=TRUE,full.names=TRUE,all.files=TRUE,no..=TRUE) else path
  }),use.names=FALSE)
  files<-sort(as.character(files));info<-file.info(files)
  if(anyNA(info$size))stop("Cannot inventory a file in ",root)
  data.frame(path=substring(files,nchar(root)+2L),size=unname(info$size),
    mtime=unname(as.numeric(info$mtime)),stringsAsFactors=FALSE)
}

ns_archive_initial <- function(s,journal) {
  home<-dirname(s$output_root);archive<-file.path(home,"archive/initial_scan")
  planfile<-file.path(journal,"initial_archive_plan.rds")
  if(!file.exists(planfile)) {
    if(dir.exists(archive))stop("Initial-scan archive already exists without this consolidation journal.")
    if(!file.exists(file.path(home,"manifest.rds")))stop("Cannot find the original scan manifest to archive.")
    initial<-readRDS(file.path(home,"manifest.rds"))
    if(!is.character(initial$run_id)||length(initial$run_id)!=1L)stop("Invalid original scan identity.")
    entries<-setdiff(list.files(home,all.files=TRUE,no..=TRUE),
      c("runtime","run.sh","maintenance","archive","current","summaries"))
    ns_save(list(run_id=initial$run_id,entries=entries,inventory=ns_tree_inventory(home,entries)),planfile)
  }
  plan<-readRDS(planfile)
  dir.create(archive,recursive=TRUE,showWarnings=FALSE)
  for(entry in plan$entries) {
    from<-file.path(home,entry);to<-file.path(archive,entry)
    if(file.exists(from)&&file.exists(to))stop("Both original and archived entry exist: ",entry)
    if(file.exists(from)) {
      if(!file.rename(from,to))stop("Cannot preserve original scan entry: ",entry)
      hook<-getOption("ns_archive_after_move");if(is.function(hook))hook(entry)
    } else if(!file.exists(to))stop("Original scan entry is missing from both locations: ",entry)
  }
  if(!identical(ns_tree_inventory(archive,plan$entries),plan$inventory))
    stop("Original scan archive inventory changed; preserve all files for inspection.")
  ns_csv(plan$inventory,file.path(journal,"initial_archive_inventory.csv"))
  invisible(TRUE)
}

ns_archive_summaries <- function(s,journal) {
  planfile<-file.path(journal,"summary_archive_plan.rds")
  if(!file.exists(planfile)) {
    candidates<-file.path(s$project_dir,c("summary_slider_npmle_unimod_reuse100_20261206","summary_slider_npmle_unimod"))
    paths<-candidates[dir.exists(candidates)]
    ns_save(lapply(paths,function(path)list(source=path,
      target=file.path(dirname(s$output_root),"archive/previous_summaries",basename(path)),
      inventory=ns_tree_inventory(path,list.files(path,all.files=TRUE,no..=TRUE)))),planfile)
  }
  for(item in readRDS(planfile)) {
    if(dir.exists(item$source)&&dir.exists(item$target))stop("Both old summary and its archive exist: ",item$source)
    if(dir.exists(item$source)) {
      dir.create(dirname(item$target),recursive=TRUE,showWarnings=FALSE)
      if(!file.rename(item$source,item$target))stop("Cannot archive old summary: ",item$source)
    } else if(!dir.exists(item$target))stop("Journaled old summary is missing: ",item$source)
    observed<-ns_tree_inventory(item$target,list.files(item$target,all.files=TRUE,no..=TRUE))
    if(!identical(observed,item$inventory))stop("Archived summary inventory changed: ",item$target)
  }
}

ns_check_output_links <- function(paths,readlink=Sys.readlink) {
  targets<-readlink(paths)
  # On Unix a missing destination returns NA, while unsupported platforms can
  # return "". nzchar(NA) is TRUE by default: only an actual link target counts.
  if(any(!is.na(targets)&nzchar(targets)))stop("Output roots must be real directories, not links.")
  invisible(TRUE)
}

ns_migrate <- function(s) {
  s<-ns_resolve(s)
  source_root<-file.path(s$project_dir,"slider_fit_npmle_unimod_reuse100_20261206")
  source_summary<-file.path(s$project_dir,"summary_slider_npmle_unimod_reuse100_20261206")
  journal<-file.path(s$project_dir,"slider_fit_npmle_unimod/maintenance/consolidation_20261209")
  dir.create(journal,recursive=TRUE,showWarnings=FALSE)
  backup<-file.path(journal,"source_manifest.rds")
  intent<-file.path(journal,"rename_intent.rds")
  if(dir.exists(source_root)&&dir.exists(s$output_root))stop("Both source and destination exist; refusing to merge results.")
  if(!dir.exists(source_root)&&!dir.exists(s$output_root))stop("Neither source nor destination exists.")
  ns_check_output_links(c(source_root,s$output_root))
  active<-if(dir.exists(source_root))source_root else s$output_root
  manifest<-file.path(active,"manifest.rds")
  comparable<-function(x){x[c("output_root","summary_root","code_dir")]<-NULL;x}
  if(!file.exists(backup)) {
    if(!identical(active,source_root))stop("Destination exists without a migration journal.")
    m<-readRDS(manifest)
    if(!identical(comparable(m$config),comparable(s)))stop("Migration settings differ from the original run.")
    if(!identical(m$config$output_root,source_root)||!identical(m$config$summary_root,source_summary))
      stop("Unexpected source output or summary paths.")
    if(!identical(m$code,ns_code(m$config)))stop("Original frozen runtime code changed; restore it before migration.")
    if(!isTRUE(readRDS(file.path(active,"REUSE_COMPLETE.rds"))$complete))stop("Initial fit import is unfinished.")
    ns_validate_owned_priors(list(output_root=active),m)
    if(dir.exists(s$summary_root))stop("Requested summary destination already exists; no summaries overwritten.")
    if(!file.exists(file.path(dirname(s$output_root),"manifest.rds")))stop("Original scan manifest is missing.")
    if(dir.exists(file.path(dirname(s$output_root),"archive/initial_scan")))stop("An initial-scan archive already exists.")
    digest<-ns_md5(manifest);hash_path<-file.path(journal,"source_manifest.md5")
    if(file.exists(hash_path)&&!identical(readLines(hash_path,warn=FALSE),digest))
      stop("Source manifest changed after backup started.")
    hash_tmp<-tempfile("manifest_hash_",tmpdir=journal)
    writeLines(digest,hash_tmp)
    if(!file.rename(hash_tmp,hash_path))stop("Cannot publish manifest backup hash.")
    copy_tmp<-tempfile("manifest_copy_",tmpdir=journal)
    on.exit(if(file.exists(copy_tmp))unlink(copy_tmp),add=TRUE)
    if(!file.copy(manifest,copy_tmp)||!identical(ns_md5(copy_tmp),digest)||
       !file.rename(copy_tmp,backup))stop("Cannot atomically back up source manifest.")
  }
  if(!identical(ns_md5(backup),readLines(file.path(journal,"source_manifest.md5"),warn=FALSE)))
    stop("Original manifest backup hash mismatch.")
  original<-readRDS(backup)
  if(!identical(comparable(original$config),comparable(s)))stop("Migration settings differ from the backed-up run.")
  if(!identical(original$config$output_root,source_root)||!identical(original$config$summary_root,source_summary))
    stop("Unexpected backed-up output or summary paths.")
  if(!file.exists(intent)) {
    if(!dir.exists(source_root))stop("Missing rename intent.")
    ns_save(list(source=source_root,destination=s$output_root,run_id=original$run_id,
      summary_existed=dir.exists(source_summary)),intent)
  }
  plan<-readRDS(intent)
  stopifnot(identical(plan$source,source_root),identical(plan$destination,s$output_root),identical(plan$run_id,original$run_id))
  # Freeze the complete archive plan before moving any original entries.
  ns_archive_initial(s,journal)
  ns_archive_summaries(s,journal)
  if(dir.exists(source_root)) {
    if(!identical(ns_md5(manifest),ns_md5(backup)))stop("Source manifest changed after migration was journaled.")
    if(!file.rename(source_root,s$output_root))stop("Atomic directory rename failed; no copy/delete fallback is used.")
  }
  if(dir.exists(s$summary_root)&&!file.exists(file.path(s$output_root,"MIGRATION_COMPLETE.rds")))
    stop("An unjournaled summary destination appeared during migration.")
  expected<-original;expected$config<-s;expected$code<-ns_code(s)
  expected$migration<-list(version=1L,from=source_root,manifest_md5=ns_md5(backup))
  active_manifest<-file.path(s$output_root,"manifest.rds")
  current<-readRDS(active_manifest)
  if(!identical(current,original)&&!identical(current,expected))stop("Destination manifest differs from migration plan.")
  if(!identical(current,expected))ns_save(expected,active_manifest)
  m<-ns_model(s);ns_validate_owned_priors(s,m)
  rows<-list();extras<-list();n<-0L
  for(method in c("npmle","unimodal")) {
    files<-list.files(file.path(s$output_root,method,"iteration_001/results"),all.files=TRUE,no..=TRUE)
    extra<-setdiff(files,sprintf("gene_%06d.rds",m$genes$index))
    if(length(extra))extras[[method]]<-data.frame(method,file=extra)
    for(index in m$genes$index) {
      rp<-ns_receipt_path(s,method,index)
      if(ns_done(s,m,method,index)) {
        status<-if(isTRUE(readRDS(rp)$recovered_receipt))"receipt_repaired" else "retained"
      } else {
        if(file.exists(rp))stop("An existing completion receipt failed validation: ",rp)
        status<-ns_repair_native_receipt(s,m,method,index)
      }
      if(status%in%c("retained","receipt_repaired"))ns_scheduler_receipt(s,m,method,index)
      n<-n+1L;rows[[n]]<-data.frame(method,index,status)
      if(n%%1000L==0L)message("Migration receipts checked: ",n," / ",2L*nrow(m$genes))
    }
  }
  # Preserve the initial repair audit across interrupted/repeated migrations.
  audit_path<-file.path(journal,"migration_fits.csv")
  audit<-do.call(rbind,rows)
  if(file.exists(audit_path)) {
    prior<-read.csv(audit_path,stringsAsFactors=FALSE)
    repaired<-paste(prior$method[prior$status=="receipt_repaired"],prior$index[prior$status=="receipt_repaired"])
    audit$status[paste(audit$method,audit$index)%in%repaired]<-"receipt_repaired"
  }
  ns_csv(audit,audit_path)
  ns_csv(if(length(extras))do.call(rbind,extras)else data.frame(method=character(),file=character()),file.path(journal,"extra_result_files.csv"))
  ns_scheduler_inventory(s)
  ns_save(list(complete=TRUE,run_id=m$run_id,source=source_root,destination=s$output_root,
    retained=sum(audit$status=="retained"),repaired=sum(audit$status=="receipt_repaired"),
    remaining=sum(audit$status%in%c("missing","partial"))),file.path(s$output_root,"MIGRATION_COMPLETE.rds"))
  message("Migration ready: ",sum(audit$status%in%c("retained","receipt_repaired"))," completed pairs retained; ",
    sum(audit$status%in%c("missing","partial"))," incomplete pairs. No result files rewritten or removed.")
  invisible(m)
}

if(sys.nframe()==0L) {
  args<-commandArgs(TRUE);stopifnot(length(args)==1L)
  project<-normalizePath(args[1],winslash="/",mustWork=TRUE)
  code<-file.path(project,"slider_fit_npmle_unimod/runtime/scan")
  for(name in c("settings.R","common.R","scan_core.R","slide_prior_em_utils.R","fit_helpers.R","prepare.R","worker.R","reuse.R"))
    source(file.path(code,name))
  ns_settings$project_dir<-project
  ns_migrate(ns_settings)
}
