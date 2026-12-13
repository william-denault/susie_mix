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

ns_migrate <- function(s) {
  s<-ns_resolve(s)
  source_root<-file.path(s$project_dir,"slider_fit_npmle_unimod_reuse100_20261206")
  source_summary<-file.path(s$project_dir,"summary_slider_npmle_unimod_reuse100_20261206")
  journal<-file.path(s$project_dir,"migration_slider_npmle_unimod_reuse_20261209")
  dir.create(journal,showWarnings=FALSE)
  backup<-file.path(journal,"source_manifest.rds")
  intent<-file.path(journal,"rename_intent.rds")
  if(dir.exists(source_root)&&dir.exists(s$output_root))stop("Both source and destination exist; refusing to merge results.")
  if(!dir.exists(source_root)&&!dir.exists(s$output_root))stop("Neither source nor destination exists.")
  if(nzchar(Sys.readlink(source_root))||nzchar(Sys.readlink(s$output_root)))stop("Output roots must be real directories, not links.")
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
  if(dir.exists(source_root)) {
    if(!identical(ns_md5(manifest),ns_md5(backup)))stop("Source manifest changed after migration was journaled.")
    if(!file.rename(source_root,s$output_root))stop("Atomic directory rename failed; no copy/delete fallback is used.")
  }
  if(isTRUE(plan$summary_existed)) {
    archived_summary<-file.path(journal,"previous_summary")
    if(dir.exists(source_summary)) {
      if(dir.exists(archived_summary))stop("Previous summary archive already exists; refusing to merge.")
      if(!file.rename(source_summary,archived_summary))stop("Cannot preserve previous summaries.")
    } else if(!dir.exists(archived_summary))stop("Journaled summary directory is missing.")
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
  code<-file.path(project,"script/analysis_slider_npmle_unimod_reuse/scan")
  for(name in c("settings.R","common.R","scan_core.R","slide_prior_em_utils.R","fit_helpers.R","prepare.R","worker.R","reuse.R"))
    source(file.path(code,name))
  ns_settings$project_dir<-project
  ns_migrate(ns_settings)
}
