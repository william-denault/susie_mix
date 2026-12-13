source("slider_fit_npmle_unimod/runtime/tests/test_reuse.R")
source(file.path(here,"scan/migrate.R"))
# Reproduce Linux readlink semantics even when tests run on Windows: the new
# current/ directory does not exist before migration and must yield NA.
system_readlink<-Sys.readlink
Sys.readlink<-function(paths) {
  targets<-system_readlink(paths)
  absent<-!file.exists(paths)&(is.na(targets)|targets=="")
  targets[absent]<-NA_character_
  targets
}
# Recreate the reported layout using real native and reused fits from the fixture.
stopifnot(file.rename(s$output_root,file.path(fixture,"preserved_native_scan")),
  file.rename(s$summary_root,file.path(fixture,"preserved_native_summary")))
legacy_root<-file.path(fixture,"slider_fit_npmle_unimod_reuse100_20261206")
legacy_summary<-file.path(fixture,"summary_slider_npmle_unimod_reuse100_20261206")
stopifnot(file.rename(mixed$output_root,legacy_root),file.rename(mixed$summary_root,legacy_summary))
old_code<-file.path(fixture,"script/analysis_slider_npmle_unimod_reuse100_20261206")
dir.create(old_code,recursive=TRUE)
stopifnot(all(file.copy(list.files(code,full.names=TRUE),old_code,recursive=TRUE)))
old_cfg<-mixed;old_cfg$output_root<-legacy_root;old_cfg$summary_root<-legacy_summary;old_cfg$code_dir<-old_code
old_model<-mm;old_model$config<-old_cfg;old_model$code<-ns_code(old_cfg)
ns_save(old_model,file.path(legacy_root,"manifest.rds"))
next_cfg<-mixed;next_cfg$output_root<-s$output_root;next_cfg$summary_root<-s$summary_root
writeLines(c("ns_settings <-",capture.output(dput(next_cfg))),file.path(code,"scan/settings.R"))
# Populate the existing permanent home with the original strict run. Preserve
# even the unrelated test placeholder, as consolidation must keep every entry.
home<-dirname(next_cfg$output_root)
stopifnot(file.rename(file.path(home,"npmle"),file.path(home,"test_initial_placeholder")))
for(path in list.files(strict$output_root,full.names=TRUE,all.files=TRUE,no..=TRUE))
  stopifnot(file.rename(path,file.path(home,basename(path))))
initial_entries<-setdiff(list.files(home,all.files=TRUE,no..=TRUE),c("runtime","run.sh","maintenance"))
initial_inventory<-ns_tree_inventory(home,initial_entries)
initial_hashes<-unname(tools::md5sum(file.path(home,initial_inventory$path)))
# One complete native checkpoint lacks its receipt; one partial needs one tissue.
for(method in c("npmle","unimodal")) {
  rp<-ns_receipt_path(old_cfg,method,3L)
  stopifnot(file.rename(rp,paste0(rp,".test_backup")))
}
partial<-ns_fit_path(old_cfg,"npmle",3L);z<-readRDS(partial);z$complete<-FALSE
z$tissues[[m$tissues[2]]]<-list(status="fit_error");ns_save(z,partial)
extra<-file.path(legacy_root,"unimodal/iteration_001/results/gene_000003.rds.tmp.interrupted")
writeLines("preserve this interrupted temporary file",extra)
paths<-unlist(lapply(c("npmle","unimodal"),function(method)file.path(legacy_root,method,"iteration_001/results",
  sprintf("gene_%06d.rds",1:3))))
before_fits<-unname(tools::md5sum(paths));before_mtime<-as.numeric(file.info(paths)$mtime)
# Conflicting destination is preserved, never merged.
dir.create(next_cfg$output_root)
reject(ns_migrate(next_cfg))
stopifnot(file.rename(next_cfg$output_root,file.path(fixture,"preserved_conflict")))
# Simulate interruption after archiving one original entry. The next invocation
# must continue the journaled moves without replacing any entry or losing fits.
options(ns_archive_after_move=function(...)stop("Injected archive interruption"))
reject(ns_migrate(next_cfg));options(ns_archive_after_move=NULL)
stopifnot(dir.exists(legacy_root),!dir.exists(next_cfg$output_root))
nm<-ns_migrate(next_cfg)
initial_archive<-file.path(home,"archive/initial_scan")
stopifnot(identical(initial_inventory,ns_tree_inventory(initial_archive,initial_entries)),
  identical(initial_hashes,unname(tools::md5sum(file.path(initial_archive,initial_inventory$path)))),
  file.exists(file.path(initial_archive,"manifest.rds")),!file.exists(file.path(home,"manifest.rds")))
stopifnot(!dir.exists(legacy_root),identical(nm$run_id,old_model$run_id),
  identical(nm$settings,old_model$settings),identical(nm$priors,old_model$priors),identical(nm$proof,old_model$proof))
new_paths<-sub(legacy_root,next_cfg$output_root,paths,fixed=TRUE)
stopifnot(identical(unname(tools::md5sum(new_paths)),before_fits),
  identical(as.numeric(file.info(new_paths)$mtime),before_mtime),
  file.exists(sub(legacy_root,next_cfg$output_root,extra,fixed=TRUE)))
journal<-file.path(fixture,"slider_fit_npmle_unimod/maintenance/consolidation_20261209")
audit<-read.csv(file.path(journal,"migration_fits.csv"))
stopifnot(sum(audit$status=="retained")==4L,sum(audit$status=="receipt_repaired")==1L,
  sum(audit$status=="partial")==1L,dir.exists(file.path(home,"archive/previous_summaries",basename(legacy_summary))),
  !dir.exists(next_cfg$summary_root),nrow(read.csv(file.path(journal,"extra_result_files.csv")))==1L,
  ns_done(next_cfg,nm,"unimodal",3L,hash=TRUE),!ns_done(next_cfg,nm,"npmle",3L))
stopifnot(identical(ns_migrate(next_cfg),nm))
# All old fit sources and bootstrap are inaccessible; own frozen data suffice.
for(root in sources)stopifnot(file.rename(root,paste0(root,".preserved")))
stopifnot(identical(ns_prepare(next_cfg),nm))
counter<-0L
count_fitter<-function(...) {counter<<-counter+1L;do.call(new_fitter,list(...))}
stopifnot(ns_gene(next_cfg,nm,3L,file.path(fixture,"scratch"),fit_fun=count_fitter,extractor=extractor),counter==1L)
ns_scheduler_inventory(next_cfg);ns_check_complete(next_cfg,hash=TRUE)
stopifnot(all(read.csv(file.path(next_cfg$output_root,"scheduler/tasks.csv"))$complete))
# Migrated summaries and one pairwise comparison through production entry point.
Sys.setenv(SLURM_JOB_ID="migration_test")
for(task in c(1L,3L)) {
  status<-system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(file.path(code,"run_analysis.R")),shQuote(fixture),task))
  stopifnot(status==0L)
}
stopifnot(file.exists(file.path(next_cfg$summary_root,"npmle/ANALYSIS_COMPLETE.txt")),
  file.exists(file.path(next_cfg$summary_root,"prior_sensitivity/npmle_vs_unimodal/ANALYSIS_COMPLETE.txt")))
Sys.readlink<-system_readlink
cat("PASS: Linux missing-destination readlink semantics, one permanent home, intact original archive, interrupted archive recovery, atomic migration,\n",
  "conflict refusal, immutable completed results/mtime, mixed provenance, native receipt repair,\n",
  "one-tissue-only retry, preserved temporary files, archived old summary, idempotence, unavailable old sources,\n",
  "new summary and comparison paths. Fixture: ",fixture,"\n",sep="")
