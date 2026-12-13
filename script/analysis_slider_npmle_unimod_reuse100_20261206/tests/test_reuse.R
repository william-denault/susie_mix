# Build native fixture and verify the inherited scan/summary behavior first.
source("script/analysis_slider_npmle_unimod_reuse100_20261206/tests/test_scan.R")
strict<-s;strict$output_root<-file.path(fixture,"source_strict")
strict$summary_root<-file.path(fixture,"source_strict_summary")
strict$tol<-1e-5;strict$max_iter<-1000L
sm<-ns_prepare(strict)
strict_fitter<-function(...) {
  a<-list(...);stopifnot(a$tol==1e-5,a$max_iter==1000L)
  do.call(susieRSlidePrior::susie,a)
}
for(method in c("npmle","unimodal"))
  stopifnot(ns_gene(strict,sm,1L,file.path(fixture,"scratch"),fit_fun=strict_fitter,extractor=extractor,methods=method))
for(i in 2:3)stopifnot(ns_gene(strict,sm,i,file.path(fixture,"scratch"),fit_fun=strict_fitter,extractor=extractor,methods="npmle"))
stopifnot(!ns_gene(strict,sm,2L,file.path(fixture,"scratch"),
  fit_fun=function(...)stop("Incomplete source tissue"),extractor=extractor,methods="unimodal"))
bad_receipt<-ns_receipt_path(strict,"npmle",3L);r<-readRDS(bad_receipt);r$md5<-"corrupt";saveRDS(r,bad_receipt)

# A second, already-launched fast100 run can supply another completed pair.
secondary<-file.path(fixture,"source_fast100");dir.create(secondary)
saveRDS(m,file.path(secondary,"manifest.rds"))
for(method in c("npmle","unimodal")) {
  dir.create(file.path(secondary,method),recursive=TRUE)
  stopifnot(file.copy(file.path(s$output_root,method,"priors.csv"),file.path(secondary,method,"priors.csv")))
}
for(pair in list(list(method="npmle",index=1L),list(method="unimodal",index=2L))) {
  method<-pair$method;i<-pair$index;ss<-list(output_root=secondary)
  fp<-ns_fit_path(ss,method,i);dir.create(dirname(fp),recursive=TRUE)
  stopifnot(file.copy(ns_fit_path(s,method,i),fp))
  r<-readRDS(ns_receipt_path(s,method,i));fi<-file.info(fp)
  r$size<-unname(fi$size);r$mtime<-unname(as.numeric(fi$mtime))
  ns_save(r,ns_receipt_path(ss,method,i))
}
sources<-c(strict$output_root,secondary)
source_files<-unlist(lapply(sources,list.files,recursive=TRUE,full.names=TRUE))
before_sources<-tools::md5sum(source_files)

mixed<-s;mixed$output_root<-file.path(fixture,"mixed_results")
mixed$summary_root<-file.path(fixture,"mixed_summaries");mixed$reuse_roots<-sources
# Reproduce the reported RCC failure: mutable bootstrap now says incomplete.
boot_file<-file.path(s$bootstrap_dir,"results.rds");incomplete<-readRDS(boot_file)
incomplete$complete<-FALSE;saveRDS(incomplete,boot_file)
reject(ns_prior_means(s$bootstrap_dir,ready$tissues,TRUE))
bootstrap_hashes<-tools::md5sum(list.files(s$bootstrap_dir,recursive=TRUE,full.names=TRUE))
# Even an unavailable bootstrap location must not matter to a reuse run.
mixed$bootstrap_dir<-file.path(fixture,"bootstrap_no_longer_available")
bootstrap_reader<-ns_prior_means
ns_prior_means<-function(...)stop("Unexpected access to mutable bootstrap")
# Child-process analysis entry points must read the same frozen configuration.
writeLines(c("ns_settings <-",capture.output(dput(mixed))),file.path(code,"scan/settings.R"))
options(ns_reuse_after_copy=function(...)stop("Simulated interruption after copy"))
reject(ns_prepare(mixed));options(ns_reuse_after_copy=NULL)
stopifnot(file.exists(ns_fit_path(mixed,"npmle",1L)),!file.exists(ns_receipt_path(mixed,"npmle",1L)))
mm<-ns_prepare(mixed)
stopifnot(identical(ns_prepare(mixed),mm))
stopifnot(identical(mm$priors,sm$priors),identical(mm$proof$boot,sm$proof$boot),
  identical(mm$prior_source$run_id,sm$run_id),
  identical(bootstrap_hashes,tools::md5sum(list.files(s$bootstrap_dir,recursive=TRUE,full.names=TRUE))))
# Reject malformed frozen vectors, a broken zero mode, and a changed prior CSV.
bad<-sm$priors$npmle;bad$w_01[1]<--.1;reject(ns_validate_frozen_prior(bad,ready$tissues,"npmle"))
bad<-sm$priors$npmle;bad$w_09[1]<-2;reject(ns_validate_frozen_prior(bad,ready$tissues,"npmle"))
bad<-sm$priors$unimodal;bad[1,sprintf("w_%02d",1:17)]<-0
bad$w_01[1]<-.8;bad$w_09[1]<-.2;reject(ns_validate_frozen_prior(bad,ready$tissues,"unimodal"))
prior_csv<-file.path(strict$output_root,"npmle/priors.csv")
prior_bytes<-readBin(prior_csv,"raw",n=file.info(prior_csv)$size)
bad<-read.csv(prior_csv);bad$w_05[1]<-bad$w_05[1]+.01;bad$w_09[1]<-bad$w_09[1]-.01
write.csv(bad,prior_csv,row.names=FALSE);reject(ns_prepare(mixed))
writeBin(prior_bytes,prior_csv)
stopifnot(identical(ns_prepare(mixed),mm))
ns_scheduler_inventory(mixed)
inv<-read.csv(file.path(mixed$output_root,"scheduler/tasks.csv"))
stopifnot(sum(inv$complete)==4L,all(inv$index[!inv$complete]==3L))
for(method in c("npmle","unimodal")) {
  stopifnot(identical(ns_md5(ns_fit_path(mixed,method,1L)),ns_md5(ns_fit_path(strict,method,1L))))
  stopifnot(ns_done(mixed,mm,method,1L,hash=TRUE))
}
stopifnot(identical(ns_md5(ns_fit_path(mixed,"unimodal",2L)),
                   ns_md5(ns_fit_path(list(output_root=secondary),"unimodal",2L))))
# No fitter or extractor call is allowed for any of the four reused pairs.
fail<-function(...)stop("Unexpected computation for a completed gene")
for(i in 1:2)stopifnot(ns_gene(mixed,mm,i,file.path(fixture,"scratch"),fit_fun=fail,extractor=fail))
audit<-read.csv(file.path(mixed$output_root,"reuse_audit.csv"))
stopifnot(sum(audit$status=="reused")==4L,audit$status[audit$index==3&audit$method=="npmle"]=="invalid")

# Incompatible priors, cached inputs or other model settings must be rejected.
for(field in c("priors","proof","settings")) {
  bad<-mm
  if(field=="priors")bad$priors$npmle$w_09[1]<-.1
  if(field=="proof")bad$proof$covariates<-"wrong"
  if(field=="settings")bad$settings$L<-11L
  reject(ns_reuse_source(strict$output_root,bad))
}
count_new<-0L
new_fitter<-function(...) {
  a<-list(...);stopifnot(a$max_iter==100L,a$tol==1e-4)
  count_new<<-count_new+1L;do.call(susieRSlidePrior::susie,a)
}
stopifnot(ns_gene(mixed,mm,3L,file.path(fixture,"scratch"),fit_fun=new_fitter,extractor=extractor),count_new==4L)
ns_check_complete(mixed,hash=TRUE)
p<-read.csv(file.path(mixed$output_root,"fit_provenance.csv"))
stopifnot(nrow(p)==6L,sum(p$fit_origin=="reused")==4L,sum(p$fit_origin=="new")==2L,
  all(p$fit_tol[p$fit_origin=="new"]==1e-4),all(p$fit_max_iter[p$fit_origin=="new"]==100L),
  sum(p$fit_tol==1e-5)==3L,sum(p$fit_max_iter==1000L)==3L,
  identical(tools::md5sum(source_files),before_sources),
  identical(ns_md5(file.path(mixed$output_root,"fit_provenance.csv")),ns_md5(file.path(mixed$summary_root,"fit_provenance.csv"))))
cat("PASS: four reused pairs, two missing pairs fitted with new controls; byte-identical old fits,\n",
  "independent method completion, partial/corrupt-source rejection, strict-source precedence, fast100 fallback,\n",
  "interrupted import recovery, zero fitting/extraction for completed pairs, mixed-control provenance, unchanged sources.\n",
  "Frozen priors reused exactly despite incomplete/unavailable bootstrap; corrupt frozen weights/CSV rejected.\n",
  "Mixed fixture: ",fixture,"\n",sep="")
