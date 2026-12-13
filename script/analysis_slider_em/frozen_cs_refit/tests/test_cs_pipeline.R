# Portable test from project root, with mixsqp and ggplot2 available.
project<-normalizePath(".",winslash="/");code<-file.path(project,"script/analysis_slider_em/frozen_cs_refit")
for(f in c("settings.R","support/helpers.R","support/optimizer.R","support/bootstrap_engine.R","selection.R","pipeline.R"))source(file.path(code,f))
dir.create("tmp",showWarnings=FALSE);root<-tempfile("high_cs_fixture_",tmpdir=file.path(project,"tmp"));dir.create(root)
cache<-file.path(root,"cache");dir.create(file.path(cache,"checkpoints/genes"),recursive=TRUE)
files<-sprintf("gene_%06d.rds",1:4);genes<-paste0("G",1:4);grid<-seq(-1,1,length.out=17)
src<-data.frame(path=paste0("/UNAVAILABLE_RAW/iteration_001/results/",files),bytes=1001:1004,mtime=1795721471+1:4)
sm<-list(source=src,likelihood="synthetic normalized cached effect likelihood")
saveRDS(sm,file.path(cache,"manifest.rds"));whole<-list(Alpha=list(),Beta=list())
for(i in 1:4) {
  parts<-list()
  for(tissue in c("Alpha","Beta")) {
    M<-rbind(.1+exp(-15*(grid+.125)^2),.1+exp(-10*(grid-.25)^2))
    M<-M/rowMeans(M)
    gd<-data.frame(gene=genes[i],tissue,status="converged",source_file=files[i],neg_log10_p=NA_real_)
    cd<-data.frame(gene=genes[i],tissue,component=1:2,V=.1,used=TRUE,neg_log10_p=NA_real_)
    parts[[tissue]]<-list(M=M,component=cd,gene=gd,prior=data.frame(gene=genes[i],tissue,delta=grid,probability=1/17))
    whole[[tissue]][[i]]<-parts[[tissue]]
  }
  saveRDS(list(source=src[i,,drop=FALSE],error=NULL,value=list(gene=genes[i],tissues=parts)),
    file.path(cache,"checkpoints/genes",files[i]))
}
# G1 component 2 is selected, not the first slot; exactly .5 and NA are excluded.
# G4 component 2 has an empty reported set and must also be excluded.
cs<-data.frame(gene=c("G1","G1","G2","G2","G3","G4","G3"),
  tissue=c(rep("Alpha",6),"Beta"),component=c(1,2,1,2,1,2,1),cs=c("L1","L2","L1","L2","L1","L2","L1"),
  n_snps=c(2,2,2,2,2,0,1),purity=c(.2,.9,.5,.8,NA,.99,.95),cs_coverage=.95)
cs$file<-files[match(cs$gene,genes)]
audit<-expand.grid(gene=genes,tissue=c("Alpha","Beta"),stringsAsFactors=FALSE)
audit$file<-files[match(audit$gene,genes)];audit$status<-"ok"
summary<-list(results=cs,audit=audit,files=data.frame(file=files,gene=genes,status="included"),errors=data.frame(),
  metadata=list(settings=list(results_dir="/UNAVAILABLE_RAW/iteration_001/results"),
    files=data.frame(file=files,bytes=src$bytes,modified=format(as.POSIXct(src$mtime,origin="1970-01-01",tz="America/Chicago"),"%Y-%m-%d %H:%M:%S",tz="America/Chicago"))))
label_file<-file.path(root,"cs.rds");saveRDS(summary,label_file)
s<-cs_settings;s$project_dir<-root;s$cache_dir<-cache;s$cs_summary<-label_file;s$code_dir<-code
s$output_dir<-file.path(root,"analysis");s$n_boot<-2L;s$update_every<-1L;s$show_plots<-FALSE
input_paths<-c(file.path(cache,"manifest.rds"),list.files(file.path(cache,"checkpoints/genes"),full.names=TRUE),label_file)
before<-tools::md5sum(input_paths)
r<-hp_run(s)
stopifnot(r$complete,identical(before,tools::md5sum(input_paths)),nrow(r$priors)==68L,
  all(r$bootstrap_counts$accepted==2L),all(r$selected$index$components==c(2L,1L)))
alpha<-readRDS(file.path(r$output_dir,r$selected$index$file[1]))
stopifnot(identical(alpha$row_metadata$gene,c("G1","G2")),all(alpha$row_metadata$component==2L),
  identical(alpha$M,rbind(whole$Alpha[[1]]$M[2,,drop=FALSE],whole$Alpha[[2]]$M[2,,drop=FALSE])),
  all(is.na(alpha$genes$neg_log10_p)),nrow(alpha$genes)==2L,all(alpha$row_metadata$cs_purity>.5))
# Independent original score check and paired cluster bootstrap multiplicities.
for(tissue in names(r$fits)) {
  row<-r$selected$index[r$selected$index$tissue==tissue,]
  x<-readRDS(file.path(r$output_dir,row$file))
  for(method in c("NPMLE","Unimodal0")) {
    f<-r$fits[[tissue]][[method]];expected<-sum(log(drop(x$M%*%f$prior)))+2*log(f$prior[9])
    stopifnot(abs(expected-f$objective)<1e-8)
  }
  for(b in 1:2) {
    z<-readRDS(file.path(r$output_dir,"bootstrap",sprintf("tissue_%03d",row$tissue_id),"checkpoints",sprintf("bootstrap_%06d.rds",b)))
    freq<-tabulate(z$draw,nbins=nrow(x$genes));gi<-match(x$row_metadata$gene,x$genes$gene)
    for(method in c("NPMLE","Unimodal0")) {
      f<-z$methods[[method]]$fit
      expected<-sum(freq[gi]*log(drop(x$M%*%f$prior)))+2*log(f$prior[9])
      stopifnot(abs(expected-f$objective)<1e-8,length(z$draw)==nrow(x$genes))
    }
  }
}
# Resume must reuse originals, selected matrices and accepted bootstrap fits.
hp_plot<-function(...)invisible(NULL);fb_plots<-function(...)invisible(NULL)
ff<-list.files(file.path(r$output_dir,"fits"),full.names=TRUE);tt<-file.info(ff)$mtime
saved_fit<-fc_fit;fc_fit<-function(...)stop("Unexpected refit on resume")
r2<-hp_run(s);stopifnot(r2$complete,identical(tt,file.info(ff)$mtime),identical(r$priors,r2$priors));fc_fit<-saved_fit
# A metadata mismatch and an unrecognized CS effect must not silently select rows.
bad<-summary;bad$metadata$files$bytes[1]<-0;badfile<-file.path(root,"bad_cs.rds");saveRDS(bad,badfile)
bad_s<-s;bad_s$cs_summary<-badfile;bad_s$output_dir<-file.path(root,"bad_output")
stopifnot(inherits(try(hp_run(bad_s),silent=TRUE),"try-error"))
bad_cs<-summary$results[2,,drop=FALSE];bad_cs$component<-99
stopifnot(inherits(try(hp_select_matrix(alpha,bad_cs,.5),silent=TRUE),"try-error"))
# Complete aggregate matrices should give the same selected rows as checkpoints.
dir.create(file.path(cache,"likelihoods"));ix<-list()
for(i in seq_along(whole)) {
  tissue<-names(whole)[i];p<-whole[[i]]
  x<-list(tissue=tissue,grid=grid,M=do.call(rbind,lapply(p,`[[`,"M")),
    row_metadata=fc_bind(lapply(p,`[[`,"component")),genes=fc_bind(lapply(p,`[[`,"gene")),
    source_priors=fc_bind(lapply(p,`[[`,"prior")),baseline_data_loglik=0,definition=sm$likelihood)
  rel<-sprintf("likelihoods/tissue_%03d.rds",i);saveRDS(x,file.path(cache,rel));ix[[i]]<-data.frame(tissue,file=rel)
}
write.csv(fc_bind(ix),file.path(cache,"likelihood_index.csv"),row.names=FALSE)
s$output_dir<-file.path(root,"matrices");s$stage<-"prepare"
prepared<-hp_run(s);zz<-readRDS(file.path(prepared$output_dir,prepared$selected$index$file[1]))
stopifnot(identical(alpha$M,zz$M),identical(alpha$row_metadata,zz$row_metadata))
cat("PASS: strict purity/nonempty-CS selection, source identity guards, exact cached row reuse, no p filter, paired selected-gene bootstrap and resume.\n")
cat("Fixture:",r$output_dir,"\n")
