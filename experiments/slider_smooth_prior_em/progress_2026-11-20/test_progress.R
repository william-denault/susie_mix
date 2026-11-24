repo <- normalizePath(".",winslash="/")
code <- file.path(repo,"experiments/slider_smooth_prior_em/progress_2026-11-20/check_minibatch_progress.R")
expr <- parse(code);eval(expr[-length(expr)],globalenv())
work <- tempfile("smooth_progress_",file.path(repo,"tmp"));dir.create(work)
root <- file.path(work,"run");dir.create(root)
put <- function(name,x)jsonlite::write_json(x,file.path(root,name),auto_unbox=TRUE,pretty=TRUE)
put("config.json",list(passes=4,expected_genes=10,batch_size=3))
for(iter in 0:1)for(kind in c("completed","results"))dir.create(file.path(root,sprintf("iteration_%03d",iter),kind),recursive=TRUE)
for(i in 1:10) {
  writeLines("{}",file.path(root,"iteration_000/completed",sprintf("gene_%06d.json",i)))
  writeLines("fixture",file.path(root,"iteration_000/results",sprintf("gene_%06d.rds",i)))
}
for(i in 1:4)writeLines("{}",file.path(root,"iteration_001/completed",sprintf("gene_%06d.json",i)))
for(i in 1:5)writeLines("fixture",file.path(root,"iteration_001/results",sprintf("gene_%06d.rds",i)))
# Filename-based counts must ignore partially published receipt filenames.
writeLines("{}",file.path(root,"iteration_001/completed/gene_000006.json.tmp.ignore"))
put("heartbeat.json",list(time=as.numeric(Sys.time()),iteration=1,batch=2,batch_completed=1,batch_total=3,
  running=1,pending=1,failed=0,committed_updates=5,total_updates=16))
put("PREFLIGHT_PASS.json",list(indices=c(1,2,3)))
cols <- sprintf("w_%02d",1:17)
h <- expand.grid(tissue=c("Tissue A","Tissue B"),stage=0:5,stringsAsFactors=FALSE)
h$iteration <- pmax(0L,(h$stage-1L)%/%4L);h$batch <- ifelse(h$stage==0,0L,(h$stage-1L)%%4L+1L)
h$prior_role <- ifelse(h$stage==0,"initial","updated");h$rho <- .8
W <- matrix(1/17,nrow(h),17);W[,9] <- W[,9]+h$stage*.001;W[,10] <- W[,10]-h$stage*.001
h[cols] <- W
write.csv(h,file.path(root,"prior_history.csv"),row.names=FALSE)
inputs <- list.files(root,recursive=TRUE,full.names=TRUE);before <- tools::md5sum(inputs)
pdf(file.path(work,"printed.pdf"))
a <- check_minibatch_progress(root)
stopifnot(identical(a$counts$completed_genes,c(10L,4L,0L,0L)),
  identical(a$counts$unfinished_checkpoints,c(0L,1L,0L,0L)),
  nrow(a$changes)==10L,max(abs(a$changes$diff-.002))<1e-12,
  a$update_summary$iteration[5]==1L,a$update_summary$batch[5]==1L,
  max(abs(a$update_summary$mean_diff-.002))<1e-12,max(a$update_summary$sd_diff)<1e-12,
  length(a$plots)==4L,identical(before,tools::md5sum(inputs)))
for(p in a$plots)ggplot2::ggplot_build(p)
ggplot2::ggsave(file.path(work,"history.png"),a$plots$prior_history,width=10,height=5,dpi=120)
ggplot2::ggsave(file.path(work,"changes.png"),a$plots$change_by_tissue,width=10,height=5,dpi=120)
write.csv(h[h$stage==0,],file.path(root,"prior_history.csv"),row.names=FALSE)
b <- check_minibatch_progress(root)
stopifnot(nrow(b$changes)==0L,length(b$plots)==1L,nrow(b$history)==2L)
ggplot2::ggplot_build(b$plots$prior_history)
write.csv(h[h$stage<=1,],file.path(root,"prior_history.csv"),row.names=FALSE)
c <- check_minibatch_progress(root)
stopifnot(nrow(c$changes)==2L,nrow(c$update_summary)==1L,length(c$plots)==4L)
for(p in c$plots)ggplot2::ggplot_build(p)
missing <- file.path(work,"not_prepared");dir.create(missing)
jsonlite::write_json(list(passes=4,expected_genes=18263,batch_size=300),file.path(missing,"config.json"),auto_unbox=TRUE)
d <- check_minibatch_progress(missing,make_plots=FALSE)
stopifnot(all(d$counts$completed_genes==0),is.null(d$history),length(d$plots)==0L)
dev.off()
cat("PASS: receipt/checkpoint distinction; current heartbeat schema; missing history; initial-only and one-update cases; exact L1 changes across passes; read-only; plots.\nArtifacts:",work,"\n")
