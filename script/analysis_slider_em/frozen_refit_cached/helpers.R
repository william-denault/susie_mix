fc_bind<-function(rows) {
  rows<-Filter(function(x)is.data.frame(x)&&nrow(x)>0,rows)
  if(!length(rows))return(data.frame())
  cols<-unique(unlist(lapply(rows,names)))
  rows<-lapply(rows,function(x){for(n in setdiff(cols,names(x)))x[[n]]<-NA;x[cols]})
  if(requireNamespace("data.table",quietly=TRUE))return(as.data.frame(data.table::rbindlist(rows,use.names=TRUE)))
  x<-do.call(rbind,rows);rownames(x)<-NULL;x
}
fc_path<-function(path,root)if(grepl("^(/|[A-Za-z]:[/\\\\])",path))path else file.path(root,path)
fc_atomic<-function(path,writer) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(paste0(".",basename(path),".tmp-"),tmpdir=dirname(path))
  on.exit(if(file.exists(tmp))unlink(tmp),add=TRUE)
  writer(tmp)
  if(!file.rename(tmp,path))stop("Cannot atomically publish ",path)
  invisible(path)
}
fc_save<-function(x,path)fc_atomic(path,function(tmp)saveRDS(x,tmp))
fc_write<-function(x,path)fc_atomic(path,function(tmp)write.csv(x,tmp,row.names=FALSE,na="NA"))
fc_signature<-function(paths) {
  z<-file.info(paths)
  if(anyNA(z$size))stop("Required cached inputs are missing. No raw-fit fallback is performed.")
  data.frame(path=normalizePath(paths,winslash="/",mustWork=TRUE),bytes=z$size,mtime=as.numeric(z$mtime),row.names=NULL)
}
fc_filter_name<-function(p)paste0("p_lt_",format(p,scientific=TRUE,trim=TRUE))
fc_masks<-function(neg_log10_p,s) {
  x<-if(s$include_unfiltered)list(all_genes=rep(TRUE,length(neg_log10_p)))else list()
  for(p in s$p_cutoffs)x[[fc_filter_name(p)]]<-!is.na(neg_log10_p)&neg_log10_p> -log10(p)
  x
}
fc_score<-function(M,p,lambda) {
  v<-if(nrow(M))log(drop(M%*%p))else numeric()
  penalty<-if(lambda>0)lambda*log(p[9])else 0
  c(data_loglik=sum(v),mean_loglik=if(length(v))mean(v)else NA_real_,
    zero_penalty=penalty,penalized_loglik=sum(v)+penalty)
}
fc_validate_matrix<-function(x) {
  stopifnot(is.character(x$tissue),length(x$tissue)==1L,!is.na(x$tissue),nzchar(x$tissue),
    identical(as.numeric(x$grid),seq(-1,1,length.out=17)),is.matrix(x$M),ncol(x$M)==17L,
    all(is.finite(x$M)),all(x$M>=0),all(rowSums(x$M)>0),
    is.data.frame(x$row_metadata),is.data.frame(x$genes),
    all(c("gene","tissue","component","V","neg_log10_p")%in%names(x$row_metadata)),
    all(c("gene","tissue","neg_log10_p","status")%in%names(x$genes)),
    nrow(x$row_metadata)==nrow(x$M),!anyDuplicated(x$genes$gene),
    !anyDuplicated(x$row_metadata[c("gene","component")]),all(x$row_metadata$V>0),
    all(x$row_metadata$tissue==x$tissue),all(x$genes$tissue==x$tissue),
    all(x$row_metadata$gene%in%x$genes$gene))
  gm<-match(x$row_metadata$gene,x$genes$gene)
  stopifnot(identical(as.numeric(x$row_metadata$neg_log10_p),as.numeric(x$genes$neg_log10_p[gm])))
  invisible(TRUE)
}
