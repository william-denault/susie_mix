args<-commandArgs(TRUE)
if(length(args)>=2L) project<-normalizePath(args[2],winslash="/",mustWork=TRUE)
two_save<-function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(".two_write_",tmpdir=dirname(path));on.exit(unlink(tmp))
  saveRDS(x,tmp,compress=FALSE)
  if(!file.rename(tmp,path))stop("Atomic RDS rename failed: ",path)
}
two_csv<-function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(".two_write_",tmpdir=dirname(path));on.exit(unlink(tmp))
  write.csv(x,tmp,row.names=FALSE,na="")
  if(!file.rename(tmp,path))stop("Atomic CSV rename failed: ",path)
}
two_json<-function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(".two_write_",tmpdir=dirname(path));on.exit(unlink(tmp))
  jsonlite::write_json(x,tmp,auto_unbox=TRUE,pretty=TRUE,digits=16)
  if(!file.rename(tmp,path))stop("Atomic JSON rename failed: ",path)
}
two_md5<-function(p)unname(tools::md5sum(p))
two_source<-function(project) {
  source(file.path(project,"code/fitter.R"),local=globalenv())
  source(file.path(project,"code/script/scan_tissue_attempt/em_utils.R"),local=globalenv())
}

two_capture<-function(project,branch) {
  file<-file.path(project,"seed/model.rds")
  if(file.exists(file))return(invisible(NULL))
  m<-readRDS(file.path(branch,"model.rds"));st<-readRDS(file.path(branch,"state.rds"))
  actual<-setNames(vapply(names(m$packages),function(p)as.character(packageVersion(p)),character(1)),names(m$packages))
  if(!identical(actual,m$packages))stop("R package versions differ from the paused workflow")
  if(length(m$genes)!=18263L||anyDuplicated(m$genes)||
     !identical(names(m$cohorts),m$genes)||
     !isTRUE(all.equal(m$settings$delta_grid,seq(-1,1,.125),tolerance=1e-12))||
     !all(c("Kidney","Blood","Muscle","Thyroid")%in%st$priors$tissue))stop("Unexpected source cohort/prior")
  thyroid<-as.numeric(st$priors[st$priors$tissue=="Thyroid",sprintf("w_%02d",1:17)])
  if(any(!is.finite(thyroid))||any(thyroid<0)||abs(sum(thyroid)-1)>1e-8)stop("Invalid Thyroid seed")
  m$thyroid<-thyroid;m$source_stage<-st$stage
  m$source_branch<-branch;m$initial_priors<-st$priors
  m$source_state_md5<-two_md5(file.path(branch,"state.rds"))
  m$tissues<-c("Kidney","Blood","Muscle")
  files<-file.path(m$datadir,c("plink2","GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz",
    "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz",
    "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz",
    "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz",
    paste0("GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv",c(".bed",".bim",".fam"))))
  info<-file.info(files)
  if(anyNA(info$size))stop("A required GTEx/PLINK input is missing")
  m$data_files<-data.frame(path=files,size=info$size,mtime=as.numeric(info$mtime))
  for(t in m$tissues)if(!sum(vapply(m$cohorts,function(x)t%in%names(x),logical(1))))stop("Empty cohort: ",t)
  dir.create(file.path(project,"seed"),showWarnings=FALSE)
  if(!file.copy(file.path(branch,"state.rds"),file.path(project,"seed/source_state.rds"),overwrite=TRUE))stop("Cannot snapshot source state")
  if(!file.copy(file.path(m$source_project,"results_slide_prior_em/prior_history.csv"),
            file.path(project,"seed/source_prior_history.csv"),overwrite=TRUE))stop("Cannot snapshot source history")
  two_csv(st$priors,file.path(project,"seed/source_priors.csv"))
  two_csv(data.frame(gene=m$genes),file.path(project,"seed/genes.csv"))
  two_csv(m$data_files,file.path(project,"seed/input_files.csv"))
  two_save(m,file)
  cat("Captured committed stage",st$stage,"; standard arms start from its Thyroid prior.\n")
}

two_expression<-function(project) {
  done<-file.path(project,"cache/expression/COMPLETE.rds")
  if(file.exists(done))return(invisible(NULL))
  m<-readRDS(file.path(project,"seed/model.rds"));dd<-m$datadir
  library(data.table)
  c1<-read.table(file.path(dd,"GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz"),header=TRUE,sep="\t",stringsAsFactors=FALSE)
  c2<-read.table(file.path(dd,"GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz"),header=TRUE,sep="\t",quote="",stringsAsFactors=FALSE)
  c2<-transform(c2,SUBJID=substr(SAMPID,1,10))
  cov<-merge(c1,c2,by="SUBJID")
  cov<-cov[c("SUBJID","SAMPID","SEX","AGE","SMTS","SMTSD","SMGEBTCHT","SMAFRZE")]
  cov<-subset(cov,SMAFRZE=="RNASEQ")
  cov<-transform(cov,SEX=SEX-1,AGE=factor(AGE),SMTS=factor(SMTS),SMTSD=factor(SMTSD),
                 SMGEBTCHT=factor(SMGEBTCHT),SMAFRZE=factor(SMAFRZE))
  rownames(cov)<-cov$SAMPID
  cat("Reading expression once and preserving total library counts across all genes.\n")
  x<-fread(file.path(dd,"GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"),skip=2,sep="\t")
  gi<-as.data.frame(x[,1:2]);expr<-as.matrix(x[,-c(1,2)]);rm(x);gc(FALSE)
  storage.mode(expr)<-"double"
  ids<-intersect(cov$SAMPID,colnames(expr));cov<-cov[match(ids,cov$SAMPID),,drop=FALSE]
  ix<-match(ids,colnames(expr));reads<-colSums(expr[,ix,drop=FALSE],na.rm=TRUE)
  keep<-cov$SMTS%in%m$tissues;cov<-cov[keep,,drop=FALSE];ix<-ix[keep];reads<-reads[keep]
  dir.create(dirname(done),recursive=TRUE,showWarnings=FALSE)
  selected<-vector("list",length(m$genes));ng<-0L
  for(g in m$genes) {
    f<-file.path(dirname(done),paste0(g,".rds"))
    map<-m$map[m$map$gene==g,,drop=FALSE]
    j<-if(nrow(map))which(gi$Name==map$expression_id) else which(gi$Description==g)
    if(!length(j)|| (nrow(map)&&(length(j)!=1L||gi$Description[j]!=map$expression_symbol)))
      stop("Missing/changed frozen expression identity: ",g)
    # Match the old workhorse exactly for ordinary duplicate symbols: first
    # GCT row. Renamed-gene records require their unique frozen stable ID.
    matches<-length(j);j<-j[1]
    ng<-ng+1L;selected[[ng]]<-data.frame(gene=g,expression_id=gi$Name[j],
      expression_symbol=gi$Description[j],symbol_matches=matches,
      selection=if(nrow(map))"frozen_ensembl_id"else "original_first_symbol_match")
    ph<-cbind(cov,count=expr[j,ix],total_read_count=reads)
    if(!file.exists(f))two_save(ph,f)
  }
  two_csv(do.call(rbind,selected),file.path(project,"seed/expression_identity.csv"))
  fam<-read.table(paste0(file.path(dd,"GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv"),".fam"))
  counts<-do.call(rbind,lapply(m$tissues,function(t) {
    p<-cov[cov$SMTS==t,,drop=FALSE]
    data.frame(tissue=t,expression_samples=nrow(p),unique_donors=length(unique(p$SUBJID)),
      genotype_matched_donors=length(intersect(p$SUBJID,fam$V2)))
  }))
  two_csv(counts,file.path(project,"sample_sizes.csv"))
  two_save(list(genes=m$genes,source_stage=m$source_stage),done)
  cat("Expression cache ready.\n");print(counts)
}

two_prepare_gene<-function(project,d,g) {
  m<-readRDS(file.path(project,"seed/model.rds"))
  source(file.path(project,"code/prepare_gene.R"),local=TRUE)
  prior<-m$initial_priors[m$initial_priors$tissue%in%m$tissues,,drop=FALSE]
  map<-m$map[m$map$gene==g,,drop=FALSE];s<-m$settings
  a<-c(list(target_gene=if(nrow(map))map$expression_symbol else g,
    target_gene_id=if(nrow(map))map$stable_id else NULL,tissue_priors=prior,
    project_dir=file.path(project,"code"),datadir=m$datadir,
    expression_cache=file.path(project,"cache/expression",paste0(g,".rds")),
    temp_dir=file.path(project,"cache/plink",g)),
    s[intersect(names(s),setdiff(names(formals(run_slide_prior_gene)),c("target_gene","tissue_priors")))])
  out<-do.call(run_slide_prior_gene,a)
  if(length(attr(out,"tissue_errors")))stop("Tissue preparation failed: ",g)
  expected<-intersect(m$tissues,names(m$cohorts[[g]]))
  if(!setequal(names(out),expected))stop("Eligible tissue cohort changed: ",g)
  f<-file.path(d,"results",paste0(g,".rds"));two_save(out,f)
  two_save(list(gene=g,input_md5=two_md5(file.path(d,"input.rds")),
      tissue=names(out),n_ind=vapply(out,function(z)z$n_ind,integer(1)),
      n_SNP=vapply(out,function(z)z$n_SNP,integer(1))),file.path(d,"summaries",paste0(g,".rds")))
}

two_fit_gene<-function(project,d,g) {
  x<-readRDS(file.path(d,"input.rds"));m<-readRDS(file.path(project,"seed/model.rds"))
  actual<-setNames(vapply(names(m$packages),function(p)as.character(packageVersion(p)),character(1)),names(m$packages))
  if(!identical(actual,m$packages))stop("R package versions changed")
  two_load_fitter(project)
  dat<-readRDS(file.path(project,"cache/prepared/results",paste0(g,".rds")))[[x$tissue]]
  if(is.null(dat))stop("Missing frozen tissue data: ",g)
  f<-file.path(d,"results",paste0(g,".rds"))
  if(file.exists(f)) {
    z<-readRDS(f)
    if(z$input_md5!=two_md5(file.path(d,"input.rds")))stop("Foreign saved fit")
    fit<-z$fit
  } else {
    warm<-NULL; old<-NULL; reused<-FALSE
    warmdir<-if(nzchar(x$warm))x$warm else x$warm_paths[[g]]
    if(is.null(warmdir))warmdir<-""
    if(nzchar(warmdir)) {
      if(!startsWith(normalizePath(warmdir,winslash="/",mustWork=TRUE),
                     paste0(normalizePath(file.path(project,"evaluations"),winslash="/"),"/")))
        stop("Warm start outside experiment evaluations")
      previous<-readRDS(file.path(warmdir,"input.rds"))
      if(!identical(previous$name,x$name)||!identical(previous$tissue,x$tissue)||
         !identical(previous$grid,x$grid))stop("Warm start belongs to another experiment or grid")
      wf<-file.path(warmdir,"results",paste0(g,".rds"))
      rec<-jsonlite::read_json(file.path(warmdir,"receipts",paste0(g,".json")),simplifyVector=TRUE)
      if(two_md5(wf)!=rec$result_md5)stop("Warm-start checksum changed: ",g)
      old<-readRDS(wf)
      if(old$input_md5!=two_md5(file.path(warmdir,"input.rds")))stop("Warm-start input changed")
      if(!identical(old$sample_ids,dat$sample_ids)||!identical(old$snps,dat$snps))stop("Warm-start sample/SNP mismatch")
      warm<-old$fit
      reused<-identical(as.numeric(previous$weights),as.numeric(x$weights))
      if(reused)two_counts(warm,x$grid,x$weights)
    }
    a<-list(X=dat$X*1,y=dat$y,L=m$settings$L,delta_grid=x$grid,delta_prior=x$weights,
      min_obs=m$settings$min_obs,standardize=m$settings$standardize,
      estimate_prior_method=m$settings$estimate_prior_method,
      min_abs_corr=m$settings$min_abs_corr,max_iter=5000,tol=m$settings$tol,
      cache_heterozygotes=TRUE)
    if(!is.null(warm)){warm$call<-NULL;a$model_init<-warm}
    set.seed(m$settings$seed)
    started<-proc.time()[3]
    fit<-if(reused)warm else do.call(susieRSlidePrior::susie,a)
    fit$call<-NULL
    two_counts(fit,x$grid,x$weights)
    z<-list(fit=fit,sample_ids=dat$sample_ids,snps=dat$snps,
      input_md5=two_md5(file.path(d,"input.rds")),elapsed=unname(proc.time()[3]-started),
      fit_reused=reused,warm_source=warmdir,
      source_fit_seconds=if(reused)old$elapsed else NULL)
    two_save(z,f)
  }
  c<-two_counts(fit,x$grid,x$weights);elbo<-tail(fit$elbo,1)
  if(length(elbo)!=1||!is.finite(elbo))stop("Missing finite variational objective")
  two_save(c(list(gene=g,input_md5=two_md5(file.path(d,"input.rds")),elbo=elbo,
    n_ind=dat$n_ind,n_SNP=dat$n_SNP,elapsed=z$elapsed,niter=fit$niter,
    fit_reused=isTRUE(z$fit_reused)),c),file.path(d,"summaries",paste0(g,".rds")))
}

two_collect<-function(project,d) {
  x<-readRDS(file.path(d,"input.rds")); md<-two_md5(file.path(d,"input.rds"))
  summaries<-lapply(x$genes,function(g) {
    f<-file.path(d,"summaries",paste0(g,".rds"))
    rec<-jsonlite::read_json(file.path(d,"receipts",paste0(g,".json")),simplifyVector=TRUE)
    sm<-readRDS(f)
    if(sm$gene!=g||sm$input_md5!=md||rec$summary_md5!=two_md5(f))stop("Changed validated summary: ",g)
    sm
  })
  if(x$kind=="prepare") {
    m<-readRDS(file.path(project,"seed/model.rds"))
    info<-file.info(m$data_files$path)
    if(anyNA(info$size)||any(info$size!=m$data_files$size)||
       any(abs(as.numeric(info$mtime)-m$data_files$mtime)>0.001))stop("GTEx inputs changed during preparation")
    two_json(list(genes=length(summaries),complete=TRUE),file.path(d,"aggregate.json"))
  } else {
    counts<-Reduce(`+`,lapply(summaries,`[[`,"counts"))
    rho<-x$rho
    if(length(rho)!=1L||!is.finite(rho)||rho<=0||rho>1)stop("Invalid frozen damping")
    em<-if(sum(counts)>0)counts/sum(counts)else x$weights
    w<-(1-rho)*x$weights+rho*em
    w<-w/sum(w)
    obj<-sum(vapply(summaries,`[[`,numeric(1),"elbo"))
    qgain<-two_qgain(counts,x$weights,w)
    two_json(list(weights=I(w),undamped_weights=I(em),rho=rho,counts=I(counts),elbo=obj,post_m_bound=obj+qgain,
      q_gain=qgain,genes=length(summaries),free_mass=sum(counts),
      active=sum(vapply(summaries,`[[`,numeric(1),"active"))),file.path(d,"aggregate.json"))
    two_csv(do.call(rbind,lapply(summaries,function(z)data.frame(gene=z$gene,n_ind=z$n_ind,
      n_SNP=z$n_SNP,active=z$active,free_mass=z$free_mass,elbo=z$elbo,seconds=z$elapsed,
      niter=z$niter,fit_reused=z$fit_reused))),file.path(d,"audit.csv"))
  }
}

two_input<-function(project,d) {
  x<-jsonlite::read_json(file.path(d,"input.json"),simplifyVector=TRUE)
  x$genes<-as.character(x$genes);x$weights<-as.numeric(x$weights);x$grid<-as.numeric(x$grid)
  two_save(x,file.path(d,"input.rds"))
}

if(length(args)>=2L) {
  two_source(project)
  switch(args[1],capture=two_capture(project,args[3]),expression=two_expression(project),
    input=two_input(project,args[3]),prepare=two_prepare_gene(project,args[3],args[4]),
    fit=two_fit_gene(project,args[3],args[4]),collect=two_collect(project,args[3]),stop("Unknown R action"))
}
