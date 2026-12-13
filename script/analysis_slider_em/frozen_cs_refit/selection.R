hp_key<-function(d)paste(d$gene,d$tissue,d$component,sep="\r")
hp_load_cs<-function(s) {
  cm<-readRDS(file.path(s$cache_dir,"manifest.rds"));sm<-cm
  while(is.null(sm$source)&&!is.null(sm$source_manifest))sm<-sm$source_manifest
  if(!is.data.frame(sm$source)||!all(c("path","bytes","mtime")%in%names(sm$source)))stop("Unrecognized cache manifest.")
  d<-readRDS(s$cs_summary);src<-sm$source;mf<-d$metadata$files
  stopifnot(is.data.frame(mf),all(c("file","bytes","modified")%in%names(mf)),
    !anyDuplicated(basename(src$path)),!anyDuplicated(mf$file),nrow(src)>0)
  j<-match(basename(src$path),mf$file)
  timestamp<-format(as.POSIXct(src$mtime,origin="1970-01-01",tz=s$source_mtime_tz),
    "%Y-%m-%d %H:%M:%S",tz=s$source_mtime_tz)
  check<-data.frame(file=basename(src$path),in_cs_snapshot=!is.na(j),
    bytes_match=src$bytes==mf$bytes[j],mtime_match=timestamp==mf$modified[j],
    path_match=src$path==file.path(d$metadata$settings$results_dir,basename(src$path)))
  if(anyNA(check)||!all(as.matrix(check[-1])))stop("CS summary does not match the cached source snapshot (names, paths, sizes or timestamps). No row selection performed.")
  if(is.data.frame(d$errors)&&nrow(d$errors))stop("CS summary contains extraction errors; use a complete matching CS summary.")
  if(!all(c("file","gene","status")%in%names(d$files))||anyDuplicated(d$files$file))stop("Invalid CS file audit.")
  j<-match(check$file,d$files$file)
  if(anyNA(j)||any(d$files$status[j]!="included"))stop("CS summary did not successfully inspect every cached source file.")
  required<-c("gene","tissue","component","cs","n_snps","purity","file","cs_coverage")
  if(!is.data.frame(d$results)||!all(required%in%names(d$results)))stop("CS summary is missing component or purity metadata.")
  cs<-d$results[d$results$file%in%check$file,,drop=FALSE]
  if(anyNA(cs[c("gene","tissue","component","file")])||anyDuplicated(hp_key(cs)))stop("Ambiguous CS component identities.")
  if(any(cs$component<1|cs$component!=floor(cs$component)))stop("Invalid CS component indices.")
  if(any(cs$gene!=d$files$gene[match(cs$file,d$files$file)]))stop("CS gene/file identities disagree.")
  audit<-d$audit[d$audit$file%in%check$file,,drop=FALSE]
  tissues<-if(is.null(s$tissues))sort(unique(audit$tissue))else s$tissues
  if(!length(tissues)||anyDuplicated(tissues)||!all(tissues%in%audit$tissue))stop("Unknown or duplicated requested tissue.")
  # Reported, nonempty CSs only; slots with no reported CS never enter this table.
  selected<-cs[cs$tissue%in%tissues & !is.na(cs$n_snps)&cs$n_snps>0 &
    is.finite(cs$purity)&cs$purity>s$purity_min,,drop=FALSE]
  selected<-selected[order(selected$file,selected$tissue,selected$component),,drop=FALSE]
  list(source_manifest=sm,cache_manifest=cm,summary=d,cs=selected,tissues=tissues,
    snapshot_check=check,audit=audit,source=src)
}
hp_plan<-function(s,ctx) {
  wanted<-ctx$tissues[ctx$tissues%in%ctx$cs$tissue]
  index_path<-file.path(s$cache_dir,"likelihood_index.csv")
  ix<-if(file.exists(index_path))read.csv(index_path,stringsAsFactors=FALSE)else data.frame()
  if(nrow(ix)&&!all(c("tissue","file")%in%names(ix)))stop("Malformed cached likelihood_index.csv.")
  # An old failed run has no index and only its first aggregated matrix.
  # If no complete matrix index exists, default to compact gene checkpoints.
  have_checkpoints<-dir.exists(file.path(s$cache_dir,"checkpoints/genes"))
  if(!nrow(ix)&&(s$input_mode=="tissue_matrices"||!have_checkpoints)) {
    files<-sort(list.files(file.path(s$cache_dir,"likelihoods"),pattern="^tissue_[0-9]+\\.rds$",full.names=TRUE))
    ix<-fc_bind(lapply(files,function(p)data.frame(tissue=readRDS(p)$tissue,file=p)))
  }
  matrix_ready<-!length(wanted)||(nrow(ix)>0&&!anyDuplicated(ix$tissue)&&all(wanted%in%ix$tissue))
  mode<-s$input_mode
  if(mode=="auto")mode<-if(matrix_ready)"tissue_matrices"else"gene_checkpoints"
  if(mode=="tissue_matrices") {
    if(!matrix_ready)stop("Not all requested tissues have assembled matrices. Use gene_checkpoints mode or supply a complete matrix cache.")
    paths<-if(length(wanted))vapply(ix$file[match(wanted,ix$tissue)],fc_path,"",root=s$cache_dir)else character()
    inputs<-if(length(paths))fc_signature(paths)else data.frame(path=character(),bytes=numeric(),mtime=numeric())
    return(list(mode=mode,inputs=inputs,tissues=wanted,source_indices=integer()))
  }
  ii<-sort(match(unique(ctx$cs$file),basename(ctx$source$path)))
  if(anyNA(ii))stop("CS source file is not part of the frozen cache.")
  paths<-file.path(s$cache_dir,"checkpoints/genes",sprintf("gene_%06d.rds",ii))
  inputs<-if(length(paths))fc_signature(paths)else data.frame(path=character(),bytes=numeric(),mtime=numeric())
  list(mode=mode,inputs=inputs,tissues=wanted,source_indices=ii)
}
hp_select_matrix<-function(x,cs,purity_min) {
  fc_validate_matrix(x)
  cs<-cs[cs$tissue==x$tissue,,drop=FALSE]
  if(anyDuplicated(hp_key(cs)))stop("Duplicate CS component keys.")
  if(!nrow(cs))return(NULL)
  jj<-match(hp_key(cs),hp_key(x$row_metadata))
  if(anyNA(jj))stop("A selected reported CS has no cached positive-variance likelihood row in ",x$tissue,
    ". Refusing to silently substitute or discard an unmatched component.")
  gg<-match(cs$gene,x$genes$gene)
  if(anyNA(gg)||!"source_file"%in%names(x$genes)||any(cs$file!=x$genes$source_file[gg]))stop("Cached gene/file identity does not match selected CSs.")
  if(any(!is.finite(cs$purity)|cs$purity<=purity_min|cs$n_snps<=0))stop("Invalid selected CS.")
  x$M<-x$M[jj,,drop=FALSE];x$row_metadata<-x$row_metadata[jj,,drop=FALSE]
  x$row_metadata$cs<-cs$cs;x$row_metadata$cs_purity<-cs$purity
  x$row_metadata$cs_n_snps<-cs$n_snps;x$row_metadata$cs_coverage<-cs$cs_coverage
  x$row_metadata$source_file<-cs$file
  x$genes<-x$genes[x$genes$gene%in%cs$gene,,drop=FALSE]
  if(is.data.frame(x$source_priors))x$source_priors<-x$source_priors[x$source_priors$gene%in%cs$gene,,drop=FALSE]
  x$selection<-list(rule="Reported nonempty CS, positive effect variance, strict min.abs.corr > purity_min",
    purity_min=purity_min,p_value_filter=NULL,bootstrap_population="Genes with at least one selected CS",
    likelihood_scope="Select entire cached effect likelihood rows; do not restrict the SNP sum to CS members.")
  fc_validate_matrix(x);x
}
hp_prepare<-function(s,ctx,plan,out) {
  marker<-file.path(out,"selection.rds")
  if(file.exists(marker)) {
    selected<-readRDS(marker)
    if(!identical(unname(tools::md5sum(file.path(out,selected$index$file))),selected$md5))stop("Selected likelihood matrices changed.")
    message("Reusing selected CS matrices; no gene checkpoints re-read.")
    return(selected)
  }
  parts<-setNames(vector("list",length(ctx$tissues)),ctx$tissues)
  if(plan$mode=="tissue_matrices") {
    for(i in seq_len(nrow(plan$inputs))) {
      x<-readRDS(plan$inputs$path[i]);z<-hp_select_matrix(x,ctx$cs,s$purity_min)
      if(!is.null(z))parts[[x$tissue]]<-list(z)
    }
  } else {
    by_file<-split(ctx$cs,ctx$cs$file)
    for(i in seq_len(nrow(plan$inputs))) {
      z<-readRDS(plan$inputs$path[i]);si<-plan$source_indices[i]
      if(!identical(z$source,ctx$source[si,,drop=FALSE])||!is.null(z$error)||is.null(z$value))stop("Invalid compact checkpoint: ",plan$inputs$path[i])
      cs<-by_file[[basename(ctx$source$path[si])]]
      for(tissue in unique(cs$tissue)) {
        a<-z$value$tissues[[tissue]]
        if(is.null(a))stop("Selected CS has no cached tissue fit: ",tissue," / ",z$value$gene)
        x<-list(tissue=tissue,grid=seq(-1,1,length.out=17),M=a$M,row_metadata=a$component[a$component$used,,drop=FALSE],
          genes=a$gene,source_priors=a$prior,baseline_data_loglik=0,definition=ctx$source_manifest$likelihood)
        chosen<-hp_select_matrix(x,cs,s$purity_min)
        parts[[tissue]][[length(parts[[tissue]])+1L]]<-chosen
      }
      if(i%%500L==0L||i==nrow(plan$inputs))message("Read compact CS-bearing gene checkpoints: ",i,"/",nrow(plan$inputs))
    }
  }
  index<-counts<-rows<-list()
  for(ti in seq_along(ctx$tissues)) {
    tissue<-ctx$tissues[ti];p<-parts[[tissue]]
    n_input<-sum(ctx$audit$tissue==tissue&ctx$audit$status=="ok")
    if(!length(p)) {
      counts[[ti]]<-data.frame(tissue,cached_fit_genes=n_input,genes=0L,components=0L,status="no_qualifying_CS");next
    }
    x<-p[[1]];x$M<-do.call(rbind,lapply(p,`[[`,"M"))
    x$row_metadata<-fc_bind(lapply(p,`[[`,"row_metadata"));x$genes<-fc_bind(lapply(p,`[[`,"genes"))
    x$source_priors<-fc_bind(lapply(p,`[[`,"source_priors"));fc_validate_matrix(x)
    expected<-ctx$cs[ctx$cs$tissue==tissue,,drop=FALSE]
    if(!setequal(hp_key(expected),hp_key(x$row_metadata)))stop("Incomplete CS row selection: ",tissue)
    rel<-sprintf("likelihoods/high_purity_cs/tissue_%03d.rds",ti);dest<-file.path(out,rel)
    if(file.exists(dest)) {if(!identical(readRDS(dest),x))stop("Partially selected matrix differs from source: ",tissue)}else fc_save(x,dest)
    index[[ti]]<-data.frame(tissue,file=rel,tissue_id=ti,genes=nrow(x$genes),components=nrow(x$M))
    counts[[ti]]<-data.frame(tissue,cached_fit_genes=n_input,genes=nrow(x$genes),components=nrow(x$M),status="selected")
    rows[[ti]]<-x$row_metadata
    message("Selected ",tissue,": ",nrow(x$M)," CS rows from ",nrow(x$genes)," genes")
  }
  if(nrow(plan$inputs)&&!identical(plan$inputs,fc_signature(plan$inputs$path)))stop("Cached likelihood inputs changed during selection.")
  index<-fc_bind(index);counts<-fc_bind(counts)
  if(!nrow(index))stop("No qualifying CSs in the requested tissues.")
  fc_write(index,file.path(out,"likelihood_index.csv"));fc_write(counts,file.path(out,"cs_counts_by_tissue.csv"))
  fc_write(fc_bind(rows),file.path(out,"selected_components.csv"))
  fc_write(ctx$snapshot_check,file.path(out,"source_snapshot_check.csv"))
  selected<-list(index=index,counts=counts,md5=unname(tools::md5sum(file.path(out,index$file))))
  fc_save(selected,marker);writeLines("Selected CS matrices complete; no raw gene fits read.",file.path(out,"PREPARE_COMPLETE.txt"))
  selected
}
