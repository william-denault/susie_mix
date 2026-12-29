# Recovery of the 22 December MIX comparison. No change to any fit.
# A gene may contribute comparisons only if represented in the verified
# paired archive. The original MIX and additive records stay immutable.
rc_parent <- "775a3f3063e2bd32a134ce74390bf8ff"

rc_save <- function(x, path) {
  tmp <- tempfile(tmpdir=dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x,tmp)
  stopifnot(!file.exists(path),file.rename(tmp,path))
}

rc_manifest <- function(context,run,support) {
  a <- fread(file.path(run,"all_reported","regions.csv"),
             select=c("gene","tissue","method","status","additive_status"))
  m <- as.data.table(context$manifest)[,.(chunk,gene)]
  ledger <- rbindlist(lapply(unique(m$chunk),function(k) {
    d <- fread(file.path(context$iteration_dir,"completed",sprintf("chunk_%03d.csv",k)),
               select=c("gene","status"))
    stopifnot(identical(d$gene,m[chunk==k,gene]))
    d
  }))
  stopifnot(!anyDuplicated(ledger$gene),setequal(m$gene,ledger$gene),
            all(ledger$status %in% c("finished","gene_error")),
            all(support$gene %in% m$gene))
  m[,em_status:=ledger$status[match(gene,ledger$gene)]]
  eligible <- support[,.(n_pairs=.N),by=gene]
  m[,pairs:=eligible$n_pairs[match(gene,eligible$gene)]]
  m[is.na(pairs),pairs:=0L]
  m[,reason:="eligible"]
  m[em_status=="gene_error",reason:="MIX gene error"]
  missing <- m[pairs==0 & em_status=="finished",gene]
  d <- a[gene %chin% missing]
  stopifnot(!any(d$status=="comparable"),setequal(d$gene,missing))
  bad <- unique(d[additive_status=="invalid_fit" & tissue=="error",gene])
  mismatch <- unique(d[status=="sample_mismatch",gene])
  empty <- setdiff(missing,c(bad,mismatch))
  stopifnot(identical(mismatch,"ENY2"),
            all(d[gene %chin% c(bad,empty),status]=="fit_unavailable"),
            all(d[gene %chin% empty,additive_status]=="missing_tissue"),
            nrow(d[gene=="ENY2" & status=="sample_mismatch"])==40L)
  m[gene %chin% bad,reason:="Additive gene error"]
  m[gene %chin% empty,reason:="No additive tissues"]
  m[gene %chin% mismatch,reason:="Incompatible samples and predictor maps"]
  stopifnot(nrow(m)==18468L,sum(m$pairs)==398256L,
            sum(as.numeric(support$n_common_snps))==838081571,
            all((m$reason=="eligible")==(m$pairs>0L)),
            m[pairs>0,.N]==14802L,m[em_status=="gene_error",.N]==851L,
            length(bad)==2802L,length(empty)==12L,
            m[gene=="DDX46",reason]=="Additive gene error")
  m[]
}

rc_record <- function(b,id,reason) {
  if (reason=="No additive tissues" && is.list(b) && length(b)==0L)
    return("Empty tissue list")
  if (reason=="Additive gene error" && is.list(b) && length(b)==2L &&
      setequal(names(b),c("gene","error")) &&
      isTRUE(as.character(b[["gene"]])==id) && is.character(b[["error"]]) &&
      length(b[["error"]])==1L && !is.na(b[["error"]]) && nzchar(b[["error"]]))
    return(gsub("[\r\n]+"," ",b[["error"]]))
  stop("Unexpected additive record for ",id,". Inspect before proceeding.")
}

rc_verify_records <- function(m,context) {
  d <- copy(m[pairs==0])
  d[,detail:="Iteration 018 completion ledger"]
  j <- which(d$reason %in% c("Additive gene error","No additive tissues"))
  files <- file.path(context$baseline_dir,paste0(d$gene[j],".rds"))
  details <- vapply(seq_along(j),function(i)
    rc_record(readRDS(files[i]),d$gene[j[i]],d$reason[j[i]]),character(1))
  d[j,detail:=details]
  issue <- tryCatch({
    em_join_gene(file.path(context$iteration_dir,"results","ENY2.rds"),context)
    ""
  },error=conditionMessage)
  if (!identical(issue,"Original and EM predictor maps differ: ENY2 / Adipose Tissue"))
    stop("ENY2 diagnostic changed. Check both fits before proceeding. ",issue)
  d[gene=="ENY2",detail:=issue]
  d[]
}

rc_logs <- function(m,dir) {
  failed <- rbindlist(lapply(1:64,function(i) {
    f <- file.path(dir,sprintf("mx18_65717572_%d.log",i))
    lines <- trimws(readLines(f,warn=FALSE))
    if (any(lines==paste("Finished worker",i))) {
      stopifnot(!any(lines=="Execution halted"))
      return(NULL)
    }
    last <- tail(grep("^Processing chunk [0-9]+$",lines,value=TRUE),1L)
    msg <- grep("^Original (gene result is unavailable for comparison|and EM predictor maps differ): ",lines,value=TRUE)
    if (length(msg)!=1L || length(last)!=1L || !any(lines=="Execution halted"))
      stop("Unclassified worker failure, inspect ",f)
    k <- as.integer(sub("^Processing chunk ","",last))
    id <- sub(" / .*","",sub("^[^:]+: ","",msg))
    expected_reason <- if (grepl("predictor maps",msg)) "Incompatible samples and predictor maps" else "Additive gene error"
    stopifnot((k-1L)%%64L+1L==i,m[gene==id & chunk==k & pairs==0 & reason==expected_reason,.N]==1L)
    data.table(task=i,chunk=k,gene=id,diagnostic=msg)
  }))
  stopifnot(nrow(failed)==58L,failed[task==14 & gene=="ENY2",.N]==1L,
            failed[task==1 & gene=="DDX46",.N]==1L)
  failed
}

# Check exact IDs and denominators even for migrated chunks. A missing
# eligible pair must never be reported as a gene with zero credible sets.
rc_check <- function(tables,ids,support) {
  p <- support[gene %chin% ids]
  needed <- c("gene","tissue")
  for (nm in c("regions","sd_regions")) {
    z <- as.data.table(tables[[nm]])
    if (!nrow(p) && !nrow(z)) next
    if (nrow(z)!=nrow(p) || anyDuplicated(z,by=needed))
      stop("Unexpected ",nm," count near ",ids[1],". Expected ",nrow(p)," got ",nrow(z))
    idx <- z[p,on=needed,which=TRUE]
    stopifnot(!anyNA(idx),!anyDuplicated(idx))
    if (nm=="regions") {
      stopifnot(all(z$n_snps[idx]==p$n_common_snps),all(z$n_ind[idx]==p$n_samples_additive))
    } else stopifnot(all(z$tested[idx]==p$n_common_snps))
  }
  invisible(TRUE)
}

rc_migrate <- function(old,old_stamp,new_stamp,ids,support,checksum) {
  stopifnot(identical(old$stamp,old_stamp),identical(old$genes,ids),
            is.list(old$tables),!is.null(old$tables))
  rc_check(old$tables,ids,support)
  list(stamp=new_stamp,genes=ids,tables=old$tables,
       inherited=list(key=rc_parent,stamp=old_stamp,md5=checksum))
}

rc_audit <- function(context,run,support,stamp,old_stamp,summary_dir,result) {
  audit <- file.path(result,"recovery")
  dir.create(audit,recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(summary_dir,"chunks"),recursive=TRUE,showWarnings=FALSE)
  m <- rc_manifest(context,run,support)
  print(m[,.(genes=.N,pairs=sum(pairs)),by=reason])
  fwrite(m,file.path(audit,"gene_eligibility.csv"))
  failed <- rc_logs(m,file.path(dirname(result),"logs"))
  fwrite(failed,file.path(audit,"worker_failures.csv"))
  excluded <- rc_verify_records(m,context)
  fwrite(excluded,file.path(audit,"unpaired_genes.csv"))
  old_dir <- file.path(dirname(summary_dir),rc_parent,"chunks")
  ix <- sort(unique(m$chunk))
  names_rds <- sprintf("chunk_%03d.rds",ix)
  old <- file.path(old_dir,names_rds)
  paths <- file.path(summary_dir,"chunks",names_rds)
  found <- file.exists(old)
  expected <- vapply(ix,function(k) {
    issue <- failed$chunk[failed$task==(k-1L)%%64L+1L]
    !length(issue) || k<issue
  },logical(1))
  stopifnot(sum(found)==100L,all(found==expected))
  md <- rep(NA_character_,length(ix))
  md[found] <- unname(tools::md5sum(old[found]))
  stopifnot(!anyNA(md[found]))
  for (i in which(found | file.exists(paths))) {
    ids <- m[chunk==ix[i],gene]
    if (!file.exists(paths[i])) {
      migrated <- rc_migrate(readRDS(old[i]),old_stamp,stamp,ids,support,md[i])
      rc_save(migrated,paths[i])
      rm(migrated)
    } else {
      prior <- readRDS(paths[i])
      stopifnot(identical(prior$stamp,stamp),identical(prior$genes,ids))
      if (found[i]) stopifnot(identical(prior$inherited$md5,md[i]))
      rc_check(prior$tables,ids,support)
      rm(prior)
    }
  }
  fwrite(data.table(chunk=ix,parent=rc_parent,from_parent=found,md5=md),
         file.path(audit,"checkpoint_sources.csv"))
  plan <- list(stamp=stamp,genes=m$gene,keep=m$gene[m$pairs>0],excluded=excluded$gene,
               reason=excluded$reason)
  ready <- file.path(summary_dir,"recovery_ready.rds")
  if (file.exists(ready)) stopifnot(identical(readRDS(ready),plan)) else rc_save(plan,ready)
  message("Verified ",nrow(failed)," failures and ",sum(found)," archived checkpoints. ",
          sum(!file.exists(paths))," chunks remaining.")
}

rc_read <- function(summary_dir,stamp,manifest,support) {
  plan <- readRDS(file.path(summary_dir,"recovery_ready.rds"))
  stopifnot(identical(plan$stamp,stamp),identical(plan$genes,manifest$gene),
            setequal(plan$keep,support$gene),!length(intersect(plan$excluded,support$gene)),
            setequal(plan$excluded,setdiff(manifest$gene,plan$keep)))
  plan
}

rc_process <- function(id,plan,process) {
  j <- match(id,plan$excluded)
  if (!is.na(j)) return(list(exclusions=data.frame(gene=id,tissue=NA_character_,
                                                   reason=plan$reason[j])))
  if (!id %in% plan$keep) stop("Gene absent from the audit ",id)
  tryCatch(process(id),error=function(e) stop("Eligible gene ",id,": ",conditionMessage(e),call.=FALSE))
}
