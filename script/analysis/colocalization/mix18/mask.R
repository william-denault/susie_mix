# Remove segmentally duplicated SNPs from the shared variant set. Freeze
# the original signal assignment, full eQTL mass and full GWAS BF denominator.
# The same 90% mass and 100-SNP criteria therefore remain meaningful.
mx_mask_gwas <- function(gwas, annotate) {
  stopifnot(inherits(gwas,"fc_gwas"))
  markers <- unique(unlist(lapply(gwas,"[[","snp"),use.names=FALSE))
  drop <- annotate(markers)[,"segmental_duplication"]
  stopifnot(length(drop)==length(markers),!anyNA(drop))
  clean <- gwas
  for (i in seq_along(clean)) {
    keep <- !drop[match(gwas[[i]]$snp,markers)]
    for (k in c("snp","reverse","lbf")) if (length(gwas[[i]][[k]]))
      clean[[i]][[k]] <- gwas[[i]][[k]][keep]
  }
  clean
}

# Only the high-purity, matched four-method sensitivity needs the raw
# Slider BFs. Read at most one checkpoint per gene and prior.
mx_slider_file <- function(ctx,id,method) {
  idx <- ctx$genes$index[match(id,ctx$genes$gene)]
  file <- sprintf("gene_%06d.rds",idx)
  path <- file.path(ctx$home,method,"iteration_001","results",file)
  receipt <- readRDS(file.path(ctx$home,method,"receipts",file))
  info <- file.info(path)
  stopifnot(isTRUE(receipt$complete),identical(receipt$run_id,ctx$run_id),
            identical(receipt$method,method),isTRUE(receipt$index==idx),
            isTRUE(receipt$gene==id),isTRUE(info$size==receipt$size),
            isTRUE(as.numeric(info$mtime)==receipt$mtime))
  z <- readRDS(path)
  stopifnot(isTRUE(z$complete),is.null(z[["error"]]),isTRUE(z$iteration==1L),
            isTRUE(z$gene==id),isTRUE(z$index==idx),identical(z$method,method),
            all(z$run_id==receipt$audit$source_run_id))
  z$tissues
}

mx_mask_slider <- function(rows,ctx,gene_id,joined,original,clean,config) {
  # Pair through the shared additive anchor. Skip unpaired signals.
  hs <- rows$coloc_changes
  if (!NROW(hs)) return(NULL)
  tasks <- hs[scope=="purity_gt_0.5" & comparison=="matched" & status=="ok"]
  if (!nrow(tasks)) return(NULL)
  tissues <- unique(tasks$tissue)
  rbindlist(lapply(c("npmle","unimodal"),function(arm) {
    z <- mx_slider_file(ctx,gene_id,arm)
    rbindlist(lapply(tissues,function(t) {
      reg <- ff_region(gene_id,t,arm,joined[[t]],z[[t]],tasks$locus[1],.5)
      if (reg$audit$status!="comparable" || !reg$audit$n_matched_cs) return(NULL)
      pairs <- function(g) {
        p <- fc_analyze(reg,g,config)$coloc_pairs
        p[model=="slider" & class=="shared",
          .(gene,tissue,trait,signal=as.character(signal),model=arm,cs,status,H4,top_snp,top_pp,n_common)]
      }
      a <- pairs(original)
      b <- if (identical(original,clean)) copy(a) else pairs(clean)
      stopifnot(identical(a[,1:6],b[,1:6]))
      b[,unmasked_H4:=a$H4]
      b
    }))
  }))
}

mx_mask_join <- function(x,rows) {
  keys <- c("gene","tissue","trait","signal","model","cs")
  a <- copy(rows$masked_pairs[scope=="purity_gt_0.5"])
  b <- copy(rows$coloc_pairs[scope=="purity_gt_0.5"])
  stopifnot(identical(a[,..keys],b[,..keys]))
  a[,unmasked_H4:=b$H4]
  vars <- c("status","H4","top_snp","top_pp","n_common")
  cols <- c(keys,vars,"unmasked_H4")
  q <- rbindlist(list(a[,..cols],rows$masked_slider),use.names=TRUE)
  q[,signal:=as.character(signal)]
  stopifnot(!anyDuplicated(q,by=keys))
  for (arm in c("additive","mix","npmle","unimodal")) {
    d <- x[,.(gene,tissue,trait,signal=as.character(signal),model=arm,cs=get(paste0(arm,"_cs")))]
    hit <- q[d,on=keys]
    stopifnot(nrow(hit)==nrow(d),!anyNA(hit$status),
              all(abs(hit$unmasked_H4-x[[paste0(arm,"_H4")]])<1e-8))
    for (k in vars) set(x,j=paste0(arm,"_clean_",k),value=hit[[k]])
  }
  x[,assessable_after_mask:=is.finite(additive_clean_H4) & is.finite(mix_clean_H4) &
        is.finite(npmle_clean_H4) & is.finite(unimodal_clean_H4)]
  x[]
}

mx_mask_summary <- function(x,threshold) {
  # Use a common denominator to distinguish H4 losses from missing support.
  rbindlist(lapply(c("original","clean_sets","clean_sets_and_snps"),function(analysis) {
    d <- x[analysis=="original" | all_sets_clean]
    keep <- analysis!="clean_sets_and_snps" | d$assessable_after_mask
    pre <- if (analysis=="clean_sets_and_snps") "_clean_" else "_"
    rbindlist(lapply(c("additive","mix","npmle","unimodal"),function(arm) {
      q <- data.table(trait=d$trait,eligible=keep,H4=d[[paste0(arm,pre,"H4")]],
                      before=d[[paste0(arm,"_H4")]],locus=d$locus)
      q[,.(analysis=analysis,model=arm,matched=.N,assessable=sum(eligible),
          loci=uniqueN(locus[eligible]),supported=sum(H4[eligible]>=threshold),
          gains=sum(before[eligible]<threshold & H4[eligible]>=threshold),
          losses=sum(before[eligible]>=threshold & H4[eligible]<threshold)),by=trait]
    }))
  }))
}
