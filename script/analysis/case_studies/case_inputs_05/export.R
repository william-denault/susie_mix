#!/usr/bin/env Rscript
# A read-only extraction from the original GTEx v8 fits. Keep outputs private.
kit <- "case_inputs_05"
source(file.path(kit,"helpers.R"),local=TRUE)

load_references <- function(folder=kit) {
  files <- c("regions","sets","calls")
  setNames(lapply(files,function(f) read.csv(file.path(folder,paste0(f,".csv")),
    stringsAsFactors=FALSE,check.names=FALSE)),files)
}

get_case <- function(ref,g,t) {
  lapply(ref,function(x) x[x$gene==g & x$tissue==t,,drop=FALSE])
}

# Preserve all SNPs and all sets, including sets failing the purity filter.
# A SNP belonging to two sets has one PIP and two membership rows.
fit_tables <- function(g,t,model,f,ids,ref) {
  p <- sem_pip(f)
  bp <- sem_coordinates(ids)$position
  stopifnot(length(p)==length(ids),all(is.finite(bp)),all(is.finite(p)),all(p>=0 & p<=1),
            !anyNA(ids),!anyDuplicated(ids))
  regional <- data.frame(gene=g,tissue=t,model=model,snp=ids,bp=bp,pip=p)
  cs <- sem_cs(f)
  key <- if(model=="npmle") "slider" else "additive"
  s <- ref$sets[ref$sets$model==key,,drop=FALSE]
  stopifnot(nrow(cs)==nrow(s),nrow(cs)==ref$regions[[paste0("reported_n_cs_",key)]],
            sum(cs$purity>.5)==ref$regions[[paste0("n_cs_",key)]])
  members <- sem_bind(lapply(seq_len(nrow(cs)),function(i) {
    j <- f$sets$cs[[i]]
    lead <- cs$lead_index[i]
    r <- s[s$cs==cs$cs[i],,drop=FALSE]
    stopifnot(nrow(r)==1L,length(j)==r$n_snps,
              setequal(ids[j],strsplit(r$members,";",fixed=TRUE)[[1L]]),
              ids[lead]==r$lead_snp,abs(p[lead]-r$lead_pip)<1e-8,
              abs(cs$purity[i]-r$purity)<1e-8)
    data.frame(gene=g,tissue=t,model=model,cs=cs$cs[i],snp=ids[j],
               bp=bp[j],pip=p[j],lead=j==lead,purity=cs$purity[i],n_snps=length(j))
  }))
  list(regional=regional,members=members)
}

plot_tables <- function(g,t,leads,e,ref) {
  r <- ref$calls[match(leads$cs,ref$calls$cs),,drop=FALSE]
  stopifnot(nrow(leads)==nrow(ref$calls),all(leads$lead_snp==r$lead_snp),
            all(abs(leads$lead_delta_mean-r$lead_delta_mean)<1e-7),
            all(abs(leads$lead_lfsr-r$lead_lfsr)<1e-7),all(abs(leads$cs_lfsr-r$cs_lfsr)<1e-7))
  points <- boxes <- vector("list",nrow(leads))
  for(i in seq_len(nrow(leads))) {
    k <- e$column[i]
    x <- e$g[,k]; y <- e$y[,k]
    count <- tabulate(x+1L,nbins=3L)
    stopifnot(all(count==as.numeric(unlist(r[i,c("lead_n0","lead_n1","lead_n2")]))),
              all(count>0),length(x)==ref$regions$n_slider,all(is.finite(y)))
    # Break any dependence on donor order. No subject key leaves the input step.
    j <- order(x,y)
    points[[i]] <- data.frame(gene=g,tissue=t,cs=leads$cs[i],lead_snp=leads$lead_snp[i],
                             genotype=x[j],expression=y[j],row.names=NULL)
    boxes[[i]] <- sem_bind(lapply(0:2,function(a) {
      z <- y[x==a]
      b <- grDevices::boxplot.stats(z,do.conf=FALSE,do.out=FALSE)$stats
      data.frame(gene=g,tissue=t,cs=leads$cs[i],lead_snp=leads$lead_snp[i],genotype=a,
        n=length(z),lo=b[1],q1=b[2],median=b[3],q3=b[4],hi=b[5],mean=mean(z),row.names=NULL)
    }))
  }
  list(points=sem_bind(points),boxes=sem_bind(boxes))
}

extract_case <- function(g,t,gene,slider,add,ref) {
  n <- ref$regions$n_slider
  f <- slider$fit_slide_prior
  a <- add$susie_add
  ids <- sem_validate_slider(f,slider$predictor_map)
  aid <- sem_snps(a,add$add_predictor_map)
  nadd <- if(length(add$n_ind)) add$n_ind else add$n
  if(!length(nadd)) nadd <- length(add$sample_ids)
  stopifnot(nrow(ref$regions)==1L,n==nadd,n==length(slider$sample_ids),
            !anyDuplicated(slider$sample_ids),length(ids)==ref$regions$n_common_snps,
            setequal(ids,aid))
  if(length(add$sample_ids))
    stopifnot(identical(as.character(add$sample_ids),as.character(slider$sample_ids)))
  first <- fit_tables(g,t,"additive",a,aid,ref)
  second <- fit_tables(g,t,"npmle",f,ids,ref)
  leads <- sem_cs_rows(f,slider$predictor_map,g,t,list(high_purity=.5))
  stopifnot(nrow(leads)>0,all(leads$purity>.5))
  # Reuse the same response reconstruction and joint beta/delta coefficients
  # as the original GTEx case panels, including the tissue and SNP-order checks.
  e <- cp_expression(gene,g,t,slider,ids,leads)
  tab <- plot_tables(g,t,leads,e,ref)
  tab$regional <- rbind(first$regional,second$regional)
  tab$members <- sem_bind(list(first$members,second$members))
  snps <- sort(unique(tab$members$snp[tab$members$lead]))
  tab$r2 <- data.frame()
  if(length(snps)>1L) {
    R <- cor(gene$X[as.character(slider$sample_ids),snps,drop=FALSE])^2
    z <- which(upper.tri(R),arr.ind=TRUE)
    stopifnot(all(is.finite(R)),all(R<=1+1e-8))
    tab$r2 <- data.frame(gene=g,tissue=t,snp1=snps[z[,1]],snp2=snps[z[,2]],r2=R[z],row.names=NULL)
  }
  tab$audit <- data.frame(gene=g,tissue=t,n=n,p=length(ids),n_points=nrow(tab$points),
     n_regional=nrow(tab$regional),n_members=nrow(tab$members),
     additive_match=if(length(add$sample_ids)) "ids" else "counts_only",
     expression=if(nrow(leads)>1L) "other_leads_removed" else "normalized",
     additive_converged=isTRUE(a$converged),npmle_converged=isTRUE(f$converged))
  tab
}

inputs <- function(genes) {
  home <- "slider_fit_npmle_unimod"
  cur <- file.path(home,"current")
  manifest <- file.path(cur,"manifest.rds")
  m <- readRDS(manifest)
  code <- c("scan/scan_core.R","scan/fit_helpers.R")
  scripts <- file.path(home,"runtime",code)
  stopifnot(all(code %in% names(m$code)),all(unname(tools::md5sum(scripts))==unname(m$code[code])))
  files <- setNames(c(manifest,file.path(m$cache,"inputs","covariates.rds"),
                      file.path(kit,"SHA256SUMS"),scripts),c("manifest","covariates","kit",code))
  for(g in genes) {
    idx <- m$genes$index[match(g,m$genes$gene)]
    stopifnot(length(idx)==1L,!is.na(idx))
    leaf <- sprintf("gene_%06d.rds",idx)
    files[paste(g,"input")] <- file.path(m$cache,"inputs","genes",leaf)
    files[paste(g,"npmle")] <- file.path(cur,"npmle","iteration_001","results",leaf)
    files[paste(g,"additive")] <- file.path("results",paste0(g,".rds"))
  }
  missing <- names(files)[!file.exists(files)]
  if(length(missing)) stop("Missing deployed inputs for ",paste(missing,collapse=", "),
                           ". Run from the original Midway susie_mix directory.")
  hashes <- setNames(unname(tools::md5sum(files)),names(files))
  stopifnot(!anyNA(hashes))
  list(shared=cp_load_inputs(home),paths=files,hashes=hashes)
}

one_gene <- function(g,ref,src) {
  m <- src$shared$m
  ts <- ref$regions$tissue[ref$regions$gene==g]
  gene <- cp_gene_inputs(src$shared,g)
  fit <- readRDS(src$paths[[paste(g,"npmle")]])
  add <- readRDS(src$paths[[paste(g,"additive")]])
  stopifnot(isTRUE(fit$complete),fit$gene==g,fit$method=="npmle",
            fit$index==m$genes$index[match(g,m$genes$gene)],
            fit$input_md5==src$hashes[[paste(g,"input")]],all(ts %in% names(fit$tissues)),
            all(ts %in% names(add)))
  lapply(ts,function(t) {
    message("[",match(TRUE,ref$regions$gene==g & ref$regions$tissue==t),"/10] ",g," / ",t)
    extract_case(g,t,gene,fit$tissues[[t]],add[[t]],get_case(ref,g,t))
  })
}

run <- function() {
  job <- Sys.getenv("SLURM_JOB_ID")
  stopifnot(grepl("^[0-9]+$",job))
  out <- file.path("summary/analysis",paste0(kit,"_",job))
  stopifnot(!file.exists(out))
  ref <- load_references()
  genes <- unique(ref$regions$gene)
  stopifnot(length(genes)==8L,nrow(ref$regions)==10L,nrow(ref$calls)==19L,
            !anyDuplicated(ref$regions[c("gene","tissue")]))
  src <- inputs(genes)
  data <- list()
  for(g in genes) {
    data <- c(data,one_gene(g,ref,src))
    gc(FALSE)
  }
  stopifnot(identical(unname(src$hashes),unname(tools::md5sum(src$paths))))
  tables <- lapply(setNames(names(data[[1]]),names(data[[1]])),function(k) sem_bind(lapply(data,"[[",k)))
  stopifnot(nrow(tables$audit)==10L,nrow(tables$points)==5927L,nrow(tables$boxes)==57L,
            nrow(tables$regional)==56666L,nrow(tables$members)==sum(ref$sets$n_snps),
            sum(tables$members$lead)==nrow(ref$sets),sum(tables$boxes$n)==nrow(tables$points))
  tables$inputs <- data.frame(source=names(src$hashes),md5=unname(src$hashes))
  if(!dir.create(out,recursive=TRUE,mode="0700",showWarnings=FALSE)) stop("Cannot create ",out)
  for(k in names(tables)) write.csv(tables[[k]],file.path(out,paste0(k,".csv")),row.names=FALSE,na="")
  writeLines(c(paste("SLURM job",job),R.version.string,
               "Controlled-access GTEx plot data. Keep under the study's approved access conditions."),
             file.path(out,"COMPLETE"))
  message("Original-data tables verified at ",out)
}

if(sys.nframe()==0L) run()

