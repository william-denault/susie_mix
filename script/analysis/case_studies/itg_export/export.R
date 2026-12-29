# Aggregate-only report. Start from the original susie_mix root on RCC.
variant <- "chr16_31393250_T_C_b38_T"

# Capture the QC decision before em_extract discards the per-SNP audit.
# Retain the original PLINK column name as a stable key even after a flip.
orientation <- function(raw, qc) {
  id <- grep("^chr16_31393250_T_C_b38_",colnames(raw),value=TRUE)
  stopifnot(identical(id,variant),id %in% colnames(qc$X))
  a <- qc$audit[qc$audit$snp==id,,drop=FALSE]
  x <- raw[,id]
  flip <- mean(x)>1
  expected <- if (flip) 2-x else x
  stopifnot(nrow(a)==1L,a$complete,a$passed_global_qc,
            a$flipped_to_minor==flip,all(expected==qc$X[,id]),
            same(mean(expected)/2,a$maf_global),a$maf_global<=.5)
  data.frame(rsid="rs8050500",scan_key=id,plink_counted="T",
             global_flip=flip,fit_counted=if(flip) "C" else "T",
             global_n=length(x),plink_freq=mean(x)/2,fit_freq=mean(expected)/2)
}

read_gene <- function(shared) {
  impl <- shared$impl
  original <- impl$ia_qc
  on.exit(impl$ia_qc <- original)
  audit <- NULL
  impl$ia_qc <- function(X,...) {
    z <- original(X,...)
    stopifnot(is.null(audit))
    audit <<- orientation(X,z)
    z
  }
  g <- cp_gene_inputs(shared,"ITGAD")
  stopifnot(!is.null(audit))
  list(g=g,audit=audit)
}

groups <- function(x,y) {
  stopifnot(length(x)==length(y),all(x %in% 0:2),all(is.finite(y)))
  n <- tabulate(1L+x,nbins=3L)
  # A small cell never reveals its mean or a contrast containing that mean.
  mu <- vapply(0:2,function(i) if(n[i+1L]>=5L) mean(y[x==i]) else NA_real_,0.0)
  data.frame(n0=n[1],n1=n[2],n2=n[3],mean0=mu[1],mean1=mu[2],mean2=mu[3],
             midpoint_gap=mu[2]-(mu[1]+mu[3])/2)
}

measure <- function(f,ids,model,ref) {
  j <- match(variant,ids)
  stopifnot(length(ids)==ncol(f$alpha),!anyDuplicated(ids))
  p <- sem_pip(f)[j]
  cs <- sem_cs(f)
  hit <- which(vapply(f$sets$cs,function(x) j %in% x,logical(1)))
  hp <- hit[which(cs$purity[hit]>.5)]
  stopifnot(nrow(cs)==ref[[paste0(model,"_sets")]],
            length(hit)==ref[[paste0(model,"_memberships")]],
            length(hp)==ref[[paste0(model,"_hp")]])
  known <- ref[[paste0(model,"_pip")]]
  if (!is.na(known)) stopifnot(same(p,known),j %in% cs$lead_index)
  z <- data.frame(pip=p,sets=nrow(cs),member=length(hit),hp_member=length(hp))
  names(z) <- paste0(model,"_",names(z))
  z
}

one <- function(g,t,zz,add,ref) {
  d <- make_design(g,t,zz$npmle$settings)
  ids <- colnames(d$X)
  donors <- rownames(d$X)
  x <- g$X[donors,variant]
  stopifnot(nrow(ref)==1L,ref$n==length(x),ref$p==length(ids))
  z <- data.frame(gene="ITGAD",tissue=t,n=length(x),p=length(ids),
                  retained=variant %in% ids,
                  shared_with_liver=sum(donors %in% zz$npmle$tissues$Liver$sample_ids),
                  groups(x,d$y))
  for (method in names(zz)) {
    v <- zz[[method]]$tissues[[t]]
    f <- check_slider(v,d)
    z <- cbind(z,measure(f,ids,method,ref))
  }
  a <- add[[t]]
  n <- if (length(a$n_ind)) a$n_ind else a$n
  if (!length(n) || is.na(n)) n <- length(a$sample_ids)
  ai <- sem_snps(a$susie_add,a$add_predictor_map)
  stopifnot(n==nrow(d$X),setequal(ai,ids))
  cbind(z,measure(a$susie_add,ai,"additive",ref))
}

run <- function() {
  source("itg_export/helpers.R")
  job <- Sys.getenv("SLURM_JOB_ID")
  stopifnot(grepl("^[0-9]+$",job))
  out <- file.path("summary/analysis",paste0("itg_export_",job))
  stopifnot(!file.exists(out))
  home <- "slider_fit_npmle_unimod"
  cur <- file.path(home,"current")
  manifest <- file.path(cur,"manifest.rds")
  m <- readRDS(manifest)
  methods <- c("npmle","unimodal")
  leaf <- "gene_007472.rds"
  code <- c("scan/scan_core.R","scan/fit_helpers.R")
  paths <- c(manifest=manifest,release="itg_export/SHA256SUMS",
             covariates=file.path(m$cache,"inputs/covariates.rds"),
             gene=file.path(m$cache,"inputs/genes",leaf),additive="results/ITGAD.rds",
             setNames(file.path(home,"runtime",code),code),
             setNames(file.path(cur,methods,"iteration_001/results",leaf),methods))
  hashes <- setNames(unname(tools::md5sum(paths)),names(paths))
  stopifnot(!anyNA(hashes),all(code %in% names(m$code)),
            all(hashes[code]==m$code[code]),length(m$tissues)==27L,
            !anyDuplicated(m$tissues),m$genes$index[match("ITGAD",m$genes$gene)]==7472)
  shared <- cp_load_inputs(home)
  gene <- read_gene(shared)
  ref <- read.csv("itg_export/checks.csv",na.strings="")
  stopifnot(nrow(ref)==27L,setequal(m$tissues,ref$tissue))
  add <- readRDS(paths[["additive"]])
  zz <- setNames(lapply(methods,function(method) {
    obj <- readRDS(paths[[method]])
    stopifnot(obj$gene=="ITGAD",obj$method==method,isTRUE(obj$complete),
              obj$index==7472,obj$input_md5==hashes[["gene"]],
              setequal(names(obj$tissues),m$tissues))
    obj
  }),methods)
  tab <- do.call(rbind,lapply(m$tissues,function(t)
    one(gene$g,t,zz,add,ref[ref$tissue==t,,drop=FALSE])))
  stopifnot(nrow(tab)==27L,all(tab$n0+tab$n1+tab$n2==tab$n),
            all(tab[tab$tissue=="Liver",c("n0","n1","n2")]==c(44,71,25)),
            identical(unname(hashes),unname(tools::md5sum(paths))))
  if(!dir.create(out,recursive=TRUE,showWarnings=FALSE,mode="0700")) stop("Output exists")
  save_csv <- function(z,name) write.csv(z,file.path(out,name),row.names=FALSE,na="")
  save_csv(gene$audit,"alleles.csv")
  save_csv(tab,"tissues.csv")
  save_csv(data.frame(source=names(hashes),md5=unname(hashes)),"inputs.csv")
  writeLines(c(paste("RCC",job),R.version.string,
               paste("data.table",packageVersion("data.table"))),file.path(out,"COMPLETE"))
}
if (sys.nframe()==0L) run()
