args <- commandArgs(TRUE)
if(length(args)<2L)stop("Expected action and run directory")
mode <- args[1];root <- normalizePath(args[2],winslash="/",mustWork=TRUE)
source(file.path(root,"code/scan_core.R"),local=TRUE)
if(!requireNamespace("data.table",quietly=TRUE))stop("R module must provide data.table")
data.table::setDTthreads(1L)
fingerprint <- readLines(file.path(root,"CONFIG_SHA256"),warn=FALSE)
settings <- list(min_maf=.05,hwe_threshold=1e-8,min_samples=50L,min_allele_count=5L,
                 cis_window=5e5,scaled_beta_variance=.2,delta_grid=ia_grid(),delta_prior=rep(1/17,17))

setup <- function() {
  if(file.exists(file.path(root,"inputs/READY.rds")))return(invisible(NULL))
  cfg <- read.delim(file.path(root,"settings.tsv"),stringsAsFactors=FALSE,colClasses="character")
  get <- function(key)cfg$value[match(key,cfg$key)]
  datadir <- get("datadir");model <- readRDS(file.path(root,"inputs/source_model.rds"))
  genes <- as.character(model$genes)
  if(!length(genes)||anyDuplicated(genes)||anyNA(genes))stop("Invalid source gene list")
  paths <- file.path(datadir,c("GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz",
    "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz",
    "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz",
    "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz",
    "plink2",paste0("GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv",c(".bed",".bim",".fam"))))
  if(any(!file.exists(paths)))stop("Missing GTEx inputs: ",paste(paths[!file.exists(paths)],collapse=", "))
  ia_csv(data.frame(path=paths,bytes=file.info(paths)$size,mtime=as.numeric(file.info(paths)$mtime)),file.path(root,"inputs/data_manifest.csv"))
  if(system2(paths[5],"--version",stdout=file.path(root,"logs/plink_version.txt"),stderr=file.path(root,"logs/plink_version.err"))!=0L)stop("PLINK cannot execute on Midway3")
  cov1 <- read.table(paths[1],header=TRUE,sep="\t",stringsAsFactors=FALSE)
  cov2 <- read.table(paths[2],header=TRUE,sep="\t",quote="",stringsAsFactors=FALSE)
  cov2$SUBJID <- substr(cov2$SAMPID,1,10)
  cov <- merge(cov1,cov2,by="SUBJID")
  cov <- cov[c("SUBJID","SAMPID","SEX","AGE","SMTS","SMTSD","SMGEBTCHT","SMAFRZE")]
  cov <- cov[cov$SMAFRZE=="RNASEQ",,drop=FALSE];cov$SEX <- cov$SEX-1
  # Same parser/annotation rules as the original scan, with gzip via system gzip.
  fread <- function(file,...)ia_read(file,...)
  source(file.path(root,"code/get_gene_annotations.R"),local=TRUE)
  annotation <- get_gene_annotations(paths[4])
  cat("Reading expression matrix once for all genes.\n");flush.console()
  expression <- ia_read(paths[3],sep="\t",skip=2,header=TRUE,showProgress=FALSE)
  info <- as.data.frame(expression[,1:2,with=FALSE])
  samples <- names(expression)[-(1:2)]
  ids <- intersect(cov$SAMPID,samples);cov <- cov[match(ids,cov$SAMPID),,drop=FALSE]
  # Library size includes every expression row, matching the original scan.
  total <- vapply(expression[,ids,with=FALSE],sum,numeric(1),na.rm=TRUE)
  cov$total_read_count <- unname(total)
  tissue_names <- sort(unique(as.character(cov$SMTS)))
  ia_save(cov,file.path(root,"inputs/covariates.rds"))
  map <- model$map
  manifest <- lapply(seq_along(genes),function(i) {
    gene <- genes[i];m <- if(is.null(map))data.frame()else map[map$gene==gene,,drop=FALSE]
    symbol <- if(nrow(m))m$expression_symbol[1]else gene
    ex <- which(info$Description==symbol)
    an <- if(nrow(m))which(sub("\\.[0-9]+$","",annotation$ensembl)==m$stable_id[1])else which(annotation$gene_name==gene)
    reason <- if(!length(ex))"expression_missing"else if(!length(an))"annotation_missing"else"ready"
    if(nrow(m)&&length(an)!=1L)reason <- "ambiguous_recovery_annotation"
    data.frame(index=i,gene=gene,status=reason,expression_row=if(length(ex))ex[1]else NA_integer_,
      expression_id=if(length(ex))as.character(info$Name[ex[1]])else NA_character_,
      expression_matches=length(ex),annotation_matches=length(an),
      chromosome=if(length(an))sub("^chr","",annotation$chromosome[an[1]])else NA_character_,
      tss=if(length(an))if(annotation$strand[an[1]]=="+")annotation$start[an[1]]else annotation$end[an[1]]else NA_real_,stringsAsFactors=FALSE)
  })
  manifest <- do.call(rbind,manifest);manifest$chromosome[manifest$chromosome=="M"] <- "MT"
  dir.create(file.path(root,"inputs/genes"),showWarnings=FALSE)
  for(first in seq.int(1L,nrow(manifest),by=200L)) {
    ii <- first:min(nrow(manifest),first+199L);valid <- ii[manifest$status[ii]=="ready"]
    if(length(valid)) {
      counts <- as.matrix(expression[manifest$expression_row[valid],ids,with=FALSE])
      for(j in seq_along(valid)) {
        index <- valid[j]
        ia_save(list(metadata=manifest[index,,drop=FALSE],count=as.numeric(counts[j,]),sample_ids=ids),
                file.path(root,"inputs/genes",sprintf("gene_%06d.rds",index)))
      }
    }
    for(index in setdiff(ii,valid))ia_save(list(metadata=manifest[index,,drop=FALSE]),file.path(root,"inputs/genes",sprintf("gene_%06d.rds",index)))
    cat("Cached genes ",max(ii),"/",nrow(manifest),"\n",sep="");flush.console()
  }
  ia_csv(manifest,file.path(root,"inputs/genes.csv"))
  ia_save(list(config_sha256=fingerprint,settings=settings,tissues=tissue_names,datadir=datadir,
      n_genes=length(genes),data_table_version=as.character(packageVersion("data.table"))),file.path(root,"inputs/READY.rds"))
  writeLines(capture.output(sessionInfo()),file.path(root,"inputs/setup_sessionInfo.txt"))
}

worker <- function(index) {
  ready <- readRDS(file.path(root,"inputs/READY.rds"))
  if(!identical(ready$config_sha256,fingerprint)||as.character(packageVersion("data.table"))!=ready$data_table_version)stop("Run or R module changed")
  input_path <- file.path(root,"inputs/genes",sprintf("gene_%06d.rds",index))
  input <- readRDS(input_path);meta <- input$metadata;gene <- meta$gene
  directory <- file.path(root,"genes",sprintf("gene_%06d",index));dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  output <- list();audits <- list();input_md5 <- ia_md5(input_path)
  checkpoint_path <- file.path(directory,"checkpoint.rds")
  checkpoint <- if(file.exists(checkpoint_path))readRDS(checkpoint_path)else
    list(config_sha256=fingerprint,input_md5=input_md5,tissues=list())
  if(!identical(checkpoint$config_sha256,fingerprint)||checkpoint$input_md5!=input_md5)stop("Wrong gene checkpoint")
  geno <- NULL;global_qc <- NULL
  if(meta$status=="ready"&&length(checkpoint$tissues)<length(ready$tissues)) {
    temp <- Sys.getenv("SLURM_TMPDIR",tempdir());dir.create(temp,recursive=TRUE,showWarnings=FALSE)
    prefix <- tempfile(paste0("init_gene_",index,"_"),tmpdir=temp)
    on.exit(unlink(Sys.glob(paste0(prefix,".*"))),add=TRUE)
    datadir <- ready$datadir
    call <- c("--bfile",shQuote(file.path(datadir,"GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv")),
      "--chr",shQuote(as.character(meta$chromosome)),"--from-bp",format(max(0,meta$tss-settings$cis_window),scientific=FALSE),
      "--to-bp",format(meta$tss+settings$cis_window,scientific=FALSE),"--snps-only","--max-alleles","2",
      "--rm-dup","exclude-all","--threads","1","--memory","4000","--maf","0","--recode","A","--out",shQuote(prefix))
    code <- system2(file.path(datadir,"plink2"),call,stdout=file.path(directory,"plink.out"),stderr=file.path(directory,"plink.err"))
    if(code!=0L||!file.exists(paste0(prefix,".raw")))stop("PLINK extraction failed; see gene plink.err/out")
    raw <- data.table::fread(paste0(prefix,".raw"),header=TRUE,showProgress=FALSE)
    if(anyDuplicated(raw$IID))stop("Duplicate genotype IID")
    G <- as.matrix(raw[,-(1:6),with=FALSE]);storage.mode(G) <- "double";rownames(G) <- as.character(raw$IID)
    rm(raw)
    qc <- ia_qc(G,settings$min_maf,settings$hwe_threshold);geno <- qc$X;global_qc <- qc$retained
    checkpoint$genotype_qc <- list(n_extracted=nrow(qc$audit),n_complete=sum(qc$audit$complete),
      n_retained=ncol(geno),n_flipped=sum(qc$audit$flipped_to_minor))
    rm(G,qc)
    cov <- readRDS(file.path(root,"inputs/covariates.rds"))
    stopifnot(identical(as.character(cov$SAMPID),input$sample_ids))
    cov$count <- input$count
  }
  for(i in seq_along(ready$tissues)) {
    tissue <- ready$tissues[i]
    if(!is.null(checkpoint$tissues[[tissue]])) {
      saved <- checkpoint$tissues[[tissue]]
      if(saved$tissue!=tissue||nrow(saved$leads)!=2L)stop("Wrong tissue checkpoint")
      output[[i]] <- saved$leads;audits[[i]] <- saved$audit;next
    }
    status <- meta$status;n <- NA_integer_;result <- NULL;ids <- character();n_tested <- 0L
    if(meta$status=="ready") {
      if(!ncol(geno))status <- "no_snps_after_global_qc"
      else {
        pheno <- ia_pheno(cov[cov$SMTS==tissue,,drop=FALSE],rownames(geno),settings$min_samples)
        status <- pheno$status;n <- pheno$n
        if(status=="ok") {
          ids <- pheno$ids;X <- geno[ids,,drop=FALSE]
          sx <- colSums(X);xx <- colSums(X*X)-sx*sx/nrow(X)
          keep <- sx>=settings$min_allele_count&xx>0
          X <- X[,keep,drop=FALSE]
          n_tested <- ncol(X)
          if(!n_tested)status <- "no_snps_after_tissue_qc"
          else {
            result <- ia_scan(X,pheno$y,settings$scaled_beta_variance)
            info <- global_qc[match(result$snp,global_qc$snp),,drop=FALSE]
            result <- cbind(result,info[,setdiff(names(info),"snp"),drop=FALSE])
            result$position <- suppressWarnings(as.numeric(sub("^chr[^_]+_([0-9]+)_.*$","\\1",result$snp)))
            result$distance_to_tss <- result$position-meta$tss
          }
        }
      }
    }
    leads <- if(!is.null(result)) {
      x <- ia_select(result);x$gene <- gene;x$tissue <- tissue;x$status <- "ok";x
    }else ia_placeholder(gene,tissue,status,n)
    leads$gene_index <- index;leads$expression_id <- meta$expression_id;leads$chromosome <- meta$chromosome;leads$tss <- meta$tss
    leads$n_snps_tested <- n_tested
    audit <- data.frame(gene_index=index,gene=gene,tissue=tissue,status=status,n=n,n_snps_tested=n_tested)
    # Keep only the two selected SNPs, their posteriors, and tissue audit.
    saved <- list(gene=gene,tissue=tissue,sample_ids=ids,leads=leads,audit=audit)
    checkpoint$tissues[[tissue]] <- saved
    ia_save(checkpoint,checkpoint_path)
    rm(result)
    output[[i]] <- leads;audits[[i]] <- audit
    cat(gene,tissue,status,n_tested,"SNPs\n");flush.console()
  }
  leads <- data.table::rbindlist(output,fill=TRUE);audit <- data.table::rbindlist(audits,fill=TRUE)
  ia_save(leads,file.path(directory,"leads.rds"));ia_csv(leads,file.path(directory,"leads.csv"))
  ia_csv(audit,file.path(directory,"tissue_audit.csv"))
  ia_csv(data.frame(index=index,gene=gene,config_sha256=fingerprint,n_rows=nrow(leads),
    n_tested_tissues=sum(audit$status=="ok"),n_skipped_tissues=sum(audit$status!="ok"),
    leads_md5=ia_md5(file.path(directory,"leads.rds")),audit_md5=ia_md5(file.path(directory,"tissue_audit.csv"))),
    file.path(directory,"DONE.tsv"),sep="\t")
}

if(mode=="setup") {
  setup()
} else if(mode=="worker") {
  worker(as.integer(args[3]))
} else if(mode!="library")stop("Unknown action")
