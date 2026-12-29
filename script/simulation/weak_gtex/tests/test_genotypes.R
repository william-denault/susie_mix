# Synthetic fixture for the reader. No donor data or PLINK required.
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
root <- dirname(dirname(normalizePath(file)))
source(file.path(root, "genotypes.R"))

check <- function() {
  temp <- tempfile("wg_fixture_")
  stopifnot(dir.create(temp))
  on.exit(unlink(temp,recursive=TRUE),add=TRUE)
  bfile <- file.path(temp,"GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv")
  stopifnot(file.create(paste0(bfile,c(".bed",".bim",".fam"))))
  genes <- file.path(temp,"genes.txt")
  writeLines(c("A","B","C"),genes)
  gtf <- file.path(temp,"Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz")
  con <- gzfile(gtf,"wt")
  writeLines(sprintf('chr%s\tref\tgene\t1100000\t1200000\t.\t%s\t.\tgene_type "protein_coding"; gene_name "%s";',
                     c("1","2","X"),c("+","-","+"),c("A","B","C")),con)
  close(con)
  src <- wg_genotype_source(datadir=temp,gene_file=genes,plink=file.path(
    R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript"))
  stopifnot(identical(src$loci$gene,c("A","B")),
            all(src$loci$from_bp==c(600000L,700000L)),
            all(src$loci$to_bp==c(1600000L,1700000L)))
  set.seed(241)
  saved <- .Random.seed
  plan <- wg_locus_plan(src,400)
  stopifnot(identical(saved,.Random.seed),nrow(plan)==400,
            identical(plan[1:2,],wg_locus_plan(src,2)))
  loc <- plan[1,,drop=FALSE]
  rows <- wg_geno_seed(loc$geno_seed,{sample.int(1L,1L); sample.int(866L,500L)})
  X <- matrix(rbinom(866*23,2,.35),866,23,dimnames=list(NULL,paste0("v",1:23)))
  X[,1] <- rbinom(866,2,.10)
  X[rows[1:150],1] <- 0 # Filter at n=150 only, changing column positions.
  X[,2] <- 2-X[,2]
  X[1,3] <- NA_real_
  X[,4] <- 2
  X[,5] <- rep(c(0,2),433) # HWE failure.
  X[,6] <- rep(c(1,rep(0,32)),length.out=866)
  X[,7] <- rbinom(866,2,.12)
  X[rows[1:150],7] <- rep(c(1,0,0,0,0),30) # Keep as a proxy.
  fixture <- function(executable,args,logfile) {
    arg <- function(name) args[match(name,args)+1L]
    stopifnot(arg("--chr")==loc$chromosome,as.integer(arg("--to-bp"))==loc$to_bp,
              arg("--rm-dup")=="exclude-all","--snps-only" %in% args)
    df <- data.frame(FID=0,IID=paste0("mock",1:866),PAT=0,MAT=0,SEX=0,PHENO=-9,X)
    write.table(df,paste0(arg("--out"),".raw"),quote=FALSE,sep="\t",row.names=FALSE)
    0L
  }
  saved <- .Random.seed
  g <- wg_load_genotypes(src,loc,scratch=temp,run_plink=fixture)
  stopifnot(identical(saved,.Random.seed),identical(names(g),c("150","250","500")),
    !length(list.files(temp,pattern="^slider_ld_")),
    !"v1" %in% colnames(g[["150"]]$X),"v1" %in% colnames(g[["500"]]$X),
    "v7" %in% colnames(g[["150"]]$X))
  common <- function(x) x$X[,x$eligible,drop=FALSE]
  stopifnot(!"v7" %in% colnames(common(g[[1]])))
  for (z in g) {
    n <- nrow(z$X)
    stopifnot(is.double(z$X),is.null(rownames(z$X)),z$qc$n==n,
      z$qc$n_common_eligible==length(z$eligible),
      !any(paste0("v",3:6) %in% colnames(z$X)),
      all(z$X[,"v2"] == 2-X[rows[seq_len(n)],"v2"]),
      identical(common(z),common(g[["500"]])[seq_len(n),,drop=FALSE]))
    for (code in 0:2) stopifnot(all(colSums(common(z)==code)>=5))
  }
  failure <- function(expr,pattern) {
    error <- tryCatch({force(expr); ""},error=conditionMessage)
    stopifnot(grepl(pattern,error,fixed=TRUE))
  }
  failure(wg_filter_genotypes(X[,10:11],loc$geno_seed),"eligible causal SNPs")
  failure(wg_load_genotypes(src,transform(loc,tss=42),run_plink=fixture),"planned locus")
  writeLines(c("A","B"),genes)
  failure(wg_load_genotypes(src,loc,run_plink=fixture),"inputs changed")
  message("Passed locus selection, QC, donor nesting, common causal indices and input checks.")
}
check()
