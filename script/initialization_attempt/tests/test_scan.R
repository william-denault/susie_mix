a <- commandArgs(TRUE);bundle <- normalizePath(if(length(a))a[1]else"output/slider_initialization_attempt_midway3_2026-11-17",winslash="/",mustWork=TRUE)
invisible(loadNamespace("data.table"))
source(file.path(bundle,"scan_core.R"))
set.seed(192)
X <- matrix(rbinom(600*12,2,.35),600,12);colnames(X) <- sprintf("chr1_%d_A_C_b38_C",seq_len(12)*100)
y <- 2*(X[,1]+.5*(X[,1]==1))+rnorm(600)
z <- ia_scan(X,y,chunk_size=5)
for(j in seq_len(ncol(X))) {
  fit <- summary(lm(y~X[,j]))$coefficients[2,]
  stopifnot(abs(z$beta_add[j]-fit[1])<1e-10,abs(z$se_add[j]-fit[2])<1e-10,
            abs(z$p_add[j]-fit[4])<1e-10)
}
stopifnot(nrow(z)==ncol(X),all(abs(rowSums(z[ia_weights()])-1)<1e-12))
flip <- ia_scan(2-X,y)
stopifnot(max(abs(z$delta_mean+flip$delta_mean))<1e-11,max(abs(z$log_bf_slider-flip$log_bf_slider))<1e-10)
for(effect in c(-1,0,1)) {
  set.seed(5);response <- 5*(X[,1]+effect*(X[,1]==1))+rnorm(nrow(X),sd=.3)
  test <- ia_scan(X[,1,drop=FALSE],response)
  stopifnot(abs(test$delta_mean-effect)<.08)
}
rare <- matrix(c(rep(0,100),rep(1,99),2),ncol=1,dimnames=list(NULL,"rare"))
r <- ia_scan(rare,rnorm(200)+rare[,1])
stopifnot(r$low_genotype_count,all(as.numeric(r[ia_weights()])>0),r$delta_sd>0)
tie <- z[c(1,1),];tie$snp <- c("B","A")
chosen <- ia_select(tie);stopifnot(all(chosen$snp=="A"),all(chosen$same_lead_snp))

# Independent numerical comparison with the deployed compiled slider kernel.
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
ns <- loadNamespace("susieRSlidePrior")
native <- get("slide_prior_ser_native",ns)
yc <- y-mean(y);n <- length(y);H <- 1*(X==1);sx <- colSums(X);sh <- colSums(H)
reference <- native(as.double(colSums(X*X)-sx*sx/n),as.double(sh-sx*sh/n),as.double(sh-sh*sh/n),
  as.double(crossprod(yc,X)),as.double(crossprod(yc,H)),as.double(.2*var(y)),as.double(var(y)),ia_grid(),rep(1/17,17),rep(FALSE,ncol(X)))
stopifnot(max(abs(reference$summary[,1]-z$delta_mean))<1e-11,
          max(abs(reference$summary[,2]-z$log_bf_slider))<1e-10,
          max(abs(reference$weights-as.matrix(z[ia_weights()])))<1e-11)

# Original QC equivalence, including allele orientation and missing hard calls.
old <- new.env(parent=globalenv());old$target_gene <- "test"
sys.source("output/slider_prior_informed_online_zero_v2_2026-11-17/runtime/script/scan_tissue_attempt/workhorse_utils.R",old)
G <- cbind(X,high=2-X[,1],low=c(2,rep(0,599)),missing=c(NA,X[-1,1]))
ours <- ia_qc(G)
original <- old$qc_filter_geno(G[,colSums(is.na(G))==0,drop=FALSE])$X
stopifnot(identical(colnames(ours$X),colnames(original)),all(ours$X==original))

# Full setup, two actual gene workers and automatic aggregation on synthetic
# GTEx-like input. Only gzip transport and the external PLINK executable mock.
dir.create("tmp",showWarnings=FALSE)
root <- tempfile("initialization_fixture_",tmpdir=normalizePath("tmp",winslash="/"));dir.create(root)
for(d in c("code","inputs","logs","genes","summary","data"))dir.create(file.path(root,d))
files <- list.files(bundle,full.names=TRUE);files <- files[!dir.exists(files)]
invisible(file.copy(files,file.path(root,"code"),overwrite=TRUE,recursive=FALSE))
writeLines("test_config",file.path(root,"CONFIG_SHA256"))
datadir <- file.path(root,"data")
writeLines(c("key\tvalue",paste("datadir",datadir,sep="\t")),file.path(root,"settings.tsv"))
model <- list(genes=c("GENE_A","GENE_B"),map=data.frame(gene=character(),expression_symbol=character(),stable_id=character()))
saveRDS(model,file.path(root,"inputs/source_model.rds"))
set.seed(35);n <- 120L
genotypes <- matrix(rbinom(n*8,2,.35),n,8);colnames(genotypes) <- sprintf("chr1_%d_A_C_b38_C",1:8*100)
ids <- sprintf("GTEX-%05d",1:n);sex <- rep(1:2,length.out=n)
samples <- c(paste0(ids,"-A"),paste0(ids,"-B"))
write_gz <- function(lines,path) {con <- gzfile(path,"wt");writeLines(lines,con);close(con)}
write_gz(c("SUBJID\tSEX\tAGE",paste(ids,sex,"40-49",sep="\t")),file.path(datadir,"GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz"))
covar <- data.frame(SAMPID=samples,SMTS=rep(c("Tissue_A","Tissue_B"),each=n),SMTSD="detail",SMGEBTCHT="batch",SMAFRZE="RNASEQ")
lines <- c(paste(names(covar),collapse="\t"),apply(covar,1,paste,collapse="\t"))
write_gz(lines,file.path(datadir,"GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz"))
counts <- rbind(round(100+rep(genotypes[,1]+(genotypes[,1]==1),2)*150+rpois(2*n,10)),rep(0,2*n),rep(500,2*n))
write_gz(c("#1.2",paste(3,2*n,sep="\t"),paste(c("Name","Description",samples),collapse="\t"),
  paste(c("ENSG_A.1","GENE_A",counts[1,]),collapse="\t"),paste(c("ENSG_B.1","GENE_B",counts[2,]),collapse="\t"),
  paste(c("ENSG_OTHER.1","OTHER",counts[3,]),collapse="\t")),file.path(datadir,"GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"))
write_gz(c("#fixture",'chr1\tensembl\tgene\t100\t200\t.\t+\t.\tgene_id "ENSG_A"; gene_type "protein_coding"; gene_name "GENE_A";',
 'chr1\tensembl\tgene\t300\t400\t.\t-\t.\tgene_id "ENSG_B"; gene_type "protein_coding"; gene_name "GENE_B";'),
 file.path(datadir,"Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz"))
for(file in c("plink2",paste0("GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv",c(".bed",".bim",".fam"))))writeLines("fixture",file.path(datadir,file))
e <- new.env(parent=globalenv());e$commandArgs <- function(...)c("library",root)
sys.source(file.path(bundle,"engine.R"),e)
e$ia_read <- function(path,...) {
  con <- if(grepl("[.]gz$",path))gzfile(path)else file(path)
  text <- readLines(con,warn=FALSE);close(con)
  data.table::fread(text=paste(text,collapse="\n"),...)
}
calls <- 0L
e$system2 <- function(command,args,stdout,stderr) {
  if(identical(args,"--version"))return(0L)
  calls <<- calls+1L
  prefix <- gsub('^["\x27]|["\x27]$','',args[match("--out",args)+1])
  raw <- cbind(data.frame(FID=ids,IID=ids,PAT=0,MAT=0,SEX=sex,PHENOTYPE=-9),as.data.frame(genotypes))
  data.table::fwrite(raw,paste0(prefix,".raw"),sep="\t");0L
}
e$setup()
stored <- readRDS(file.path(root,"inputs/covariates.rds"))
expected <- colSums(counts)[match(stored$SAMPID,samples)]
stopifnot(identical(stored$total_read_count,as.numeric(expected)))
pheno <- stored;pheno$count <- counts[1,match(stored$SAMPID,samples)]
pheno <- pheno[pheno$SMTS=="Tissue_A",]
normal <- ia_ranknorm(log1p(pheno$count/(pheno$total_read_count/mean(pheno$total_read_count))))
reference_y <- ia_ranknorm(resid(lm(normal~pheno$SEX)))
stopifnot(max(abs(ia_pheno(pheno,ids)$y-reference_y))<1e-12)
e$worker(1L);e$worker(2L)
before <- calls;e$worker(1L);stopifnot(calls==before)
checkpoint <- readRDS(file.path(root,"genes/gene_000001/checkpoint.rds"))
stopifnot(all(vapply(checkpoint$tissues,function(t)is.null(t$results)&&nrow(t$leads)==2,logical(1))))
data.table::fwrite(data.frame(index=1:2,gene=model$genes,outcome="completed",reason=""),file.path(root,"gene_outcomes.csv"))
ae <- new.env(parent=globalenv());sys.source(file.path(bundle,"aggregate.R"),ae)
ae$aggregate_initialization(root)
main <- readRDS(file.path(root,"summary/lead_snps_all.rds"))
stopifnot(identical(names(main),c("gene","tissue","lead_type","p_additive","lBF_slider","posterior_mean_slider")),
          nrow(main)==8L,identical(sort(unique(main$lead_type)),c("add","slider")),
          all(is.na(main$p_additive[main$gene=="GENE_B"])))
source(file.path(bundle,"plot_leads.R"))
plot_initialization(root,p_cutoff=1e-6)
stopifnot(file.exists(file.path(root,"summary/lead_snps_all.csv.gz")),file.exists(file.path(root,"summary/index.html")))
checkpoint$tissues$Tissue_B <- NULL
saveRDS(checkpoint,file.path(root,"genes/gene_000001/checkpoint.rds"))
data.table::fwrite(data.frame(index=1:2,gene=model$genes,outcome=c("failed","completed"),reason=c("TIMEOUT","")),file.path(root,"gene_outcomes.csv"))
ae$aggregate_initialization(root)
partial <- readRDS(file.path(root,"summary/lead_snps_details.rds"))
stopifnot(all(is.finite(partial$p_additive[partial$gene=="GENE_A"&partial$tissue=="Tissue_A"])),
          all(is.na(partial$p_additive[partial$gene=="GENE_A"&partial$tissue=="Tissue_B"])),
          all(partial$gene_job_outcome[partial$gene=="GENE_A"]=="failed"))
cat("PASS: lm p-values; native slider BFs/posteriors; add/dom/rec effects; allele flips; rare-class uniform posterior; original QC and phenotype transforms; cached library totals; two gene jobs; checkpoint resume; six-column unfiltered tables and PDF plots.\n")
cat("Synthetic report:",root,"\n")
