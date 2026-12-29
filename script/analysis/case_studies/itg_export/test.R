# Local smoke test of bundled helpers. No raw GTEx or cluster access.
args <- commandArgs(TRUE)
if (length(args)) {
  payload <- function(leaf) {
    con <- unz(args[1],paste0("itg_export/",leaf),open="r")
    on.exit(close(con))
    readLines(con,warn=FALSE)
  }
  for (file in c("helpers.R","export.R")) {
    e <- parse(text=payload(file))
    # The last expression of export.R starts the RCC entry point.
    if (file=="export.R") e <- head(e,-1L)
    eval(e)
  }
  checks <- read.csv(text=paste(payload("checks.csv"),collapse="\n"),na.strings="")
} else {
  source("itg_export/helpers.R")
  source("itg_export/export.R")
  checks <- read.csv("itg_export/checks.csv",na.strings="")
}
stopifnot(nrow(checks)==27L,sum(checks$npmle_hp)==4L,sum(checks$unimodal_hp)==4L,
          sum(checks$additive_hp)==2L,sum(checks$additive_memberships)==8L)
core <- new.env()
sys.source("slider_fit_npmle_unimod/runtime/scan/scan_core.R",envir=core)
set.seed(41)
ids <- paste0("mock",1:100)
x <- rep(0:2,c(36,48,16))
X <- cbind(x,sample(x))
dimnames(X) <- list(ids,c(variant,"other"))
for (flip in c(FALSE,TRUE)) {
  raw <- if (flip) 2-X else X
  qc <- core$ia_qc(raw)
  o <- orientation(raw,qc)
  stopifnot(o$global_flip==flip,o$fit_counted==if(flip)"C" else "T",o$fit_freq==.4)
  qc$X[1,1] <- 1
  stopifnot(inherits(try(orientation(raw,qc),silent=TRUE),"try-error"))
}
local({
  original <- core$ia_qc
  cp_gene_inputs <- function(shared,gene) {
    stopifnot(gene=="ITGAD")
    list(X=shared$impl$ia_qc(2-X,.05,1e-8)$X)
  }
  read <- read_gene
  environment(read) <- environment()
  a <- read(list(impl=core))
  stopifnot(identical(core$ia_qc,original),a$audit$fit_counted=="C",all(a$g$X==X))
})
small <- groups(c(x[1:84],2),1:85)
stopifnot(small$n2==1L,is.na(small$mean2),is.na(small$midpoint_gap))

cov <- data.frame(SUBJID=ids,SMTS="Liver",SEX=rep(1:2,50),count=sample(100),total_read_count=1e6)
s <- list(min_samples=50,min_n_rec=5)
g <- list(X=X,cov=cov,ia_pheno=core$ia_pheno)
d <- make_design(g,"Liver",s)
counts <- sapply(0:2,function(i) colSums(X==i))
colnames(counts) <- as.character(0:2)
a <- matrix(c(.98,.02),1,2,dimnames=list(NULL,colnames(X)))
f <- list(alpha=a,pip=as.numeric(a),delta_grid=c(-1,0,1),delta_forced=c(FALSE,FALSE),
          alpha_delta=array(c(0,0,a,0,0),c(1,2,3)),genotype_counts=counts,
          sets=list(cs=list(L1=1L),cs_index=1L,purity=data.frame(min.abs.corr=1)))
v <- list(status="ok",sample_ids=ids,n=100,n_snps=2,snps=colnames(X),
          min_pv=min(apply(X,2,function(g)cor.test(g,d$y)$p.value)),
          mean_read=d$mean_read,median_read=d$median_read,fit_slide_prior=f)
model <- list(tissues=list(Liver=v),settings=s)
af <- list(alpha=a[,2:1,drop=FALSE],pip=c(.79,.21))
ref <- checks[checks$tissue=="Liver",]
ref$n <- 100
ref$p <- 2
ref$npmle_pip <- ref$unimodal_pip <- .98
z <- one(g,"Liver",list(npmle=model,unimodal=model),
         list(Liver=list(susie_add=af,n_ind=100)),ref)
stopifnot(z$n0==36,z$n1==48,z$n2==16,z$shared_with_liver==100,
          same(z$mean1,mean(d$y[x==1])),z$additive_pip==.21,z$additive_member==0,
          z$npmle_pip==.98,z$unimodal_pip==.98,z$npmle_hp_member==1,
          !any(unlist(z) %in% ids))
ref$npmle_pip <- .8
stopifnot(inherits(try(measure(f,colnames(X),"npmle",ref),silent=TRUE),"try-error"))
message("OK: 27 archived records, both allele orientations, genotype counts and means, off-set PIP, mismatches")
