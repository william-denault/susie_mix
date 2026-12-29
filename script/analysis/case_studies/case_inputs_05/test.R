# Smoke tests use mock inputs only. Run from the directory containing case_inputs_05/.
source("case_inputs_05/export.R",local=TRUE)
launcher <- readLines("case_inputs_05/run.sh",warn=FALSE)
stopifnot("#SBATCH --mem=24G" %in% launcher,
          "export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432" %in% launcher)
refs <- load_references()
stopifnot(sum(refs$sets$n_snps)==1229L,
          setequal(unique(refs$regions$gene), c("ITGAD","TSKS","CYP4F11","TPSD1","TEKT3","FAM118A","ZNF205","TCERG1L")))
stopifnot(nrow(refs$regions)==10L,nrow(refs$calls)==19L,nrow(refs$sets)==32L,
          length(unique(refs$regions$gene))==8L,!anyDuplicated(refs$regions[c("gene","tissue")]),
          sum(refs$regions$n_common_snps)*2==56666L,
          sum(refs$regions$n_slider*refs$regions$n_cs_slider)==5927L)
for(i in seq_len(nrow(refs$regions))) {
  v <- refs$regions[i,]
  r <- get_case(refs,v$gene,v$tissue)
  stopifnot(nrow(r$calls)==v$n_cs_slider,nrow(r$sets)==v$reported_n_cs_additive+v$reported_n_cs_slider,
            all(rowSums(r$calls[,c("lead_n0","lead_n1","lead_n2")])==v$n_slider))
}

set.seed(681)
n <- 60L
id <- paste0("mock",seq_len(n))
snp <- paste0("chr19_",c(123,234,345),"_T_A_b38_T")
X <- replicate(3,sample(rep(0:2,n/3)))
dimnames(X) <- list(id,snp)
y <- seq(-1,1,length.out=n)
e <- list(gene="Mock",X=X,cov=data.frame(SMTS=rep("Liver",n)),
          settings=list(min_samples=10L,min_n_rec=5L),
          ia_pheno=function(cov,ids,minimum) list(ids=ids,y=y,status="ok"))
a <- matrix(c(.96,.01,.03,.04,.95,.01),byrow=TRUE,nrow=2,dimnames=list(NULL,snp))
f <- list(alpha=a,mu=matrix(c(.4,0,0,0,.8,0),2,byrow=TRUE),
          mu_delta=matrix(c(.1,0,0,0,-.2,0),2,byrow=TRUE),
          pip=1-apply(1-a,2,prod),delta_grid=c(-1,0,1),delta_prior=c(.1,.8,.1),
          alpha_delta=array(c(a*0,a,a*0),c(2,3,3)),delta_forced=rep(FALSE,3),
          genotype_counts=matrix(n/3,3,3,dimnames=list(snp,as.character(0:2))),
          X_column_scale_factors=c(1,1,1),
          sets=list(cs=list(L1=1L,L2=2L),cs_index=1:2,purity=data.frame(min.abs.corr=c(1,1))))
base <- list(susie_add=list(alpha=a[1,3:1,drop=FALSE],pip=a[1,3:1]),n_ind=n)
v <- list(sample_ids=id,fit_slide_prior=f)
r <- list(regions=data.frame(n_slider=n,n_common_snps=3L,reported_n_cs_additive=0L,
                            n_cs_additive=0L,reported_n_cs_slider=2L,n_cs_slider=2L),
          sets=data.frame(model="slider",cs=c("L1","L2"),lead_snp=snp[1:2],lead_pip=f$pip[1:2],
                          n_snps=1L,purity=1,members=snp[1:2]),
          calls=data.frame(cs=c("L1","L2"),lead_snp=snp[1:2],lead_n0=20L,lead_n1=20L,lead_n2=20L,
                           lead_delta_mean=0,lead_lfsr=1,cs_lfsr=1))
go <- function(vv=v,aa=base,rr=r) extract_case("Mock","Liver",e,vv,aa,rr)
z <- go()
y1 <- y-.95*(.8*X[,2]-.2*(X[,2]==1))
y2 <- y-.96*(.4*X[,1]+.1*(X[,1]==1))
stopifnot(nrow(z$points)==120L,nrow(z$boxes)==6L,nrow(z$regional)==6L,nrow(z$members)==2L,
          nrow(z$r2)==1L,abs(z$r2$r2-cor(X[,1],X[,2])^2)<1e-8,
          all(z$regional$pip[1:3]==a[1,3:1]),!any(grepl("mock",z$points$lead_snp)),
          max(abs(z$points$expression-c(y1[order(X[,1],y1)],y2[order(X[,2],y2)])))<1e-10,
          all(z$boxes$n==20L),!any(c("id","sample_ids","SAMPID","subject") %in% names(z$points)))
bad <- v
bad$sample_ids <- rev(id)
stopifnot(inherits(try(go(bad),silent=TRUE),"try-error"))
bad <- r
bad$sets$lead_pip[1] <- 0
stopifnot(inherits(try(go(rr=bad),silent=TRUE),"try-error"))
bad <- base
bad$sample_ids <- rev(id)
stopifnot(inherits(try(go(aa=bad),silent=TRUE),"try-error"))
bad <- base
bad$susie_add$pip[1] <- 1.5
stopifnot(inherits(try(go(aa=bad),silent=TRUE),"try-error"))
bad <- r
bad$calls$lead_n0[1] <- 19
stopifnot(inherits(try(go(rr=bad),silent=TRUE),"try-error"))
# Two overlapping additive sets, including one below the retention threshold.
af <- list(alpha=a,pip=f$pip,
   sets=list(cs=list(L1=c(1L,3L),L2=c(2L,3L)),cs_index=1:2,purity=data.frame(min.abs.corr=c(.49,.9))))
r$regions$reported_n_cs_additive <- 2L
r$regions$n_cs_additive <- 1L
extra <- transform(r$sets,model="additive",purity=c(.49,.9),n_snps=2,
                   members=paste(snp[1:2],snp[3L],sep=";"))
r$sets <- rbind(r$sets,extra)
z <- go(aa=list(susie_add=af,n=n))
stopifnot(nrow(z$members)==6L,nrow(z$regional)==6L,
          sum(z$members$snp==snp[3])==2L,sum(z$members$purity<.5)==2L)
message("Checked aggregate references, original PIPs, expression adjustments, LD and failure paths.")

