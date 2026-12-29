# Rscript --vanilla script/analysis/credible_sets/tissue_dnase/test_inputs.R
# A synthetic fixture with deliberately permuted predictors, no GTEx genotypes.
if (file.exists("script/enrichment/mix18/slider_reader.R")) {
  source("script/enrichment/mix18/slider_reader.R")
  source("script/analysis/credible_sets/tissue_dnase/inputs.R")
} else {
  source("slider_reader.R")
  source("inputs.R")
}
stopifnot(identical(td_contains(list(chr1=list(start=c(1,2),end=c(3,6))),"chr1",1:7),
                    c(FALSE,rep(TRUE,5),FALSE)))
root <- tempfile("paired_input_")
home <- file.path(root,"slider_fit_npmle_unimod","current")
dir.create(home,recursive=TRUE)
dir.create(file.path(root,"results"))
genes <- data.frame(index=1L,gene="GENE",chromosome="chr1",tss=122)
pri <- data.frame(tissue="Skin",as.list(setNames(rep(1/17,17),sprintf("w_%02d",1:17))))
saveRDS(list(genes=genes,tissues="Skin",priors=list(npmle=pri,unimodal=pri),
             run_id="now"),file.path(home,"manifest.rds"))
saveRDS(list(complete=TRUE,n_genes=1L,n_tissues=1L,run_id="now"),file.path(home,"SCAN_COMPLETE.rds"))
ctx <- e18_slider_context(home)
ctx$results <- file.path(root,"results")
ctx$dup <- list(chr1=list(start=125,end=126))
ctx$pooled <- list(chr1=list(start=123,end=125))
ids <- paste0("chr1_",123:126,"_A_G_b38_A")
samples <- paste0("sim",1:10)
perm <- c(3L,2L,1L,4L)
fit <- function(pr,ord) {
  alpha <- rbind(rep(.25,4),pr[ord])
  colnames(alpha) <- ids[ord]
  list(alpha=alpha,pip=pr[ord],sets=list(cs=list(L2=match(1:2,ord)),cs_index=2L,
     purity=data.frame(min.abs.corr=.83,row.names="L2")))
}
map <- data.frame(predictor_index=1:4,snp=ids,predictor_name=ids)
saveRDS(list(Skin=list(susie_add=fit(c(.71,.26,.02,.01),1:4),
                       n_ind=10L,add_predictor_map=map)),file.path(ctx$results,"GENE.rds"))
for (m in c("unimodal","npmle")) {
  f <- fit(c(.42,.54,.025,.015),perm)
  f$delta_grid <- seq(-1,1,length.out=17)
  f$delta_prior <- rep(1/17,17)
  f$genotype_counts <- matrix(c(1,2,7, 5,2,3, 2,6,2, 4,6,0),ncol=3,byrow=TRUE,
                             dimnames=list(ids,as.character(0:2)))[perm,,drop=FALSE]
  x <- list(status="ok",sample_ids=samples,n=10L,n_snps=4L,snps=ids[perm],fit_slide_prior=f)
  src <- list(gene="GENE",method=m,index=1L,complete=TRUE,iteration=1L,
              run_id="old",tissues=list(Skin=x))
  p <- file.path(home,m,"iteration_001/results/gene_000001.rds")
  rec <- file.path(home,m,"receipts/gene_000001.rds")
  dir.create(dirname(p),recursive=TRUE)
  dir.create(dirname(rec),recursive=TRUE)
  saveRDS(src,p)
  audit <- data.frame(index=1,gene="GENE",method=m,tissue="Skin",status="ok",
                      n=10,n_snps=4,source_run_id="old")
  fi <- file.info(p)
  saveRDS(list(complete=TRUE,run_id="now",reused_from=list(run_id="old"),
               gene="GENE",index=1L,method=m,audit=audit,mtime=as.numeric(fi$mtime),
               size=fi$size),rec)
}
r <- data.frame(method=c("unimodal","npmle"),gene="GENE",tissue="Skin",locus="chr1_0",
                additive_lead=ids[1],slider_lead=ids[2],additive_dist=1,slider_dist=2,
                additive_cs="L2",slider_cs="L2",additive_purity=.83,slider_purity=.83,
                additive_size=2,slider_size=2,additive_n_dup=0,slider_n_dup=0,
                additive_peak=FALSE,slider_peak=TRUE,additive_full_A=.28,slider_full_A=.565,
                n_intersection=2,n_union=2,clean=TRUE)
r$additive_dist[2] <- r$slider_dist[2] <- NA
x <- td_gene(ctx,r)
stopifnot(length(x)==2L,all(x[[1]]$dist==1:4),all(is.na(x[[2]]$dist)),
          all(x[[2]]$scan_dist==1:4),identical(ids,x[[1]]$snp),
          all(x[[1]]$slider==c(.42,.54,.025,.015)),
          identical(x[[1]]$dup,c(FALSE,FALSE,FALSE,TRUE)),
          isTRUE(all.equal(x[[1]]$maf,c(.2,.4,.5,.3))))
bad <- r
bad$additive_full_A <- .26 # intentionally truncates mass outside the CS
stopifnot(inherits(try(td_gene(ctx,bad),silent=TRUE),"try-error"))
ctx$meta <- genes
ctx$extract <- function(...) list(X=matrix(as.numeric(rep(0:1,1732)),866,4,
                                           dimnames=list(NULL,ids)))
y <- td_gene(ctx,r)
stopifnot(all(y[[1]]$maf==.25),all(y[[1]]$maf_fitted==x[[1]]$maf))
message("Input reader checks passed")
