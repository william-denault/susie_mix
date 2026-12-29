# From the project root using the simulated data in test_mix_coloc.R.
here <- "script/analysis/colocalization/mix18"
source(file.path(here,"test_mix_coloc.R"))
source(file.path(here,"mask.R"))
x <- mk()
slider <- base
slider$delta_method <- "fixed discrete prior"
slider$log_bf_type <- "beta integrated analytically; delta averaged over fixed prior"
brain <- list(Brain=list(n=n,snps=snps,status="ok",fit_slide_prior=slider))
ctx <- list(genes=data.frame(gene="GENE",index=1L),home=tempfile(),run_id="example")
for (arm in c("npmle","unimodal")) {
  folder <- file.path(ctx$home,arm)
  dir.create(file.path(folder,"receipts"),recursive=TRUE)
  dir.create(file.path(folder,"iteration_001/results"),recursive=TRUE)
  path <- file.path(folder,"iteration_001/results/gene_000001.rds")
  saveRDS(list(complete=TRUE,iteration=1L,gene="GENE",index=1L,method=arm,run_id="first",
               tissues=brain),path)
  saveRDS(list(complete=TRUE,run_id="example",method=arm,index=1L,gene="GENE",size=file.size(path),
               mtime=as.numeric(file.mtime(path)),audit=data.frame(source_run_id="first")),
          file.path(folder,"receipts/gene_000001.rds"))
}
g0 <- fc_prepare_gwas(g)
for (mask in list(integer(),1L,119L,1:p)) {
  ann <- function(snp) cbind(segmental_duplication=snp %in% ids[mask])
  clean <- mx_mask_gwas(g0,ann)
  stopifnot(length(clean[[1]]$snp)==p-length(mask),identical(clean[[1]]$total,g0[[1]]$total))
  run_arm <- function(ev) mc18_analyze("GENE","Brain",x,mc18_fit(x,X),"chr1_0",ev,.5)
  a <- run_arm(g0)
  b <- run_arm(clean)
  a$masked_pairs <- b$coloc_pairs
  rows <- mx_bind(list(a))
  rows$masked_slider <- mx_mask_slider(rows,ctx,"GENE",list(Brain=x),g0,clean,list())
  stopifnot(nrow(rows$masked_slider)==2L,all(rows$masked_slider$n_common==p-length(mask)))
  matched <- rows$coloc_changes[comparison=="matched"]
  matched[,':='(npmle_cs="L1",unimodal_cs="L1",npmle_H4=additive_H4,unimodal_H4=additive_H4,
      all_sets_clean=!(1L %in% mask))]
  d <- mx_mask_join(matched,rows)
  sm <- mx_mask_summary(d,.8)
  stopifnot(d$assessable_after_mask==!(1L %in% mask),
            sm[analysis=="original" & model=="mix",assessable]==1L)
  if (!length(mask)) stopifnot(d$mix_clean_H4==d$mix_H4,all(sm$losses==0))
  if (1L %in% mask) stopifnot(all(!is.finite(rows$masked_pairs$H4)))
}
message("Four-model segmental duplication and coverage checks passed.")
