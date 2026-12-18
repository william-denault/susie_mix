source("script/analysis_slider_npmle_unimod/gwas_pipeline.R")
source("slider_fit_npmle_unimod/runtime/slider_em_utils.R")
source("script/analysis_slider_npmle_unimod/followup_coloc.R")
data.table::setDTthreads(1)
Sys.unsetenv(c("GWAS_LD_KEEP","GWAS_PADDING","GWAS_SCREEN_P","GWAS_MAX_S","GWAS_MIN_LD_FRAC","GWAS_MAX_SNPS"))
root <- tempfile("gwas-")
dir.create(root)
root <- normalizePath(root, winslash = "/")
home <- file.path(root, "home")
dir.create(home)
run <- file.path(root,"runs","unit")
genes <- data.frame(index = 1:4, gene = c("A","B","C","D"), chromosome = c(1,1,1,2), tss = (1:4)*1e6)
saveRDS(list(genes = genes, run_id = "test", settings = list(cis_window=500000)),file.path(home,"manifest.rds"))
saveRDS(list(n_genes = 4, run_id = "test", complete = TRUE),file.path(home,"SCAN_COMPLETE.rds"))
Sys.setenv(GWAS_TRAITS="ad,crohn",GWAS_CHROMS="1,2",GWAS_SHARDS="2",GWAS_LD_ANCESTRY="EUR",
           GWAS_LD_BUILD="GRCh38",GWAS_LD_BFILE=file.path(root,"panel"))
file.create(file.path(root,paste0("panel.",c("bed","bim","fam"))))
plan <- gp_design(home,root)
gp_prepare(run,plan)
times <- file.info(file.path(run,"targets.csv"))$mtime
gp_prepare(run,gp_design(home,root))
stopifnot(plan$targets$start[1] == 4e5, plan$targets$end[1] == 16e5,
          file.info(file.path(run,"targets.csv"))$mtime == times)
bad <- plan
bad$traits <- "ad"
stopifnot(inherits(try(gp_prepare(run,bad),silent=TRUE),"try-error"))
for (trait in plan$traits) for (chr in plan$chroms) for (worker in 1:2) {
  g <- plan$targets[plan$targets$chromosome == chr, ]
  g <- g[(seq_len(nrow(g))-1) %% 2 == worker - 1, ]
  a <- gm_audit(plan$targets[1, ], trait, plan$config)[0, ]
  for (i in seq_len(nrow(g))) {
    w <- gm_audit(g[i, ],trait,plan$config)
    w$status <- "below_screen"
    if (g$gene[i] == "A") {
      w$path <- file.path(run,"fits",trait,w$region_id,"gwas_bfs.rds")
      w$n_cs <- 1L
      w$n_analyzed <- 100L
      w$status <- "ok"
      lbf <- matrix(1:100/5,1,100,dimnames=list(NULL,paste0("1:",1e6+1:100,":A:G")))
      gm_publish(w$path,list(analysis="GWAS_SuSiE_RSS",components=1L,trait=trait,build="GRCh38",
                             region_id=w$region_id,lbf=lbf))
    }
    a <- rbind(a,w)
  }
  path <- file.path(run,"audit",trait,sprintf("chr%s_worker%s.csv",chr,worker))
  gm_publish(path,a,TRUE)
}
index <- gp_collect(run,plan)
x <- fu_manifest(run,"gwas",genes$gene,character())
stopifnot(nrow(index) == 2L, all(index$gene == "A"), all(index$format == "susie_rss"),
          length(fu_gwas(x,"1")) > 0L, identical(readLines(file.path(root,"latest_gwas.txt")),run))
gm_publish(file.path(run,"audit/ad/chr1_worker1.csv"),a,TRUE)
stopifnot(inherits(try(gp_collect(run,plan),silent=TRUE),"try-error"))
cat("PASS GWAS windows, frozen restarts, empty shards, gene-trait audit and coloc handoff\n")
