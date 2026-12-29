# Run after extracting the release. All fitted designs here are synthetic.
source("cyp_stability_v2/run.R")
sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
scan <- Sys.getenv("REFIT_SCAN","slider_fit_npmle_unimod/runtime/scan")
impl <- new.env(parent=globalenv())
for(k in c("scan_core.R","slide_prior_em_utils.R","fit_helpers.R"))
  sys.source(file.path(scan,k),envir=impl)
stopifnot(nrow(refs$fits)==49L,nrow(refs$inputs)==11L,nrow(refs$tags)==10L)
fails <- function(x) stopifnot(inherits(try(force(x),silent=TRUE),"try-error"))
for(i in seq_len(nrow(refs$fits))) {
  v <- refs$fits[i,]
  cc <- select_case(refs$components,v$gene,v$tissue,v$prior,v$model)
  a <- list(fits=v,components=cc)
  stopifnot(compare_saved(a)==0)
  a$fits$secondary_pip <- -1
  fails(compare_saved(a))
  if(v$gene=="TSKS") {
    a$fits <- v
    a$fits$gene <- "CYP4F11"
    fails(compare_saved(a))
  }
}
s <- impl$spe_settings()
s$max_iter <- 100L
s$tol <- 1e-4
prior <- rep(1/17,17)
rows <- list()
for(gene in names(cases)) {
  set.seed(10)
  X <- matrix(as.numeric(rbinom(240*30,2,.35)),240)
  rownames(X) <- paste0("d",seq_len(nrow(X)))
  if(gene=="TSKS") {
    colnames(X) <- c("chr19_49762292_T_G_b38_T","chr19_49761973_C_T_b38_C",paste0("s",3:30))
    y <- 1.5*(X[,1]+.65*(X[,1]==1))+X[,2]+rnorm(240,sd=.4)
  } else {
    colnames(X) <- c(unname(tags),"chr19_15935840_C_A_b38_C",paste0("s",6:30))
    X[,3] <- X[,2]
    y <- 1.5*(X[,1]+.65*(X[,1]==1))+X[,2]+.90*X[,4]+rnorm(240,sd=.4)
  }
  d <- list(X=X,y=y)
  set.seed(s$seed)
  old <- impl$em_fit(X,y,prior,s)
  for(t in cases[[gene]]) {
    g <- case_targets(gene,t,X,old)
    if(gene=="TSKS") {
      stopifnot(classify(list(g$P,g$S),g)$distinct_tags,
                !classify(list(g$P,c(g$P,g$S)),g)$distinct_tags,
                classify(list(g$P,g$S),g)$s_status=="index SNP only")
    }
    # Create a synthetic saved table with the original whole-CS mask helpers.
    fake <- list()
    for(m in methods_fit) {
      masks <- mask_plan(g,ncol(X))
      for(nm in names(masks)) {
        f <- run_mask(d,old,prior,s,impl,masks[[nm]])
        fake <- c(fake,list(score_fit(d,g,f,gene,t,m,nm,"replay",100L,1e-4)))
      }
    }
    fake <- c(fake,standalone_checks(d,gene,t,old,"workhorse",prev=NULL))
    saved <- combine(fake)
    saved$tags <- subset(saved$tags,model=="full" & prior=="npmle" & !grepl("^proxy",tag))
    for(m in methods_fit) {
      rows <- c(rows,slider_checks(d,gene,t,m,old,s,prior,impl,"replay",prev=saved))
      rows <- c(rows,slider_checks(d,gene,t,m,old,s,prior,impl,"extended",limit=110L))
    }
    rows <- c(rows,standalone_checks(d,gene,t,old,c("workhorse","matched","extended","no_null_check"),saved))
  }
}
tables <- combine(rows)
check_tables(tables)
tt <- subset(tables$tags,gene=="TSKS" & prior!="standalone")
stopifnot(setequal(tt$tag,c("primary","secondary")),
          all(tt$forced[tt$model=="primary_fixed" & tt$tag=="primary"]),
          all(!tt$forced[tt$model=="primary_fixed" & tt$tag=="secondary"]),
          all(tt$forced[tt$model=="primary_only" & tt$tag=="secondary"]),
          all(!tt$forced[tt$model=="primary_only" & tt$tag=="primary"]),
          all(is.na(tables$tags$pip[tables$tags$tag=="proxy2"])),
          all(tables$fits$cap[tables$fits$stage=="extended" & tables$fits$prior!="standalone"]==110))
dir <- paste0(bundle,"_1234")
stopifnot(dir.create(dir))
save_tables(tables,dir,"1234",data.frame(source="synthetic",md5="fixture"))
message("All 104 synthetic comparisons and 49 reference table checks passed.")
