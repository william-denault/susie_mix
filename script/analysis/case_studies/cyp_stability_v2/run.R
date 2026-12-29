#!/usr/bin/env Rscript
bundle <- "cyp_stability_v2"
methods_fit <- c("npmle","unimodal")
for (file in c("helpers.R","slider_em_utils.R","models.R","score.R","contrast.R"))
  source(file.path(bundle,file),local=TRUE)
cases <- list(CYP4F11=c("Thyroid","Adrenal Gland"),TSKS="Skin")
reference <- function(k) read.csv(file.path(bundle,paste0("reference_",k,".csv")),
                                   stringsAsFactors=FALSE,na.strings=c("","NA"))
refs <- lapply(setNames(c("inputs","fits","components","tags"),c("inputs","fits","components","tags")),reference)
select_case <- function(x,gene,t,m,nm) {
  x[x$gene==gene & x$tissue==t & x$prior==m & x$model==nm,,drop=FALSE]
}
case_targets <- function(gene,t,X,old) {
  stopifnot(gene %in% names(cases),t %in% cases[[gene]])
  if(gene=="CYP4F11") return(target(t,X,old))
  # Skin also occurs in the CYP4F11 data. Isolate TSKS using both keys.
  row <- data.frame(gene=gene,tissue=t,role="main",
        primary="chr19_49762292_T_G_b38_T",secondary="chr19_49761973_C_T_b38_C",
        partner=NA_character_,other=NA_character_)
  g <- make_targets(row,old,X)
  stopifnot(length(g$P)==1L,length(g$S)==1L,!any(old$delta_forced[c(g$P,g$S)]),
            identical(unname(g$LD),g$P),!length(g$O))
  g$B <- g$local <- g$S
  g$SLD <- which(rowSums(cor(X,X[,g$S,drop=FALSE])^2>=.80)>0)
  g$overlap <- FALSE
  g
}
check_tags <- function(gene,t,observed,ref=refs$tags) {
  saved <- ref[ref$gene==gene & ref$tissue==t,,drop=FALSE]
  v <- observed[match(saved$tag,observed$tag),]
  stopifnot(nrow(saved)==if(gene=="TSKS") 2L else 4L,identical(v$snp,saved$snp),
            all(v$n0==saved$n0),all(v$n1==saved$n1),all(v$n2==saved$n2),
            max(abs(v$primary_r2-saved$primary_r2))<1e-8)
}

# A score of zero means equality at the recorded precision. TSKS has no
# partner or thyroid comparator. Its first export did not record convergence.
compare_saved <- function(a,prev=refs) {
  y <- a$fits
  pick <- function(v) select_case(v,y$gene,y$tissue,y$prior,y$model)
  x <- pick(prev$fits)
  z <- pick(prev$components)
  cc <- a$components
  if(nrow(cc) && "hp" %in% names(cc)) cc <- cc[cc$hp,,drop=FALSE]
  stopifnot(nrow(y)==1L,nrow(x)==1L,nrow(z)==x$n_cs,nrow(cc)==x$n_cs,
            isTRUE(x$distinct_tags==y$distinct_tags))
  fields <- c("n","markers","n_cs","iterations","last_step","primary_pip",
              "secondary_pip","partner_pip","ell","elbo")
  if(y$gene=="CYP4F11" && y$prior!="standalone") {
    fields <- c(fields,"s_cs_lbf","s_cs_tag_mass","s_cs_purity","max_free_primary_proxy_pip")
    stopifnot(isTRUE(x$converged==y$converged),identical(x$s_status,y$s_status))
  }
  key <- function(d) paste(d$cs,d$lead,d$members)
  err <- function(x,y) {
    stopifnot(identical(is.na(as.numeric(x)),is.na(as.numeric(y))))
    max(c(0,abs(as.numeric(x)-as.numeric(y))),na.rm=TRUE)
  }
  delta <- err(x[1,fields],y[1,fields])
  if(nrow(z)) {
    stopifnot(identical(sort(key(z)),sort(key(cc))))
    obs <- cc[match(key(z),key(cc)),,drop=FALSE]
    delta <- max(delta,err(z$purity,obs$purity),err(z$pip,obs$pip))
  }
  if(!is.finite(delta) || delta>=1e-6)
    stop("Replay failed for ",y$gene," / ",y$tissue," / ",y$prior," / ",y$model," (",delta,")")
  delta
}

score_fit <- function(d,g,f,gene,t,m,nm,stage,cap,tol) {
  slider <- m!="standalone"
  a <- evaluate(f,d,g,nm,slider)
  a$fits$residual_variance <- f$sigma2
  a$fits$n_active <- sum(f$V>1e-9)
  a$fits$ld_size <- length(g$LD)
  a$fits$secondary_free <- if(slider) !f$delta_forced[g$j["secondary"]] else FALSE
  if(nrow(a$components)) {
    tab <- sem_cs(f)
    a$components$lead_r2_primary <- as.vector(cor(d$X[,tab$lead_index,drop=FALSE],d$X[,g$P])^2)
    a$components$prior_variance <- f$V[tab$component]
  }
  if(gene=="CYP4F11") {
    trace <- c(g$tags,proxy1="chr19_15935840_C_A_b38_C",proxy2="chr19_15958833_G_A_b38_G")
    a$tags <- data.frame(model=nm,tag_summary(f,d$X,trace,slider))
  }
  lapply(a,function(v) if(nrow(v)) data.frame(gene=gene,tissue=t,prior=m,stage=stage,
                    cap=cap,tol=tol,v,row.names=NULL) else v)
}

slider_checks <- function(d,gene,t,m,old,s,prior,impl,stage,prev=refs,limit=1000L) {
  stopifnot(s$max_iter==100L,s$tol==1e-4,s$L==10,!s$standardize,s$min_abs_corr==.5,
            s$estimate_prior_method=="EM",s$min_obs==5,s$min_n_rec==5,s$seed==1L,
            stage %in% c("replay","extended"),limit>100L)
  g <- case_targets(gene,t,d$X,old)
  plan <- plans(t,g,ncol(d$X))
  stopifnot(length(plan)==if(t=="Thyroid") 9L else 7L,"primary_ld_fixed" %in% names(plan))
  if(gene=="TSKS") stopifnot(identical(plan$primary_fixed,plan$primary_ld_fixed))
  if(stage=="extended") s$max_iter <- limit
  lapply(names(plan),function(nm) {
    message(gene," / ",t," / ",m," / ",stage," / ",nm)
    f <- run_mask(d,old,prior,s,impl,plan[[nm]])
    if(nm=="full" && stage=="replay") check_replay(old,f)
    if(nm=="primary_fixed") stopifnot(identical(unname(which(old$delta_forced!=f$delta_forced)),g$P))
    a <- score_fit(d,g,f,gene,t,m,nm,stage,s$max_iter,s$tol)
    if(stage=="replay" && !is.null(prev)) {
      if(nm=="full") check_tags(gene,t,a$tags,prev$tags)
      a$fits$max_replay_error <- compare_saved(a,prev)
    }
    a
  })
}

standalone_checks <- function(d,gene,t,old,stages,prev=refs,limit=1000L) {
  g <- case_targets(gene,t,d$X,old)
  lapply(stages,function(stage) {
    message(gene," / ",t," / standalone / ",stage)
    cap <- if(stage %in% c("extended","no_null_check")) limit else 100L
    tol <- if(stage=="workhorse") .001 else .0001
    threshold <- if(stage=="no_null_check") -Inf else 0
    if(stage=="workhorse") {
      f <- fit_additive(d)
    } else {
      set.seed(1L)
      invisible(sample(d$y))
      f <- susieR::susie(d$X,d$y,L=10,standardize=FALSE,estimate_prior_method="EM",
                  min_abs_corr=0,coverage=.95,max_iter=cap,tol=tol,n_purity=100,
                  check_null_threshold=threshold,verbose=FALSE)
    }
    stopifnot(identical(sem_snps(f),colnames(d$X)),all(is.finite(f$elbo)))
    a <- score_fit(d,g,f,gene,t,"standalone","susie_1_0",stage,cap,tol)
    if(stage=="workhorse" && !is.null(prev)) a$fits$max_replay_error <- compare_saved(a,prev)
    a
  })
}

# Use the two-gene manifest convention of primary_refit_main_66197922.
load_scan <- function() {
  sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
  home <- "slider_fit_npmle_unimod"
  cur <- file.path(home,"current")
  manifest <- file.path(cur,"manifest.rds")
  m <- readRDS(manifest)
  scan <- c("scan/scan_core.R","scan/fit_helpers.R","scan/slide_prior_em_utils.R")
  code <- file.path(home,"runtime",scan)
  stopifnot(all(scan %in% names(m$code)),all(unname(tools::md5sum(code))==unname(m$code[scan])))
  files <- setNames(c(manifest,file.path(m$cache,"inputs","covariates.rds"),
                      file.path(bundle,"SHA256SUMS"),code),c("manifest","covariates","release",scan))
  for(gene in names(cases)) {
    idx <- m$genes$index[match(gene,m$genes$gene)]
    stopifnot(length(idx)==1L,!is.na(idx))
    leaf <- sprintf("gene_%06d.rds",idx)
    files[paste(gene,"input")] <- file.path(m$cache,"inputs","genes",leaf)
    files[paste(gene,methods_fit)] <- file.path(cur,methods_fit,"iteration_001","results",leaf)
  }
  hashes <- setNames(unname(tools::md5sum(files)),names(files))
  h <- refs$inputs
  stopifnot(!anyNA(hashes),setequal(h$source,setdiff(names(hashes),"release")),
            identical(unname(hashes[h$source]),h$md5))
  shared <- cp_load_inputs(home)
  sys.source(code[3],envir=shared$impl)
  list(shared=shared,files=files,hashes=hashes)
}

process_case <- function(scan,gene,stage) {
  shared <- scan$shared
  m <- shared$m
  idx <- m$genes$index[match(gene,m$genes$gene)]
  g <- cp_gene_inputs(shared,gene)
  zz <- setNames(lapply(methods_fit,function(meth) {
    z <- readRDS(scan$files[[paste(gene,meth)]])
    stopifnot(isTRUE(z$complete),z$index==idx,z$method==meth,z$gene==gene,
              z$input_md5==scan$hashes[[paste(gene,"input")]],all(cases[[gene]] %in% names(z$tissues)))
    z
  }),methods_fit)
  rows <- list()
  for(t in cases[[gene]]) {
    for(meth in methods_fit) {
      z <- zz[[meth]]
      d <- make_design(g,t,z$settings)
      if(meth=="npmle") first <- d else stopifnot(identical(first,d))
      old <- check_slider(z$tissues[[t]],d)
      prior <- shared$impl$spe_prior(m$priors[[meth]],t)
      stopifnot(isTRUE(all.equal(as.numeric(old$delta_prior),prior,tolerance=1e-10)))
      rows <- c(rows,slider_checks(d,gene,t,meth,old,z$settings,prior,shared$impl,stage))
    }
    controls <- if(stage=="replay") "workhorse" else c("matched","extended","no_null_check")
    rows <- c(rows,standalone_checks(first,gene,t,zz$npmle$tissues[[t]]$fit_slide_prior,controls))
  }
  rows
}

check_tables <- function(tables) {
  x <- tables$fits
  checked <- x$stage %in% c("replay","workhorse")
  stopifnot(nrow(x)==104L,sum(x$gene=="TSKS")==32L,sum(checked)==49L,
            all(is.finite(x$max_replay_error[checked])),max(x$max_replay_error[checked])<1e-6,
            sum(x$prior=="standalone")==12L,nrow(tables$tags)==496L,nrow(tables$filters)==416L,
            !anyDuplicated(x[c("gene","tissue","model","prior","stage")]))
  # P has no dosage proxy at the cutoff in TSKS. The two masks must agree.
  for(meth in methods_fit) for(st in c("replay","extended")) {
    b <- x[x$gene=="TSKS" & x$prior==meth & x$stage==st,,drop=FALSE]
    u <- b[b$model=="primary_fixed",]
    v <- b[b$model=="primary_ld_fixed",]
    stopifnot(nrow(b)==7L,all(b$ld_size==1L),all(is.na(b$partner_pip)),
              nrow(u)==1L,nrow(v)==1L,u$n_cs==v$n_cs,u$distinct_tags==v$distinct_tags,
              abs(u$elbo-v$elbo)<1e-6,abs(u$secondary_pip-v$secondary_pip)<1e-6)
  }
  invisible(TRUE)
}

save_tables <- function(tables,out,id,inputs) {
  check_tables(tables)
  tables$inputs <- inputs
  for(k in names(tables)) write.csv(tables[[k]],file.path(out,paste0(k,".csv")),row.names=FALSE,na="")
  writeLines(c(paste("RCC",id,"CYP4F11 and TSKS. References 66213724 and 66197922."),
    "Frozen priors and cold fits. Check stage, cap and converged for each comparison.",
    capture.output(sessionInfo())),file.path(out,"provenance.txt"))
  writeLines(id,file.path(out,"COMPLETE"))
}

main <- function() {
  options(warn=1)
  id <- Sys.getenv("SLURM_JOB_ID")
  stopifnot(grepl("^[0-9]+$",id))
  out <- file.path("summary","analysis",paste0(bundle,"_",id))
  if(!dir.create(out,showWarnings=FALSE,recursive=TRUE,mode="0700")) stop("Output in use: ",out)
  scan <- load_scan()
  rows <- list()
  for(stage in c("replay","extended")) {
    for(gene in names(cases)) {
      rows <- c(rows,process_case(scan,gene,stage))
      gc(FALSE)
    }
    stopifnot(identical(unname(scan$hashes),unname(tools::md5sum(scan$files))))
    if(stage=="replay") {
      stopifnot(length(rows)==49L)
      message("Verified 46 Slider and 3 standalone replays. Starting extended comparisons.")
    }
  }
  tables <- combine(rows)
  save_tables(tables,out,id,data.frame(source=names(scan$files),md5=unname(scan$hashes)))
  print(with(tables$fits,table(gene,stage,converged)))
}
if(sys.nframe()==0L) main()
