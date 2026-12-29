#!/usr/bin/env Rscript
# Read-only extraction from saved GTEx fits. Base R 4.2+. Run from susie_mix.
# The bundle provides case_lbf/targets.csv with gene,tissue,file.
same <- function(x, y, tol=1e-7)
  length(x)==1L && length(y)==1L &&
    ((is.na(x) && is.na(y)) || isTRUE(abs(x-y) < tol))

read_reference <- function(scan, method, targets) {
  folder <- file.path(scan, "summaries", method, "vs_susie1.0")
  select <- function(name, keep) {
    path <- file.path(folder,paste0("agreement_",name,".csv"))
    header <- names(read.csv(path,nrows=0L))
    stopifnot(all(keep %in% header))
    d <- read.csv(path, colClasses=ifelse(header %in% keep,NA_character_,"NULL"),
                  stringsAsFactors=FALSE, comment.char="")
    d[d$gene %in% targets$gene & d$tissue %in% targets$tissue,,drop=FALSE]
  }
  regions <- select("summary",c("gene","tissue","status","sample_check",
    "additive_status","slider_status","n_cs_additive","n_cs_slider","n_additive",
    "n_slider","n_snps_additive","n_snps_slider","n_common_snps","likelihood_difference"))
  sets <- select("cs",c("gene","tissue","model","cs_number","cs","component",
    "n_snps","purity","lead_index","lead_snp","lead_pip"))
  list(regions=regions,sets=sets)
}

# Same posterior check as ff_bf_status in the scan's followup_fits.R.
# Keep saved component values, including the legacy additive rounding convention.
component_bf <- function(f, ell, j, model) {
  a <- f[["alpha"]]
  component <- f[["lbf"]][ell]
  scalar <- length(component)==1L && is.finite(component)
  if (!scalar) component <- NA_real_
  mat <- f[["lbf_variable"]]
  variable <- !is.null(mat)
  lead <- NA_real_
  if (variable) {
    stopifnot(is.matrix(mat), identical(dim(mat),dim(a)),
              is.null(colnames(mat)) || identical(colnames(mat),colnames(a)),
              is.null(rownames(mat)) || is.null(rownames(a)) || identical(rownames(mat),rownames(a)))
    variable <- all(is.finite(mat[ell,]))
    if (variable) lead <- mat[ell,j]
  }
  status <- if (!variable && !scalar) "missing_both" else if (!variable) "missing_variable" else
    if (!scalar) "missing_component" else "ok"
  prior <- f[["pi"]]
  if (variable && is.null(prior)) status <- paste0(status,"_unchecked_prior")
  if (variable && !is.null(prior)) {
    stopifnot(length(prior)==ncol(a), all(is.finite(prior)), all(prior>0),
              same(sum(prior),1,1e-6),
              is.null(names(prior)) || identical(names(prior),colnames(a)))
    x <- mat[ell,]
    v <- x + log(prior)
    offset <- max(v)
    total <- offset + log(sum(exp(v-offset)))
    stopifnot(max(abs(exp(v-total)-a[ell,])) < 1e-6)
    valid <- total
    if (model=="additive")
      valid <- c(total,offset+log(sum(exp(x-offset)*(prior+sqrt(.Machine$double.eps)))))
    if (scalar && !any(abs(valid-component)<1e-6)) stop("Inconsistent component log BF")
  }
  data.frame(component_lbf=unname(component),lead_lbf=unname(lead),lbf_status=status)
}

get_fit <- function(x, model, ref, sets) {
  additive <- model=="additive"
  label <- if (additive) "additive" else "slider"
  f <- x[[if (additive) "susie_add" else "fit_slide_prior"]]
  rows <- sets[sets$model==label,,drop=FALSE]
  if (ref[[paste0(label,"_status")]]!="ok") {
    stopifnot(!nrow(rows))
    return(list(ell=NA_real_,ids=character(),sets=NULL))
  }
  if (is.null(f)) stop("Missing expected ", model, " fit")
  a <- f[["alpha"]]
  ids <- colnames(a)
  # Match sem_snps for both scans. Some checkpoints use predictor labels
  # in alpha and store biological variant IDs in a separate map.
  map <- x[[if (additive) "add_predictor_map" else "predictor_map"]]
  if (!is.null(map)) {
    stopifnot(all(c("predictor_index","snp") %in% names(map)))
    stopifnot(!anyDuplicated(map$predictor_index),setequal(map$predictor_index,seq_len(ncol(a))))
    k <- match(seq_len(ncol(a)),map$predictor_index)
    if (!is.null(ids) && !is.null(map$predictor_name))
      stopifnot(identical(ids,as.character(map$predictor_name[k])))
    ids <- as.character(map$snp[k])
  }
  if (!additive && length(x[["snps"]])) stopifnot(identical(ids,as.character(x[["snps"]])))
  n <- if (length(x[["n_ind"]])) x[["n_ind"]] else x[["n"]]
  if (!length(n) || is.na(n)) n <- if (length(x[["sample_ids"]])) length(x[["sample_ids"]]) else NA_integer_
  stopifnot(is.matrix(a),length(ids)==ncol(a),!anyNA(ids),all(nzchar(ids)),!anyDuplicated(ids),
            all(is.finite(a)),max(abs(rowSums(a)-1))<1e-6,
            ncol(a)==ref[[paste0("n_snps_",label)]],
            same(n,ref[[paste0("n_",label)]]))
  elbo <- f[["elbo"]]
  kl <- f[["KL"]]
  ell <- if (length(elbo) && length(kl) && is.finite(tail(elbo,1L)) && all(is.finite(kl)))
    as.numeric(tail(elbo,1L)+sum(kl)) else NA_real_
  cs <- f$sets$cs
  ix <- f$sets$cs_index
  stopifnot(length(cs)==nrow(rows),length(cs)==ref[[paste0("n_cs_",label)]],
            length(ix)==length(cs),!anyNA(ix),all(ix %in% seq_len(nrow(a))))
  result <- lapply(seq_along(cs),function(k) {
    e <- ix[k]
    members <- cs[[k]]
    j <- members[which.max(a[e,members])]
    id <- if (is.null(names(cs))) paste0("L",e) else names(cs)[k]
    r <- rows[rows$cs_number==k,,drop=FALSE]
    purity <- f$sets$purity
    value <- NA_real_
    if ("min.abs.corr" %in% colnames(purity)) {
      at <- if (id %in% rownames(purity)) match(id,rownames(purity)) else k
      value <- as.numeric(purity[at,"min.abs.corr"])
    }
    stopifnot(nrow(r)==1L,r$component==e,r$cs==id,r$lead_index==j,
              r$lead_snp==ids[j],r$n_snps==length(members),same(r$purity,value),
              same(r$lead_pip,f$pip[j]))
    data.frame(gene=ref$gene,tissue=ref$tissue,model=model,cs=id,component=e,
      n_snps=length(members),purity=value,high_purity=value>.5,
      lead_snp=ids[j],lead_pip=f$pip[j],lead_alpha=a[e,j],
      component_bf(f,e,j,model),row.names=NULL)
  })
  list(ell=ell,ids=ids,sets=do.call(rbind,result))
}

case_export <- function(targets_path="case_lbf/targets.csv",
                        run=Sys.getenv("SLURM_JOB_ID"), root=".") {
  if (!grepl("^[A-Za-z0-9_-]+$",run)) stop("Supply a fresh run ID")
  scan <- file.path(root,"slider_fit_npmle_unimod")
  out <- file.path(root,"summary","analysis",paste0("case_lbf_",run))
  if (file.exists(out)) stop("Existing output: ",out)
  targets <- read.csv(targets_path,colClasses="character")
  stopifnot(all(c("gene","tissue","file") %in% names(targets)),nrow(targets)>0,
            !anyNA(targets),all(grepl("^gene_[0-9]{6}\\.rds$",targets$file)),
            all(grepl("^[A-Za-z0-9_.-]+$",targets$gene)),all(nzchar(targets$tissue)),
            !anyDuplicated(targets[c("gene","tissue")]))
  methods <- c("npmle","unimodal")
  refs <- setNames(lapply(methods,function(m) read_reference(scan,m,targets)),methods)
  regions <- sets <- list()
  for (g in unique(targets$gene)) {
    targets_g <- targets[targets$gene==g,,drop=FALSE]
    file <- unique(targets_g$file)
    stopifnot(length(file)==1L)
    message("Reading ",g," (",file,")")
    original <- file.path(root,"results",paste0(g,".rds"))
    baseline <- if (file.exists(original)) readRDS(original) else list()
    for (m in methods) {
      path <- file.path(scan,"current",m,"iteration_001","results",file)
      saved <- readRDS(path)
      stopifnot(isTRUE(saved$complete),saved$gene==g,saved$method==m,
                identical(sprintf("gene_%06d.rds",saved$index),file))
      for (t in targets_g$tissue) {
        message("  ",m," / ",t)
        pick <- function(tbl) tbl[tbl$gene==g & tbl$tissue==t,,drop=FALSE]
        ref <- pick(refs[[m]]$regions)
        cs <- pick(refs[[m]]$sets)
        if (nrow(ref)!=1L) stop("Missing or repeated agreement record")
        a <- get_fit(baseline[[t]],"additive",ref,cs)
        b <- get_fit(saved$tissues[[t]],m,ref,cs)
        common <- length(intersect(a$ids,b$ids))
        score <- if (ref$sample_check %in% c("ids_match","counts_match_ids_unavailable"))
          2*(b$ell-a$ell) else NA_real_
        stopifnot(common==ref$n_common_snps,same(score,ref$likelihood_difference,1e-6))
        if (m=="npmle") sets[[length(sets)+1L]] <- a$sets
        sets[[length(sets)+1L]] <- b$sets
        regions[[length(regions)+1L]] <- data.frame(gene=g,tissue=t,method=m,
          sample_check=ref$sample_check,n_additive=ref$n_additive,n_slider=ref$n_slider,
          n_common_snps=common,additive_ell=a$ell,slider_ell=b$ell,
          likelihood_difference=score,status=ref$status,
          n_cs_additive=ref$n_cs_additive,n_cs_slider=ref$n_cs_slider,
          n_snps_additive=ref$n_snps_additive,n_snps_slider=ref$n_snps_slider)
      }
      rm(saved)
    }
    rm(baseline)
  }
  sets <- do.call(rbind,sets)
  regions <- do.call(rbind,regions)
  stopifnot(nrow(regions)==2L*nrow(targets),!is.null(sets),
            !anyDuplicated(sets[c("gene","tissue","model","cs")]))
  if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Cannot create ",out)
  write.csv(sets,file.path(out,"sets.csv"),row.names=FALSE,na="")
  write.csv(regions,file.path(out,"regions.csv"),row.names=FALSE,na="")
  stopifnot(file.copy(targets_path,file.path(out,"targets.csv")))
  print(table(sets$model,sets$lbf_status))
  writeLines(c(paste("targets",nrow(targets)),paste("sets",nrow(sets)),R.version.string),
             file.path(out,"COMPLETE"))
  message("Verified ",nrow(regions)," comparisons. Results in ",out)
  invisible(out)
}

if (sys.nframe()==0L) case_export()
