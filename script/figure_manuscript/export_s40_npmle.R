#!/usr/bin/env Rscript
# Run from the RCC susie_mix root on a compute node. No packages or refitting.
# Rscript --vanilla script/figure_manuscript/export_s40_npmle.R
# Sync only output/figure_manuscript/s40_npmle/slider_lead_effects_npmle.rds.
# Repeating the same command reuses complete batches and checks the final export.

s40_gene_beta <- function(rows, fit_dir) {
  path <- file.path(fit_dir, rows$file[1L])
  z <- readRDS(path)
  if (!isTRUE(z$complete) || !identical(z$method, "npmle") ||
      !isTRUE(all(z$gene == rows$gene))) stop("Wrong or incomplete fit in ", path)
  vapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i, ]
    f <- z$tissues[[r$tissue]]$fit_slide_prior
    j <- r$lead_index
    e <- r$component
    scale <- f$X_column_scale_factors[j]
    if (!isTRUE(colnames(f$alpha)[j] == r$lead_snp &&
                f$sets$cs_index[r$cs_number] == e &&
                abs(f$alpha[e,j] - r$lead_alpha) < 1e-7 &&
                abs(weighted.mean(f$delta_grid, f$alpha_delta[e,j,]) -
                    r$lead_delta_mean) < 1e-7 &&
                is.finite(scale) && scale > 0 && is.finite(f$mu[e,j])))
      stop("Fit and CS summary disagree for ", r$gene, " / ", r$tissue, " / ", r$cs)
    unname(f$mu[e,j] / scale)
  }, numeric(1))
}

export_s40_npmle <- function(root="slider_fit_npmle_unimod",
                             out="output/figure_manuscript/s40_npmle",
                             cache="~/slider_lead_effects_npmle.rds",
                             batch_size=50L) {
  src <- file.path(root, "summaries/npmle/delta_summary.rds")
  fits <- file.path(root, "current/npmle/iteration_001/results")
  if (!file.exists(src)) stop("Run from the RCC project root. Missing ", src)
  signature <- unname(tools::md5sum(src))
  s <- readRDS(src)
  stopifnot(!is.na(signature), isTRUE(s$metadata$progress$complete), !NROW(s$errors))
  fields <- c("gene","tissue","cs_number","cs","component","lead_snp",
              "lead_delta_mean","lead_delta_forced","lead_lfsr")
  d <- as.data.frame(s$results)[c(fields,"lead_index","lead_alpha","file")]
  use <- !d$lead_delta_forced
  stopifnot(nrow(d)==31895L, !anyNA(use), length(unique(d$tissue))==27L,
            !anyDuplicated(d[c("gene","tissue","cs_number")]),
            all(is.finite(d$lead_delta_mean[use])), all(is.finite(d$lead_lfsr[use])),
            sum(d$lead_lfsr[use] < .05)==1727L)
  rm(s)
  target <- file.path(out,"slider_lead_effects_npmle.rds")
  save_new <- function(value,path) {
    tmp <- tempfile(tmpdir=dirname(path))
    saveRDS(value,tmp)
    if (file.exists(path) || !file.rename(tmp,path)) stop("Cannot publish ",path)
  }
  # Check the summary signature and all lead identities in their original order.
  read_beta <- function(file) {
    x <- readRDS(file)
    y <- as.data.frame(x$data)
    if (!identical(x$signature,signature) || nrow(y)!=nrow(d) ||
        !is.numeric(y$beta) || !all(vapply(fields, function(k)
          identical(d[[k]],y[[k]]), logical(1))))
      stop("Cache does not match the NPMLE summary: ",file)
    y$beta
  }
  if (file.exists(target)) {
    stopifnot(all(is.finite(read_beta(target)[use])))
    message("Verified existing export ",target)
    return(invisible(target))
  }
  beta <- rep(NA_real_, nrow(d))
  if (file.exists(cache)) beta <- tryCatch(read_beta(cache),error=function(e) {
    message(conditionMessage(e),". Reading saved gene fits instead.")
    rep(NA_real_, nrow(d))
  })
  message(sum(use & is.finite(beta))," / ",sum(use)," estimable leads available in cache.")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  # Batches are defined by all estimable leads so a growing home cache cannot
  # change the mapping between a checkpoint and its CS rows.
  groups <- split(which(use), d$file[use])
  batches <- split(groups, ceiling(seq_along(groups)/batch_size))
  folder <- file.path(out,paste0("batches-v1-",signature,"-",batch_size))
  if (any(!is.finite(beta[use]))) dir.create(folder,showWarnings=FALSE)
  for (k in seq_along(batches)) {
    batch <- batches[[k]]
    ii <- unlist(batch,use.names=FALSE)
    if (all(is.finite(beta[ii]))) next
    path <- file.path(folder,sprintf("batch_%04d.rds",k))
    if (file.exists(path)) {
      b <- readRDS(path)
      stopifnot(identical(ii,b$rows),length(b$beta)==length(ii),all(is.finite(b$beta)))
      beta[ii] <- b$beta
    } else {
      message("Reading batch ",k," / ",length(batches))
      for (idx in batch) {
        missing <- idx[!is.finite(beta[idx])]
        if (length(missing)) beta[missing] <- s40_gene_beta(d[missing,],fits)
      }
      stopifnot(all(is.finite(beta[ii])))
      save_new(list(rows=ii,beta=beta[ii]),path)
    }
  }
  # Keep all CSs for denominator checks. No beta is needed for fixed-zero leads.
  beta[!use] <- NA_real_
  stopifnot(all(is.finite(beta[use])),identical(signature,unname(tools::md5sum(src))))
  save_new(list(signature=signature,data=data.frame(d[fields],beta=beta)),target)
  stopifnot(identical(beta,read_beta(target)))
  message("Verified ",sum(use)," estimable leads among ",nrow(d)," CSs. Sync ",target)
  invisible(target)
}

if (sys.nframe()==0L) export_s40_npmle()
