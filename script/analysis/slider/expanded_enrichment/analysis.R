# R 4.2 and data.table. Keep the original fixed-prior extraction and matching logic.
suppressPackageStartupMessages(library(data.table))
app <- "script/analysis/slider/expanded_enrichment"
source(file.path(app,"engine/followup.R"))
source(file.path(app,"engine/delta_groups.R"))
source(file.path(app,"review.R"))
fu_scripts <- c(fu_scripts,file.path(app,c("analysis.R","review.R","engine/delta_groups.R")))

# Retain the fitted object just within this tissue. Nothing is refitted.
base_region <- ff_region
ff_region <- function(gene,tissue,method,additive,slider,locus,min_purity=NULL,include_pip=FALSE) {
  r <- base_region(gene,tissue,method,additive,slider,locus,min_purity,include_pip)
  if (any(r$signals$model=="slider")) {
    r$fit <- slider[["fit_slide_prior"]]
    r$ids <- sem_snps(r$fit,slider[["predictor_map"]])
  }
  r
}

# A continuous score can look binary when only a few rows have measurements.
base_pip <- fp_count
fp_count <- function(r, annotations) {
  base_pip(r,annotations[!grepl("^(siraj_abs_log2skew|eqtl_r7_)",names(annotations))])
}

# Append the CS sign and a single component-specific record per SNP/tissue.
# Never condition a component's functional score on its CS or on nonzero delta.
expanded_delta <- function(r, ann) {
  z <- r$signals
  z$cs_lfsr <- z$cs_mean_delta <- NA_real_
  z$direction <- NA_character_
  z$any_segdup <- NA
  idx <- which(z$model=="slider")
  members <- NULL
  if (length(idx)) {
    f <- r$fit
    ids <- r$ids
    m <- match(ff_snp_id(ids),r$snps)
    grid <- f$delta_grid
    stopifnot(!anyNA(m),is.logical(f$delta_forced),length(f$delta_forced)==length(ids),
              identical(dim(f$alpha_delta),c(dim(f$alpha),length(grid))),
              any(grid==0),all(is.finite(grid)),!anyDuplicated(grid))
    chunks <- lapply(idx,function(k) {
      j <- f$sets$cs[[z$cs_number[k]]]
      ell <- z$component[k]
      w <- matrix(f$alpha_delta[ell,j,,drop=FALSE],nrow=length(j))
      a <- f$alpha[ell,j]
      mass <- rowSums(w)
      stopifnot(length(j)==z$n_snps[k],all(is.finite(w)),all(w>=0),
                all(abs(mass-a)<1e-7),all(!is.na(f$delta_forced[j])),
                all(w[f$delta_forced[j],grid!=0,drop=FALSE]<1e-9))
      cs <- sem_delta(colSums(w),grid)
      meta <- list(cs_lfsr=cs$lfsr,cs_mean_delta=cs$delta_mean,
                   direction=if(cs$p_recessive_like>cs$p_dominant_like) "negative" else
                     if(cs$p_recessive_like<cs$p_dominant_like) "positive" else "tied",
                   any_segdup=if(is.null(ann$segmental_duplication)) NA else
                     any(ann$segmental_duplication[m[j]]==1))
      rows <- NULL
      if (isTRUE(z$purity[k]>.5)) {
        p <- w/mass
        pos <- rowSums(p[,grid>0,drop=FALSE])
        neg <- rowSums(p[,grid<0,drop=FALSE])
        status <- ifelse(f$delta_forced[j],"forced_delta_zero",ifelse(mass>0,"ok","zero_mass"))
        ok <- status=="ok"
        rows <- data.table(gene=r$gene,tissue=r$tissue,locus=r$locus,method=r$method,
          snp=ids[j],component=ell,cs=z$cs[k],alpha=a,lead=seq_along(j)==which.max(a),
          pip=sem_pip(f)[j],status=status,
          lfsr=ifelse(ok,rowSums(p[,grid==0,drop=FALSE])+pmin(neg,pos),NA_real_),
          direction=ifelse(!ok,NA_character_,ifelse(neg>pos,"negative",ifelse(pos>neg,"positive","tied"))),
          index=m[j])
      }
      list(meta=meta,rows=rows)
    })
    s <- rbindlist(lapply(chunks,"[[","meta"))
    for(nm in names(s)) z[[nm]][idx] <- s[[nm]]
    members <- rbindlist(lapply(chunks,"[[","rows"))
    if (NROW(members)) {
      setorder(members,-alpha,component)
      members <- members[!duplicated(snp)]
      for(nm in names(ann)) set(members,j=paste0("track_",nm),value=ann[[nm]][members$index])
      members[,index:=NULL]
    } else members <- NULL
  }
  list(signals=z,members=members)
}

base_score <- fu_score
fu_score <- function(r,annotations,gwas,config) {
  if (!nrow(r$signals)) return(base_score(r,annotations,gwas,config))
  d <- expanded_delta(r,annotations)
  r$signals <- d$signals
  out <- base_score(r,annotations,gwas,config)
  out$member_scores <- d$members
  if (NROW(out$enrichment_pairs)) {
    # Distinguish well-assayed posterior mass from well-assayed redistribution.
    s <- r$signals
    i <- which(s$model=="slider" & s$class=="shared")
    j <- which(s$model=="additive" & s$class=="shared")
    j <- j[match(s$pair[i],s$pair[j])]
    change <- abs(r$alpha[i,,drop=FALSE]-r$alpha[j,,drop=FALSE])
    total <- rowSums(change)
    observed <- change %*% !is.na(do.call(cbind,annotations))
    coverage <- observed/total
    coverage[total<=1e-12,] <- NA_real_
    stopifnot(identical(out$enrichment_pairs$pair,rep(s$pair[i],length(annotations))))
    out$enrichment_pairs$posterior_tv <- rep(total/2,length(annotations))
    out$enrichment_pairs$observed_change_fraction <- as.numeric(coverage)
  }
  out
}

expanded_main <- function(args) {
  phase <- args[1]
  if (phase %in% c("prepare","extract","summarize")) {
    fu_main(c("enrichment",args))
    return(invisible(NULL))
  }
  dir <- file.path(Sys.getenv("FU_OUT"),"enrichment")
  p <- readRDS(file.path(dir,"plan.rds"))
  stopifnot(identical(p$methods,fu_methods),identical(p$mode,"enrichment"))
  fu_check(p)
  if (phase=="validate") {
    fu_check(p,seq_len(nrow(p$genes)))
    stopifnot(identical(tools::md5sum(p$stamps$path),p$signature))
    return(invisible(NULL))
  }
  stopifnot(phase=="review")
  fu_verify(p,dir)
  expanded_review(p)
}

if(sys.nframe()==0L) expanded_main(commandArgs(TRUE))
