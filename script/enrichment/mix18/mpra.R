# Wang et al. MPRA. Match autosomal GRCh38 variants by ordered alleles.
# Tier 1 and tier 1+2 are nested definitions of a hit in the same assay.
# Preserve negative assay results (0) and unmeasured variants (NA).
e18_mpra_types <- c(Blood="k562",Liver="hepg2")
e18_mpra_models <- c("additive","mix","npmle","unimodal")
e18_mpra_tracks <- function(tissue) paste0("mpra_",e18_mpra_types[[tissue]],c("_tier1","_tier12"))

e18_mpra_spec <- function(run) {
  manifest <- file.path(run,"annotations.csv")
  a <- read.csv(manifest,stringsAsFactors=FALSE)
  tissues <- names(e18_mpra_types)
  tracks <- unlist(lapply(tissues,e18_mpra_tracks),use.names=FALSE)
  i <- match(tracks,a$annotation)
  stopifnot(all(c("format","build","tissue","missing") %in% names(a)),
            !anyNA(i),!anyDuplicated(a$annotation),all(a$format[i]=="variants"),
            all(a$build[i]=="GRCh38"),all(a$missing[i]=="unknown"),
            all(a$tissue[i]==rep(tissues,each=2)))
  files <- sapply(1:22,function(ch) file.path(run,"tracks",ch,paste0(i,".rds")))
  dimnames(files) <- list(tracks,as.character(1:22))
  if (!all(file.exists(files))) stop("Missing cached MPRA tracks in ",run)
  list(files=files,sources=c(manifest,as.vector(files)))
}

e18_mpra_reader <- function(spec) {
  # Only about ten thousand measured variants per cell line. Read once per worker.
  track <- function(label) {
    z <- do.call(rbind,lapply(spec$files[label,],function(path) {
      x <- readRDS(path)
      if (is.null(x)) return(NULL)
      stopifnot(all(c("key","value") %in% names(x)),all(x$value %in% 0:1))
      data.frame(key=as.character(x$key),value=as.integer(x$value))
    }))
    stopifnot(NROW(z)>0L,!anyDuplicated(z$key),identical(e18_slider_names(z$key),z$key))
    setNames(z$value,z$key)
  }
  assays <- lapply(names(e18_mpra_types),function(tissue) {
    labels <- e18_mpra_tracks(tissue)
    t1 <- track(labels[1])
    t12 <- track(labels[2])
    stopifnot(setequal(names(t1),names(t12)))
    mat <- cbind(t1,t12[names(t1)])
    colnames(mat) <- labels
    stopifnot(all(mat[,1]<=mat[,2]))
    mat
  })
  names(assays) <- names(e18_mpra_types)
  function(snps,tissue) {
    if (!tissue %in% names(assays)) return(NULL)
    mat <- assays[[tissue]]
    ids <- e18_slider_names(snps)
    a <- mat[match(ids,rownames(mat)),,drop=FALSE]
    rownames(a) <- snps
    a
  }
}

e18_mpra_pair <- function(fits,a,keep) {
  stopifnot(all(e18_mpra_models %in% names(fits)),is.matrix(a),ncol(a)==2L,
            is.logical(keep),length(keep)==nrow(a),!anyNA(keep),
            identical(is.na(a[,1]),is.na(a[,2])),all(is.na(a) | a %in% 0:1))
  j <- which(!is.na(a[,1]))
  stopifnot(all(a[j,1]<=a[j,2]))
  regions <- data.frame(tested=nrow(a),measured=length(j),
                        tested_clean=sum(keep),measured_clean=sum(keep[j]))
  data <- list(snp=if (length(j)) e18_slider_names(rownames(a)[j]) else character(),
               clean=unname(keep[j]),tier1=unname(a[j,1]),tier12=unname(a[j,2]))
  for (model in e18_mpra_models) {
    f <- fits[[model]]
    stopifnot(identical(names(f$pip),rownames(a)),all(is.finite(f$pip)),
              all(f$pip>=0 & f$pip<=1))
    data[[model]] <- unname(f$pip[j])
    sets <- f$sets$cs
    lead <- integer(length(sets))
    clean_set <- logical(length(sets))
    if (length(j) && length(sets)) {
      s <- f$cs_summary
      el <- if (model %in% c("mix","additive")) s$component[which(s$retained)] else seq_along(sets)
      stopifnot(length(el)==length(sets),all(el>=1 & el<=nrow(f$alpha)),ncol(f$alpha)==nrow(a))
      for (i in seq_along(sets)) {
        ids <- sets[[i]]
        stopifnot(length(ids)>0L,all(ids>=1 & ids<=nrow(a)))
        q <- f$alpha[el[i],]
        top <- which(q==max(q))
        if (length(top)==1L) {
          stopifnot(top %in% ids)
          lead[i] <- top
        }
        clean_set[i] <- all(keep[ids])
      }
    }
    data[[paste0(model,"_member")]] <- j %in% unlist(sets,use.names=FALSE)
    data[[paste0(model,"_lead")]] <- j %in% lead
    data[[paste0(model,"_member_clean_cs")]] <- j %in% unlist(sets[clean_set],use.names=FALSE)
    data[[paste0(model,"_lead_clean_cs")]] <- j %in% lead[clean_set]
  }
  list(mpra_regions=regions,mpra_hits=as.data.frame(data,stringsAsFactors=FALSE,row.names=NULL))
}

e18_mpra_report <- function(rows,matched,out) {
  key <- c("gene","tissue")
  support <- data.table::as.data.table(matched)[matched==TRUE & tissue %in% names(e18_mpra_types),
                                             .(gene,tissue,n_common_snps)]
  if (!nrow(support)) return(invisible(NULL))
  stopifnot(!anyDuplicated(support,by=key),NROW(rows$mpra_regions)>0)
  r <- merge(support,data.table::as.data.table(rows$mpra_regions),by=key,all.x=TRUE)
  stopifnot(nrow(r)==nrow(support),all(r$tested==r$n_common_snps),all(r$measured<=r$tested),
            all(r$measured_clean<=r$tested_clean),all(r$tested_clean<=r$tested))
  h <- merge(support[,.(gene,tissue)],data.table::as.data.table(rows$mpra_hits),by=key)
  stopifnot(!anyDuplicated(h,by=c(key,"snp")),nrow(h)==sum(r$measured),
            sum(h$clean)==sum(r$measured_clean))
  # One vote per biological variant per cell line. The maximum PIP across
  # mapped genes can come from a different gene for each method.
  if (nrow(h)) {
    agree <- h[,.(consistent=data.table::uniqueN(clean)==1L &&
       data.table::uniqueN(tier1)==1L && data.table::uniqueN(tier12)==1L),by=.(tissue,snp)]
    stopifnot(all(agree$consistent))
    flags <- setdiff(names(h),c(key,"snp","clean","tier1","tier12"))
    v <- h[,lapply(.SD,max),by=.(tissue,snp,clean,tier1,tier12),.SDcols=flags]
    v <- merge(v,h[,.(genes=.N),by=.(tissue,snp)],by=c("tissue","snp"))
  } else {
    v <- h[,!"gene",with=FALSE]
    v[,genes:=integer()]
  }
  write <- function(d,name) data.table::fwrite(d,file.path(out,paste0("mpra_",name,".csv")))
  write(v,"unique_variants")
  edges <- c(0,.001,.01,.1,.5,.9,1)
  bins <- c("[0,0.001)","[0.001,0.01)","[0.01,0.1)","[0.1,0.5)","[0.5,0.9)","[0.9,1)","1")
  background <- pip <- cs <- list()
  for (t in unique(r$tissue)) for (mask in c("all","no_segdup")) {
    clean_only <- mask=="no_segdup"
    d <- v[v$tissue==t & (!clean_only | v$clean)]
    b <- r[r$tissue==t]
    tested <- sum(if (clean_only) b$tested_clean else b$tested)
    measured <- sum(if (clean_only) b$measured_clean else b$measured)
    stopifnot(sum(d$genes)==measured)
    for (tier in 1:2) {
      hit <- d[[c("tier1","tier12")[tier]]]
      bg <- if (length(hit)) mean(hit) else NA_real_
      tag <- data.frame(tissue=t,annotation=e18_mpra_tracks(t)[tier],mask=mask)
      background[[length(background)+1L]] <- data.frame(tag,regions=nrow(b),
        tested_occurrences=tested,measured_occurrences=measured,unassayed_occurrences=tested-measured,
        measured_variants=length(hit),hits=sum(hit),background=bg)
      summarize <- function(model,selection,take) {
        n <- sum(take)
        k <- sum(hit[take])
        frac <- if (n) k/n else NA_real_
        data.frame(tag,model=model,selection=selection,measured=n,hits=k,
                   fraction=frac,background=bg,fold=if (isTRUE(bg>0)) frac/bg else NA_real_)
      }
      for (model in e18_mpra_models) {
        at <- findInterval(d[[model]],edges)
        stopifnot(all(at %in% seq_along(bins)))
        for (i in seq_along(bins))
          pip[[length(pip)+1L]] <- summarize(model,bins[i],at==i)
        pip[[length(pip)+1L]] <- summarize(model,">=0.90",at>=6L)
        for (k in c("member","lead",if(clean_only) c("member_clean_cs","lead_clean_cs")))
          cs[[length(cs)+1L]] <- summarize(model,k,as.logical(d[[paste0(model,"_",k)]]))
      }
    }
  }
  b <- data.table::rbindlist(background)
  write(b,"background")
  write(data.table::rbindlist(pip),"pip")
  write(data.table::rbindlist(cs),"cs")
  invisible(b)
}
