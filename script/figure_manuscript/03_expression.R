#!/usr/bin/env Rscript
# Rscript --vanilla script/figure_manuscript/03_expression.R
# Run from susie_mix. Add --all-lfsr to require full CS scores for all curves.
# Otherwise, if full scores are unavailable, only the 0.10 curve uses the
# smaller expression.html export, with its own ranks and denominator.
expr_out <- "output/figure_manuscript/expression"
expr_col <- c(npmle="#046B75", unimodal="#B44617")
expr_ink <- "#132C3D"
expr_root <- "slider_fit_npmle_unimod/summaries"
expr_scores <- "output/figure_manuscript/score_inputs"

expression_score_file <- function(method) {
  files <- c(file.path(expr_root,method,"delta_summary.rds"),
             file.path(expr_scores,paste0(method,".csv")))
  files[file.exists(files)][1L]
}

expression_full_scores <- function() {
  all(!is.na(vapply(names(expr_col),expression_score_file,character(1))))
}

expression_calls <- function(method) {
  folder <- file.path(expr_root, method, "vs_susie1.0/plot")
  calls <- read.csv(file.path(folder, "slider_cs_lfsr_lt_0.05/selected_cs.csv"))
  weights <- file.path(folder, "additive_1_cs_vs_slider_2_cs/regression_priors.csv")
  stopifnot(all(calls$prior_md5 == unname(tools::md5sum(weights))),
            all(calls$method == method), all(calls$purity > .5),
            all(calls$cs_lfsr >= 0 & calls$cs_lfsr < .05),
            !anyDuplicated(calls[c("gene","tissue","cs")]))
  calls
}

# The selected CSs identify every call at .01 and .05. For a full-scan .10
# curve use either RCC summaries or the corresponding scalar CSV exports.
expression_pairs <- function(method, include_10 = FALSE) {
  file <- file.path("output/slider_expression", method, "gene_tissue.csv")
  cols <- c("gene","tissue","mean_cpm","n_hp","n_positive")
  if (requireNamespace("data.table", quietly=TRUE)) {
    a <- as.data.frame(data.table::fread(file, select=cols, nThread=2L))
  } else {
    a <- read.csv(file, colClasses=ifelse(names(read.csv(file, nrows=0)) %in% cols,
                                       NA_character_, "NULL"))
  }
  key <- function(x) paste(x$gene, x$tissue, sep="\r")
  stopifnot(nrow(a) == 490509L, !anyDuplicated(key(a)),
            all(a$n_positive >= 0 & a$n_positive <= a$n_hp))
  a <- a[a$n_hp > 0, ]
  stopifnot(all(is.finite(a$mean_cpm) & a$mean_cpm >= 0), length(unique(a$tissue)) == 27L)
  d <- expression_calls(method)
  id <- match(key(d), key(a))
  stopifnot(!anyNA(id), all(tabulate(id, nrow(a)) == a$n_positive))
  a$n01 <- tabulate(id[d$cs_lfsr < .01], nrow(a))
  a$n05 <- a$n_positive
  if (include_10) {
    path <- expression_score_file(method)
    if (is.na(path)) stop("Missing full CS scores for ",method,". Supply delta_summary.rds or ",
                          file.path(expr_scores,paste0(method,".csv")))
    if (endsWith(path,".rds")) {
      obj <- readRDS(path)
      stopifnot(isTRUE(obj$metadata$progress$complete), !NROW(obj$errors))
      z <- as.data.frame(obj$results)
    } else z <- read.csv(path)
    stopifnot(all(c("gene","tissue","cs","purity","cs_lfsr") %in% names(z)))
    stopifnot(all(is.finite(z$purity)))
    z <- z[z$purity > .5, ]
    i <- match(key(z), key(a))
    stopifnot(!anyNA(i), !anyDuplicated(z[c("gene","tissue","cs")]),
              all(tabulate(i, nrow(a)) == a$n_hp),
              all(is.finite(z$cs_lfsr) & z$cs_lfsr >= 0 & z$cs_lfsr <= 1),
              all(tabulate(i[z$cs_lfsr < .05], nrow(a)) == a$n05),
              all(tabulate(i[z$cs_lfsr < .01], nrow(a)) == a$n01))
    a$n10 <- tabulate(i[z$cs_lfsr < .10], nrow(a))
  }
  a
}

# A pair's sets tie on CPM. Assign one midrank to them all, then sum their
# actual positive counts. Rerank separately for the gene-tissue analysis.
read_expression_bins <- function(include_10 = FALSE) {
  methods <- names(expr_col)
  rows <- lapply(methods, function(m) {
    a <- expression_pairs(m, include_10)
    tissues <- sort(unique(a$tissue))
    counts <- a[intersect(c("n01","n05","n10"),names(a))]
    bins <- function(unit) {
      per_cs <- unit == "per_CS"
      n <- if (per_cs) a$n_hp else rep(1L,nrow(a))
      hits <- if (per_cs) counts else 1L * (counts > 0)
      i <- rep(seq_len(nrow(a)), n)
      ranks <- ave(a$mean_cpm[i],a$tissue[i],FUN=function(x)
        1L + floor(20 * (rank(x, ties.method="average") - .5) / length(x)))
      bin <- ranks[cumsum(n)]
      group <- (match(a$tissue,tissues)-1L)*20L + bin
      tally <- function(x) {
        v <- numeric(length(tissues)*20L)
        y <- rowsum(x, group, reorder=FALSE)
        v[as.integer(rownames(y))] <- y[,1L]
        c(rowSums(matrix(v, nrow=20L)), v)
      }
      data.frame(unit,method=m,tissue=rep(c("All",tissues),each=20L),bin=1:20,
                 total=tally(n),lapply(as.data.frame(hits),tally))
    }
    rbind(bins("per_CS"),bins("primary"))
  })
  x <- do.call(rbind,rows)
  stopifnot(nrow(x)==4*28*20,!anyDuplicated(x[c("unit","method","tissue","bin")]),
            all(x$n01 <= x$n05 & x$n05 <= x$total))
  x
}

expression_tables <- function(x, out) {
  stats <- intersect(c("total","n01","n05","n10"),names(x))
  extra <- subset(x, tissue!="All" & !tissue %in% c("Ovary","Uterus","Prostate","Vagina"))
  extra$tissue <- "Excluding four tissues"
  x <- rbind(x,extra)
  rates <- function(a) {
    y <- colSums(a[stats])
    pct <- round(100 * y[-1L] / y[1L], 4)
    names(pct) <- sub("^n","pct",names(pct))
    c(y,pct)
  }
  bands <- list("0-100"=1:20,"0-5"=1,"0-10"=1:2,"10-30"=3:6,"0-50"=1:10,"50-100"=11:20,"80-100"=17:20)
  tbl <- do.call(rbind,lapply(split(x,x[c("unit","method","tissue")],drop=TRUE),function(g) {
    a <- do.call(rbind,lapply(bands,function(b) rates(g[g$bin %in% b,])))
    data.frame(unit=g$unit[1],method=g$method[1],tissue=g$tissue[1],percentile=names(bands),a)
  }))
  write.csv(tbl,file.path(out,"expression_bands.csv"),row.names=FALSE)

  check <- do.call(rbind,lapply(names(expr_col),function(m) {
    root <- file.path(expr_root,m,"vs_susie1.0/plot")
    priors <- file.path(root,"additive_1_cs_vs_slider_2_cs/regression_priors.csv")
    w <- as.matrix(read.csv(priors)[,sprintf("w_%02d",1:17)])
    d <- expression_calls(m)
    v <- subset(tbl,method==m & unit=="per_CS" & percentile=="0-100" & tissue=="All")
    stopifnot(nrow(v)==1L, v$n05==nrow(d), v$n01==sum(d$cs_lfsr<.01))
    res <- data.frame(method=m,median_p0=median(w[,9]),median_p_abs_le_025=median(rowSums(w[,7:11])),
      cs01=v$n01,cs05=v$n05,mean_lfsr05=mean(d$cs_lfsr),sum_lfsr05=sum(d$cs_lfsr),
      share_from_delta_zero=sum(d$cs_p_additive)/sum(d$cs_lfsr))
    if ("n10" %in% names(v)) {
      res$cs10 <- v$n10
      res$mean_lfsr10_lower <- (sum(d$cs_lfsr)+.05*(v$n10-v$n05))/v$n10
      res$mean_lfsr10_upper <- (sum(d$cs_lfsr)+.10*(v$n10-v$n05))/v$n10
    }
    res
  }))
  write.csv(check,file.path(out,"cs_sign_error_bounds.csv"),row.names=FALSE)
  tbl
}

# Switch unit to "primary" to count each gene once in each tissue.
plot_expression_panel <- function(x = read_expression_bins(), unit = "per_CS",
                                  cutoff = "n05", top_margin = 1.65) {
  op <- par(mar=c(3.2,3.5,top_margin,.95), mgp=c(1.8,.42,0),
            tcl=-.18, las=1, family="sans", col.axis=expr_ink, fg=expr_ink)
  on.exit(par(op))
  d <- x[x$unit == unit & x$tissue == "All",]
  d$pct <- 100 * d[[cutoff]] / d$total
  yt <- pretty(c(0, max(d$pct)*1.06), 5)
  plot(NA, xlim=c(0,100), ylim=range(yt), xaxs="i", yaxs="i",
       xlab="", ylab="", axes=FALSE)
  abline(h=yt, col="#DBE5E9", lwd=.75)
  axis(1, seq(0,100,20), cex.axis=.80, lwd=.65)
  axis(2, yt, cex.axis=.80, lwd=.65)
  mtext("Within-tissue expression percentile", side=1, line=1.56, cex=.88)
  mtext(if (unit == "per_CS") "CSs below threshold (%)" else "Pairs with a call (%)",
        side=2, line=2.05, las=0, cex=.88)
  for (m in names(expr_col)) {
    v <- d[d$method == m,]
    lines(5*v$bin-2.5, v$pct, type="o", col=expr_col[m],
          pch=if (m == "npmle") 16 else 2, cex=.65, lwd=1.2)
  }
  legend("topright", legend=c("NPMLE","Unimodal"), col=expr_col, pch=c(16,2),
         lwd=1.2, bty="n", cex=.80, seg.len=1.3, text.col=expr_ink, inset=.008)
}

# Read only the numeric 20-bin counts in the archived expression explorer.
# Its data rows encode n05, total, CPM minimum, CPM maximum, n01 and n10.
# The archive's ranks were computed on its own sample. Never merge its
# positive counts into full-scan bins or divide by full-scan totals.
archived_expression_bins <- function(path="expression.html") {
  src <- readLines(path,warn=FALSE)
  stopifnot("const preview=false;" %in% src, any(startsWith(src,'const tissues=["All",')))
  do.call(rbind, lapply(names(expr_col),function(m) {
    prefix <- paste0('"20/eligible/per_CS/',m,'/1":')
    line <- src[startsWith(src,prefix)]
    stopifnot(length(line)==1L)
    txt <- sub(",$","",substring(line,nchar(prefix)+1L))
    a <- read.csv(text=gsub("],[","\n",substring(txt,3,nchar(txt)-2),fixed=TRUE),
                  header=FALSE,na.strings="null",colClasses="integer")
    stopifnot(nrow(a)==20L, ncol(a)==6L, all(a$V2>0), all(a$V5>=0 & a$V5<=a$V1),
              all(a$V1<=a$V6 & a$V6<=a$V2))
    data.frame(method=m,bin=1:20,total=a$V2,n01=a$V5,n05=a$V1,n10=a$V6)
  }))
}

expression_curves <- function(x) {
  full <- subset(x,unit=="per_CS" & tissue=="All")
  curve <- function(z, sample, field, shown) {
    data.frame(method=z$method, sample, cutoff=as.integer(sub("^n","",field))/100,
               bin=z$bin, positive=z[[field]], total=z$total,
               percent=100*z[[field]]/z$total, shown)
  }
  rows <- list(curve(full,"full","n01",TRUE),curve(full,"full","n05",TRUE))
  if ("n10" %in% names(full)) {
    rows[[3]] <- curve(full,"full","n10",TRUE)
  } else {
    message("S38 uses the smaller expression.html sample only for lfsr < 0.10.")
    a <- archived_expression_bins()
    # Check totals within each prior. Bin assignments can differ between scans.
    for (m in names(expr_col)) {
      totals <- function(z) colSums(z[z$method==m,c("total","n01","n05")])
      missing <- totals(full)-totals(a)
      stopifnot(all(missing>=0), missing["n01"]<=missing["n05"], missing["n05"]<=missing["total"])
    }
    rows[[3]] <- curve(a,"expression.html","n10",TRUE)
    # Keep matched-sample sensitivity results in the exported table.
    rows[[4]] <- curve(a,"expression.html","n01",FALSE)
    rows[[5]] <- curve(a,"expression.html","n05",FALSE)
  }
  do.call(rbind,rows)
}

plot_expression_supplement <- function(x, bands, curves=expression_curves(x)) {
  # Shared scales across columns. Every dot in the lower plots pools ten bins.
  d <- bands[bands$unit == "per_CS" & bands$percentile %in% c("0-50","50-100") &
               !bands$tissue %in% c("All","Excluding four tissues"),]
  dd <- merge(d[d$percentile == "0-50",], d[d$percentile == "50-100",],
              by=c("method","tissue"), suffixes=c("_low","_high"))
  layout(matrix(1:4,2,byrow=TRUE), heights=c(1,2.15))
  par(family="sans", cex=1, fg=expr_ink, col.axis=expr_ink, col.lab=expr_ink,
      mgp=c(1.75,.42,0), cex.axis=.83, cex.lab=.88, tcl=-.2, las=1)
  lab <- c(npmle="NPMLE",unimodal="Unimodal")
  palette <- c("#677582","#046B75","#B44617")
  ticks <- seq(0,4*ceiling(max(curves$percent[curves$shown])/4),4)
  cuts <- c(.01,.05,.10)
  for (m in names(lab)) {
    v <- curves[curves$shown & curves$method==m,]
    labels <- sprintf("lfsr < %.2f",cuts)
    types <- c(1,1,1)
    if (any(v$sample=="expression.html")) {
      labels[3] <- paste(labels[3],"(subset)")
      types[3] <- 2
    }
    par(mar=c(3.5,3.2,1.7,.85))
    plot(NA, xlim=c(0,100), ylim=range(ticks), xaxs="i", yaxs="i", axes=FALSE,
         xlab="Within-tissue expression percentile", ylab="CSs below threshold (%)")
    abline(h=ticks, col="#DBE5E9", lwd=.75)
    axis(1,seq(0,100,20)); axis(2,ticks)
    for (k in seq_along(cuts)) {
      z <- v[v$cutoff==cuts[k],]
      stopifnot(nrow(z)==20L,all(z$bin==1:20))
      lines(5*z$bin-2.5, z$percent, col=palette[k], type="o", pch=c(0,16,2)[k],
            lty=types[k], lwd=1.15, cex=.62)
    }
    legend("topright", legend=labels, col=palette, lty=types, pch=c(0,16,2), lwd=1.15,
           cex=.79, bg="white", box.col=NA, seg.len=1.5, text.col=expr_ink)
    mtext(paste(if(m=="npmle") "a " else "b ", lab[m]), 3, .55, adj=0, font=2, cex=1.08)
    n <- function(cut) format(sum(v$total[v$cutoff==cut]),big.mark=",")
    note <- paste(n(.05),"CSs")
    if (types[3]==2) note <- paste0(note,"  /  subset of ",n(.10))
    mtext(note,3,.55,adj=1,cex=.78,col="#4A6370")
  }
  xt <- pretty(c(0,dd$pct05_low,dd$pct05_high), n=5)
  for (m in names(lab)) {
    v <- dd[dd$method == m,]
    v <- v[order(v$tissue, decreasing=TRUE),]
    j <- seq_len(nrow(v))
    par(mar=c(3.1,7.1,2.6,1.15))
    plot(NA, xlim=range(xt), ylim=c(.3,27.7), axes=FALSE, xaxs="i", yaxs="i",
         xlab="CSs with lfsr < 0.05 (%)", ylab="")
    abline(v=xt, col="#DBE5E9", lwd=.75)
    abline(h=j, col="#EFF2F4", lwd=.6)
    axis(1, xt); axis(2, at=j, labels=v$tissue, tick=FALSE, cex.axis=.78)
    segments(v$pct05_high, j, v$pct05_low, j, col="#92A7AE", lwd=1.1)
    points(v$pct05_high, j, pch=2, col=palette[3], cex=.72, xpd=NA)
    points(v$pct05_low, j, pch=16, col=palette[2], cex=.77, xpd=NA)
    mtext(paste(if(m=="npmle") "c " else "d ", lab[m]),3,1.55,adj=0,font=2,cex=1.08)
    legend(x=0, y=29.3, legend=c("Lower half","Upper half"), horiz=TRUE,
           col=palette[2:3], pch=c(16,2), cex=.80, bty="n", xpd=NA, text.col=expr_ink)
  }
}

build_expression <- function(out=expr_out, include_10=expression_full_scores()) {
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  x <- read_expression_bins(include_10)
  b <- expression_tables(x, out)
  write.csv(x, file.path(out,"bins.csv"), row.names=FALSE)
  curves <- expression_curves(x)
  write.csv(curves, file.path(out,"expression_supplement_curves.csv"), row.names=FALSE)
  cairo_pdf(file.path(out,"expression_supplement.pdf"), 7.2, 8.2, pointsize=9)
  tryCatch(plot_expression_supplement(x,b,curves), finally=dev.off())
  invisible(x)
}
if (sys.nframe() == 0L)
  build_expression(include_10=expression_full_scores() || "--all-lfsr" %in% commandArgs(TRUE))
