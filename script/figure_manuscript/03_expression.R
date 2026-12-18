#!/usr/bin/env Rscript
# Rscript --vanilla script/figure_manuscript/03_expression.R
# Work from susie_mix. Requires jsonlite. No JavaScript is executed.
expr_out <- "output/figure_manuscript/expression"
expr_col <- c(npmle="#046B75", unimodal="#B44617")
expr_ink <- "#132C3D"

# Dashboard columns 1, 5 and 6 count detections for 0.05, 0.01 and 0.10.
# Use the combined eligibility rule and the same independently ranked units.
read_expression_bins <- function() {
  src <- readLines("expression.html",warn=FALSE)
  stopifnot("const preview=false;" %in% src)
  tn <- jsonlite::fromJSON(sub(";$","",sub("^const tissues=","",grep("^const tissues=",src,value=TRUE))))
  lines <- grep('^"20/eligible/',src,value=TRUE)
  ids <- strsplit(sub('^"20/eligible/([^"]+)":.*$','\\1',lines),"/")
  rows <- lapply(seq_along(lines),function(i) {
    tags <- ids[[i]]
    mat <- jsonlite::fromJSON(sub(",$","",sub('^"[^"]+":',"",lines[i])))
    stopifnot(nrow(mat)==20,ncol(mat)==6,all(mat[,5]<=mat[,1] & mat[,1]<=mat[,6] & mat[,6]<=mat[,2]))
    data.frame(unit=tags[1],method=tags[2],tissue=tn[as.integer(tags[3])],bin=1:20,
               total=mat[,2],n01=mat[,5],n05=mat[,1],n10=mat[,6])
  })
  x <- do.call(rbind,rows)
  stopifnot(nrow(x)==4*length(tn)*20,!anyDuplicated(x[c("unit","method","tissue","bin")]))
  totals <- aggregate(cbind(total,n01,n05,n10) ~ method + unit + bin,
                      x[x$tissue != "All",], sum)
  stopifnot(nrow(merge(x[x$tissue == "All",], totals)) == 80)
  x
}

expression_tables <- function(x, out) {
  tn <- unique(x$tissue)
  subsets <- c("Ovary","Uterus","Prostate","Vagina")
  extra <- subset(x, tissue!="All" & !tissue %in% subsets)
  extra$tissue <- "Excluding four tissues"
  x <- rbind(x,extra)
  counts <- function(a) colSums(a[c("total","n01","n05","n10")])
  rates <- function(a) {
    y <- counts(a)
    c(y,round(100*y[2:4]/y[1],4))
  }
  bands <- list("0-100"=1:20,"0-5"=1,"0-10"=1:2,"10-30"=3:6,"0-50"=1:10,"50-100"=11:20,"80-100"=17:20)
  tbl <- do.call(rbind,lapply(split(x,x[c("unit","method","tissue")],drop=TRUE),function(g) {
    a <- t(vapply(bands,function(b) rates(g[g$bin %in% b,]),numeric(7)))
    colnames(a) <- c("total","n01","n05","n10","pct01","pct05","pct10")
    data.frame(unit=g$unit[1],method=g$method[1],tissue=g$tissue[1],percentile=names(bands),a)
  }))
  write.csv(tbl,file.path(out,"expression_bands.csv"),row.names=FALSE)
  
  
  # Previously reported positive fits excluded by the final ELBO increment filter.
  omit <- list(unimodal=c("AXDND1 Thyroid","NPS Uterus","VGLL2 Adipose Tissue"),
               npmle=c("ATOH1 Prostate","AXDND1 Thyroid","PRAMEF18 Prostate","PWP2 Brain",
                       "SFXN4 Vagina","VGLL2 Adipose Tissue"))
  check <- do.call(rbind,lapply(names(omit),function(m) {
    root <- file.path("slider_fit_npmle_unimod/summaries",m,"vs_susie1.0/plot")
    priors <- file.path(root,"additive_1_cs_vs_slider_2_cs/regression_priors.csv")
    w <- as.matrix(read.csv(priors)[,sprintf("w_%02d",1:17)])
    d <- read.csv(file.path(root,"slider_cs_lfsr_lt_0.05/selected_cs.csv"))
    rmfit <- paste(d$gene,d$tissue) %in% omit[[m]]
    stopifnot(all(d$prior_md5==unname(tools::md5sum(priors))),all(!d$converged[rmfit]),
              all(d$cs_lfsr>=0 & d$cs_lfsr<.05 & d$purity>.50),!anyDuplicated(d[c("gene","tissue","cs")]))
    d <- d[!rmfit,]
    for (unit in c("primary","per_CS")) {
      a <- subset(tbl,method==m & percentile=="0-100")
      a <- a[a$unit==unit,]
      for (t in tn) {
        y <- a[a$tissue==t,]
        z <- if(t=="All") d else d[d$tissue==t,]
        n <- function(v) if(unit=="primary") nrow(unique(v[c("gene","tissue")])) else nrow(v)
        stopifnot(nrow(y)==1,n(z)==y$n05,n(z[z$cs_lfsr<.01,])==y$n01)
      }
    }
    v <- subset(tbl,method==m & unit=="per_CS" & percentile=="0-100" & tissue=="All")
    nnew <- v$n10-v$n05
    data.frame(method=m,median_p0=median(w[,9]),median_p_abs_le_025=median(rowSums(w[,7:11])),
      cs01=v$n01,cs05=v$n05,cs10=v$n10,mean_lfsr05=mean(d$cs_lfsr),sum_lfsr05=sum(d$cs_lfsr),
      share_from_delta_zero=sum(d$cs_p_additive)/sum(d$cs_lfsr),
      mean_lfsr10_lower=(sum(d$cs_lfsr)+.05*nnew)/v$n10,
      mean_lfsr10_upper=(sum(d$cs_lfsr)+.10*nnew)/v$n10)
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

plot_expression_supplement <- function(x, bands) {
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
  for (m in names(lab)) {
    v <- x[x$unit == "per_CS" & x$tissue == "All" & x$method == m,]
    par(mar=c(3.5,3.2,1.7,.85))
    plot(NA, xlim=c(0,100), ylim=c(0,16), xaxs="i", yaxs="i", axes=FALSE,
         xlab="Within-tissue expression percentile", ylab="CSs below threshold (%)")
    abline(h=seq(0,16,4), col="#DBE5E9", lwd=.75)
    axis(1,seq(0,100,20)); axis(2,seq(0,16,4))
    for (k in 1:3) {
      yy <- 100 * v[[c("n01","n05","n10")[k]]] / v$total
      stopifnot(max(yy) <= 16)
      lines(5*v$bin-2.5, yy, col=palette[k], type="o", pch=c(0,16,2)[k], lwd=1.15, cex=.62)
    }
    legend("topright", legend=c("lfsr < 0.01","lfsr < 0.05","lfsr < 0.10"), col=palette,
           pch=c(0,16,2), lwd=1.15, cex=.79, bty="n", seg.len=1.25, text.col=expr_ink)
    mtext(paste(if(m=="npmle") "a " else "b ", lab[m]), 3, .55, adj=0, font=2, cex=1.08)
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
    points(v$pct05_high, j, pch=2, col=palette[3], cex=.72)
    points(v$pct05_low, j, pch=16, col=palette[2], cex=.77)
    mtext(paste(if(m=="npmle") "c " else "d ", lab[m]),3,1.55,adj=0,font=2,cex=1.08)
    legend(x=0, y=29.3, legend=c("Lower half","Upper half"), horiz=TRUE,
           col=palette[2:3], pch=c(16,2), cex=.80, bty="n", xpd=NA, text.col=expr_ink)
  }
}

build_expression <- function(out=expr_out) {
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  x <- read_expression_bins()
  b <- expression_tables(x, out)
  write.csv(x, file.path(out,"bins.csv"), row.names=FALSE)
  cairo_pdf(file.path(out,"expression_supplement.pdf"), 7.2, 8.2, pointsize=9)
  tryCatch(plot_expression_supplement(x,b), finally=dev.off())
  invisible(x)
}
if (sys.nframe() == 0L) build_expression()
