#!/usr/bin/env Rscript
# Run after 02 and 04. Count genes across comparable tissues and ask whether
# matched sets change lead more frequently when the slider CS lfsr is < 0.05.
gene_and_lead_checks <- function(root="slider_fit_npmle_unimod/summaries",
                                 out="output/figure_manuscript", B=1000L) {
  tables <- file.path(out,"agreement")
  a <- read.csv(file.path(tables,"agreement_cs_details.csv"))
  b <- read.csv(file.path(tables,"agreement_jaccard.csv"))
  z <- merge(a[a$matched,], b, by.x=c("gene","tissue","method","cs"),
             by.y=c("gene","tissue","method","slider_cs"))
  stopifnot(nrow(z)==nrow(b), !anyNA(z$lt05))
  set.seed(11503)
  stats <- lapply(c("npmle","unimodal"), function(m) {
    path <- file.path(root,m,"vs_susie1.0")
    x <- readRDS(file.path(path,"agreement_summary.rds"))
    g <- x$metadata$settings$gene_index
    # A gene with a call in any comparable tissue counts once per method.
    d <- subset(x$results, status=="comparable")
    index <- function(v) paste(v$gene, v$tissue, sep="\r")
    cs <- x$cs[x$cs$purity > .5,]
    counts <- function(model) tabulate(match(index(cs[cs$model==model,]),index(d)),nrow(d))
    s <- counts("slider")
    r <- counts("additive")
    totals <- rowsum(cbind(s, r, mismatch=as.integer(s!=r)), d$gene)
    stopifnot(nrow(d)==398256, nrow(totals)==14802, sum(r)==23895,
              sum(s)==sum(a$method==m))
    gs <- totals[,"s"]>0
    gr <- totals[,"r"]>0

    # Resample TSS blocks, retaining all tissues and all matches in a block.
    y <- z[z$method==m,]
    j <- match(y$gene,g$gene)
    block <- paste(g$chromosome[j],(g$tss[j]-1) %/% 1e6)
    hit <- y$lt05
    change <- !y$same_lead
    stopifnot(!anyNA(j), !anyNA(change))
    tab <- rowsum(1*cbind(hit, other=!hit, yes=change & hit, no=change & !hit),block)
    nr <- nrow(tab)
    pct_diff <- function(v) 100*(v["yes"]/v["hit"]-v["no"]/v["other"])
    boot <- replicate(B, pct_diff(colSums(tab[sample.int(nr,nr,replace=TRUE),])))
    ci <- quantile(boot,c(.025,.975),names=FALSE)
    data.frame(method=m, genes=nrow(totals), both=sum(gs & gr), either=sum(gs | gr),
               slider_only=sum(gs & !gr), additive_only=sum(!gs & gr),
               same_profile=sum(totals[,"mismatch"]==0),
               same_nonzero_profile=sum(totals[,"mismatch"]==0 & gs),
               n_blocks=nr, n_lt05=sum(hit), changed_lt05=sum(change & hit),
               n_other=sum(!hit), changed_other=sum(change & !hit),
               pct_point_difference=unname(pct_diff(colSums(tab))),
               lower95=ci[1], upper95=ci[2], mean_jaccard_lt05=mean(y$jaccard[hit]),
               mean_jaccard_other=mean(y$jaccard[!hit]))
  })
  stats <- do.call(rbind,stats)
  write.csv(stats,file.path(tables,"gene_and_lead_checks.csv"),row.names=FALSE)
  print(stats,row.names=FALSE)
  # Check the example is not driving the correlation in the main scatter.
  d <- subset(read.csv(file.path(out,"sharing/scatter.csv")),
              rule=="all" & tissue_x=="Blood Vessel" & tissue_y=="Nerve")
  f <- lapply(split(d,d$method), function(y) {
    keep <- y$gene!="TMEM191B"
    data.frame(method=y$method[1], n=nrow(y), r=cor(y$x,y$y),
               n_other=sum(keep), r_other=cor(y$x[keep],y$y[keep]))
  })
  write.csv(do.call(rbind,f),file.path(out,"sharing/highlight_check.csv"),row.names=FALSE)
  invisible(stats)
}
if (sys.nframe()==0L) gene_and_lead_checks()
