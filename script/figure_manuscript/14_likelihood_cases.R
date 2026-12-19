#!/usr/bin/env Rscript
# Exploratory case review, separate from the paper. Run from susie_mix.
# First run script/analysis/slider_likelihood_extremes.R with top >= 20.
# Uses base R for the index. The optional qpdf package appends archived pages.
build_likelihood_cases <- function(out="output/slider_likelihood_extremes",
                                   append_plots=requireNamespace("qpdf",quietly=TRUE)) {
  read <- function(n) read.csv(file.path(out,paste0(n,".csv")),stringsAsFactors=FALSE)
  x <- read("extremes")
  summary <- read("summary")
  h <- subset(summary,group=="histogram")
  key <- function(z) paste(z$gene,z$tissue,sep="/")
  # Explicit case selection. The negative tail includes the top three losses
  # and two further negative cases for which regional plots are available.
  ids <- c("MDGA1/Blood","TPSD1/Adipose Tissue","TPSD1/Muscle",
           "OR4C46/Uterus","OR5M11/Uterus","PRB1/Vagina","CYP4F11/Thyroid","ARL17B/Skin",
           "DEFB118/Ovary","DRICH1/Spleen","NAPRT/Blood Vessel","NPIPA5/Thyroid","CGB8/Muscle")
  cases <- function(p) {
    a <- subset(x,prior==p)
    z <- a[match(ids,key(a)),]
    stopifnot(!anyNA(z$D),identical(key(z),ids))
    z
  }
  a <- cases("npmle")
  a$unimodal <- cases("unimodal")$D
  selected <- !is.na(a$existing_plot) & file.exists(a$existing_plot) & !is.na(a$page)
  a$booklet <- NA_integer_
  a$booklet[selected] <- 1L+seq_len(sum(selected))
  write.csv(a,file.path(out,"case_index.csv"),row.names=FALSE)
  cover <- file.path(out,"case_index.pdf")
  draw <- function() {
    ink <- "#153349"
    grey <- "#476171"
    teal <- "#006963"
    rust <- "#AB411E"
    line <- "#C7D8DF"
    par(mar=rep(0,4), xaxs="i", yaxs="i", family="sans")
    plot.new()
    plot.window(c(0,600),c(0,760))
    lab <- function(x,y,v,size=10,col=ink,bold=FALSE,right=FALSE)
      text(x,y,v,adj=c(as.numeric(right),.5),cex=size/10,col=col,font=if (bold) 2 else 1)
    rule <- function(y) segments(24,y,576,y,col=line,lwd=.8)
    lab(24,731,"GTEx     /     EXPLORATORY MODEL COMPARISON",9,teal,TRUE)
    lab(24,704,"Where does Slider fit better or worse?",19,ink,TRUE)
    lab(24,681,"D is twice the difference in expected log likelihood between Slider and SuSiE 1.0.",10.8)
    lab(24,665,"Positive values favour Slider. This in-sample score has no calibrated significance threshold.",10.8)
    rule(649)
    lab(24,632,"Regions with a high-purity credible set (CS) in both fits",11.5,ink,TRUE)
    xs <- c(24,215,311,399,486,572)
    row <- function(x,y,v,b=FALSE,col=ink,size=10) {
      for(i in seq_along(x)) lab(x[i],y,v[i],size,rep_len(col,length(x))[i],b,i>1)
    }
    row(xs,611,c("Prior","Regions","D > 0","Median D","D > 10","D < -10"),TRUE,grey,9.4)
    for (i in 1:2) row(xs,611-18*i,c(c("NPMLE","Unimodal")[i],format(h$n[i],big.mark=","),
      sprintf("%.1f%%",h$pct_positive[i]),sprintf("%.2f",h$median_D[i]),
      format(h$above_10[i],big.mark=","),h$below_minus10[i]))
    rule(561)
    lab(24,542,"Selected regions and archived NPMLE plots",11.5,ink,TRUE)
    xs <- c(24,183,261,334,411,479,528,575)
    row(xs,520,c("Gene","Tissue","D, NPMLE","D, unimodal","With reads","CS count","Calls","Page"),TRUE,grey,9.2)
    y <- 479-18*(seq_len(nrow(a))-1)-23*((seq_len(nrow(a))>3)+(seq_len(nrow(a))>8))
    for (i in seq_along(ids)) {
      if (i %in% c(1,4,9)) {
        label <- c("Same lead SNP with PIP above 0.5 in both fits","Five largest gains","Selected losses")
        lab(24,y[i]+19,label[match(i,c(1,4,9))],9.5,grey,TRUE)
      }
      v <- a[i,]
      color <- if (v$D>0) teal else rust
      row(xs,y[i],c(v$gene,v$tissue,sprintf("%+.2f",v$D),sprintf("%+.2f",v$unimodal),
        paste0(v$with_reads,"/",v$donors),paste(v$additive_hp,"to",v$slider_hp),v$slider_cs05,
        if(is.na(v$booklet)) "\u2014" else v$booklet),FALSE,c(ink,ink,color,color,ink,ink,ink,grey),9.7)
    }
    rule(203)
    lab(24,184,"How to read the cases",11.5,ink,TRUE)
    textlines <- c("With reads counts donors with detectable expression. CS count runs from SuSiE 1.0 to Slider",
      "at purity above 0.5. Calls count NPMLE sets with CS lfsr below 0.05. A dash marks a missing plot.",
      "MDGA1 retains the same lead in blood. Its PIP rises from 0.904 to 0.999. At NAPRT in blood",
      "vessel, Slider changes the lead and reports one set where the additive fit reports two.",
      "The three largest gains each involve a single donor with reads. All six Slider sets in these",
      "regions were constrained to additivity. A large gain alone does not establish a nonzero slider.",
      "The following pages reproduce the archived NPMLE plots. PIP axis ranges can differ by model.")
    lab(24,c(164,149,125,110,86,71,42),textlines,10.1,grey)
  }
  cairo_pdf(cover,width=600/72,height=760/72,pointsize=10)
  tryCatch(draw(),finally=dev.off())
  if (append_plots) {
    idx <- which(selected)
    tmp <- tempfile()
    dir.create(tmp)
    pages <- file.path(tmp,paste0(seq_along(idx),".pdf"))
    for (i in seq_along(idx)) {
      j <- idx[i]
      qpdf::pdf_subset(a$existing_plot[j],pages=a$page[j],output=pages[i])
    }
    qpdf::pdf_combine(c(cover,pages),output=file.path(out,"likelihood_cases.pdf"))
  }
  invisible(a)
}
if (sys.nframe()==0L) build_likelihood_cases()
