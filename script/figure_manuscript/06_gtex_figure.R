#!/usr/bin/env Rscript
# Run this script after 01--05. Edit panel order, titles and size below.
# Rscript --vanilla script/figure_manuscript/06_gtex_figure.R
fig_dir <- "script/figure_manuscript"
fig_out <- "output/figure_manuscript"
for (f in c("01_priors.R","02_agreement.R","03_expression.R","04_sharing.R"))
  source(file.path(fig_dir,f))

# EM coding weights are a separate fit. Step 18 records its largest absolute
# change from step 17 per tissue. Local prior_history.csv stops at step 4.
mix_summary <- function(out = fig_out) {
  w <- read.csv("results_em/iteration_018/priors.csv")
  cols <- c("pi_add","pi_rec","pi_dom")
  stopifnot(nrow(w)==27, all(w$iteration==18), !anyDuplicated(w$tissue),
            max(abs(rowSums(w[cols])-1))<1e-8,
            all(w$source_iteration==17), all(is.finite(w$max_abs_prior_change)))
  write.csv(w[c("tissue","iteration",cols,"max_abs_prior_change")],
            file.path(out,"mix_em.csv"),row.names=FALSE)
  invisible(w)
}

# Schematic in point units, drawn with base R primitives so labels and arrows
# remain text and vector objects in the PDF. NPMLE is the primary prior.
plot_gtex_design <- function() {
  op <- par(mar=c(.45,.25,1.8,.25), family="sans", xaxs="i", yaxs="i")
  on.exit(par(op))
  plot.new()
  plot.window(c(0,100), c(0,100))
  ink <- "#132C3D"
  grey <- "#486476"
  teal <- "#046B75"
  rule <- "#8DA5B1"
  label <- function(x,y,s,col=ink,font=1,cex=.88)
    text(x,y,s,col=col,font=font,cex=cex)
  link <- function(x,y,to) arrows(x,y,x,to,length=.045,angle=29,col=rule,lwd=.95)
  rect(2,80,98,99,col="#EAF0F5",border=NA)
  label(50,93,"GTEx v8   /   27 tissue categories",font=2,cex=.97)
  label(50,85,expression(italic(cis)*"-SNPs within 500 kb of each TSS"),grey)
  segments(50,80,50,75,col=rule)
  segments(17,75,83,75,col=rule)
  link(c(17,50,83),75,69)
  for(i in seq_along(c(17,50,83))) {
    x <- c(17,50,83)[i]
    rect(x-15.6,41,x+15.6,68,col=if(i==2) "#D9F1EC" else "#EFF3F5",border=NA)
    label(x,62,c("SuSiE 1.0","SuSiE-slider","SuSiE-MIX")[i],
          col=if(i==2) teal else ink, font=2,cex=.88)
    label(x,51,c("Additive\ndosage","17 values\nof the slider","3 codings\nfit by EM")[i],grey,cex=.84)
  }
  link(50,41,36)
  rect(29,17,98,35,col="#EAF6F4",border=NA)
  label(63.5,29.5,"Fixed tissue priors",teal,font=2)
  label(63.5,21.7,"NPMLE and unimodal",teal)
  segments(17,41,17,12,col=rule)
  segments(17,12,64,12,col=rule)
  segments(64,17,64,12,col=rule)
  link(41,12,8)
  label(50,3,"Compare CSs in 398,256 gene-tissue pairs",font=2,cex=.90)
}

panel_title <- function(letter, title) {
  x <- grconvertX(c(.015,.074), from="nfc", to="user")
  y <- grconvertY(.952, from="nfc", to="user")
  text(x,y,c(letter,title),adj=c(0,.5),cex=c(1.28,1.06),
       family="sans",font=2,col="#132C3D",xpd=NA)
}
plot_gtex <- function() {
  par(mfrow=c(3,2), cex=1, family="sans", mar=c(3,3,1.65,1))
  plot_prior_panel()
  panel_title("a","Tissue-specific slider priors")
  plot_gtex_design()
  panel_title("b","Fine-mapping gene expression")
  plot_agreement_counts()
  panel_title("c","Credible sets per gene and tissue")
  plot_agreement_enrichment()
  panel_title("d","Non-additivity in additional sets")
  plot_expression_panel(unit="per_CS",cutoff="n05",top_margin=2.18)
  panel_title("e","Expression and calls at lfsr < 0.05")
  plot_sharing_panel(top_margin=2.18)
  panel_title("f","Slider estimates at shared leads")
}

save_gtex <- function(out=fig_out, width=7.2, height=8.45) {
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  mix_summary(out)
  cairo_pdf(file.path(out,"gtex.pdf"), width=width, height=height, pointsize=9)
  tryCatch(plot_gtex(), finally=dev.off())
  png(file.path(out,"gtex.png"), width=width, height=height,
      units="in", res=320, pointsize=9, type="cairo")
  tryCatch(plot_gtex(), finally=dev.off())
  invisible(out)
}
if (sys.nframe()==0L) save_gtex()
