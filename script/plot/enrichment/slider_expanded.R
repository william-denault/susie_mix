# Primary high-purity estimates only. Standalone from the review directory or on RCC.
suppressPackageStartupMessages(library(data.table))
expanded_figures <- function(folder) {
  read <- function(n) fread(file.path(folder,paste0(n,".csv")),na.strings=c("NA",""))
  x <- read("strata")[comparison=="slider_minus_susie10" & mask=="all" & is.na(call)]
  cls <- read("classes_vs_shared")
  sign <- read("negative_vs_positive")
  recur <- read("recurrent_contrasts")
  labels <- c(dnase_cluster_pooled="Pooled DNase", phastcons_100way_element="phastCons elements",
    segmental_duplication="Segmental duplication",encode_accessible="Matched accessible cCRE",
    encode_mismatched="Mismatched accessible cCRE",encode_promoter="Promoter-like",
    encode_proximal="Proximal enhancer-like",encode_distal="Distal enhancer-like",
    encode_partial_accessible="Accessibility, partial data",encode_partial_h3k27ac="H3K27ac, partial data",
    siraj_emvar="Siraj MPRA emVar",mpra_k562_tier1="K562 tier 1",mpra_k562_tier12="K562 tiers 1 + 2",
    mpra_hepg2_tier1="HepG2 tier 1",mpra_hepg2_tier12="HepG2 tiers 1 + 2")
  ink <- "#17344A"; teal <- "#007668"; gray <- "#506779"
  pdf(file.path(folder,"enrichment_report.pdf"),width=11.7,height=8.3,useDingbats=FALSE)
  on.exit(dev.off())
  par(mar=rep(0,4),family="Helvetica",xaxs="i",yaxs="i")
  page <- 0L
  chart <- function(tab,title,subtitle,unit,caption) {
    tab <- copy(tab[annotation %in% names(labels)])
    stopifnot(!anyDuplicated(tab$annotation))
    if(!nrow(tab)) return(invisible(NULL))
    tab <- tab[order(match(annotation,names(labels)))]
    if("measured" %in% names(tab)) tab[,counts:=paste(measured,"/",eligible)]
    else tab[,counts:=paste(n,"/",n_reference)]
    page <<- page+1L
    plot.new(); plot.window(c(0,1170),c(830,0))
    rect(0,0,1170,830,col="#FBFCFD",border=NA)
    txt <- function(x,y,s,size=1,color=ink,font=1,adj=0)
      text(x,y,s,adj=c(adj,.5),cex=size,col=color,font=font)
    txt(44,37,"GTEx     /     SuSiE Slider NPMLE     /     CS purity > 0.5",.98,teal,2)
    txt(1125,37,sprintf("%02d",page),1,teal,2,1)
    txt(44,83,title,1.8,ink,2)
    txt(44,122,subtitle,1.02,gray)
    txt(44,171,"Binary annotation",.95,ink,2)
    txt(375,171,unit,.89,ink,2,.5)
    txt(681,171,"Difference in percentage points",.95,ink,2,.5)
    txt(1125,171,"Estimate  [95% interval]",.95,ink,2,1)
    y <- if(nrow(tab)==1) 300 else seq(213,min(664,213+47*(nrow(tab)-1)),length.out=nrow(tab))
    for(i in seq_along(y)) if(i%%2L) rect(37,y[i]-14,1134,y[i]+14,col="#EDF3F5",border=NA)
    d <- 100*tab$difference; a <- 100*tab$lo95; b <- 100*tab$hi95
    extent <- max(abs(c(a,b,d)),.001,na.rm=TRUE)
    step <- max(pretty(c(0,extent),n=3))
    px <- function(v) 681+195*v/step
    marks <- seq(-step,step,length.out=5)
    segments(px(marks),196,px(marks),693,col=ifelse(marks==0,"#8197A5","#DAE3E8"),lty=ifelse(marks==0,1,3))
    txt(px(marks),710,format(marks,trim=TRUE,digits=3),.88,gray,1,.5)
    txt(47,y,unname(labels[tab$annotation]),.94)
    txt(375,y,tab$counts,.89,gray,1,.5)
    col <- ifelse(d<0,"#B24C22",teal)
    segments(px(a),y,px(b),y,col=col,lwd=2)
    points(px(d),y,pch=21,bg=col,col="white",cex=1.13)
    val <- ifelse(is.finite(a),sprintf("%+.3f  [%+.3f, %+.3f]",d,a,b),
                  ifelse(is.finite(d),sprintf("%+.3f  [unavailable]",d),"Unmeasured"))
    txt(1125,y,val,.87,ink,1,1)
    txt(44,757,caption,.94,gray)
    txt(44,787,"Intervals cluster by 1 Mb block. Assays condition on measured sites. Continuous outcomes appear in the CSV tables.",.93,gray)
  }
  paired <- "SuSiE Slider NPMLE minus additive SuSiE 1.0, paired within each matched signal."
  mass <- "Each method must assign at least 80% posterior mass to observed sites. Compare scales separately across pages."
  chart(x[metric=="component" & is.na(lead_group)],"Posterior mass across matched signals",paired,"Measured / eligible",mass)
  chart(x[metric=="component" & lead_group=="changed"],"Posterior mass when the lead SNP changes",paired,"Measured / eligible",mass)
  chart(x[metric=="lead" & lead_group=="changed"],"Functional support for changed lead SNPs",paired,"Measured / eligible",
        "Both lead SNPs must be measured and untied. The outcome is the difference in the fraction annotated.")
  for(k in c("new","additional","additional_disjoint"))
    chart(cls[comparison==paste0(k,"_vs_shared")],
          paste0(switch(k,new="New",additional="Additional",additional_disjoint="Disjoint additional")," versus shared Slider sets"),
          "Difference in component enrichment over the local tested background. Positive values favor the first group.",
          "Group / shared","Groups can differ in power, LD and allele frequency. These contrasts are descriptive.")
  for(cut in c(.10,.05)) {
    chart(sign[cutoff==cut],sprintf("Negative versus positive Slider sets at lfsr < %.2f",cut),
          "Difference in enrichment over local background. Positive values indicate greater enrichment for negative delta.",
          "Negative / positive","Direction and lfsr use the conditional delta posterior for each Slider CS.")
    chart(recur[cutoff==cut & comparison=="any_vs_other"],
          sprintf("Recurrent Slider SNPs at lfsr < %.2f",cut),
          "Difference in mean annotation across distinct variants. Recurrence requires calls in at least two tissues for one gene.",
          "Recurrent / other","Both groups require at least two eligible tissues. Clusters use SNP positions. The recurrent group includes mixed signs.")
  }
  stopifnot(page>0L)
}
if(sys.nframe()==0L) expanded_figures(commandArgs(TRUE)[1])
