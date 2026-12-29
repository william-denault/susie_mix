# All coordinates use a 12.6 x 8.6 inch page. No display server or external fonts.
ink <- "#152F43"
muted <- "#50687B"
faint <- "#DFE7EB"
teal <- "#00796F"
rust <- "#A7471E"
blue <- "#35529A"
accent <- function(m) if (m == "npmle") teal else blue
er_txt <- function(x,y,z,size=14,col=ink,bold=FALSE,align=0,maxw=Inf) {
  ce <- size*.06
  if (is.finite(maxw)) {
    w <- max(strwidth(z, cex=ce, font=if(bold) 2 else 1), na.rm=TRUE)
    if (is.finite(w) && w>maxw) ce <- ce*maxw/w
  }
  text(x,y,z,cex=ce,font=if(bold) 2 else 1,col=col,adj=c(align,.5))
}
er_line <- function(x,y,x2,y2,col=faint,width=1,lty=1)
  segments(x,y,x2,y2,col=col,lwd=width,lty=lty,lend="butt")
er_box <- function(x,y,x2,y2,col) rect(x,y,x2,y2,col=col,border=NA)
er_n <- function(x) ifelse(is.finite(x), formatC(x, format="f",digits=0,big.mark=","), "-")
er_num <- function(x, signed=TRUE) {
  out <- rep("-",length(x))
  i <- which(is.finite(x))
  small <- abs(x[i]) < .005 & x[i] != 0
  out[i] <- formatC(x[i],format="f",digits=2,flag=if(signed)"+" else "")
  out[i[small]] <- formatC(x[i[small]],format="g",digits=2,flag=if(signed)"+" else "")
  out[i[x[i]==0]] <- "0.00"
  out
}
er_ticks <- function(x, ref=0, n=4) {
  v <- range(c(x[is.finite(x)],ref))
  if (diff(v) < 1e-12) v <- v+c(-1,1)
  pretty(v,n=n)
}
er_axis <- function(t) format(t,trim=TRUE,scientific=FALSE,digits=3)
er_map <- function(v, ticks, l, r) l + (r-l)*(v-min(ticks))/diff(range(ticks))

er_page <- function(p, title, desc, foot) {
  par(mar=rep(0,4), xaxs="i", yaxs="i", family="sans", bg="white", xpd=NA)
  plot.new()
  plot.window(c(0,1260),c(860,0))
  col <- accent(p$m)
  er_box(0,0,1260,7,col)
  top <- if (p$key=="overview") "COMPARISON OF PRIORS" else if(p$m=="npmle") "PRIMARY COMPARISON" else "SENSITIVITY ANALYSIS"
  er_txt(43,37,paste0("GTEx    /    ",top),14,col,TRUE)
  head <- if(p$key=="overview") "Slider vs SuSiE 1.0" else paste(er_methods[p$m],"vs SuSiE 1.0")
  er_txt(1216,37,paste(head, "   /   ", er_scopes[p$scope]),15,muted,TRUE,1)
  er_txt(42,82,title,32,ink,TRUE,maxw=1170)
  er_txt(44,121,desc,17,muted,maxw=1160)
  er_line(44,795,1216,795)
  er_txt(44,821,foot,14,muted,maxw=1078)
  er_txt(1216,821,sprintf("%02d   /   %02d", p$i,p$total),14,col,TRUE,1)
}

er_forest <- function(p, keys, headers, titles, desc, foot) {
  unit <- if (p$binary) "pp" else "units"
  er_page(p,titles,desc,foot)
  for (k in 1:2) {
    top <- 156+320*(k-1)
    q <- keys[k]
    d <- p$effects[p$effects$question==q & p$effects$tissue=="All tissues", ]
    d <- d[match(p$tracks, d$annotation),,drop=FALSE]
    is_two <- grepl("_vs_shared$|^slider_vs_additive|changed_minus_same",q)
    first <- if (is_two) "CSs   L / R" else if (grepl("within_region",q)) "Regions" else
      if (grepl("^paired|^lead_change|conditional",q)) "Pairs" else "CSs"
    if (q=="changed_minus_same") first <- "Pairs   L / R"
    er_txt(44,top+8,headers[k],19,ink,TRUE,maxw=1130)
    er_box(44,top+29,1216,top+58,"#EAF1F4")
    er_txt(55,top+44,"Annotation",14,muted,TRUE)
    er_txt(453,top+44,paste0("Difference (",unit,")"),14,muted,TRUE,.5)
    er_txt(793,top+44,"Estimate    [95% interval]",14,muted,TRUE,.5)
    er_txt(1004,top+44,first,14,muted,TRUE,.5)
    er_txt(1145,top+44,if(is_two) "Loci   L / R" else "Loci",14,muted,TRUE,.5)
    ticks <- er_ticks(c(d$display_estimate,d$display_low,d$display_high))
    xx <- function(v) er_map(v,ticks,268,635)
    rowh <- min(41,210/nrow(d))
    yy <- top+58 + (seq_len(nrow(d))-.5)*rowh
    bottom <- top+58+length(yy)*rowh
    for (i in seq_along(yy)) if (i %% 2==0)
      er_box(44,yy[i]-rowh/2,1216,yy[i]+rowh/2,"#F6F9FA")
    er_line(xx(ticks),top+58,xx(ticks),bottom)
    er_line(xx(0),top+58,xx(0),bottom,"#738998",1.3)
    er_txt(xx(ticks),bottom+14,er_axis(ticks),13,muted,align=.5)
    count <- function(a,b) if (is_two) paste(er_n(a),"/",er_n(b)) else er_n(a)
    for (i in seq_along(yy)) {
      y <- yy[i]
      v <- d$display_estimate[i]
      lo <- d$display_low[i]
      hi <- d$display_high[i]
      er_txt(55,y,er_name(p$tracks[i]),15,ink,maxw=200)
      er_txt(1004,y,count(d$n_left[i],d$n_right[i]),14,muted,align=.5,maxw=143)
      er_txt(1145,y,count(d$loci_left[i],d$loci_right[i]),14,muted,align=.5,maxw=128)
      if (!is.finite(v)) {
        er_txt(793,y,"Unavailable",14,muted,align=.5)
        next
      }
      colour <- if (v<0) rust else accent(p$m)
      ci <- is.finite(lo) && is.finite(hi)
      if (ci) {
        er_line(xx(lo),y,xx(hi),y,colour,2.4)
        er_line(xx(c(lo,hi)),y-4,xx(c(lo,hi)),y+4,colour,1.4)
      }
      points(xx(v),y,pch=21,col=colour,bg=if(ci) colour else "white",cex=.86,lwd=1.6)
      label <- if(ci) paste0(er_num(v),"   [",er_num(lo),", ",er_num(hi),"]") else paste(er_num(v),"  No interval")
      er_txt(793,y,label,14,colour,TRUE,.5,maxw=220)
    }
  }
}

# Each entry specifies two panels with their own denominators and axis ranges.
er_questions <- list(
  groups=list(c("additional_background","shared_background"),
    c("Additional Slider CSs minus local background","Shared Slider CSs minus local background"),
    "Are additional credible sets enriched?",
    "Each component contributes its posterior annotation score minus the average annotation across measured variants in its window."),
  additional=list(c("additional_vs_shared","clean_additional_vs_shared"),
    c("Additional minus shared Slider CSs","Additional minus shared, requiring every additive CS to have a match in the additional group"),
    "How do additional sets compare with shared sets?",
    "Both sides use Slider. Each difference compares mean enrichment above local background. The stricter definition limits split and merge effects."),
  all=list(c("slider_vs_additive_comparable","paired_shared"),
    c("All CSs in comparable fits, Slider minus SuSiE 1.0","Matched CSs, change in posterior annotation mass"),
    "How does support shift across all and matched signals?",
    "The first comparison includes discoveries and losses. The second holds the signal fixed and uses the full component posterior across all tested SNPs."),
  leads=list(c("paired_changed_lead","paired_same_lead"),
    c("Matched pairs with different lead SNPs","Matched pairs with the same lead SNP"),
    "Does posterior support change with the lead SNP?",
    "Each estimate is the mean change in full posterior annotation mass, Slider minus SuSiE 1.0. Tied leads are excluded from both groups."),
  direct=list(c("changed_minus_same","lead_change"),
    c("Change in posterior mass for pairs with different leads minus the change for pairs with the same lead",
      "Pairs with different leads, annotation at the Slider lead minus annotation at the SuSiE 1.0 lead"),
    "Posterior redistribution and lead replacements",
    "The first panel resamples both groups together by locus. The second measures the annotation change at untied leads measured under both models."),
  discovery=list(c("new_vs_shared","non_overlapping_vs_shared"),
    c("New minus shared Slider CSs","Non-overlapping minus shared Slider CSs"),
    "Where does the excess annotation occur?",
    "New means no additive CS in the region. Non-overlapping means additive CSs exist, but none overlap this Slider set. Both comparisons use local backgrounds."),
  disjoint=list(c("extra_disjoint_vs_shared","extra_disjoint_vs_shared_within_region"),
    c("Disjoint additional minus shared, averaged across CSs","Disjoint additional minus shared, averaged within the same gene and tissue"),
    "Do disjoint additions differ within a region?",
    "Every additive CS must be matched in regions contributing disjoint additions. The second panel gives each informative region one vote and uses full posteriors."),
  coverage=list(c("shared_conditional","changed_conditional"),
    c("Shared signals, annotation score conditional on measured probability mass","Changed leads, annotation score conditional on measured probability mass"),
    "What can partially measured assays tell us?",
    "Slider minus SuSiE 1.0 among pairs that meet the measured-mass threshold in both models. These estimates can describe a selected subset.")
)

er_draw_question <- function(p) {
  a <- er_questions[[p$key]]
  foot <- paste(if(p$binary) "pp = percentage points." else "Raw annotation units.",
                "Intervals resample loci. L / R follows the subtraction order. Open circles lack intervals. Missing values are not zero.")
  if (p$key=="coverage") foot <- paste0("Measured posterior mass must reach ",
      format(100*p$mass),"% on each side. Unassayed sites remain unknown. The intervals are pointwise locus-bootstrap intervals.")
  if (p$key=="groups") foot <- "Positive values indicate more annotation than local background. Segmental duplications indicate genomic context. Intervals resample loci."
  er_forest(p,a[[1]],a[[2]],a[[3]],a[[4]],foot)
}
