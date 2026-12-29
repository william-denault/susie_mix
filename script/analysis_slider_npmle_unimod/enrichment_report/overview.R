# Align the two comparisons without pooling their SuSiE 1.0 fits.
er_top <- c(slider_vs_additive_comparable = "All comparable CSs, difference in excess above local background",
            paired_shared = "Matched pairs, change in posterior annotation mass",
            additional_vs_shared = "Additional minus shared Slider CSs, difference in excess above local background",
            paired_changed_lead = "Changed-lead pairs, change in posterior annotation mass")

er_overview <- function(p) {
  er_page(p,"Functional enrichment across the two Slider priors",
    "Each point is a difference in percentage points. SuSiE 1.0 is the reference except for the comparison of additional with shared Slider sets.",
    "Intervals are pointwise 95% locus-bootstrap intervals. Higher segmental duplication membership can reflect structural context or mapping difficulty.")
  er_box(44,146,1216,179,"#EAF1F4")
  er_txt(56,163,"Annotation",15,ink,TRUE)
  er_txt(436,163,"Difference (pp)",15,ink,TRUE,.5)
  er_txt(766,163,"Slider NPMLE",16,teal,TRUE,.5)
  points(672,163,pch=16,col=teal)
  er_txt(1062,163,"Slider unimodal",16,blue,TRUE,.5)
  points(961,163,pch=15,col=blue)
  for (i in seq_along(er_top)) {
    y <- 199+(i-1)*150
    er_txt(53,y,er_top[i],16,ink,TRUE)
    d <- p$effects[p$effects$question==names(er_top)[i] & p$effects$annotation %in% p$tracks,]
    ticks <- er_ticks(c(d$display_estimate,d$display_low,d$display_high),n=4)
    xx <- function(x) er_map(x,ticks,265,599)
    er_line(xx(ticks),y+15,xx(ticks),y+111)
    er_line(xx(0),y+15,xx(0),y+111,"#738998",1.25)
    er_txt(xx(ticks),y+124,er_axis(ticks),12,muted,align=.5)
    for (j in seq_along(p$tracks)) {
      row <- y+31+32*(j-1)
      er_txt(55,row,er_name(p$tracks[j]),14,ink,maxw=198)
      for (m in c("npmle","unimodal")) {
        z <- d[d$annotation==p$tracks[j] & d$method==m,]
        yy <- row+if (m=="npmle") -5 else 5
        tx <- if(m=="npmle") 766 else 1062
        if (!nrow(z) || !is.finite(z$display_estimate)) {
          er_txt(tx,row,"Unavailable",14,muted,align=.5)
          next
        }
        ci <- is.finite(z$display_low) && is.finite(z$display_high)
        if(ci) er_line(xx(z$display_low),yy,xx(z$display_high),yy,accent(m),1.8)
        points(xx(z$display_estimate),yy,pch=if(m=="npmle")21 else 22,
               bg=if(ci) accent(m) else "white",col=accent(m),cex=.7)
        label <- paste0(er_num(z$display_estimate),
            if (ci) paste0("   [",er_num(z$display_low),", ",er_num(z$display_high),"]") else "   No interval")
        er_txt(tx,row,label,14,accent(m),m=="npmle",.5,maxw=278)
      }
    }
    if(i<4) er_line(44,y+136,1216,y+136)
  }
}

er_overview_page <- function(d) {
  tracks <- intersect(names(er_tracks)[1:3],d$effect$annotation[d$effect$binary])
  if (!length(tracks) || !all(names(er_methods) %in% d$methods)) return(list())
  list(list(key="overview", title="Comparison of both Slider priors", m="npmle",
            file=paste0(d$scope,"_overview"), scope=d$scope, tracks=tracks,
            effects=d$effect[d$effect$tissue=="All tissues",]))
}
