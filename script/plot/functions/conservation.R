# Inputs are tables from the conservation analysis. Load enrichment_report/figures.R first.
pc_page <- function(tab, members, audit, prior) {
  tab <- subset(tab,method==prior)
  members <- subset(members,method==prior & analysis_unit=="unique_snp")
  a <- subset(audit,method==prior & lfsr_cutoff==.1)
  stopifnot(sum(a$n)==unique(a$total))
  par(mar=rep(0,4),xaxs="i",yaxs="i",bg="white",family="sans")
  plot.new()
  plot.window(c(0,1260),c(860,0))
  col <- accent(prior)
  er_box(0,0,1260,7,col)
  er_txt(43,38,"GTEx    /    phastCons 100-way conserved elements",16,col,TRUE)
  er_txt(1217,38,if(prior=="npmle") "SuSiE Slider   /   NPMLE" else "SuSiE Slider   /   Unimodal",16,muted,TRUE,1)
  er_txt(42,82,"Conservation by the sign of the slider effect",32,ink,TRUE)
  er_txt(43,122,"Positive differences indicate greater conservation for negative delta. Bars show 95% block bootstrap intervals.",17,muted)
  draw <- function(y,d,keys,cuts,labels,title,detail,axis) {
    er_txt(43,y,title,21,ink,TRUE)
    er_txt(43,y+31,detail,16,muted,maxw=1165)
    er_box(43,y+54,1217,y+91,"#EAF1F4")
    er_txt(53,y+72,"Weighting or group",15,muted,TRUE)
    er_txt(339,y+72,"Negative",15,muted,TRUE,.5)
    er_txt(458,y+72,"Positive",15,muted,TRUE,.5)
    er_txt(738,y+72,"Negative minus positive (pp)",15,muted,TRUE,.5)
    er_txt(1085,y+72,"Difference   [95% interval]",15,muted,TRUE,.5)
    rows <- y+91+54*(seq_along(keys)-.5)
    end <- y+91+54*length(keys)
    for(i in which(seq_along(keys)%%2==0)) er_box(43,rows[i]-27,1217,rows[i]+27,"#F5F8FA")
    xp <- function(x) er_map(x,axis,550,925)
    er_line(xp(axis),y+91,xp(axis),end)
    er_line(xp(0),y+91,xp(0),end,"#7793A5",1.5)
    er_txt(xp(axis),end+17,er_axis(axis),14,muted,FALSE,.5)
    for(i in seq_along(rows)) {
      w <- d[d$population==keys[i] & d$lfsr_cutoff==cuts[i],]
      r <- subset(w,group=="negative" & comparator=="positive")
      g <- subset(w,group %in% c("negative","positive") & is.na(comparator))
      stopifnot(nrow(r)==1L,nrow(g)==2L,r$low_pp>=min(axis),r$high_pp<=max(axis))
      b <- rows[i]
      er_txt(53,b,labels[i],16,ink,TRUE,maxw=217)
      for(j in 1:2) {
        q <- g[g$group==c("negative","positive")[j],]
        value <- if(q$measure=="prevalence") sprintf("%.2f%%",q$estimate_pp) else sprintf("%+.2f pp",q$estimate_pp)
        er_txt(c(339,458)[j],b-9,value,16,ink,TRUE,.5)
        er_txt(c(339,458)[j],b+11,paste0("n = ",er_n(q$units)),13,muted,FALSE,.5)
      }
      er_line(xp(r$low_pp),b,xp(r$high_pp),b,col,2.5)
      points(xp(r$estimate_pp),b,pch=21,bg=col,col="white",cex=1.55,lwd=1.1)
      er_txt(1085,b,sprintf("%+.2f   [%+.2f, %+.2f]",r$estimate_pp,r$low_pp,r$high_pp),16,col,TRUE,.5)
    }
  }
  draw(167,tab,c("all_resolved","without_chr2_48","one_per_lead","one_per_block","all_resolved"),
       c(.10,.10,.10,.10,.05),c("Each credible set","Omit chr2, 48-49 Mb","Each recorded lead","Each 1 Mb block","Each set, lfsr < 0.05"),
       "A    Posterior mass on conserved SNPs above the local background",
       paste0("At CS lfsr < 0.10, ",er_n(sum(a$n)-a$unresolved[1])," of ",er_n(a$total[1]),
              " sets can be classified. The last row uses the complete 0.05 comparison."),seq(-4,16,4))
  draw(588,members,c("ever_lead","recurrent"),c(.10,.10),c("Lead in any tissue","Recurrent CS member"),
       "B    Percentage of distinct SNPs that overlap a conserved element",
       "SNP lfsr < 0.10. Recurrence requires a call for the same gene in at least two tissues. Mixed signs are excluded from the contrast.",seq(-3,6,1.5))
  er_line(43,821,1217,821)
  er_txt(43,841,"Purity > 0.5. Each panel uses 1,000 joint block bootstrap draws. The chromosome 2 exclusion was chosen after inspecting the data.",14,muted)
}
