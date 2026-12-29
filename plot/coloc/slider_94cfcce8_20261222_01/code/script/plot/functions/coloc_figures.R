# Draw the coloc report using the typography and primitives of enrichment_report/figures.R.
co_pct <- function(x,digits=1) ifelse(is.finite(x),sprintf("%.*f%%",digits,100*x),"-")
co_ratio <- function(i,n) paste(er_n(i),"/",er_n(n))
co_trait <- function(x) {
  labels <- c(ad="Alzheimer disease and related dementias",crohn="Crohn disease",
              platelet_count="Platelet count")
  ifelse(x %in% names(labels),labels[x],x)
}
co_snp <- function(x) sub("_b38$","",x)
co_prim <- function(x) x[scope=="all_reported" & method=="npmle"]
co_header <- function(title,subtitle,topic="MATCHED SIGNALS",right="Slider NPMLE   vs   SuSiE 1.0") {
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",bg="white")
  plot.new()
  plot.window(c(0,1260),c(884,0))
  er_box(0,0,1260,7,teal)
  er_txt(44,36,paste0("GTEx    /    COLOCALIZATION    /    ",topic),14,teal,TRUE)
  er_txt(1216,36,right,16,muted,TRUE,1)
  er_txt(42,82,title,33,ink,TRUE,maxw=1170)
  er_txt(44,124,subtitle,17,muted,maxw=1170)
}
co_footer <- function(a,b) {
  er_line(44,806,1216,806)
  er_txt(44,831,a,15,muted,maxw=1170)
  er_txt(44,858,b,15,muted,maxw=1170)
}
# Column widths are relative. All numeric columns are centered under their labels.
co_table <- function(top, headings, widths, cells, height=40, emphasis=integer(),
                     colours=rep(ink,length(widths)),left=1L,sz=16) {
  edges <- 44 + 1172*c(0,cumsum(widths)/sum(widths))
  x <- (edges[-1]+edges[-length(edges)])/2
  x[left] <- edges[left]+12
  align <- as.numeric(!seq_along(widths) %in% left)/2
  cells <- as.matrix(cells)
  stopifnot(ncol(cells)==length(widths),length(headings)==ncol(cells))
  er_box(44,top,1216,top+35,"#E8F0F4")
  for (j in seq_along(x))
    er_txt(x[j],top+18,headings[j],15,muted,TRUE,align[j],diff(edges)[j]-18)
  for (i in seq_len(nrow(cells))) {
    y <- top+35+(i-.5)*height
    hi <- i %in% emphasis
    if (hi || i%%2==0) er_box(44,y-height/2,1216,y+height/2,if (hi) "#E7F5F0" else "#F6F9FA")
    for (j in seq_along(x))
      er_txt(x[j],y,cells[i,j],sz,colours[j],hi || j==1,align[j],diff(edges)[j]-18)
  }
}
co_switch_plot <- function(d,overview,h) {
  co_header("Which shared SNP ranks first under each model?",
    sprintf("%s of %s matched comparisons changed top SNP with H4 at least %.2f in both models and a unique top SNP in each.",
            er_n(overview$supported_switches),er_n(overview$supported_unique_tops),h))
  er_box(44,153,1216,195,"#E8F0F4")
  er_txt(57,175,"Candidate SNP  /  GRCh38",16,ink,TRUE)
  er_txt(533,175,"SNP probability given H4",16,ink,TRUE,.5)
  points(788,175,pch=15,cex=1,col=blue)
  er_txt(851,175,"SuSiE 1.0",16,blue,TRUE,.5)
  points(930,175,pch=16,cex=1.1,col=teal)
  er_txt(1008,175,"Slider NPMLE",16,teal,TRUE,.5)
  er_txt(1151,175,"Shift (pp)",16,ink,TRUE,.5)
  if (!nrow(d)) {
    er_txt(44,320,"No switches met both support requirements.",20,muted)
    return(invisible())
  }
  mx <- max(c(d$slider_top_pp,d$additive_top_pp))
  ticks <- seq(0,min(1,ceiling(mx*5)/5),length.out=5)
  xx <- function(x) er_map(x,ticks,337,730)
  for (i in seq_len(nrow(d))) {
    z <- d[i]
    y <- 226+(i-1)*197
    er_txt(55,y,z$gene,21,ink,TRUE,maxw=166)
    er_txt(222,y,paste(z$tissue,co_trait(z$trait),paste("GWAS signal",z$signal),sep="   /   "),
           16,muted,TRUE,maxw=554)
    er_txt(1196,y,sprintf("H4     %.1f%%   /   %.1f%%",100*z$additive_H4,100*z$slider_H4),17,ink,TRUE,1)
    er_line(xx(ticks),y+25,xx(ticks),y+118)
    er_txt(xx(ticks),y+137,co_pct(ticks,0),13,muted,align=.5)
    vals <- rbind(c(z$additive_top_pp,z$additive_top_pp_under_slider),
                  c(z$slider_top_pp_under_additive,z$slider_top_pp))
    for (j in 1:2) {
      row <- y+50+46*(j-1)
      er_txt(55,row,co_snp(c(z$additive_top_snp,z$slider_top_snp)[j]),17,ink,maxw=266)
      er_line(xx(vals[j,1]),row,xx(vals[j,2]),row,"#9FADB4",3.7)
      points(xx(vals[j,1]),row,col="white",bg=blue,pch=22,cex=1.35,lwd=1.25)
      points(xx(vals[j,2]),row,col="white",bg=teal,pch=21,cex=1.45,lwd=1.25)
      for (k in 1:2) {
        er_txt(c(841,1000)[k],row,co_pct(vals[j,k],2),18,c(blue,teal)[k],k==j,.5)
      }
      er_txt(1151,row,sprintf("%+.2f",100*diff(vals[j,])),17,ink,FALSE,.5)
    }
    er_line(44,y+164,1216,y+164)
  }
  co_footer("Bold numbers identify each model's top SNP. Shifts are Slider minus SuSiE 1.0 in percentage points. Each GWAS component stays fixed.",
            "H4 is the posterior probability of sharing. The two SNP probabilities need not sum to 100% because other common SNPs also carry support.")
}

co_detail <- function(d,tags) {
  co_header("How decisive is the change in SNP ranking?",
            "The margin compares each winner with its actual runner-up. The eQTL lead comes from the component's largest alpha in its credible set.")
  for (i in seq_len(nrow(d))) {
    z <- d[i]
    y <- 164+214*(i-1)
    er_txt(45,y,paste(z$gene,z$tissue,sep="    /    "),20,ink,TRUE,maxw=512)
    er_txt(1216,y,paste(er_n(z$n_common),"common SNPs     /     CS Jaccard overlap",co_pct(z$jaccard)),16,muted,TRUE,1)
    both <- function(field) c(z[[paste0("additive_",field)]],z[[paste0("slider_",field)]])
    a <- tags[gene==z$gene & tissue==z$tissue & trait==z$trait & signal==z$signal &
              slider_cs==z$slider_cs & additive_cs==z$additive_cs]
    co_table(y+20,c("Model","Lead eQTL SNP","Top shared SNP","Top","Runner-up","Margin (pp)"),
             c(170,295,295,114,137,142),
             cbind(c("SuSiE 1.0","Slider NPMLE"),co_snp(both("lead")),co_snp(both("top_snp")),
                   co_pct(both("top_pp"),2),co_pct(both("runner_up_pp"),2),sprintf("%.2f",100*both("margin"))),
             height=42,left=1:3)
    labels <- c(dnase_cluster_pooled="DNase",phastcons_100way_element="phastCons",
                segmental_duplication="Segmental duplication")
    format_hit <- function(v) ifelse(is.na(v),"unknown",ifelse(v==1,"yes","no"))
    ann <- a[match(names(labels),annotation)]
    lab <- paste(labels,paste(format_hit(ann$additive_A),format_hit(ann$slider_A),sep=" / "),sep="    ")
    er_txt(57,y+166,paste(lab,collapse="          |          "),16,muted)
    er_line(44,y+193,1216,y+193)
  }
  co_footer("Annotations describe the two top shared SNPs, in SuSiE 1.0 / Slider order. DNase pools cell types. Segmental duplications indicate genomic context.",
            "SNP probabilities are conditional on H4. A high H4 can coexist with weak evidence for any individual SNP. Coordinates use GRCh38.")
}

co_frequency <- function(s,h) {
  a <- s[trait=="all" & lead_group=="all"]
  co_header("How often does the top shared SNP change?",
            sprintf("Among %s assessed comparisons, %s met the H4 threshold of %.2f in both models. Ties left %s with a unique top SNP in each.",
             er_n(a$assessed),er_n(a$both_supported),h,er_n(a$supported_unique_tops)))
  draw <- function(top,labels,z) {
    co_table(top,c("Matched comparisons","Assessed","Both pass H4","Unique tops","Switches","Rate"),
             c(380,139,167,165,148,137),
             cbind(labels,er_n(z$assessed),er_n(z$both_supported),er_n(z$supported_unique_tops),
                   er_n(z$supported_switches),co_pct(z$switch_rate)),
             height=43,emphasis=which(z$supported_switches>0),colours=c(ink,ink,ink,ink,teal,teal))
  }
  er_txt(44,174,"By eQTL lead SNP",20,ink,TRUE)
  draw(197,c("Different lead","Same lead","Tied in at least one fit","All matched comparisons"),
       s[trait=="all"][match(c("changed","same","tied","all"),lead_group)])
  er_txt(44,450,"By GWAS trait",20,ink,TRUE)
  tr <- s[trait!="all"][order(-assessed)]
  draw(474,co_trait(tr$trait),tr)
  er_box(44,675,1216,780,"#F1F6F8")
  er_txt(62,706,sprintf("Without an H4 threshold, %s of %s comparisons with unique top SNPs switch (%s).",
        er_n(a$switches),er_n(a$unique_tops),co_pct(a$switches/a$unique_tops)),19,ink,TRUE,maxw=1130)
  er_txt(62,747,sprintf("The supported comparisons with unique tops span %s genes and %s loci. Repeated tissues can contribute to the same locus.",
         er_n(a$supported_genes),er_n(a$supported_loci)),16,muted,maxw=1130)
  co_footer("Rates divide switches by comparisons with two unique top SNPs after the H4 filter. The eQTL lead and the top shared SNP can differ.",
            "One comparison holds the gene, tissue, matched eQTL signals and GWAS component fixed. Small subgroups are descriptive.")
}

co_h4 <- function(z,h,changes) {
  co_header("How much does support for sharing change?",
            sprintf("Each point compares H4 for one matched pair. Dashed lines mark %.2f. Points above the diagonal have higher H4 under Slider.",h))
  # Draw the same [0,1] horizontal and vertical scales.
  X <- function(v) 122+510*v
  Y <- function(v) 714-510*v
  br <- seq(0,1,.2)
  er_txt(122,171,"Slider NPMLE  /  H4",17,teal,TRUE)
  er_box(X(h),Y(1),X(1),Y(h),"#E2F3EF")
  er_line(X(br),Y(0),X(br),Y(1))
  er_line(X(0),Y(br),X(1),Y(br))
  er_line(X(0),Y(0),X(1),Y(1),"#92A6B5",1.4)
  er_line(X(h),Y(0),X(h),Y(1),muted,1.4,2)
  er_line(X(0),Y(h),X(1),Y(h),muted,1.4,2)
  er_txt(X(br),738,sprintf("%.1f",br),15,muted,align=.5)
  er_txt(102,Y(br),sprintf("%.1f",br),15,muted,align=1)
  er_txt(375,773,"SuSiE 1.0  /  H4",17,blue,TRUE,.5)
  points(X(z$additive_H4),Y(z$slider_H4),pch=16,col="#37557065",cex=.56)
  hi <- z[transition=="both" & switched==TRUE]
  points(X(hi$additive_H4),Y(hi$slider_H4),pch=21,bg=teal,col="white",cex=1.55)
  points(X(changes$additive_H4),Y(changes$slider_H4),pch=23,bg=rust,col="white",cex=1.55)
  er_txt(698,188,"Matched comparisons",20,ink,TRUE)
  tt <- c("both","gain","loss","neither")
  totals <- vapply(tt,function(t) sum(z$transition==t),numeric(1))
  for (j in 1:4) {
    y <- 235+38*(j-1)
    er_txt(698,y,c("Both models pass","Only Slider passes","Only SuSiE 1.0 passes","Both below threshold")[j],17,muted)
    er_txt(1206,y,er_n(totals[j]),18,ink,TRUE,1)
  }
  er_line(698,376,1216,376)
  er_txt(698,407,"Largest threshold crossings",19,ink,TRUE)
  er_txt(698,446,"Gene  /  tissue",14,muted,TRUE)
  er_txt(1038,446,"SuSiE 1.0",14,blue,TRUE,.5)
  er_txt(1160,446,"Slider",14,teal,TRUE,.5)
  for (i in seq_len(min(nrow(changes),5))) {
    y <- 485+(i-1)*39
    r <- changes[i]
    er_txt(698,y,paste(r$gene,r$tissue,sep="  /  "),16,ink,maxw=282)
    er_txt(1038,y,co_pct(r$additive_H4),17,blue,TRUE,.5)
    er_txt(1160,y,co_pct(r$slider_H4),17,teal,TRUE,.5)
  }
  points(709,702,pch=21,bg=teal,col=teal,cex=1.15)
  points(709,742,pch=23,bg=rust,col=rust,cex=1.2)
  er_txt(731,702,"Top SNP changed with support in both models",16,ink)
  er_txt(731,742,"H4 crossed the threshold",16,ink)
  co_footer("A change in support for sharing is distinct from a change in the SNP ranked first given H4. The same SNP can remain first after H4 falls.",
            sprintf("The plot includes %s assessed pairs, including tied top SNPs. Points can overlap, especially near zero and one.",er_n(nrow(z))))
}

co_classes <- function(tab,h) {
  co_header("Sharing by credible set class",
            sprintf("Bars show the fraction with H4 at least %.2f among assessed eQTL and GWAS signal pairs, separately for each model.",h),
            "CREDIBLE SETS")
  keys <- c("comparable","shared","non_overlapping","unmatched_overlap","new","lost","additional")
  lab <- c("All comparable","Shared","Non-overlapping","Unmatched overlap","New in Slider","Only in SuSiE 1.0","Additional Slider sets")
  grid <- CJ(group=keys,model=c("additive","slider"),sorted=FALSE)
  get <- function(sc) tab[scope==sc][grid,on=.(group,model)]
  a <- get("all_reported")
  b <- get("purity_gt_0.5")
  ticks <- er_ticks(100*a$support_rate,n=5)
  xx <- function(x) er_map(x,ticks,301,682)
  er_box(44,155,1216,195,"#E8F0F4")
  er_txt(58,175,"Credible set class",16,ink,TRUE)
  er_txt(493,175,"All reported sets",16,ink,TRUE,.5)
  er_txt(835,175,"Supported / assessed",16,ink,TRUE,.5)
  er_txt(1092,175,"Purity > 0.5",16,ink,TRUE,.5)
  yy <- 237+73*(0:6)
  for (i in c(2,4,6)) er_box(44,yy[i]-36,1216,yy[i]+36,"#F5F8FA")
  er_line(xx(ticks),201,xx(ticks),709)
  er_txt(xx(ticks),727,paste0(er_axis(ticks),"%"),14,muted,align=.5)
  fmt <- function(row) if (is.na(row$assessed)) "-" else
    paste0(co_ratio(row$supported,row$assessed),"   (",co_pct(row$support_rate),")")
  for (i in seq_along(yy)) {
    er_txt(56,yy[i],lab[i],17,ink,TRUE,maxw=226)
    for (j in 1:2) {
      row <- 2*(i-1)+j
      y <- yy[i]+c(-13,13)[j]
      colour <- c(blue,teal)[j]
      if (is.finite(a$support_rate[row])) {
        er_line(xx(0),y,xx(100*a$support_rate[row]),y,colour,6.5)
        points(xx(100*a$support_rate[row]),y,col=colour,pch=if(j==1)15 else 16,cex=.85)
      }
      er_txt(835,y,fmt(a[row]),16,colour,TRUE,.5)
      er_txt(1092,y,fmt(b[row]),16,colour,TRUE,.5)
    }
  }
  points(c(56,254),c(771,771),pch=c(15,16),col=c(blue,teal),cex=1.1)
  er_txt(72,771,"SuSiE 1.0",16,blue,TRUE)
  er_txt(270,771,"Slider NPMLE",16,teal,TRUE)
  er_txt(1216,771,"A dash means the group is absent. Both rates use the same H4 cutoff.",15,muted,align=1)
  co_footer("New means the comparable SuSiE 1.0 fit had no set. Non-overlapping means it had sets but none overlapped. Unavailable fits are excluded.",
            "Additional sets are unmatched Slider sets in regions with more Slider sets. This group overlaps other rows. Purity filtering repeats the matching.")
}

co_unmatched <- function(d,h) {
  co_header("Supported Slider signals without a matched SuSiE set",
            sprintf("Each row has H4 at least %.2f. These signals have no one-to-one additive counterpart, so they cannot establish a SNP switch.",h),
            "UNMATCHED SIGNALS")
  cls <- c(new="New",non_overlapping="Non-overlapping",unmatched_overlap="Unmatched overlap")
  pct <- function(u) ifelse(u>=.99995,">99.99%",co_pct(u,2))
  er_txt(44,173,"GRCh38 variants ranked first under Slider NPMLE",20,ink,TRUE)
  if (nrow(d)) {
    co_table(201,c("Gene","Tissue","GWAS","Class","Extra","H4","Top shared SNP","SNP | H4"),
             c(126,161,130,181,75,102,259,110),
             cbind(d$gene,d$tissue,paste(ifelse(d$trait=="platelet_count","PLT",toupper(d$trait)),d$signal),
                   cls[d$class],ifelse(d$additional,"Yes","No"),pct(d$H4),co_snp(d$top_snp),pct(d$top_pp)),
             height=46,emphasis=which(d$class=="new"),left=c(1,2,4,7),sz=15)
  }
  er_txt(45,733,"PLT = platelet count. AD = Alzheimer disease and related dementias. Each trait is followed by its GWAS signal number.",16,muted)
  er_txt(45,770,"Extra marks an additional set. H4 measures sharing. The last column is the probability assigned to this SNP conditional on H4.",16,muted,maxw=1170)
  co_footer("An unmatched overlap can arise when several sets overlap. A new set has no SuSiE 1.0 set in that gene and tissue.",
            "Rows describe reported sets before purity filtering. Repeated genes and tissues can point to the same SNP.")
}

co_changed_leads <- function(z,h) {
  co_header("Does a different eQTL lead also change the top shared SNP?",
            sprintf("These matched pairs have different, untied leads and H4 of at least %.2f in both models. Highlighted rows change the top shared SNP.",h))
  er_txt(44,174,"Top shared SNP under each model",20,ink,TRUE)
  er_txt(1216,174,"Percentages are conditional on H4",16,muted,TRUE,1)
  co_table(198,c("Gene","Tissue","GWAS","SuSiE 1.0","Prob.","Slider NPMLE","Prob.","Switch"),
           c(118,151,99,254,88,254,88,92),
           cbind(z$gene,z$tissue,paste(ifelse(z$trait=="platelet_count","PLT",toupper(z$trait)),z$signal),
                 co_snp(z$additive_top_snp),co_pct(z$additive_top_pp),
                 co_snp(z$slider_top_snp),co_pct(z$slider_top_pp),ifelse(z$switched,"Yes","No")),
           height=48,emphasis=which(z$switched),left=c(1,2,4,6),sz=15,
           colours=c(ink,ink,ink,blue,blue,teal,teal,ink))
  er_txt(44,645,"When the top shared SNP changes",20,ink,TRUE)
  sub <- z[switched==TRUE]
  for (j in 1:2) {
    side <- c("additive","slider")[j]
    match <- sub[[paste0(side,"_top_snp")]]==sub[[paste0(side,"_lead")]]
    er_txt(55,655+j*46,c("SuSiE 1.0","Slider NPMLE")[j],17,c(blue,teal)[j],TRUE)
    er_txt(239,655+j*46,sprintf("The top shared SNP matches its own eQTL lead in %s of %s cases%s.",
           sum(match),nrow(sub),if (any(match)) paste0(" (",paste(sub$gene[match],collapse=", "),")") else ""),17,ink,maxw=958)
  }
  co_footer("PLT = platelet count. AD = Alzheimer disease and related dementias. The number identifies the GWAS signal. SNPs use GRCh38.",
            "An eQTL lead is selected from expression data alone. The top shared SNP also uses the fixed GWAS evidence.")
}

co_stability <- function(s,h,primary) {
  co_header("Do the switches persist across analysis choices?",
            "Each row uses its own matched comparisons. The two Slider priors reuse SuSiE 1.0 results and are evaluated separately.",
            "SENSITIVITY","Slider priors   vs   SuSiE 1.0")
  sums <- s[lead_group=="all" & trait=="all"]
  m <- sums[threshold==h][order(scope,method)]
  er_txt(44,176,sprintf("Choice of Slider prior and credible set purity at H4 of at least %.2f",h),20,ink,TRUE)
  co_table(201,c("Slider prior","Credible sets","Assessed","Both pass H4","Unique tops","Switches","Rate"),
           c(173,206,161,175,159,145,121),
           cbind(ifelse(m$method=="npmle","NPMLE","Unimodal"),ifelse(m$scope=="all_reported","All reported","Purity > 0.5"),
            er_n(m$assessed),er_n(m$both_supported),er_n(m$supported_unique_tops),er_n(m$supported_switches),co_pct(m$switch_rate)),
            height=43,emphasis=1,left=1:2)
  z <- co_prim(sums)[order(threshold)]
  er_txt(44,451,"Support required in both models for Slider NPMLE, all reported sets",20,ink,TRUE)
  co_table(478,c("H4 cutoff","Both pass H4","Unique tops","Switches","Rate","H4 gains","H4 losses"),
           c(160,179,168,157,143,150,160),
           cbind(sprintf("%.2f",z$threshold),er_n(z$both_supported),er_n(z$supported_unique_tops),
           er_n(z$supported_switches),co_pct(z$switch_rate),er_n(z$gain),er_n(z$loss)),
           height=47,emphasis=which(z$threshold==h))
  cols <- grep("^switch_",names(primary),value=TRUE)
  repeated <- sum(rowSums(as.matrix(primary[,..cols]))==length(cols))
  co_footer(sprintf("%s of %s primary switches recur with the same gene, tissue, GWAS signal and two SNPs across all four analyses. All fits are treated as converged.",
                    repeated,nrow(primary)),
            "Gains and losses count upward and downward H4 threshold crossings. The purity filter precedes rematching. The H4 priors stay fixed.")
}
