# R graphics in points on an 840 x 660 page. Colours and method order are shared.
ink <- "#132F46"
muted <- "#496176"
rule <- "#D6E1E6"
teal <- "#00756C"
blue <- "#345D9E"
rust <- "#BB4D16"
purple <- "#81529A"
cols <- c(additive=blue,slider=teal,uniform=purple,mix=rust)
models <- c("SuSiE 1.0","Slider NPMLE","Slider uniform","MIX SNP-first")
mag <- c("0.00","0.05","0.10","0.20","0.35","0.50","0.75","1.00")
absdelta <- "True |\u03b4|"
num <- function(n) format(n,big.mark=",",trim=TRUE,scientific=FALSE)
label <- function(x,y,s,pt=10,col=ink,bold=FALSE,align=0)
  text(x,y,s,adj=c(align,.5),cex=pt/10,col=col,font=if(bold) 2 else 1)
lineh <- function(y,x=36,end=804,color=rule) segments(x,y,end,y,col=color)
begin_page <- function(n,headline,deck) {
  par(mar=rep(0,4),family="Arial",xaxs="i",yaxs="i",lend="butt",xpd=NA)
  plot.new()
  plot.window(c(0,840),c(660,0))
  label(36,26,"GTEx LD    /    PAIRED SIMULATIONS",9,teal,TRUE)
  label(804,26,sprintf("%02d    /    03",n),9,muted,TRUE,1)
  label(36,56,headline,21,ink,TRUE)
  label(36,83,deck,11,muted)
  lineh(102)
}
panel <- function(x,y,l,s) {
  label(x,y,l,14,teal,TRUE)
  label(x+19,y,s,13,ink,TRUE)
}
note <- function(y,lines) {
  lineh(y)
  for(i in seq_along(lines)) label(36,y+17*i,lines[i],9.5,muted)
}
series_key <- function(x,y,names,colors,shapes=rep(16,length(x))) {
  for (j in seq_along(x)) {
    segments(x[j],y,x[j]+20,y,lwd=2,col=colors[j])
    points(x[j]+10,y,pch=shapes[j],col=colors[j],cex=1)
    label(x[j]+26,y,names[j],10)
  }
}

# X positions are equally spaced tested conditions. Ranges are explicit
# so that changes in estimates beyond an axis fail a check.
graph <- function(x1,x2,y1,y2,labels,ticks,lim=range(ticks),ref=NULL) {
  xx <- seq(x1+9,x2-9,length.out=length(labels))
  yy <- function(a) y2-(a-lim[1])/diff(lim)*(y2-y1)
  for (v in ticks) {
    lineh(yy(v),x1,x2)
    label(x1-8,yy(v),v,9.5,muted,align=1)
  }
  if(length(ref)) segments(x1,yy(ref),x2,yy(ref),col=muted,lty=2,lwd=1.4)
  label(xx,y2+13,labels,9.5,muted,align=.5)
  function(value,color,symbol,off=0,lo=NULL,hi=NULL) {
    stopifnot(length(value)==length(xx),all(c(value,lo,hi)>=lim[1]),all(c(value,lo,hi)<=lim[2]))
    if(length(lo)) segments(xx+off,yy(lo),xx+off,yy(hi),col=color,lwd=1.3)
    lines(xx+off,yy(value),col=color,lwd=1.9)
    points(xx+off,yy(value),col=color,pch=symbol,cex=1)
  }
}
table_row <- function(x,y,values,pt=10,color=ink,bold=FALSE) {
  stopifnot(length(x)==length(values))
  label(x[1],y,values[1],pt,color,bold)
  label(x[-1],y,values[-1],pt,color,bold,align=1)
}
review_power <- function(data) {
  begin_page(1,"Power gains emerge at moderate departures from additivity",
    "Each fixed magnitude combines 6,400 phenotypes and 16,000 causal SNP occurrences across one to four causal SNPs.")
  series_key(c(110,272,464,645),122,models,cols,c(16,17,15,18))
  a <- subset(data$rates,rule=="native" & scenario!="mixed")
  main <- subset(a,k=="all" & metric=="power")
  select <- function(m,n=8) {
    d <- main[main$method==m,]
    d[match(mag[seq_len(n)],d$scenario),]
  }
  panel(36,153,"a","Fine-mapping power (%)")
  panel(438,153,"b","Power gain over SuSiE 1.0 near additivity (pp)")
  g <- graph(62,402,179,327,mag,seq(50,75,5),c(49,78))
  for(j in c(1,4,3,2)) g(select(names(cols)[j])$pct,cols[j],c(16,17,15,18)[j])
  g <- graph(466,795,179,327,mag[1:5],-2:2,c(-2.3,2.95),0)
  for(j in 2:4) {
    d <- select(names(cols)[j],5)
    g(d$gain_pp,cols[j],c(16,17,15,18)[j],(j-3)*7,d$lo_pp,d$hi_pp)
  }
  label(c(232,628),362,absdelta,10,align=.5)
  panel(36,397,"c","Slider NPMLE at |\u03b4| = 0.35")
  panel(438,397,"d","Paired recoveries at |\u03b4| = 0.35")
  label(36,418,"K is the number of causal SNPs. The target coverage is 95%.",9.5,muted)
  d <- subset(a,scenario=="0.35" & method=="slider")
  z <- subset(d,metric=="power")
  z <- z[match(c(1:4,"all"),z$k),]
  cov <- subset(d,metric=="coverage")
  pos <- c(36,115,203,391)
  table_row(pos,445,c("K","Power","Coverage","Power gain in pp (95% CI)"),9.5,muted,TRUE)
  lineh(458,36,400)
  for (j in seq_len(5)) {
    v <- z[j,]
    table_row(pos,472+(j-1)*23,
      c(if(j==5) "All" else j,sprintf("%.2f%%",v$pct),
        sprintf("%.2f%%",cov$pct[match(v$k,cov$k)]),
        sprintf("%+.2f  [%+.2f, %+.2f]",v$gain_pp,v$lo_pp,v$hi_pp)),10,
      if(j==5) teal else ink,j==5)
  }
  r <- subset(data$recovery,scenario=="0.35")
  label(438,418,"Each SNP counts once per phenotype, even if several sets contain it.",9.5,muted)
  x <- c(438,655,720,794)
  table_row(x,445,c("Slider NPMLE fit","Gained","Lost","Net"),9.5,muted,TRUE)
  lineh(458,438,804)
  gains <- c(r$gain_in_no_call_fit,r$gained-r$gain_in_no_call_fit,r$gained)
  losses <- c(r$loss_in_no_call_fit,r$lost-r$loss_in_no_call_fit,r$lost)
  for(i in 1:3) table_row(x,472+23*(i-1),
    c(c("No CS with \u03b4 lfsr < 0.05","At least one such CS","All fits")[i],gains[i],losses[i],
      sprintf("%+d",gains[i]-losses[i])),10,if(i==3) teal else ink,i==3)
  label(438,546,sprintf("Fits without a call contribute %+.2f pp to overall power gain",r$no_call_contribution_pp),10,ink,TRUE)
  label(438,564,sprintf("(95%% CI %+.2f to %+.2f pp). This is a post-fit breakdown.",r$no_call_lo_pp,r$no_call_hi_pp),10,muted)
  note(586,c(
    "Power measures the fraction of causal SNPs in retained 95% credible sets (CSs). Coverage measures the fraction of retained CSs containing a causal SNP.",
    "Purity > 0.50 uses each fitted method's coding and dosage LD for SNP-first MIX. Pointwise 95% intervals use 200 paired blocks. pp = percentage points.",
    "Each draw uses 500 donors and 10%, 20%, 30% or 40% variance explained. Zero denotes an additive effect. The curves omit mixed magnitudes."))
}

review_counts <- function(data) {
  begin_page(2,"Where the extra high-purity credible sets come from",
    "Slider NPMLE versus SuSiE 1.0. A region is a gene-tissue pair in GTEx and one simulated phenotype in the paired experiment.")
  a <- data$cs_ledger
  obs <- subset(a,source=="GTEx")
  sim <- subset(a,source=="Simulation" & group=="all")
  panel(36,128,"a","Net change in retained CSs per 100 additive CSs")
  rect(c(386,591),124,c(402,607),134,col=c(teal,"#9BAEC9"),border=NA)
  label(c(409,614),129,c("No Slider CS with \u03b4 lfsr < 0.05","At least one such CS"),10)
  rows <- rbind(obs,sim,a[match(c(mag,"mixed"),a$group),])
  nm <- c("GTEx","All simulations",paste0("|\u03b4| = ",mag),"Mixed |\u03b4|")
  x <- function(v) 154+v*15.0
  label(c(634,710,800),155,c("No call","With call","Total"),9.5,muted,TRUE,1)
  for(t in seq(0,25,5)) {
    segments(x(t),168,x(t),386,col=rule)
    label(x(t),155,t,9,muted,align=.5)
  }
  for(i in seq_len(nrow(rows))) {
    v <- rows[i,]
    y <- 177+19.6*(i-1)
    label(36,y,nm[i],10,ink,i<3)
    rect(x(0),y-6,x(v$no_call_net_pct),y+6,col=teal,border=NA)
    rect(x(v$no_call_net_pct),y-6,x(v$net_pct),y+6,col="#9BAEC9",border=NA)
    label(c(634,710,800),y,sprintf("%+.2f%%",c(v$no_call_net_pct,v$called_net_pct,v$net_pct)),
          10,c(teal,muted,ink),i<3,1)
  }
  panel(36,410,"b","Regions where SuSiE 1.0 reported only low-purity CSs")
  label(36,430,sprintf("Without a \u03b4 call, the GTEx net gain was %s sets. Pairs with zero high-purity additive sets gained %s and other pairs lost %s on balance.",
    num(obs$no_call_net),num(obs$no_call_zero_gain),num(-obs$no_call_positive_net)),10,muted)
  label(36,446,"The last three rows count high-purity Slider sets overlapping low-purity additive sets in the zero-baseline group without a call.",10,muted)
  x <- c(36,628,787)
  table_row(x,467,c("Quantity","GTEx","All simulations"),10,muted,TRUE)
  lineh(478)
  vals <- function(z) c(num(z$baseline),num(z$low_only_regions),num(z$no_call_low_overlap_cs),
                         sprintf("%.2f",z$overlap_per_100_low_only),sprintf("%.2f",z$overlap_per_100_baseline))
  labs <- c("All high-purity additive CSs","Regions with low-purity additive sets only",
            "Overlapping Slider CSs in regions without a call","Overlapping Slider CSs per 100 such low-purity regions",
            "Overlapping Slider CSs per 100 high-purity additive CSs")
  for(i in 1:5) table_row(x,491+20*(i-1),c(labs[i],vals(obs)[i],vals(sim)[i]),10.5,
                            if(i==5) teal else ink,i==5)
  note(589,c(
    sprintf("Among these %d simulated sets, %d contained a causal SNP (%.1f%%). A region may contribute several sets. Causal status is unknown in GTEx.",
            sim$no_call_low_overlap_cs,sim$covered,sim$coverage_pct),
    "Both panels use strict purity > 0.50. GTEx uses saved additive sets. Simulations reconstruct all active additive sets before filtering.",
    "The designs differ in sample size, effect distribution and fitting settings. The ratios describe the observed counts and do not estimate GTEx power."))
}

review_mix <- function(data) {
  begin_page(3,"Distinct MIX sets can contain the same causal SNP",
    "With one causal SNP, repeated coverage is directly observable. The fit assigns equal prior weight to each retained SNP-coding column.")
  panel(36,130,"a","Phenotypes with two or more SNP-first MIX sets containing the one causal SNP")
  k1 <- subset(data$k1,pve=="all")
  repeat_count <- function(m) num(sum(k1$multiple[k1$method==m]))
  label(36,153,sprintf("Each cell shows a percentage of 400. Across %s phenotypes, repeated coverage occurred in %s with MIX and %s with Slider NPMLE.",
    num(sum(k1$datasets[k1$method=="mix"])),repeat_count("mix"),repeat_count("slider")),10,muted)
  heat <- colorRampPalette(c("#EFF6F7","#88C8C0","#318D89","#005755"))(326)
  cell <- subset(data$k1,method=="mix" & pve!="all")
  label(37,181,"PVE",10,muted,TRUE)
  for(j in 1:8) label(137+85*(j-1),181,mag[j],10,muted,TRUE,.5)
  for(i in 1:4) {
    y <- 208+(i-1)*32
    label(37,y,paste0(i*10,"%"),11,ink,TRUE)
    for(j in 1:8) {
      x <- 137+85*(j-1)
      v <- cell$multiple_pct[cell$scenario==mag[j] & as.numeric(cell$pve)==i/10]
      rect(x-41,y-15,x+41,y+15,col=heat[1+round(10*v)],border=NA)
      label(x,y,format(v,trim=TRUE,scientific=FALSE),
            11,if(v>15) "white" else ink,v>0,.5)
    }
  }
  label(435,335,absdelta,10,align=.5)
  panel(36,370,"b","One causal SNP, |\u03b4| = 0.50 and PVE = 40%")
  panel(452,370,"c","MIX power gain over SuSiE 1.0 (pp)")
  label(36,392,"Panels a and b use dosage-based purity > 0.50.",10,muted)
  x <- c(36,207,282,356,414)
  table_row(x,420,c("Method","Sets","Covered","Recovered","Repeat"),9.5,muted,TRUE)
  lineh(433,36,418)
  b <- subset(data$k1,scenario=="0.50" & pve=="0.4")
  for(j in 1:4) {
    v <- b[b$method==names(cols)[j],]
    table_row(x,448+21*(j-1),c(models[j],v$sets,v$covered,v$recovered,v$multiple),10,
              if(j==4) rust else ink,j==4)
  }
  label(36,538,"Covered counts CSs containing the causal SNP. Recovered counts",9.5,muted)
  label(36,553,"phenotypes with at least one such CS. Repeat counts phenotypes",9.5,muted)
  label(36,568,"with two or more. PVE is the proportion of variance explained.",9.5,muted)
  q <- subset(data$purity_contrasts,pool=="all_cells" & metric=="power" &
                right=="additive" & rule!="all")
  series_key(c(453,640),394,c("Coding first, coding LD","SNP first, dosage LD"),c(blue,rust),c(16,17))
  series_key(453,412,"Coding first, dosage LD",purple,15)
  cuts <- c(50,60,70,80,90,95,99)
  g <- graph(478,799,431,541,sprintf("%.2f",cuts/100),c(-4,-2,0,2,4,6),c(-5,6),0)
  for(j in 1:3) {
    d <- q[q$left==c("mix_coding_native","mix_coding_first","mix")[j],]
    g(d$gain_pp[match(paste0("gt",cuts),d$rule)],c(blue,purple,rust)[j],c(16,15,17)[j])
  }
  label(638,575,"Minimum purity threshold (strict)",10,align=.5)
  v <- subset(data$purity_contrasts,pool=="all_cells" & rule=="gt50" & metric=="power" &
                left=="mix" & right=="mix_coding_first")
  note(592,c(
    "SNP-first MIX sums coding probabilities within each component before forming CSs. Identical memberships count once. Different components can overlap.",
    sprintf("At purity > 0.50, switching from coding first to SNP first under dosage LD changes power by %+.2f pp (95%% CI %+.2f to %+.2f pp).",
            v$gain_pp,v$lo95_pp,v$hi95_pp),
    "Panel c pools all 56,000 phenotypes, including mixed magnitudes. The GTEx MIX scan uses learned coding weights and requires a separate check."))
}
