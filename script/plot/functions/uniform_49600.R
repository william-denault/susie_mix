# Paired contrasts for the exact historical pool and each causal count.
u49_page <- function(z,group,page) {
  q <- z[z$k==group,]
  d <- q[q$reference=="susie",]
  ink <- "#142f47"; grey <- "#486279"; grid <- "#d3e1e8"
  orange <- "#b44812"; teal <- "#007565"; blue <- "#285999"
  par(mar=rep(0,4),family="Arial",xpd=NA,xaxs="i",yaxs="i",lend="butt")
  plot.new()
  plot.window(c(0,1000),c(755,0))
  txt <- function(x,y,s,pt=11,col=ink,b=FALSE,adj=0)
    text(x,y,s,adj=c(adj,.5),col=col,font=if(b)2 else 1,cex=pt/10)
  fmt <- function(v) format(v,big.mark=",",trim=TRUE)
  k <- if(group=="pooled") "K = 1 to 4 pooled" else paste("K =",group)
  txt(36,22,"UNIFORM PRIORS     /     PAIRED SIMULATIONS     /     GTEx LD",10,teal,TRUE)
  txt(965,22,paste(page," /  5"),10,grey,TRUE,1)
  txt(36,51,paste("Power across purity thresholds    /   ",k),21,ink,TRUE)
  txt(36,79,paste(fmt(d$datasets[1]),"phenotypes    /   ",fmt(d$causal[1]),
                 "causal SNP occurrences    /    10%, 20%, 30% and 40% PVE"),11,grey)
  for(j in 1:2) {
    col <- c(orange,teal)[j]; x <- c(691,820)[j]
    segments(x,79,x+23,79,col=col,lwd=2.5)
    points(x+11,79,pch=c(16,17)[j],col=col)
    txt(x+30,79,c("SuSiE-MIX","Slider uniform")[j])
  }
  cuts <- u49_cuts/100
  for(j in 1:2) {
    left <- 66+(j-1)*475
    xx <- left+6+(cuts-.5)*395/.49
    ticks <- if(group=="pooled") seq(-6,8,2) else seq(-8,10,2)
    yy <- function(v) 344-(v-min(ticks))*196/diff(range(ticks))
    title <- c("a    Historical purity","b    Common SNP dosage purity")[j]
    txt(left-29,111,title,14,ink,TRUE)
    txt(left-29,129,c("MIX forms sets from coding columns. Each model uses its own coding.",
                     "MIX sums coding probabilities first. All methods use dosage LD.")[j],10,grey)
    segments(left,yy(ticks),left+410,yy(ticks),col=grid)
    txt(left-7,yy(ticks),ticks,9,grey,adj=1)
    segments(left,yy(0),left+410,yy(0),col=grey,lty=2)
    methods <- if(j==1) c("mix_native","uniform_native") else c("mix_snp","uniform_dosage")
    for(a in 1:2) {
      s <- d[d$method==methods[a],]
      stopifnot(all(s$purity_gt==cuts),all(s$lo95>min(ticks)),all(s$hi95<max(ticks)))
      offset <- xx+(a-1.5)*5
      color <- c(orange,teal)[a]
      segments(offset,yy(s$lo95),offset,yy(s$hi95),col=color,lwd=1.5)
      lines(offset,yy(s$gain_pp),col=color,lwd=2)
      points(offset,yy(s$gain_pp),col=color,pch=c(16,17)[a],cex=.9)
    }
    txt(xx,359,sprintf("%.2f",cuts),9,grey,adj=.5)
    txt(left+205,379,"Minimum absolute correlation",10,grey,adj=.5)
  }
  text(23,246,"Power gain over SuSiE 1.0 (pp)",srt=90,cex=1,col=ink)
  txt(36,407,"c    Fine-mapping power and coverage of 95% credible sets",14,ink,TRUE)
  txt(965,407,"Each cell gives power (%)  /  coverage (%)",10,grey,adj=1)
  pos <- c(75,195,331,469,602,742,890)
  rect(36,421,965,458,col="#edf3f7",border=NA)
  txt(pos,431,c("Purity","Reference","Historical","Historical","Dosage LD","Dosage LD","Dosage LD"),9,grey,adj=.5)
  txt(pos,447,c("above","SuSiE 1.0","MIX","Slider","MIX coding-first","MIX SNP-first","Slider"),
      10,c(ink,blue,orange,teal,orange,orange,teal),TRUE,.5)
  for(i in seq_along(cuts)) {
    row <- d[d$purity_gt==cuts[i],]
    stopifnot(identical(row$method,c("susie","mix_native","uniform_native",
                                    "mix_coding_dosage","mix_snp","uniform_dosage")))
    y <- 471+23*(i-1)
    if(cuts[i]==.90)rect(36,y-11,965,y+11,col="#ddf2ed",border=NA)
    txt(pos,y,c(sprintf("%.2f",cuts[i]),sprintf("%.2f  /  %.2f",row$power_pct,row$coverage_pct)),
        10.5,ink,cuts[i]==.9,.5)
    segments(36,y+11,965,y+11,col=grid)
  }
  at90 <- function(m,b) q$gain_pp[q$method==m & q$reference==b & q$purity_gt==.9]
  txt(36,643,sprintf("At purity > 0.90, the Slider advantage over MIX changes from %.2f to %.2f percentage points.",
      at90("uniform_native","mix_native"),at90("uniform_dosage","mix_snp")),12,teal,TRUE)
  txt(36,666,sprintf("MIX gains %.2f points with dosage LD and duplicate-set removal, then %.2f points with SNP-first set construction.",
      at90("mix_coding_dosage","mix_native"),at90("mix_snp","mix_coding_dosage")),11,ink)
  txt(36,693,"All panels use the same phenotypes within a page. The historical pool includes nonzero magnitudes from 0.05 to 1 and mixed magnitudes for K above one.",10,grey)
  txt(36,712,"Power divides recovered causal SNPs by all simulated causal SNPs. Coverage divides sets containing a causal SNP by all retained sets. Filtering is strict.",10,grey)
  txt(36,731,"Bars show pointwise 95% Monte Carlo intervals for paired power differences across 200 replicate blocks. Each SNP counts once per phenotype for power.",10,grey)
}

u49_pdf <- function(z,path) {
  cairo_pdf(path,width=1000/72,height=755/72,pointsize=10)
  on.exit(dev.off())
  groups <- c("pooled",1:4)
  for(i in seq_along(groups))u49_page(z,groups[i],i)
}
