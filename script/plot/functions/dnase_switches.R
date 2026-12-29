# Two pages, one common scale per endpoint. Input is the full summary.csv.
plot_dnase_switches <- function(summary, file) {
  col <- c(raw_known_tss="#58748B",stratified="#008577",spline="#AA501E")
  ink <- "#152F43"
  muted <- "#4C6576"
  txt <- function(x,y,s,size=10,colour=ink,align="left",bold=FALSE) {
    grid::grid.text(s,x=x,y=y,just=c(align,"centre"),
      gp=grid::gpar(col=colour,fontface=if(bold) "bold" else "plain",fontsize=size))
  }
  line <- function(x,y,x1,y1,colour,width=1,dash=1) {
    grid::grid.segments(x,y,x1,y1,gp=grid::gpar(col=colour,lwd=width,lty=dash))
  }
  point <- function(x,y,j) grid::grid.points(grid::unit(x,"npc"),grid::unit(y,"npc"),
    pch=c(16,18,17)[j],size=grid::unit(c(2.15,3.25,2.15)[j],"mm"),
    gp=grid::gpar(col=col[j]))
  sig <- c(all="All pairs",lfsr01="< 0.01",lfsr05="< 0.05",lfsr10="< 0.10",remainder=">= 0.05")
  d <- subset(summary,annotation=="matched" & adjustment %in% names(col))
  stopifnot(nrow(d)==120L,length(unique(d$maf_basis))==1L)
  grDevices::pdf(file,width=11,height=8.5,family="Helvetica",useDingbats=FALSE)
  on.exit(grDevices::dev.off())
  for(e in c("posterior","lead")) {
    grid::grid.newpage()
    w <- d[d$endpoint==e,]
    ticks <- pretty(range(c(0,w$lo,w$hi,w$delta_pp),finite=TRUE),n=5)
    span <- range(ticks)
    txt(.046,.951,if(e=="posterior") "Posterior mass on tissue-matched DNase peaks" else
        "Lead SNP overlap with tissue-matched DNase peaks",19,bold=TRUE)
    txt(.952,.951,paste(if(e=="posterior") 1 else 2,"/ 2"),11,muted,"right")
    txt(.046,.908,"Matched signals with distinct, untied leads and an annotated TSS. Positive shifts favour Slider.",11,muted)
    for(j in 1:3) {
      left <- c(.055,.27,.566)[j]
      line(left-.01,.866,left+.01,.866,col[j],1.4)
      point(left,.866,j)
      txt(left+.018,.866,c("Unadjusted","Distance and MAF bins","Continuous splines")[j],10)
    }
    txt(.954,.866,paste("SNP MAF in",if(unique(w$maf_basis)=="fitted") "fitted donors" else "866 donors"),9,muted,"right")
    for(m in 1:2) for(h in 1:2) {
      method <- c("npmle","unimodal")[m]
      mask <- c("all","no_segdup")[h]
      a <- w[w$method==method & w$mask==mask,]
      left <- c(.046,.523)[h]
      top <- c(.802,.466)[m]
      low <- top-.244
      x <- function(v) left+.127+.29*(v-span[1])/diff(span)
      txt(left,top,paste(c("NPMLE","Unimodal")[m],c("   /   All regions","   /   Excluding segmental duplications")[h]),12,bold=TRUE)
      txt(left,top-.035,"CS lfsr",9,muted)
      txt(left+.097,top-.035,"Pairs",9,muted,"right")
      txt(left+.417,top-.035,"Slider minus SuSiE (pp)",9,muted,"right")
      grid::grid.rect(x=left+.215,y=top-.147,width=.44,height=.039,
                     gp=grid::gpar(fill="#EFF7F5",col=NA))
      for(t in ticks) {
        line(x(t),low,x(t),top-.048,if(t==0) "#728698" else "#DDE6EB",if(t==0) 1 else .65,if(t==0) 2 else 1)
        txt(x(t),low-.015,format(t,trim=TRUE),8.5,muted,"centre")
      }
      for(k in seq_along(sig)) {
        z <- a[a$stratum==names(sig)[k],]
        z <- z[match(names(col),z$adjustment),]
        stopifnot(nrow(z)==3,all(is.finite(z$delta_pp)),length(unique(z$pairs))==1)
        y <- top-.067-.04*(k-1)
        txt(left,y,sig[k],9,bold=(k==3))
        txt(left+.097,y,z$pairs[1],9,ink,"right",k==3)
        for(j in 1:3) {
          yj <- y+(2-j)*.010
          if(is.finite(z$lo[j]) && is.finite(z$hi[j]))
            line(x(z$lo[j]),yj,x(z$hi[j]),yj,col[j],if(j==2) 1.7 else 1)
          point(x(z$delta_pp[j]),yj,j)
        }
      }
    }
    line(.046,.161,.953,.161,"#C9D7DF")
    txt(.046,.132,"Slider minus additive SuSiE 1.0 in percentage points (pp). Bars show pointwise 95% intervals clustered by 1-Mb TSS block.",9.5)
    txt(.046,.105,if(e=="posterior")
      "Each component weights all SNPs in the tested window, including those outside its credible set." else
      "Only the lead contributes to each score. Few peak changes can produce wide or degenerate intervals.",9.5,muted)
    txt(.046,.079,"Adjustment subtracts local peak frequency at similar absolute TSS distance and SNP MAF. All three estimates use the same pairs.",9.5,muted)
    txt(.046,.053,"The highlighted row uses Slider CS delta lfsr < 0.05. Thresholds overlap. Both priors use the same GTEx data.",9.5,muted)
  }
}
