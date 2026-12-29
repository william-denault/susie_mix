# Base R figures for the fixed 66277124 analysis. All positions are GRCh38.
plot_stability <- function(page, fits, map, history) {
  ink <- "#102E45"; gray <- "#465E70"; rule <- "#D6E2E8"; bg <- "#F1F6F8"
  green <- "#006F68"; rust <- "#A04620"; violet <- "#77468F"
  before <- par(mar=rep(0,4), family="sans", xaxs="i", yaxs="i", lend=1)
  on.exit(par(before))
  plot.new()
  plot.window(c(0,1000),c(760,0))
  tx <- function(x,y,s,sz=1,col=ink,b=FALSE,a=0)
    text(x,y,s,cex=sz,col=col,font=if(b) 2 else 1,adj=c(a,.5))
  center <- function(x,y,s,sz=1,col=ink,b=FALSE) tx(x,y,s,sz,col,b,.5)
  right <- function(x,y,s,sz=1,col=ink,b=FALSE) tx(x,y,s,sz,col,b,1)
  line <- function(y,x=30,z=970) segments(x,y,z,y,col=rule,lwd=.9)
  stripe <- function(y,w=15,c=bg) rect(30,y-w,970,y+w,border=NA,col=c)
  head <- function(title,sub) {
    tx(30,23,"GTEx v8     /     EXTENDED REFITS     /     CHROMOSOME 19",.86,green,TRUE)
    right(970,23,paste0("0",page,"    /    03"),.88,gray,TRUE)
    tx(30,58,title,1.75,ink,TRUE)
    tx(30,89,sub,1.02,gray)
    line(110)
  }
  sec <- function(y,s) tx(30,y,s,1.21,ink,TRUE)
  note <- function(y,s) tx(30,y,s,.90,gray)
  p <- function(x) ifelse(x>0.9995,">0.999",sprintf("%.3f",x))
  size <- function(x) ifelse(is.na(x),"\u2014",as.character(x))
  getfit <- function(t,m,pr="npmle"){
    v <- fits[fits$tissue==t & fits$prior==pr,]
    v <- v[match(m,v$fit),]
    stopifnot(all(v$fit==m))
    v
  }
  if(page==1) {
    head("When does primary SNP coding change the secondary signal?",
         "In panel A, each row changes only the primary SNP. Circles show the secondary SNP's posterior inclusion probability (PIP).")
    sec(138,"A    Two matched tests in each tissue")
    points(c(589,765),c(137,137),pch=21,bg=c("white",green),col=c(rust,green),cex=1.25,lwd=1.7)
    tx(603,138,"Primary additive",.95,rust,TRUE)
    tx(779,138,"Primary flexible",.95,green,TRUE)
    tx(38,174,"Other SNPs",.91,gray,TRUE)
    ax <- function(v) 314+335*v
    vals <- seq(0,1,.25)
    center(ax(vals),174,c("0","0.25","0.50","0.75","1"),.86,gray)
    center(c(770,921),174,c("Secondary PIP","CS size"),.91,gray,TRUE)
    for(i in 1:3) {
      t <- c("Skin","Thyroid","Adrenal Gland")[i]
      v <- getfit(t,c("primary_fixed","full","all_fixed","primary_only"))
      y0 <- 201+(i-1)*101
      stripe(y0,13)
      tx(38,y0,paste0(v$gene[1],"    /    ",t,"     (n = ",v$n[1],")"),.98,ink,TRUE)
      segments(ax(vals),y0+21,ax(vals),y0+79,col=rule)
      for(j in 1:2) {
        y <- y0+34+32*(j-1)
        ids <- (2*j-1):(2*j)
        z <- v$s_pip[ids]
        tx(42,y,c("Eligible SNPs flexible","All additive")[j],.97)
        line(y,ax(0),ax(1))
        segments(ax(z[1]),y,ax(z[2]),y,col="#78949F",lwd=2)
        points(ax(z),c(y,y),pch=21,bg=c("white",green),col=c(rust,green),cex=1.32,lwd=1.8)
        right(755,y,p(z[1]),.98,rust,TRUE)
        center(770,y,"\u2192",.92,gray)
        tx(785,y,p(z[2]),.98,green,TRUE)
        center(921,y,paste(size(v$s_size[ids]),collapse="  \u2192  "),.97,ink,TRUE)
      }
    }
    note(503,"Slider NPMLE. Size counts variants in the retained set led by the secondary SNP. A dash means no such set.")
    line(524)
    sec(550,"B    The adrenal set reappears when SuSiE's variance check is disabled")
    tx(38,581,"Adrenal gland, all SNPs additive",.92,gray,TRUE)
    center(c(540,690,832,932),581,c("Iterations","Secondary PIP","CS size","Total CSs"),.92,gray,TRUE)
    d <- rbind(getfit("Adrenal Gland",c("extended","no_null_check"),"standalone"),
               getfit("Adrenal Gland","all_fixed"))
    for(j in 1:3) {
      y <- 610+30*(j-1)
      if(j==2) stripe(y)
      tx(38,y,c("Standalone SuSiE, variance check on","Standalone SuSiE, variance check off",
                "Slider, all SNPs additive")[j],.97)
      center(540,y,d$iterations[j],.97)
      center(690,y,sprintf("%.6f",d$s_pip[j]),.97,if(j==1) gray else green,TRUE)
      center(832,y,size(d$s_size[j]),1,ink,TRUE)
      center(932,y,d$total[j],.97)
    }
    line(695)
    note(714,"With the check off, standalone SuSiE recovers exactly the same 33 variants as all-additive Slider. All three fits converged.")
    note(736,"All panels use nominal 95% credible sets (CSs) with minimum absolute correlation above 0.50. The iteration limit was 1,000.")
  }
  if(page==2) {
    head("CYP4F11 retains the same secondary lead in two tissues",
         "Both secondary sets broaden when rs12985091 is constrained to be additive. In thyroid a linked variant takes its place.")
    sec(139,"A    Membership of the rs60938236 credible set")
    points(c(724,817,910),rep(138,3),pch=c(21,23,21),bg=c("white",violet,green),col=c(violet,violet,green),cex=1.12)
    tx(c(738,831,924),139,c("Member","Lead","Partner"),.90,gray)
    ax <- function(x) 270+540*(x-15881000)/86000
    loci <- c(15917047,15941423)
    for (i in 1:2) center(ax(loci[i]),176,c("rs60938236","rs56028435")[i],.89,c(violet,green)[i],TRUE)
    mods <- c("full","primary_fixed","primary_ld_fixed","all_fixed","primary_only")
    lab <- c("Full Slider","Primary additive","Primary + proxies additive","All SNPs additive","Only primary flexible")
    ticks <- seq(15890000,15960000,10000)
    for(i in 1:2) {
      t <- c("Thyroid","Adrenal Gland")[i]
      y0 <- 202+(i-1)*175
      stripe(y0,13)
      tx(38,y0,t,1.01,ink,TRUE)
      center(c(873,949),y0,c("PIP","Size"),.91,gray,TRUE)
      segments(ax(ticks),y0+16,ax(ticks),y0+149,col=rule)
      segments(ax(loci),y0+15,ax(loci),y0+149,col=c(violet,green),lty=3,lwd=1.2)
      v <- getfit(t,mods)
      for(j in 1:5) {
        y <- y0+31+(j-1)*27
        tx(38,y,lab[j],.94)
        line(y,270,810)
        a <- map[map$prior=="npmle" & map$tissue==t & map$model==mods[j] & map$has_s,]
        stopifnot(nrow(a)==if(is.na(v$s_size[j])) 0L else v$s_size[j])
        if(nrow(a)>0){
          stopifnot(all(a$lead_bp==loci[1]),loci[2] %in% a$bp)
          points(ax(a$bp),rep(y,nrow(a)),pch=21,bg="white",col=violet,lwd=1.15,cex=.94)
          points(ax(loci),c(y,y),pch=c(23,21),bg=c(violet,green),col=c(violet,green),cex=1.18)
        } else {
          rect(489,y-9,593,y+9,col="white",border=NA)
          center(541,y,"No retained set",.89,gray)
        }
        center(873,y,p(v$s_pip[j]),.97,if(nrow(a)>0) violet else gray,TRUE)
        center(949,y,size(v$s_size[j]),.97,ink,TRUE)
      }
    }
    center(ax(ticks),542,sprintf("%.2f",ticks/1e6),.85,gray)
    tx(38,542,"Chromosome 19 (Mb)",.9,gray)
    note(567,"The LD restriction covers 12 SNPs in thyroid and 16 in adrenal gland at dosage r\u00b2 \u2265 0.80. Nearby positions can coincide.")
    line(586)
    sec(611,"B    A change of primary lead in thyroid")
    tx(38,639,"Thyroid fit",.91,gray,TRUE)
    center(c(421,620,848),639,c("rs12985091 PIP","rs3810427 PIP","Primary lead"),.92,gray,TRUE)
    v <- getfit("Thyroid",c("full","primary_fixed"))
    for (j in 1:2) {
      y <- 666+(j-1)*27
      if(j==2) stripe(y,12)
      tx(38,y,c("Full Slider","Primary additive")[j],.95)
      center(421,y,p(v$p_pip[j]),.99,if(j==1) green else ink,TRUE)
      center(620,y,p(v$proxy1_pip[j]),.99,if(j==2) green else ink,TRUE)
      center(848,y,c("rs12985091","rs3810427")[j],.99,ink,TRUE)
    }
    note(728,"The two primary candidates lie 901 bp apart (r\u00b2 = 0.866). Both tissues use NPMLE and share 121 donors.")
  }
  if(page==3) {
    head("In skin, the second TSKS set depends on primary SNP coding",
         "The primary SNP remains a singleton in all fits. The secondary SNP leads a singleton only when the primary is flexible.")
    sec(137,"A    Two variants 319 bp apart in 522 donors")
    tx(38,171,"Variant",.92,gray,TRUE)
    center(c(272,476,666,811,923),171,c("Position (bp)","0 / 1 / 2 copies","PIP","Mean delta","lfsr"),.92,gray,TRUE)
    v <- getfit("Skin","full")
    for(j in 1:2) {
      y <- 200+31*(j-1)
      if(j==1) stripe(y,14)
      tx(38,y,c("Primary","Secondary")[j],1,ink,TRUE)
      center(272,y,c("49,762,292","49,761,973")[j])
      center(476,y,c("249 / 214 / 59","226 / 215 / 81")[j])
      center(666,y,sprintf("%.5f",c(v$p_pip,v$s_pip)[j]))
      center(811,y,sprintf("%+.3f",c(v$p_delta,v$s_delta)[j]),1,green,TRUE)
      center(923,y,sprintf("%.5f",c(v$p_lfsr,v$s_lfsr)[j]))
    }
    note(261,"Full NPMLE fit. The SNPs have dosage r\u00b2 = 0.234. Delta describes non-additivity. The lfsr measures uncertainty about its sign.")
    line(280)
    sec(304,"B    Secondary PIP under both Slider priors")
    tx(38,337,"Fit",.93,gray,TRUE)
    center(c(437,615,781,913),337,c("NPMLE","Unimodal","CS size","Total CSs"),.93,gray,TRUE)
    mods <- c("full","primary_fixed","primary_only","secondary_fixed","secondary_only","all_fixed")
    labs <- c("Full Slider","Primary additive","Only primary flexible","Secondary additive","Only secondary flexible","All SNPs additive")
    v <- getfit("Skin",mods)
    u <- getfit("Skin",mods,"unimodal")
    stopifnot(identical(v$total,u$total), identical(v$s_size,u$s_size))
    for(j in seq_along(labs)) {
      y <- 367+30*(j-1)
      if(j %% 2) stripe(y)
      tx(38,y,labs[j],.97)
      co <- if(is.na(v$s_size[j])) rust else green
      center(c(437,615),y,sprintf("%.5f",c(v$s_pip[j],u$s_pip[j])),1,co,TRUE)
      center(781,y,size(v$s_size[j]),.99,ink,TRUE)
      center(913,y,v$total[j],.99)
    }
    note(546,"Fixing only the primary SNP under NPMLE leaves the secondary SNP in a rejected 1,659-SNP set with the primary.")
    line(567)
    sec(592,"C    The same secondary SNP already leads additive sets in other tissues")
    a <- history[history$model=="additive" & history$tag=="secondary",]
    stopifnot(nrow(a)==7, sum(a$n_snps==1)==6)
    for(j in 1:7) {
      x <- 98+(j-1)*134
      center(x,630,sub("Small Intestine","Small intestine",sub("Adipose Tissue","Adipose",a$tissue[j])),.86,gray,TRUE)
      center(x,660,if(a$n_snps[j]==1) "1 SNP" else "2 SNPs",1.02,ink,TRUE)
      center(x,683,paste("PIP",p(a$lead_pip[j])),.84,gray)
    }
    line(703)
    note(728,"Earlier GTEx SuSiE scan. Both variants lead singletons in blood. Samples may share donors across tissues.")
  }
}
