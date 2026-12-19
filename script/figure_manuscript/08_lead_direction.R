#!/usr/bin/env Rscript
# Rscript --vanilla script/figure_manuscript/08_lead_direction.R
# The input CSVs are aggregate RCC summaries for the unimodal prior.
# To replace them from x in an RCC session, see the README.
direction_data <- "script/figure_manuscript/data"
direction_out <- "output/figure_manuscript/direction"
direction_four <- c("Ovary","Prostate","Uterus","Vagina")
direction_ink <- "#132C3D"
direction_teal <- "#046B75"
direction_orange <- "#B44617"
direction_grey <- "#5B7180"
direction_grid <- "#D8E3E8"

save_direction_inputs <- function(x, path=direction_data) {
  stopifnot(x$lead_lfsr_cutoff==.05, x$overall$n[1]==25578)
  dir.create(path, recursive=TRUE, showWarnings=FALSE)
  write.csv(rbind(x$overall,x$by_tissue), file.path(path,"lead_signs.csv"),row.names=FALSE)
  write.csv(x$by_magnitude, file.path(path,"lead_magnitudes.csv"),row.names=FALSE)
}

direction_inputs <- function(path=direction_data) {
  read <- function(name) read.csv(file.path(path,paste0("lead_",name,".csv")))
  s <- read("signs")
  b <- read("magnitudes")
  # R printed percentages rounded to five or more decimal places.
  # At these denominators each percentage identifies a unique integer.
  s$same <- round(s$n_signed*s$same_sign_pct/100)
  stopifnot(all(s$n==s$n_signed), all(abs(100*s$same/s$n-s$same_sign_pct)<.00001),
            !anyDuplicated(s[c("group","tissue")]), nrow(s)==56L,
            !anyDuplicated(b[c("group","bin")]),nrow(b)==20L)
  for (g in c("all","highlighted")) {
    a <- subset(s, group==g & tissue!="Pooled")
    q <- subset(s, group==g & tissue=="Pooled")
    stopifnot(nrow(a)==27L, sum(a$n)==q$n, sum(a$same)==q$same,
              sum(b$n[b$group==g])==q$n, all(direction_four %in% a$tissue))
  }
  a <- subset(s,group=="all" & tissue!="Pooled")
  h <- subset(s,group=="highlighted" & tissue!="Pooled")
  a <- a[match(h$tissue,a$tissue),]
  stopifnot(!anyNA(a$tissue),all(a$delta_pos_pct_if_beta_pos>a$delta_pos_pct_if_beta_neg))
  h$all_pct <- 100*a$same/a$n
  h$pct <- 100*h$same/h$n
  h$four <- h$tissue %in% direction_four
  list(tissue=h[order(h$four,h$tissue),],magnitude=b,signs=s)
}

# Independently compare the counts against the scan and archived CS tables.
# The individual beta estimates stay on RCC.
check_direction_counts <- function(x) {
  root <- "slider_fit_npmle_unimod/summaries/unimodal"
  t <- read.csv(file.path(root,"plot/lfsr_counts_by_tissue.csv"))
  d <- read.csv(file.path(root,"vs_susie1.0/plot/slider_lead_lfsr_lt_0.05/selected_cs.csv"))
  h <- x$tissue
  k <- match(h$tissue,t$tissue)
  all_leads <- subset(x$signs,group=="all")
  stopifnot(!anyNA(k), sum(t$n_cs)==31882L, sum(t$n_forced_leads)==6304L,
            all(t$n_lead_lfsr[k]==h$n), all(t$n_cs[k]-t$n_forced_leads[k]==
              all_leads$n[match(h$tissue,all_leads$tissue)]),
            all(!d$lead_delta_forced & d$lead_lfsr<.05),!anyDuplicated(d[c("gene","tissue","cs")]))
  # For each tissue, the number of beta-positive leads can be recovered
  # from the discordant count, delta marginals and two conditional rates.
  # Verify a unique integer solution, including tissues with only one sign.
  quad <- do.call(rbind,lapply(seq_len(nrow(h)),function(j) {
    v <- h[j,]
    delta_pos <- sum(d$tissue==v$tissue & d$lead_delta_mean>0)
    pp <- 0:delta_pos
    nn <- v$same-pp
    np <- delta_pos-pp
    pn <- v$n-v$same-np
    fits_rate <- function(y,n,rate)
      if (is.na(rate)) n==0 else n>0 & abs(100*y/n-rate)<.00001
    fit <- which(pn>=0 & nn>=0 & fits_rate(pp,pp+pn,v$delta_pos_pct_if_beta_pos) &
                 fits_rate(np,np+nn,v$delta_pos_pct_if_beta_neg))
    stopifnot(length(fit)==1L)
    data.frame(tissue=v$tissue,beta_pos_delta_pos=pp[fit],beta_pos_delta_neg=pn[fit],
               beta_neg_delta_pos=np[fit],beta_neg_delta_neg=nn[fit])
  }))
  stopifnot(all(colSums(quad[-1])==c(937,105,21,473)))
  quad
}

# All layout coordinates below are in tenths of an inch. Keep panel labels,
# text and points as vectors. The two examples are the same fitted effect.
plot_direction <- function(x) {
  ink <- direction_ink
  teal <- direction_teal
  rust <- direction_orange
  grey <- direction_grey
  grid <- direction_grid
  par(mar=rep(0,4),family="sans",fg=ink,xaxs="i",yaxs="i",xpd=NA)
  plot.new()
  plot.window(c(0,72),c(0,67))
  txt <- function(x,y,s,size=8,col=ink,bold=FALSE,align=.5,...) {
    text(x,y,s,cex=size/10,col=col,font=if(bold) 2 else 1,adj=c(align,.5),...)
  }
  heading <- function(x,y,tag,title) {
    txt(x,y,tag,11,bold=TRUE,align=0)
    txt(x+2.5,y,title,9.6,bold=TRUE,align=0)
  }
  key <- function(x,y,lab,col,pch) {
    points(x,y,pch=pch,col=col,cex=.79,lwd=1.1)
    txt(x+1.2,y,lab,7.9,align=0)
  }
  heading(.3,65.6,"a","The same heterozygote deviation under either allele coding")
  txt(1,54.5,"Mean expression",8.1,srt=90)
  for (i in 1:2) {
    right <- i==2
    xx <- c(6,18,30)+36*(i-1)
    yy <- if (right) c(1,.75,0) else c(0,.75,1)
    y <- function(z) 49+11*z
    lab <- if (right) expression(beta==-0.5*","~~delta==-0.5) else
                       expression(beta==0.5*","~~delta==0.5)
    txt(xx[2],62.4,lab,8.5)
    segments(xx[1],y(c(0,.5,1)),xx[3],y(c(0,.5,1)),
             col=c(grid,grey,grid),lty=c(1,2,1))
    txt(xx[1]-1.1,y(c(0,.5,1)),c("0","0.5","1"),7.8,grey,align=1)
    lines(xx,y(yy),lwd=1.45,col=teal)
    points(xx,y(yy),pch=c(15,16,15),col=c(ink,teal,ink),cex=c(.85,1.06,.85))
    segments(xx[2],y(.5),xx[2],y(.75),col=teal,lwd=1.3)
    points(xx[2],y(.5),bg="white",col=grey,pch=21,cex=.9)
    txt(xx[2]+if(right) 1.2 else -1.2,y(.75)+.75,"0.75",8,teal,TRUE,if(right) 0 else 1)
    txt(xx[if(right) 1 else 3],y(.5)-1.18,"Midpoint",7.7,grey,align=if(right) 0 else 1)
    txt(xx,47.2,if(right)c("BB","AB","AA") else c("AA","AB","BB"),8.3)
  }

  heading(.3,43.5,"b","Sign agreement by tissue")
  key(1.2,40.7,"All leads",grey,1)
  key(12.9,40.7,"Called leads",teal,16)
  txt(36.6,40.7,"Same / calls",7.6,bold=TRUE,align=1)
  v <- x$tissue
  y <- 38.3-(seq_len(nrow(v))-1)*1.25-.72*v$four
  X <- function(p) 11.8+.165*p
  segments(X(c(0,25,50,75,100)),4.5,X(c(0,25,50,75,100)),39,col=grid)
  split_y <- mean(c(min(y[!v$four]),max(y[v$four])))
  segments(.3,split_y,36.6,split_y,col=grey,lwd=.8)
  for (j in seq_len(nrow(v))) {
    txt(.3,y[j],v$tissue[j],7.75,if(v$four[j]) rust else ink,align=0)
    txt(36.6,y[j],paste0(v$same[j],"/",v$n[j]),7.6,align=1)
  }
  segments(X(v$all_pct),y,X(v$pct),y,col="#ADBDC5",lwd=1.05)
  points(X(v$all_pct),y,col=grey,pch=1,cex=.77)
  points(X(v$pct),y,col=teal,pch=16,cex=.8)
  txt(X(seq(0,100,25)),3.3,seq(0,100,25),7.6,grey)
  txt(X(50),1.15,"Matching signs (%)",8.3)

  heading(39.1,43.5,"c","Magnitude of the slider estimate")
  key(40,40.7,"All leads",grey,1)
  key(51.8,40.7,"Called leads",teal,16)
  xx <- seq(44.4,69.7,length.out=10)
  Y <- function(v) 4.8+66*v
  ticks <- (0:5)/10
  segments(min(xx),Y(ticks),max(xx),Y(ticks),col=grid)
  txt(min(xx)-.95,Y(ticks),sprintf("%.1f",ticks),7.6,grey,align=1)
  txt(39.8,Y(.25),expression("Median " * abs(hat(delta))),8.4,srt=90)
  for (g in c("all","highlighted")) {
    d <- subset(x$magnitude,group==g)
    k <- g=="all"
    lines(xx[d$bin],Y(d$median_abs_delta),type=if(k)"b" else "o",
          pch=if(k)1 else 16,col=if(k)grey else teal,lwd=1.3,cex=.75)
  }
  txt(xx,3.3,1:10,7.7,grey)
  txt(mean(xx),1.15,expression("Decile of " * abs(hat(beta))),8.5)
}

build_direction <- function(out=direction_out, path=direction_data) {
  x <- direction_inputs(path)
  quadrants <- check_direction_counts(x)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write.csv(quadrants,file.path(out,"called_quadrants.csv"),row.names=FALSE)
  cairo_pdf(file.path(out,"lead_direction.pdf"),width=7.2,height=6.7,pointsize=10)
  tryCatch(plot_direction(x),finally=dev.off())
  invisible(x)
}
if (sys.nframe()==0L) build_direction()
