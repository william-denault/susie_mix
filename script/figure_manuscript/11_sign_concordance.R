#!/usr/bin/env Rscript
# Redraw directly from the archived sign tables, with no fitting.
# Rscript --vanilla script/figure_manuscript/11_sign_concordance.R
# Figures pool the four combinations of signs at each |beta| and |delta|.
plot_sign_concordance <- function(ans, out, magnitudes=c(.25,.5)) {
  d <- ans$by_beta
  stopifnot(all(magnitudes %in% d$abs_delta),length(magnitudes)==2L)
  priors <- intersect(c("unimodal","npmle"),unique(d$prior))
  stopifnot(length(priors)==2L)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  files <- file.path(out,c("concordance_calls.png","concordance_all.png",
                           "concordance_fitted_calls.png","concordance_fitted_all.png"))
  if (is.null(ans$by_fitted_beta)) files <- files[1:2]
  for (j in seq_along(files)) {
    if (j>2) {
      d <- ans$by_fitted_beta
      d$abs_beta <- d$bin
    }
    png(files[j],width=10.8,height=9.25,units="in",res=180,pointsize=10,type="cairo")
    tryCatch(draw_sign_concordance(d,priors,magnitudes,j%%2L==1L,j>2L),finally=dev.off())
  }
  invisible(files)
}

draw_sign_concordance <- function(d,priors,magnitudes,calls,fitted=FALSE) {
  ink <- "#142F41"
  muted <- "#546D7B"
  grid <- "#D6E1E6"
  before <- "#046B75"
  after <- "#BA471D"
  par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,family="sans")
  plot.new()
  plot.window(c(0,108),c(0,92.5))
  lab <- function(x,y,s,size=9,col=ink,align=.5,bold=FALSE,...)
    text(x,y,s,cex=size/10,col=col,adj=c(align,.5),font=if(bold) 2 else 1,...)
  main <- if(calls) "Sign agreement among non-additive calls" else "Sign agreement across all estimable fits"
  lab(2,89.4,main,15,align=0,bold=TRUE)
  lab(2,85.7,if(fitted) "Fitted effects are in phenotype SDs. A trial can move between bins after ranking." else
      "The four combinations of true signs are equally frequent at every effect size.",9.5,muted,0)
  arms <- c("raw","gtex")
  cols <- c(before,after)
  for (i in 1:2) {
    x <- 69+(i-1)*18.1
    segments(x,89.2,x+3,89.2,col=cols[i],lty=i,lwd=1.8)
    points(x+1.5,89.2,pch=c(21,17)[i],col=cols[i],bg="white",cex=1.05,lwd=1.6)
    lab(x+4.2,89.2,c("Unranked","GTEx normalized")[i],9.4,align=0,bold=TRUE)
  }
  lab(69,85.7,"Reference line at 50% agreement",9.4,muted,0)
  for (r in 1:2) for (cc in 1:2) {
    left <- 2+(cc-1)*53
    top <- 80.9-(r-1)*36.1
    p <- priors[r]
    m <- magnitudes[cc]
    prior <- if(p=="unimodal") "Unimodal" else "NPMLE"
    lab(left,top,letters[(r-1)*2+cc],11.5,align=0,bold=TRUE)
    lab(left+2.7,top,paste(prior,"prior"),10.8,align=0,bold=TRUE)
    lab(left+48.9,top,bquote("True " * abs(delta)==.(m)),10.7,align=1)
    panel <- d[d$abs_delta==m & d$prior==p,]
    betas <- sort(unique(panel$abs_beta))
    # Even spacing accommodates denominators below the five effect sizes.
    xx <- seq(left+11.2,left+46,length.out=length(betas))
    y <- function(pct) top-21.4+.174*pct
    ticks <- c(0,25,50,75,100)
    segments(min(xx)-1.7,y(ticks),max(xx)+1.7,y(ticks),
             col=ifelse(ticks==50,"#839DAA",grid),lty=ifelse(ticks==50,3,1))
    lab(min(xx)-2.6,y(ticks),ticks,8.6,muted,1)
    lab(left+1.35,y(50),"Matching signs (%)",9.1,srt=90)
    xlabs <- if(fitted) panel$range[match(betas,panel$bin)] else format(betas,trim=TRUE,scientific=FALSE,drop0trailing=TRUE)
    lab(xx,top-23.5,xlabs,if(fitted)8.3 else 9.2,bold=TRUE)
    lab(left,top-23.5,if(fitted) expression("Fit "*abs(hat(beta))) else expression("True "*abs(beta)),9.2,align=0)
    for (i in 1:2) {
      u <- panel[panel$arm==arms[i],]
      stopifnot(nrow(u)==length(betas))
      u <- u[match(betas,u$abs_beta),]
      num <- if(calls) u$n_same_calls else u$n_same_all
      den <- if(calls) u$n_signed_calls else u$n_signed_all
      rate <- if(calls) u$pct_same_calls else u$pct_same_all
      yy <- y(rate)
      # Retain sparse cells and their exact counts, without drawing a trend
      # through a single observation or a handful of calls.
      lines(xx,ifelse(den>=10,yy,NA_real_),col=cols[i],lwd=1.9,lty=i)
      dots <- which(is.finite(rate))
      if(length(dots)) {
        sz <- ifelse(den[dots]<10,.72,1.03)
        points(xx[dots],yy[dots],pch=if(i==1)21 else 17,
               bg="white",col=cols[i],cex=sz,lwd=1.5)
      }
      row <- top-24.8-2.8*i
      lab(left,row,c("Unranked","GTEx")[i],8.7,cols[i],0,TRUE)
      lab(xx,row,ifelse(den==0,"\u2014",paste0(num,"/",den)),8.6,cols[i])
    }
    segments(left,top-25.95,left+49,top-25.95,col=grid)
  }
  lab(2,9,if (fitted) "Bins include the lower endpoint. The four sign combinations are balanced before binning. Each fitted bin can have a different mix." else
      "The horizontal axis shows the absolute effect in expected counts at mean depth. Effect sizes are equally spaced for display.",9,muted,0)
  line <- if(calls)
    "Counts give matching signs among signed calls. A dash indicates no calls. Small, unconnected points have fewer than 10 calls." else
    "Counts give matching signs among all signed credible sets. Small, unconnected points have fewer than 10 observations."
  lab(2,6.2,line,8.8,muted,0)
  lab(2,3.4,if(calls) "Each analysis selects its own calls at slider lfsr below 0.05. The two analyses use identical simulated counts." else
        "Both analyses use the same simulated counts. Agreement concerns the signs of the two posterior means, irrespective of their magnitude.",9,muted,0)
}

if (sys.nframe()==0L) {
  out <- "output/single_snp_partial"
  ans <- list(by_beta=read.csv(file.path(out,"concordance/sign_by_beta.csv")),
              by_fitted_beta=read.csv(file.path(out,"concordance/sign_by_fitted_beta.csv")))
  plot_sign_concordance(ans,out)
}
