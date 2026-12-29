#!/usr/bin/env Rscript
# Figure S40. One lead per NPMLE CS, all tissues, no filtering on lead PIP.
# From susie_mix: Rscript --vanilla script/figure_manuscript/08_s40_npmle.R
# Optional arguments: the exported RDS and a figure output directory.
s40_four <- c("Ovary","Prostate","Uterus","Vagina")
s40_dir <- "output/figure_manuscript/s40_npmle"
s40_file <- "slider_lead_effects_npmle.rds"
s40_default <- function() {
  choices <- c(file.path(s40_dir,s40_file),s40_file,path.expand(file.path("~",s40_file)))
  found <- choices[file.exists(choices)]
  if (length(found)) found[1] else choices[1]
}

s40_data <- function(file=s40_default()) {
  if (!file.exists(file)) stop("Missing ",file,". Run export_s40_npmle.R on RCC first.")
  z <- readRDS(file)
  d <- as.data.frame(z$data)
  id <- c("gene","tissue","cs_number")
  fields <- c(id,"lead_snp","component","lead_delta_forced","lead_delta_mean","lead_lfsr","beta")
  stopifnot(all(fields %in% names(d)),nrow(d)==31895L,
            !anyNA(d[id]),!anyDuplicated(d[id]),is.logical(d$lead_delta_forced),
            !anyNA(d$lead_delta_forced))
  forced <- sum(d$lead_delta_forced)
  d <- d[!d$lead_delta_forced,fields,drop=FALSE]
  stopifnot(all(is.finite(d$beta)),all(is.finite(d$lead_delta_mean)),
            all(abs(d$lead_delta_mean)<=1+1e-8),all(is.finite(d$lead_lfsr)),
            all(d$lead_lfsr>=0 & d$lead_lfsr<=1),length(unique(d$tissue))==27L)
  d$delta <- d$lead_delta_mean
  d$called <- d$lead_lfsr < .05
  d$four <- d$tissue %in% s40_four
  d$signed <- d$beta!=0 & d$delta!=0
  d$same <- d$signed & sign(d$beta)==sign(d$delta)
  stopifnot(sum(d$called)==1727L,sum(d$called & d$four)==154L,
            sum(d$called & d$four & d$delta<0)==124L,all(d$signed[d$called]))

  # Cross-check the identities and values of every call, including repeated
  # SNPs that lead different components. Fail on an incorrect prior or subset.
  ref <- file.path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/plot",
                   "slider_lead_lfsr_lt_0.05","selected_cs.csv")
  if (file.exists(ref)) {
    a <- read.csv(ref,stringsAsFactors=FALSE)
    b <- d[d$called,]
    key <- function(x) paste(x$gene,x$tissue,x$cs_number,sep="\r")
    i <- match(key(b),key(a))
    stopifnot(nrow(a)==nrow(b),!anyDuplicated(key(a)),!anyNA(i),all(a$method=="npmle"),
              all(a$lead_snp[i]==b$lead_snp),all(a$component[i]==b$component),
              all(abs(a$lead_delta_mean[i]-b$delta)<1e-8),
              all(abs(a$lead_lfsr[i]-b$lead_lfsr)<1e-8))
  }
  list(leads=d,forced=forced,signature=z$signature)
}

s40_counts <- function(d) {
  count <- function(x,label) {
    z <- x[x$called,]
    data.frame(group=label,leads=nrow(x),signed=sum(x$signed),same=sum(x$same),
        calls=nrow(z),same_calls=sum(z$same),opposite_calls=sum(!z$same),
        beta_pos_delta_pos=sum(z$beta>0 & z$delta>0),
        beta_pos_delta_neg=sum(z$beta>0 & z$delta<0),
        beta_neg_delta_pos=sum(z$beta<0 & z$delta>0),
        beta_neg_delta_neg=sum(z$beta<0 & z$delta<0))
  }
  labs <- c(sort(setdiff(unique(as.character(d$tissue)),s40_four)),s40_four)
  tissue <- do.call(rbind,lapply(labs,function(t) count(d[d$tissue==t,],t)))
  pooled <- rbind(count(d,"All 27"),count(d[d$four,],"Four tissues"),
                  count(d[!d$four,],"Other 23"),
                  count(d[!d$four & d$tissue!="Testis",],"Other 22 without testis"))
  stopifnot(all(colSums(tissue[-1])==unlist(pooled[1,-1])),
            all(tissue$calls==tissue$same_calls+tissue$opposite_calls),
            all(tissue$calls==rowSums(tissue[grep("^beta_",names(tissue))])),
            all(tissue$signed>0))
  list(tissue=tissue,pooled=pooled)
}

# Positions in tenths of an inch. Colour marks the SNP-level decision.
# Draw calls after the background, with triangles on top in each layer.
s40_draw <- function(d,tissue) {
  ink <- "#132C3D"
  grey <- "#516B7B"
  grid <- "#D6E2E8"
  blue <- "#18698E"
  rust <- "#C74D16"
  par(mar=rep(0,4),family="sans",fg=ink,xaxs="i",yaxs="i",xpd=NA)
  plot.new()
  plot.window(c(0,72),c(0,83))
  txt <- function(x,y,lab,size=8,col=ink,bold=FALSE,align=.5,...) {
    text(x,y,lab,cex=size/10,col=col,font=if(bold) 2 else 1,adj=c(align,.5),...)
  }
  head <- function(y,tag,title) {
    txt(.3,y,tag,11,bold=TRUE,align=0)
    txt(2.9,y,title,9.8,bold=TRUE,align=0)
  }
  key <- function(x,y,lab,col,pch,size=.85) {
    points(x,y,pch=pch,col=col,cex=size,lwd=1)
    txt(x+1.25,y,lab,8,align=0)
  }
  head(81.8,"a","Allelic effect and slider at the lead SNP")
  txt(71.5,81.8,paste0("NPMLE     ",format(nrow(d),big.mark=",")," leads"),8.2,grey,align=1)
  key(1.1,78.7,expression(delta~"lfsr" < 0.05),rust,15)
  key(13.5,78.7,expression(delta~"lfsr" >= 0.05),blue,15)
  key(28.0,78.7,"Ovary, prostate, uterus, vagina",ink,17,.97)
  key(57.1,78.7,"Other tissues",ink,16)
  ymax <- ceiling(max(abs(d$beta))*2)/2
  X <- function(z) 38.2 + 31.4*z
  Y <- function(z) 64.1 + 11.5*z/ymax
  dx <- seq(-1,1,.5)
  by <- pretty(c(-ymax,ymax),n=6)
  by <- by[abs(by)<=ymax]
  segments(X(0),Y(-ymax)-.65,X(0),Y(ymax)+.65,col=grey,lty=2,lwd=.8)
  segments(5.8,Y(0),70.6,Y(0),col=grey,lwd=.8)
  for (call in c(FALSE,TRUE)) for (tri in c(FALSE,TRUE)) {
    a <- d[d$called==call & d$four==tri,]
    fill <- adjustcolor(if(call) rust else blue,
                        alpha.f=if(call) if(tri) .95 else .72 else if(tri) .46 else .18)
    points(X(a$delta),Y(a$beta),pch=if(tri) 24 else 21,bg=fill,
           col=if(tri && call) "#812F09" else NA,lwd=.35,
           cex=if(tri) if(call) .76 else .54 else if(call) .62 else .43)
  }
  lines(c(5.8,5.8,70.6),c(Y(ymax)+.65,51.95,51.95),lwd=.9)
  segments(X(dx),51.95,X(dx),51.52)
  segments(5.38,Y(by),5.8,Y(by))
  txt(X(dx),50.35,dx,8,grey)
  txt(4.85,Y(by),by,8,grey,align=1)
  txt(38.2,48.25,expression("Posterior mean "*delta),8.7)
  txt(.97,64.1,expression("Estimated effect "*hat(beta)),8.7,srt=90)

  head(44.3,"b","Sign agreement by tissue")
  key(1.1,41.4,"All signed leads",grey,1)
  key(22.8,41.4,expression("Leads with "*delta~"lfsr" < 0.05),rust,16)
  txt(71.5,41.4,"Same / calls",7.8,bold=TRUE,align=1)
  v <- tissue
  four <- v$group %in% s40_four
  y <- 38.75-(seq_len(nrow(v))-1)*1.27-.75*four
  X <- function(p) 15.45+.446*p
  ticks <- seq(0,100,25)
  segments(X(ticks),4.38,X(ticks),39.45,col=grid)
  sep <- mean(c(min(y[!four]),max(y[four])))
  segments(.3,sep,71.5,sep,col=grey,lwd=.75)
  for (i in seq_len(nrow(v))) {
    txt(.3,y[i],v$group[i],7.8,ink,bold=four[i],align=0)
    txt(71.5,y[i],paste0(v$same_calls[i],"/",v$calls[i]),7.7,align=1)
  }
  a <- X(100*v$same/v$signed)
  b <- X(100*v$same_calls/v$calls)
  segments(a,y,b,y,col="#9BB1BC",lwd=1)
  points(a,y,col=grey,pch=1,cex=.81)
  points(b,y,col=rust,pch=ifelse(four,17,16),cex=ifelse(four,.96,.8))
  txt(X(ticks),3.05,ticks,7.9,grey)
  txt(X(50),1.06,expression("Matching signs of "*beta*" and "*delta*" (%)"),8.5)
}

build_s40_npmle <- function(file=s40_default(),out=s40_dir) {
  x <- s40_data(file)
  z <- s40_counts(x$leads)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  pdf_file <- file.path(out,"lead_direction.pdf")
  if (capabilities("cairo")) cairo_pdf(pdf_file,width=7.2,height=8.3,pointsize=10)
  else pdf(pdf_file,width=7.2,height=8.3,pointsize=10,useDingbats=FALSE)
  tryCatch(s40_draw(x$leads,z$tissue),finally=dev.off())
  write.csv(rbind(z$pooled,z$tissue),file.path(out,"sign_counts.csv"),row.names=FALSE)
  writeLines(c("Prior: NPMLE",paste("Summary MD5:",x$signature),
               paste("Export MD5:",unname(tools::md5sum(file))),
               paste("Fixed-zero leads excluded:",x$forced),
               paste("Unforced leads plotted:",nrow(x$leads)),
               paste("Signed leads for panel b:",sum(x$leads$signed)),
               "Threshold: SNP-level delta lfsr < 0.05",R.version.string),
             file.path(out,"figure_source.txt"))
  # Text for the manuscript. All counts refer to estimable NPMLE leads.
  p <- z$pooled
  count <- function(n) format(n,big.mark=",",trim=TRUE)
  fraction <- function(i) sprintf("%s of %s (%.1f%%)",count(p$same_calls[i]),
      count(p$calls[i]),100*p$same_calls[i]/p$calls[i])
  writeLines(c(
    paste0("We excluded ",count(x$forced)," of 31,895 CS leads for which the model fixed the slider at zero."),
    paste0("Across the 27 tissues, the estimated signs agreed at ",count(p$same[1])," of ",
      count(p$signed[1])," leads with nonzero estimates of both parameters."),
    paste0("Among leads with SNP-level slider lfsr below 0.05, the signs agreed in ",
      fraction(1)," overall, ",fraction(2)," in ovary, prostate, uterus and vagina, and ",
      fraction(3)," in the other 23 tissues."),
    paste0("After also excluding testis, signs agreed in ",fraction(4),"."),
    paste0("Among the ",p$opposite_calls[1]," calls with opposite signs, ",
      p$opposite_calls[2]," were from the four tissues highlighted in panel a.")
  ),file.path(out,"manuscript_counts.txt"))
  print(z$pooled,row.names=FALSE)
  message("Figure S40 saved in ",pdf_file)
  invisible(z)
}
if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args)<=2L)
  do.call(build_s40_npmle,as.list(args))
}
