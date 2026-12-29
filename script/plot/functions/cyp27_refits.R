# Base R. The page uses a 1000 x 765 canvas with the origin at top left.
draw_cyp27 <- function(focal, tissues, prior = "npmle") {
  stopifnot(prior %in% c("npmle", "unimodal"))
  f <- focal[focal$prior == prior, ]
  t <- tissues[tissues$prior == prior, ]
  sw <- t[t$full_p_role == "lead" & t$fixed_p_role != "lead", ]
  sw <- sw[match(c("Thyroid","Skin","Small Intestine","Stomach","Vagina"),sw$tissue), ]
  stopifnot(nrow(t)==27, nrow(sw)==5, !anyNA(sw$fixed_q_lead_pip),
            sum(t$full_p_role=="lead")==20, all(t$full_cs==t$fixed_cs))
  ink <- "#142E45"
  slate <- "#455E73"
  teal <- "#00746E"
  purple <- "#783F89"
  rule <- "#D7E2E8"
  old <- par(mar=rep(0,4), family="sans", xaxs="i", yaxs="i", fg=ink, lend=1)
  on.exit(par(old))
  plot.new()
  plot.window(c(0,1000),c(765,0))
  txt <- function(x,y,s,sz=1,col=ink,bold=FALSE,adj=0)
    text(x,y,s,adj=c(adj,.5),font=if(bold) 2 else 1,cex=sz,col=col)
  line <- function(y,x=28,z=972) segments(x,y,z,y,col=rule,lwd=.9)
  shade <- function(y,ht=14,col="#F2F6F8") rect(28,y-ht,972,y+ht,border=NA,col=col)
  prob <- function(x) ifelse(x>.9995,">0.999",sprintf("%.3f",x))
  txt(28,24,"GTEx v8    /    CYP4F11    /    CHROMOSOME 19",.88,teal,TRUE)
  txt(972,24,if(prior=="npmle") "Slider NPMLE" else "Slider unimodal",.93,teal,TRUE,1)
  txt(28,59,"Forcing rs12985091 to be additive broadens both secondary sets",1.72,ink,TRUE)
  txt(28,89,"rs60938236 still leads in both tissues. The adrenal set also survives an all-additive Slider fit.",1.04,slate)
  line(110)
  txt(28,136,"A",1.27,ink,TRUE)
  txt(56,136,"Secondary SNP inclusion probability and credible set size",1.22,ink,TRUE)
  model <- c("full","primary_fixed","primary_ld_fixed","all_fixed","primary_only","susie_1_0")
  labs <- c("Full Slider","Only primary fixed","Primary + LD proxies fixed",
            "All SNPs fixed","Only primary flexible","Standalone SuSiE 1.0")
  ys <- c(222,254,286,318,350,391)
  shade(ys[2],15,"#E8F4F2")
  shade(ys[5],15)
  line(371)
  txt(36,192,"Fit",.93,slate,TRUE)
  txt(36,ys,labs,1,ink)
  for (i in 1:2) {
    tissue <- c("Thyroid","Adrenal Gland")[i]
    d <- f[f$tissue == tissue, ]
    d <- d[match(model,d$model), ]
    stopifnot(identical(model,d$model), all(d$n==c(390,141)[i]))
    x <- c(266,635)[i]
    w <- 156
    txt(x,166,paste0(tissue, "   (n = ",d$n[1],")"),1.06,teal,TRUE)
    grid <- c(0,.5,1)
    txt(x+grid*w,192,c("0","0.5","1"),.86,slate,FALSE,.5)
    txt(x+c(207,268,319),192,c("PIP","Size","Total"),.89,slate,TRUE,.5)
    segments(x+w*grid,206,x+w*grid,361,col=rule,lwd=.8)
    for (j in seq_along(ys)) {
      y <- ys[j]
      co <- if(is.na(d$s_size[j])) slate else purple
      line(y,x,x+w)
      end <- x+w*d$s_pip[j]
      segments(x,y,end,y,col=co,lwd=2.1)
      points(end,y,pch=21,bg=if(is.na(d$s_size[j])) "white" else co,
             col=co,cex=1.19,lwd=1.4)
      txt(x+207,y,prob(d$s_pip[j]),.99,co,TRUE,.5)
      txt(x+268,y,ifelse(is.na(d$s_size[j]),"\u2014",d$s_size[j]),1,co,TRUE,.5)
      txt(x+319,y,d$cs[j],1,ink,FALSE,.5)
    }
  }
  segments(604,157,604,406,col=rule)
  txt(28,425,"Fixed means additive. The LD masks include the primary and its proxies at r\u00b2 \u2265 0.80 (12 SNPs in thyroid, 16 in adrenal).",.90,slate)
  txt(28,446,"Size counts SNPs in the rs60938236 set. An open point and dash indicate no such set. Total counts all retained credible sets.",.90,slate)
  line(465)
  txt(28,490,"B",1.27,ink,TRUE)
  txt(56,490,"rs3810427 replaces rs12985091 as lead in 5 of 20 tissues",1.22,ink,TRUE)
  txt(36,521,"Tissue",.93,slate,TRUE)
  txt(240,521,"n",.93,slate,TRUE,.5)
  txt(443,521,"rs12985091 PIP",.93,slate,TRUE,.5)
  txt(752,521,"rs3810427 PIP",.93,slate,TRUE,.5)
  txt(920,521,"CSs",.93,slate,TRUE,.5)
  txt(358,540,"Fixed",.84,slate,FALSE,1)
  txt(c(380,506),540,c("0","1"),.84,slate,FALSE,.5)
  txt(528,540,"Full",.84,slate,FALSE,0)
  txt(752,540,"Primary fixed",.84,slate,FALSE,.5)
  txt(920,540,"Both fits",.84,slate,FALSE,.5)
  for (j in seq_len(nrow(sw))) {
    a <- sw[j, ]
    y <- 564+(j-1)*26
    if(j %% 2) shade(y,12.8)
    txt(36,y,a$tissue,.98)
    txt(240,y,a$n,.96,ink,FALSE,.5)
    txt(358,y,prob(a$fixed_p_pip),.97,ink,FALSE,1)
    txt(528,y,prob(a$full_p_pip),.97,ink,FALSE,0)
    pos <- function(x) 380+126*x
    line(y,380,506)
    segments(pos(a$fixed_p_pip),y,pos(a$full_p_pip),y,col=teal,lwd=1.7)
    points(pos(a$full_p_pip),y,pch=21,bg=teal,col=teal,cex=1.08)
    points(pos(a$fixed_p_pip),y,pch=21,bg="white",col=teal,cex=1.08,lwd=1.4)
    txt(752,y,prob(a$fixed_q_lead_pip),.98,teal,TRUE,.5)
    txt(920,y,a$full_cs,.98,ink,FALSE,.5)
  }
  line(693)
  txt(28,714,"Fixing only rs12985091 preserves CS counts in all 27 groups. We retained nominal 95% sets with minimum |r| > 0.50.",.89,slate)
  txt(28,736,"Thyroid and adrenal gland share 121 donors. Both full fits and all adrenal Slider fits reached the 100-iteration limit.",.89,slate)
}
