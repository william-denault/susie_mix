# Plot saved pilot outputs only; no fitting or EM updates.
root <- "results_slide_prior_informed_em"
em <- read.csv(file.path(root,"simulation_pilot/weights.csv"))
sq <- read.csv(file.path(root,"simulation_squarem/weights.csv"))
em <- em[em$start=="spike52",]
sq <- sq[sq$start=="spike52",]
scenarios <- c("smooth","dominant15","recessive10","dominant15_recessive10")
titles <- c("Smooth tails","15% dominant spike","10% recessive spike","15% dominant + 10% recessive")
snapshots <- c(0L,1L,3L,10L)
snapshot_colors <- c("#8C939B","#79AFC7","#3976AD","#075C51")
get_prior <- function(d,s,i) {
  x<-d[d$scenario==s & d$iteration==i,]
  x<-x[order(x$slider_value),]
  stopifnot(nrow(x)==17,abs(sum(x$probability)-1)<1e-10)
  x
}
panel <- function(d,s,title) {
  initial<-get_prior(d,s,0)
  stopifnot(abs(initial$probability[initial$slider_value==0]-.52)<1e-10,
    all(abs(initial$probability[initial$slider_value!=0]-.03)<1e-10))
  plot(initial$slider_value,initial$truth,type="n",ylim=c(0,.7),xaxt="n",yaxt="n",
    xlab="Slider delta",ylab="Prior probability",main=title)
  axis(1,at=c(-1,-.5,0,.5,1));axis(2,at=seq(0,.7,.1),labels=paste0(seq(0,70,10),"%"),las=1)
  abline(h=seq(0,.7,.1),col="#E9EDF0",lwd=.8)
  for(k in seq_along(snapshots)) {
    x<-get_prior(d,s,snapshots[k])
    lines(x$slider_value,x$probability,type="b",pch=if(k==1)1 else 16,cex=.6,
      col=snapshot_colors[k],lty=if(k==1)3 else 1,lwd=if(k==4)2.2 else 1.4)
  }
  lines(initial$slider_value,initial$truth,col="#16191C",lwd=2.1,lty=2)
}
figure_legend <- function() {
  par(fig=c(0,1,0,1),new=TRUE,mar=rep(0,4),oma=rep(0,4))
  plot.new()
  legend("top",inset=.09,horiz=TRUE,
    legend=c("True prior","Start: 52% / 3%","Scan 1","Scan 3","Scan 10"),
    col=c("#16191C",snapshot_colors),lty=c(2,3,1,1,1),lwd=c(2,1.4,1.4,1.4,2.2),
    pch=c(NA,1,16,16,16),bty="n",cex=.9)
}
png(file.path(root,"spike52_prior_evolution.png"),width=2100,height=1550,res=165)
par(mfrow=c(2,2),mar=c(4.2,4.4,2.5,1),oma=c(2,0,7,0),family="sans",las=1)
for(j in seq_along(scenarios))panel(em,scenarios[j],titles[j])
mtext("How the 52% / 3% start evolves: online EM",outer=TRUE,line=4.7,font=2,cex=1.45)
mtext("100 genes | 500 individuals | PVE 40% | rho = 0.8 | 10 genes per simulation minibatch",outer=TRUE,line=3.3,cex=.9)
mtext("Each scan visits all 100 genes. Delta -1 = recessive; 0 = additive; +1 = dominant.",outer=TRUE,side=1,line=.5,cex=.85)
figure_legend();dev.off()

png(file.path(root,"spike52_squarem_prior_evolution.png"),width=2100,height=1550,res=165)
par(mfrow=c(2,2),mar=c(4.2,4.4,2.5,1),oma=c(2,0,7,0),family="sans",las=1)
for(s in c("dominant15","recessive10")) {
  name<-titles[match(s,scenarios)]
  panel(em,s,paste(name,"- online EM"))
  panel(sq,s,paste(name,"- minibatch SQUAREM"))
}
mtext("Same 52% / 3% start: online EM and minibatch SQUAREM",outer=TRUE,line=4.7,font=2,cex=1.35)
mtext("Same data and batches | rho = 0.8 | Truth shown in black dashes",outer=TRUE,line=3.3,cex=.9)
mtext("10 scans: EM 2,100 gene fits; SQUAREM 6,100, including monitoring (shared anchors excluded).",outer=TRUE,side=1,line=.5,cex=.85)
figure_legend();dev.off()

png(file.path(root,"spike52_iteration_trajectories.png"),width=2200,height=1950,res=170)
par(mfrow=c(4,3),mar=c(3.4,4.1,2.9,1),oma=c(2.5,0,6,0),family="sans",las=1,mgp=c(2.1,.6,0))
for(j in seq_along(scenarios))for(delta in c(0,1,-1)) {
  s<-scenarios[j]
  a<-em[em$scenario==s & em$slider_value==delta,];a<-a[order(a$iteration),]
  b<-sq[sq$scenario==s & sq$slider_value==delta,];b<-b[order(b$iteration),]
  yl<-if(delta==0)c(0,.7)else if(delta==1)c(0,.20)else c(0,.30)
  label<-if(delta==0)"Additive (delta = 0)"else if(delta==1)"Dominant (delta = +1)"else"Recessive (delta = -1)"
  plot(a$iteration,a$probability,type="n",xlim=c(0,10),ylim=yl,xaxt="n",yaxt="n",
    xlab="Full scan",ylab="",main=paste(titles[j],label,sep="\n"),cex.main=.92)
  mtext("Probability",side=2,line=2.7,las=0,cex=.65)
  ticks<-pretty(yl,n=4)
  axis(1,at=c(0,2,4,6,8,10));axis(2,at=ticks,labels=paste0(round(100*ticks),"%"))
  abline(h=ticks,col="#EBEEF1",lwd=.8)
  abline(h=a$truth[1],col="#16191C",lty=2,lwd=1.8)
  lines(a$iteration,a$probability,type="b",col="#087E8B",lwd=2,pch=16,cex=.7)
  if(nrow(b))lines(b$iteration,b$probability,type="b",col="#BC582D",lwd=2,pch=17,cex=.7)
}
mtext("Every scan from the 52% / 3% start",outer=TRUE,line=4,font=2,cex=1.4)
mtext("Population additive mass is 50% in all four scenarios | 100 genes | PVE 40% | rho = 0.8",outer=TRUE,line=2.7,cex=.9)
mtext("SQUAREM was assessed only in the dominant-only and recessive-only scenarios. One simulated data set per scenario.",
  outer=TRUE,side=1,line=1,cex=.82)
par(fig=c(0,1,0,1),new=TRUE,mar=rep(0,4),oma=rep(0,4));plot.new()
legend("top",inset=.048,horiz=TRUE,legend=c("True prior","Online EM","Minibatch SQUAREM"),
  col=c("#16191C","#087E8B","#BC582D"),lty=c(2,1,1),lwd=2,pch=c(NA,16,17),bty="n",cex=.95)
dev.off()
cat("Saved three figures from the existing pilot data; no fits rerun.\n")
