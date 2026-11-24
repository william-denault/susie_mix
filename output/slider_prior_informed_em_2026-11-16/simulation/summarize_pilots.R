options(informed_em.run=FALSE)
source("script/informed_em/run_simulation.R")
root <- dirname(CONFIG$output_dir)
em <- readRDS(file.path(root,"simulation_pilot/comparison.rds"))
sq <- readRDS(file.path(root,"simulation_squarem/comparison.rds"))
plot_pilot(sq,file.path(root,"simulation_squarem/prior_comparison.png"))
plot_trajectories(sq,file.path(root,"simulation_squarem/trajectories.png"))
eq <- function(a,b)stopifnot(isTRUE(all.equal(a,b,tolerance=1e-9,check.attributes=FALSE)))
for(s in names(sq$truths))for(start in names(sq$starts)) {
  eq(sq$empirical[[s]],em$empirical[[s]])
  columns<-c("iteration","batch","rho","n_genes","genes")
  eq(sq$fits[[s]][[start]]$batches[columns],em$fits[[s]][[start]]$batches[columns])
}
for(s in names(em$truths)) {
  genes<-readRDS(file.path(root,"simulation_pilot/data",s,"simulated_genes.rds"))
  stopifnot(length(genes)==100L)
  for(g in genes)stopifnot(abs(g$diagnostics$genetic_variance-.4)<1e-10,length(g$causal$delta)==4)
}
for(ans in list(em,sq))for(s in names(ans$fits))for(start in names(ans$starts)) {
  fit<-ans$fits[[s]][[start]]
  stopifnot(all(fit$batches$rho==.8),all(is.finite(fit$weights$probability)),
    all(fit$weights$probability>=0),nrow(fit$history)==11L)
  for(i in 0:10)eq(sum(fit$weights$probability[fit$weights$iteration==i]),1)
  for(i in 0:10) {
    d<-file.path(ans$config$output_dir,sprintf("iteration_%03d",i),s,start)
    stopifnot(file.exists(file.path(d,"COMPLETE")))
    checkpoint<-readRDS(file.path(d,"checkpoint.rds"))
    eq(checkpoint$prior,checkpoint$statistics/sum(checkpoint$statistics))
    eq(checkpoint$prior,fit$weights$probability[fit$weights$iteration==i])
  }
  eq(fit$weights$probability[fit$weights$iteration==0],ans$starts[[start]])
}
rows <- budget_rows <- list()
for(method in c("Online EM","Minibatch SQUAREM")) {
  ans<-if(method=="Online EM")em else sq
  for(s in names(ans$fits))for(start in names(ans$starts)) {
    fit<-ans$fits[[s]][[start]];h<-fit$history
    h$total_gene_fits<-h$training_gene_fits+h$monitoring_gene_fits
    last<-tail(h,1);last$method<-method
    last$mean_l1_last5<-mean(tail(h$l1_truth,5))
    last$mean_l1_first5<-mean(h$l1_truth[h$iteration %in% 1:5])
    last$mean_additive_last5<-mean(tail(h$p_zero,5))
    last$mean_dominant_last5<-mean(tail(h$p_dominant,5))
    last$mean_recessive_last5<-mean(tail(h$p_recessive,5))
    last$true_zero<-ans$truths[[s]][9];last$true_dominant<-ans$truths[[s]][17];last$true_recessive<-ans$truths[[s]][1]
    last$empirical_zero<-ans$empirical[[s]][9];last$empirical_dominant<-ans$empirical[[s]][17];last$empirical_recessive<-ans$empirical[[s]][1]
    rows[[length(rows)+1L]]<-last
    budget<-tail(h[h$total_gene_fits<=2100,],1);budget$method<-method;budget$budget_cap<-2100L
    budget_rows[[length(budget_rows)+1L]]<-budget
  }
}
bind<-function(x) {
  names_all<-unique(unlist(lapply(x,names)))
  do.call(rbind,lapply(x,function(r){for(n in setdiff(names_all,names(r)))r[[n]]<-NA;r[,names_all]}))
}
summary<-bind(rows);budget<-bind(budget_rows)
write_csv(summary,file.path(root,"pilot_comparison_summary.csv"))
write_csv(budget,file.path(root,"pilot_comparison_budget_2100.csv"))
write_csv(data.frame(slider_value=DELTA_GRID,probability=spiked_start(.52)),file.path(root,"starting_prior.csv"))
colors<-c("#087E8B","#C0662F","#6B4C9A","#BC4B74")
labels<-c("EM / 52% start","EM / 85% start","SQUAREM / 52% start","SQUAREM / 85% start")
png(file.path(root,"method_comparison.png"),width=2200,height=1350,res=180)
par(mfrow=c(2,3),mar=c(4,4,3,1),oma=c(1,0,2,0))
for(s in names(sq$truths)) {
  fits<-c(em$fits[[s]],sq$fits[[s]])
  matplot(DELTA_GRID,do.call(cbind,lapply(fits,`[[`,"prior")),type="b",col=colors,
    lty=c(1,1,2,2),pch=c(16,17,16,17),ylim=c(0,.65),xlab="Slider",ylab="Final mass",main=paste(s,"- final priors"))
  lines(DELTA_GRID,em$truths[[s]],lwd=2,col="black")
  legend("topleft",c(labels,"Truth"),col=c(colors,"black"),lty=c(1,1,2,2,1),cex=.66,bty="n")
  for(metric in c("l1_truth","p_zero")) {
    costs<-lapply(fits,function(f)(f$history$training_gene_fits+f$history$monitoring_gene_fits)/100)
    values<-lapply(fits,function(f)f$history[[metric]])
    plot(NA,xlim=range(unlist(costs)),ylim=range(c(if(metric=="p_zero").5 else 0,unlist(values))),
      xlab="Gene fits / 100 (including monitoring)",ylab=if(metric=="p_zero")"Additive mass"else"L1 distance to truth",
      main=paste(s,if(metric=="p_zero")"- additive"else"- recovery"))
    for(i in 1:4)lines(costs[[i]],values[[i]],col=colors[i],lty=if(i<=2)1 else 2,pch=if(i%%2)16 else 17,type="b",cex=.65)
    if(metric=="p_zero")abline(h=.5,lty=3)
    abline(v=21,lty=3,col="#888888")
  }
}
mtext("100-gene pilots, PVE 0.40: ordinary online EM vs minibatch SQUAREM",outer=TRUE,font=2,cex=1.1)
dev.off()
print(summary[,c("method","scenario","start","p_zero","p_dominant","p_recessive","l1_truth","mean_l1_last5","total_gene_fits")],row.names=FALSE,digits=4)
cat("\nAt most 2,100 fitted genes, including full-data monitoring:\n")
print(budget[,c("method","scenario","start","iteration","total_gene_fits","l1_truth")],row.names=FALSE,digits=4)
cat("PASS: paired data/batches, requested PVE, normalized priors, first-ten-scan rho and complete checkpoints.\n")
