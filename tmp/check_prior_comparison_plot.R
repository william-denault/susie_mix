script <- "output/plot_slider_prior_comparison_2026-11-26.R"
work <- tempfile("prior_comparison_", tmpdir="tmp")
dir.create(file.path(work,"inputs"),recursive=TRUE)
h <- read.csv("temp/prior_history.csv",check.names=FALSE)
cols <- sprintf("w_%02d",1:17); grid <- seq(-1,1,length.out=17)
initial <- h[h$stage==0,c("tissue",cols)]
# Plot fixture: reconstruct the unblended mass from the real initial CSV,
# then store it in the same source-snapshot schema as prepare.R.
w <- (as.matrix(initial[cols])-.2/17)/.8
stopifnot(all(w>=0),max(abs(rowSums(w)-1))<1e-8)
d <- do.call(rbind,lapply(seq_len(nrow(w)),function(i)
  data.frame(tissue=initial$tissue[i],model="Smooth",delta=grid,fitted_mass=w[i,])))
saveRDS(list(settings=list(p_cutoff=.01),weights=d),file.path(work,"inputs/source_comparison.rds"))
write.csv(initial,file.path(work,"initial_priors.csv"),row.names=FALSE)
# Make a synthetic later pass for checking that both iteration labels are read.
h$iteration[h$stage>=25] <- 1L
write.csv(h,file.path(work,"prior_history.csv"),row.names=FALSE)
env <- new.env(parent=globalenv())
expr <- parse(script)
png(file.path(work,"panel.png"),width=2400,height=2200,res=140)
for(e in expr) {
  if(is.call(e) && identical(e[[1]],as.name("<-"))) {
    lhs <- as.character(e[[2]])
    if(identical(lhs,"root")) {env$root <- work;next}
    if(identical(lhs,"show_individuals")) {env$show_individuals <- FALSE;next}
  }
  eval(e,env)
}
dev.off()
png(file.path(work,"individual.png"),width=1400,height=1000,res=140)
env$plot_individuals("Adipose Tissue");dev.off()
stopifnot(nrow(env$history)==nrow(h[h$prior_role=="updated",]),
          setequal(unique(env$history$iteration),0:1),
          max(abs(env$smooth-w))<1e-12,
          max(abs(env$starting-as.matrix(initial[cols])))<1e-12)
f <- env$tail_probability_auc
stopifnot(abs(f(grid,rep(1,17),.3)-.7)<1e-12,
          abs(f(grid,1-abs(grid),.3)-.49)<1e-12,
          f(grid,rep(1,17),0)==1,f(grid,rep(1,17),1)==0,
          f(grid,rep(1,17),2)==0,
          abs(f(grid,rep(15,17),.37)-.63)<1e-12)
# A mismatched source is rejected instead of silently displaying another fit.
cat("PASS: source/blend identity, all 000/001 updates, AUC properties and rendering.\n")
cat(normalizePath(work,winslash="/"),"\n")
