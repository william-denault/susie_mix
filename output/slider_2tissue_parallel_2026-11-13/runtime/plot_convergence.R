# Run these lines in RStudio after setting the project path.
project <- "/project2/mstephens/wdenault/susie_mix_2tissue"
history <- read.csv(file.path(project,"prior_history.csv"))
evaluations <- read.csv(file.path(project,"evaluation_history.csv"))
par(mfrow=c(2,2))
for (arm in unique(history$arm)) {
  h <- history[history$arm==arm,]
  plot(range(h$slider),range(h$weight),type="n",main=arm,
       xlab="Slider",ylab="Prior probability")
  cycles <- sort(unique(h$cycle))
  colours <- hcl.colors(length(cycles),"Viridis")
  for (j in seq_along(cycles)) {
    x <- h[h$cycle==cycles[j],]
    x <- x[order(x$slider),]
    lines(x$slider,x$weight,col=colours[j],lwd=1)
  }
  lines(x$slider,x$weight,col="black",lwd=3)
}
par(mfrow=c(2,2))
for (arm in unique(evaluations$arm)) {
  e <- evaluations[evaluations$arm==arm,]
  plot(seq_len(nrow(e)),pmax(e$max_mapping_change,1e-16),type="b",log="y",
       main=arm,xlab="Map evaluations (mostly batches)",ylab="Max batch EM map change")
}
# Small changes on a particular batch do not establish full-data convergence.
# Use FINAL.json/status.json full_map_residual after the final full refit.
par(mfrow=c(1,1))
