options(slider_experiment.run=FALSE)
.libPaths(c('C:/Users/willi/AppData/Local/R/win-library/4.6',.libPaths()))
base <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/experiments_squarem_minibatch'
out <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/tmp/slider_implementation_audit'
source(file.path(out,'experiment_source.R'))
set.seed(1901)
# Exact finite mixture with fixed components, independently optimized by mixsqp.
n <- 300L; truth <- make_true_prior(); sigma <- .12
y <- sample(DELTA_GRID,n,TRUE,truth)+rnorm(n,sd=sigma)
logL <- outer(y,DELTA_GRID,function(a,b) dnorm(a,b,sigma,log=TRUE))
peak <- apply(logL,1,max); L <- exp(logL-peak)
ev <- function(w,indices=seq_len(n)) {
  mat <- L[indices,,drop=FALSE]; density <- drop(mat%*%w)
  counts <- colSums(sweep(mat,1,density,'/')*rep(w,each=length(indices)))
  nextw <- counts/sum(counts)
  list(prior=w,next_prior=nextw,counts=counts,objective=sum(log(density)+peak[indices]),
    residual=max(abs(nextw-w)),inner_iterations=0,n_genes=length(indices))
}
reference <- mixsqp::mixsqp(L,control=list(verbose=FALSE))$x
ref_obj <- ev(reference)$objective
cfg <- SETTINGS; cfg$n_genes <- n; cfg$workers <- 1L; cfg$max_evaluations <- 3000L
cfg$prior_tol <- 1e-8; cfg$objective_tolerance <- 1e-10
fits <- lapply(c('EM','SQUAREM'),function(method)
  learn_slider_prior(method,ev,rep(1/17,17),truth,cfg))
result <- do.call(rbind,lapply(fits,function(f) data.frame(f$summary,
  objective_gap_to_mixsqp=ref_obj-tail(f$history$elbo,1))))
print(result)
stopifnot(max(abs(result$objective_gap_to_mixsqp))<1e-4)

# With one full batch and rho=1, online count averaging is exactly one EM step.
cfg$max_evaluations <- 5L; cfg$online_batch_size <- n; cfg$online_rho0 <- 1
cfg$online_monitor_every <- 1
on <- learn_online_slider_prior(ev,rep(1/17,17),truth,cfg)
first <- on$weights$probability[on$weights$iteration==1]
stopifnot(length(first)==17,max(abs(first-ev(rep(1/17,17))$next_prior))<1e-12)
write.csv(result,file.path(out,'algorithm_checks.csv'),row.names=FALSE)
cat('PASS: EM/SQUAREM match independent mixture optimizer; online rho=1 matches EM.\n')
