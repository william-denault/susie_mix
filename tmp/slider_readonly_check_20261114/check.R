# Reads production files; writes only diagnostic outputs beside this file.
options(slider_experiment.run=FALSE)
.libPaths(c('C:/Users/willi/AppData/Local/R/win-library/4.6',.libPaths()))
root <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/experiments_squarem_minibatch'
source(file.path(root,'02_slider_prior/compare_slider_em_squarem.R'))
out <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/tmp/slider_readonly_check_20261114'
result <- readRDS(file.path(root,'results_triangular_online/20261113_185422/comparison.rds'))
cat('Completed-run settings:',result$config$n_genes,'genes, PVE',result$config$pve,'\n')

# Check the saved outputs without loading or refitting the active 18,000-gene data.
for(f in result$fits) {
  stopifnot(valid_prior(f$prior),max(abs(f$prior-tail(f$weights$probability,17)))<1e-12,
    abs(sum(abs(f$prior-result$true_prior))-f$summary$l1_truth)<1e-10,
    abs(max(abs(f$counts/sum(f$counts)-f$prior))-f$summary$residual)<1e-10)
  if(f$summary$method!='Online EM')
    stopifnot(all(diff(f$history$elbo)>=-result$config$objective_tolerance-1e-8))
}
stopifnot(identical(result$fits$Online_EM_uniform$batches[c('size','rho','genes')],
                    result$fits$Online_EM_near_truth$batches[c('size','rho','genes')]))
cat('PASS: all nine saved probability/count/residual records, deterministic-method safeguards, paired batches.\n')

# A small independent serial calculation of the objective gradient. Starting
# the same RNG/design generates the first 12 genes without loading a large RDS.
cfg <- result$config; cfg$n_genes <- 12L; cfg$workers <- 1L
cfg$inner_tol <- 1e-8; cfg$inner_max_iter <- 3000L
genes <- simulate_slider_genes(cfg)
anchors <- lapply(genes,fit_slider_gene,prior=rep(1/17,17),config=cfg)
evaluate <- make_slider_evaluator(genes,anchors,cfg)
w <- result$initial_priors$near_truth
a <- evaluate(w)
directions <- list(zero_to_neighbours=replace(numeric(17),c(8,9,10),c(.5,-1,.5)),
                   shift_left_to_right=replace(numeric(17),c(7,11),c(-1,1)))
rows <- list()
for(nm in names(directions)) {
  d <- directions[[nm]]
  predicted <- sum(a$counts*d/w)
  for(h in c(1e-3,3e-4,1e-4)) {
    plus <- evaluate(w+h*d); minus <- evaluate(w-h*d)
    finite_difference <- (plus$objective-minus$objective)/(2*h)
    rows[[length(rows)+1]] <- data.frame(direction=nm,h=h,posterior_count_derivative=predicted,
      finite_difference=finite_difference,absolute_error=abs(finite_difference-predicted))
  }
}
gradient <- do.call(rbind,rows); print(gradient)
write.csv(gradient,file.path(out,'gradient_check.csv'),row.names=FALSE)
stopifnot(all(subset(gradient,h==1e-4)$absolute_error < .02))

# The categorical M-step maximizes sum_k C_k log(w_k) at C/sum(C).
Q <- function(p) sum(a$counts[a$counts>0]*log(p[a$counts>0]))
cat('Frozen-posterior Q improvement:',Q(a$next_prior)-Q(w),'\n')
stopifnot(Q(a$next_prior)>=Q(w)-1e-10)

# Verify the package actually loaded by this audit uses its checked convergence
# rule; inspect posterior weights/counts in installed code rather than assume
# the separate source checkout matches the installed package.
for(nm in c('check_convergence.default','.slide_prior_warm_start',
            'post_loglik_prior_hook.slide_individual','cleanup_model.slide_individual')) {
  writeLines(deparse(getFromNamespace(nm,'susieRSlidePrior')),
             file.path(out,paste0(gsub('[^A-Za-z0-9_]','_',nm),'.txt')))
}
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
cat('PASS: count derivative matches reoptimized ELBO; categorical M-step increases Q.\n')
