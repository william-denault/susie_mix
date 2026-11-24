# Optional developer checks; run from the experiments folder.
options(slider_experiment.run = FALSE)
source("02_slider_prior/compare_slider_em_squarem.R")
equal <- function(a, b, tolerance = 1e-10)
  stopifnot(isTRUE(all.equal(a, b, tolerance = tolerance, check.attributes = FALSE)))

# True prior: a 0.5 atom at zero plus linear, symmetric off-zero tails.
truth <- make_true_prior()
initials <- make_starting_priors()
equal(sum(truth), 1); equal(truth[DELTA_GRID == 0], .5)
equal(truth, rev(truth)); equal(truth[abs(DELTA_GRID) == 1], c(0, 0))
equal(diff(truth[DELTA_GRID < 0]), rep(1/112, 7L))
for (w in initials) stopifnot(valid_prior(w), all(w > 0))
equal(initials$step[DELTA_GRID == 0], .7)
equal(initials$step[DELTA_GRID != 0 & abs(DELTA_GRID) <= .25], rep(1/30,4L))
equal(initials$step[abs(DELTA_GRID) > .25], rep(1/72,12L))
equal(sum(initials$step[abs(DELTA_GRID) <= .25]), 5/6)
equal(sum(initials$step[DELTA_GRID < -.25]), 1/12)
equal(sum(initials$step[DELTA_GRID > .25]), 1/12)
equal(initials$near_truth, .9 * truth + .1 / 17)
equal(initials$near_truth[DELTA_GRID == 0], .9 * .5 + .1 / 17)
equal(sum(abs(initials$near_truth-truth)), .1 * sum(abs(initials$uniform-truth)))
custom_truth <- make_true_prior(.7)
equal(make_starting_priors(true_prior=custom_truth,near_truth_fraction=.8)$near_truth,
      .8 * custom_truth + .2 / 17)
equal(make_starting_priors(step_probability_at_zero=.6)$step[DELTA_GRID==0],.6)

# Count averaging must retain varying posterior mass rather than average
# normalized probabilities. Here the updated probabilities should be 0.8/0.2.
s <- c(4, rep(0,16)); counts <- c(0, 2, rep(0,15))
updated <- online_count_update(s, counts, batch_n = 2, rho = .5)
equal(updated / sum(updated), c(.8, .2, rep(0,15)))

# A contraction with a known fixed point checks SQUAREM analytically.
cfg <- SETTINGS; cfg$n_genes <- 4L; cfg$max_evaluations <- 8L
cfg$online_batch_size <- 2L; cfg$online_monitor_every <- .5
target <- seq_len(17L) / sum(seq_len(17L))
mock <- function(w, indices = seq_len(cfg$n_genes)) {
  new <- .8 * w + .2 * target
  list(prior = w, next_prior = new, counts = sum(indices) * new,
    objective = -length(indices) * sum((w - target)^2), residual = max(abs(new - w)),
    inner_iterations = length(indices), n_genes = length(indices))
}
sq <- learn_slider_prior("SQUAREM", mock, initials$uniform, target, cfg)
equal(sq$prior, target)
stopifnot(sq$status == "converged", sq$summary$evaluations <= 5L)

# DAAREM uses the actual CRAN solver and a full-data probability residual.
# Account for all actual evaluations, and reuse objective/map calls at a point.
check_daarem_package(cfg)
cfg_da <- cfg; cfg_da$max_evaluations <- 50L
calls <- 0L
counted <- function(w) { calls <<- calls + 1L; mock(w) }
da <- learn_daarem_slider_prior(counted, initials$uniform, target, cfg_da)
stopifnot(da$status == "converged", max(abs(da$prior-target)) < 5e-5,
  calls == da$summary$evaluations, nrow(da$evaluation_log) == calls,
  calls <= cfg_da$max_evaluations)
equal(da$summary$residual, mock(da$prior)$residual)
cfg_da$max_evaluations <- 5L
limited <- learn_daarem_slider_prior(mock, initials$uniform, target, cfg_da)
stopifnot(limited$status == "evaluation_budget", limited$summary$evaluations == 5L,
  tail(limited$history$evaluations,1) == 5L,
  limited$summary$residual >= cfg_da$prior_tol)
equal(tail(limited$history$elbo,1),mock(limited$prior)$objective)
equal(logratio_to_prior(prior_to_logratio(initials$step)),initials$step)
stopifnot(valid_prior(logratio_to_prior(seq(-2000,2000,length.out=16))),
  all(logratio_to_prior(seq(-2000,2000,length.out=16)) > 0))

# Separate exact finite-mixture likelihood: compare DAAREM to mixsqp when
# available. mixsqp is already used by the original slider package.
if (requireNamespace("mixsqp",quietly=TRUE)) {
  set.seed(40)
  observations <- rep(DELTA_GRID,each=8)+rnorm(17*8,sd=.06)
  likelihood <- outer(observations,DELTA_GRID,function(y,d) dnorm(y,d,.06))
  likelihood <- likelihood/apply(likelihood,1,max)
  exact <- function(w) {
    den <- drop(likelihood%*%w)
    cnt <- w*colSums(likelihood/den); nw <- cnt/sum(cnt)
    list(prior=w,next_prior=nw,counts=cnt,objective=sum(log(den)),
      residual=max(abs(nw-w)),inner_iterations=0,n_genes=cfg$n_genes)
  }
  opt <- mixsqp::mixsqp(likelihood,control=list(verbose=FALSE))$x
  cfg_exact <- cfg; cfg_exact$max_evaluations <- 150L; cfg_exact$prior_tol <- 1e-7
  da_exact <- learn_daarem_slider_prior(exact,initials$step,truth,cfg_exact)
  stopifnot(abs(exact(da_exact$prior)$objective-exact(opt)$objective)<1e-5)
}

# Online diagnostics must not modify the count state, and the two starts must
# see identical sampled batches. A first update with rho=1 is an ordinary map.
cfg$online_rho0 <- 1
online <- learn_online_slider_prior(mock, initials$uniform, target, cfg, "uniform")
step <- learn_online_slider_prior(mock, initials$step, target, cfg, "step")
near <- learn_online_slider_prior(mock, initials$near_truth, target, cfg, "near_truth")
equal(online$batches[c("size","rho","genes")], step$batches[c("size","rho","genes")])
equal(online$batches[c("size","rho","genes")], near$batches[c("size","rho","genes")])
equal(online$weights$probability[online$weights$iteration == 1], mock(initials$uniform)$next_prior)
equal(online$history$gene_fits,
      online$history$training_gene_fits + online$history$monitoring_gene_fits)
equal(online$summary$gene_fits, cfg$n_genes * cfg$max_evaluations)
equal(tail(online$history$elbo,1), mock(online$prior)$objective)
equal(tail(online$history$residual,1), mock(online$prior)$residual)
stopifnot(online$status == "evaluation_budget", all(diff(online$batches$rho) < 0))

# Verify monitoring frequency does not feed full-data posterior counts back
# into the stochastic updates. Compare states after the same number of batches.
cfg2 <- cfg; cfg2$online_monitor_every <- 1
less_monitoring <- learn_online_slider_prior(mock, initials$uniform, target, cfg2)
common_steps <- intersect(online$weights$iteration, less_monitoring$weights$iteration)
for (i in common_steps) equal(online$weights$probability[online$weights$iteration == i],
                             less_monitoring$weights$probability[less_monitoring$weights$iteration == i])

# Real simulation and the original fitter, at the requested sample/SNP sizes.
cfg <- SETTINGS; cfg$n_genes <- 4L; cfg$max_evaluations <- 5L
cfg$online_batch_size <- 2L
cfg$output_dir <- getOption("slider_experiment.validation_output",
                            file.path(tempdir(), "slider_online_validation"))
dir.create(cfg$output_dir, recursive = TRUE)
check_slider_package(cfg$extra_library)
genes <- simulate_slider_genes(cfg)
stopifnot(identical(genes, simulate_slider_genes(cfg)))
for (g in genes) stopifnot(identical(dim(g$X), c(500L,100L)), length(g$y) == 500L,
  length(unique(g$causal$index)) == 4L, all(g$causal$delta %in% DELTA_GRID[truth > 0]),
  abs(g$diagnostics$genetic_variance - cfg$pve) < 1e-12)

# Top-eQTL rank agrees with a direct marginal additive regression scan.
selected <- select_top_eqtl(genes[[1]])
correlations <- apply(genes[[1]]$X,2,function(x) cor(x,genes[[1]]$y)^2)
stopifnot(selected$index == which.max(correlations))
no_labels <- genes[[1]]; no_labels$causal <- NULL; no_labels$diagnostics <- NULL
equal(select_top_eqtl(no_labels), selected)
evidence <- top_eqtl_evidence(no_labels,cfg)
single <- no_labels; single$X <- single$X[,selected$index,drop=FALSE]
single_cfg <- cfg; single_cfg$fit_L <- 1L
single_fit <- fit_slider_gene(single,initials$uniform,single_cfg)
prob <- exp(evidence$logbf-max(evidence$logbf)); prob <- prob/sum(prob)
if(evidence$record$used) equal(prob,slider_counts(single_fit,initials$uniform),tolerance=1e-6)
top <- learn_top_eqtl_start(genes,cfg)
stopifnot(valid_prior(top$prior),all(top$prior>0),nrow(top$selected)==length(genes),
  top$summary$single_snp_fits==length(genes),all(diff(top$history$log_likelihood)>=-1e-8))
equal(top$prior,(1-cfg$top_eqtl_uniform_mix)*top$raw_prior+cfg$top_eqtl_uniform_mix/17)
anchors <- lapply(genes, fit_slider_gene, prior = initials$uniform, config = cfg)
for (fit in anchors) {
  direct <- apply(fit$alpha_delta, c(1,3), sum); direct[fit$V == 0,] <- 0
  equal(unname(colSums(direct)), slider_counts(fit, initials$uniform))
}
evaluate <- make_slider_evaluator(genes, anchors, cfg)
before <- evaluate(initials$uniform)
intervening <- evaluate(initials$step, c(1L,3L))
equal(before, evaluate(initials$uniform))
equal(evaluate(initials$uniform, c(1L,3L))$counts,
      evaluate(initials$uniform, 1L)$counts + evaluate(initials$uniform, 3L)$counts)
cluster <- make_slider_cluster(cfg)
tryCatch({
  parallel_evaluate <- make_slider_evaluator(genes, anchors, cfg, cluster)
  equal(before, parallel_evaluate(initials$uniform))
  equal(intervening, parallel_evaluate(initials$step, c(1L,3L)))
}, finally = if (!is.null(cluster)) parallel::stopCluster(cluster))

# Sixteen-run check: four methods and four starts, including calibrated top-SNP
# evidence and the actual DAAREM solver, with comparable work accounting.
ans <- run_slider_experiment(cfg)
stopifnot(nrow(ans$summary) == 16L, length(ans$fits) == 16L,
  setequal(unique(ans$summary$start),c("uniform","step","near_truth","top_eqtl")),
  setequal(unique(ans$summary$method),c("EM","SQUAREM","DAAREM","Online EM")),
  identical(normalizePath(dirname(ans$config$output_dir),winslash="/"),
            normalizePath(cfg$output_dir,winslash="/")),
  all(ans$summary$gene_fits <= cfg$n_genes * cfg$max_evaluations),
  all(ans$summary$gene_fits == ans$summary$training_gene_fits + ans$summary$monitoring_gene_fits),
  all(vapply(ans$fits, function(fit) valid_prior(fit$prior), logical(1))),
  all(file.exists(file.path(ans$config$output_dir, c("comparison.png","convergence.png","prior_definitions.csv",
    "top_eqtl_selected_snps.csv","top_eqtl_summary.csv","top_eqtl_prior.csv","daarem_evaluations.csv")))))
equal(ans$true_prior, truth)
equal(ans$empirical_prior, tabulate(match(unlist(lapply(genes, function(g) g$causal$delta)),
                                        DELTA_GRID), nbins=17L) / (4 * cfg$n_genes))
equal(ans$fits$Online_EM_uniform$batches[c("size","rho","genes")],
      ans$fits$Online_EM_step$batches[c("size","rho","genes")])
equal(ans$fits$Online_EM_uniform$batches[c("size","rho","genes")],
      ans$fits$Online_EM_near_truth$batches[c("size","rho","genes")])
equal(ans$fits$Online_EM_uniform$batches[c("size","rho","genes")],
      ans$fits$Online_EM_top_eqtl$batches[c("size","rho","genes")])
equal(ans$prior_definitions$near_truth_start,initials$near_truth)
equal(ans$prior_definitions$top_eqtl_start,ans$top_eqtl_initialization$prior)
stopifnot(all(ans$summary$top_eqtl_initialization_single_snp_fits==cfg$n_genes),
  all(ans$summary$start_specific_seconds[ans$summary$start!="top_eqtl"]==0))
for (fit in ans$fits) {
  if (fit$summary$method %in% c("EM","SQUAREM"))
    stopifnot(all(diff(fit$history$elbo) >= -cfg$objective_tolerance - 1e-10))
  equal(tail(fit$weights$probability,17L), fit$prior)
}
cat("PASS: four starts (including top-eQTL), CRAN DAAREM, independent mixture optimization,\n",
    "stochastic counts, paired batches, work budgets, serial/parallel subsets and all sixteen runs.\n")
