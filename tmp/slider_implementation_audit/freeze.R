options(slider_experiment.run=FALSE)
base <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/experiments_squarem_minibatch'
out <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/tmp/slider_implementation_audit'
source(file.path(base,'02_slider_prior/compare_slider_em_squarem.R'))
saved <- readRDS(file.path(base,'results_triangular_online/comparison.rds'))
stopifnot(saved$config$pve==.2,abs(saved$reference_elbo+68061.6756231066)<1e-7)
saveRDS(saved,file.path(out,'original_comparison.rds'))
# audit.R already verified exact equality between regeneration and the original
# simulated_genes.rds before that file was replaced by the user's new run.
genes <- simulate_slider_genes(saved$config)
saveRDS(genes,file.path(out,'original_genes.rds'))
cat('Frozen original 20% PVE comparison and exactly reproducible input data.\n')
