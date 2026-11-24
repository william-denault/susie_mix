options(slider_experiment.run=FALSE)
.libPaths(c('C:/Users/willi/AppData/Local/R/win-library/4.6',.libPaths()))
base <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/experiments_squarem_minibatch'
out <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/tmp/slider_implementation_audit'
source(file.path(out,'experiment_source.R'))
saved <- readRDS(file.path(out,'original_comparison.rds'))
genes <- readRDS(file.path(out,'original_genes.rds'))
anchors <- readRDS(file.path(out,'anchors.rds'))
cfg <- saved$config; cfg$output_dir <- out; cfg$workers <- 1L
cfg$max_evaluations <- 160L
evaluate <- make_slider_evaluator(genes,anchors,cfg)
fits <- list()
for (nm in c('uniform','step')) {
  cat('Continuing SQUAREM from saved',nm,'fit with up to 160 additional full evaluations.\n')
  f <- learn_slider_prior('SQUAREM',evaluate,saved$fits[[paste0('SQUAREM_',nm)]]$prior,
    saved$true_prior,cfg,nm)
  f$summary$p0 <- f$prior[9]
  fits[[nm]] <- f
  print(f$summary)
  saveRDS(f,file.path(out,paste0('extended_',nm,'.rds')))
  write.csv(do.call(rbind,lapply(fits,`[[`,'summary')),file.path(out,'extended_summary.csv'),row.names=FALSE)
}
