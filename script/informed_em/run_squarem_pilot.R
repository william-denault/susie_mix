options(informed_em.run=FALSE)
.a <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
.dir <- if(length(.a))dirname(normalizePath(tail(.a,1))) else "script/informed_em"
source(file.path(.dir,"run_simulation.R"))
run_squarem_pilot <- function(config=CONFIG) {
  original <- config$output_dir
  config$output_dir <- file.path(dirname(original),"simulation_squarem")
  config$method <- "minibatch SQUAREM"
  if(length(list.files(config$output_dir,pattern="^iteration_")))stop("Refusing to overwrite SQUAREM results")
  dir.create(config$output_dir,recursive=TRUE,showWarnings=FALSE)
  check_slider_package(config$extra_library)
  cluster <- make_slider_cluster(config)
  if(!is.null(cluster))on.exit(parallel::stopCluster(cluster),add=TRUE)
  truths <- truth_scenarios()[c("dominant15","recessive10")]
  starts <- list(spike52=spiked_start(.52),spike85=spiked_start(.85))
  fits <- empirical <- list()
  for(scenario in names(truths)) {
    d <- file.path(original,"data",scenario)
    genes <- readRDS(file.path(d,"simulated_genes.rds"))
    anchors <- readRDS(file.path(d,"shared_uniform_anchors.rds"))
    causal <- do.call(rbind,lapply(genes,`[[`,"causal"))
    empirical[[scenario]] <- tabulate(match(causal$delta,DELTA_GRID),nbins=17)/nrow(causal)
    evaluate <- make_slider_evaluator(genes,anchors,config,cluster)
    fits[[scenario]] <- list()
    for(start in names(starts))fits[[scenario]][[start]] <- run_online_pilot(
      evaluate,starts[[start]],truths[[scenario]],empirical[[scenario]],config,scenario,start)
  }
  flat <- unlist(fits,recursive=FALSE)
  ans <- list(config=config,truths=truths,empirical=empirical,starts=starts,fits=fits,
    history=do.call(rbind,lapply(flat,`[[`,"history")),
    weights=do.call(rbind,lapply(flat,`[[`,"weights")),batches=do.call(rbind,lapply(flat,`[[`,"batches")))
  ans$summary <- ans$history[ans$history$iteration==config$iterations,]
  for(n in c("history","weights","batches","summary"))write_csv(ans[[n]],file.path(config$output_dir,paste0(n,".csv")))
  saveRDS(ans,file.path(config$output_dir,"comparison.rds"))
  writeLines(capture.output(sessionInfo()),file.path(config$output_dir,"sessionInfo.txt"))
  plot_pilot(ans,file.path(config$output_dir,"prior_comparison.png"))
  plot_trajectories(ans,file.path(config$output_dir,"trajectories.png"))
  invisible(ans)
}
if(isTRUE(getOption("squarem_pilot.run",TRUE)))squarem_pilot <- run_squarem_pilot()
