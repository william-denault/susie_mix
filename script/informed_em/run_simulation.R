# Source this file in RStudio, or Rscript --vanilla script/informed_em/run_simulation.R.
# Load functions only with options(informed_em.run = FALSE).
.files <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, "")
.files <- .files[nzchar(.files)]
if (!length(.files)) .files <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
.here <- dirname(normalizePath(tail(.files, 1)))
source(file.path(.here, "simulation_core.R"))
.project <- normalizePath(file.path(.here, "../.."), winslash="/")
.local_libs <- c(Sys.getenv("SLIDER_R_LIBRARY"), file.path(.project,"tmp/slider_prior_impl/library"))
if (.Platform$OS.type == "windows") .local_libs <- c(.local_libs,
  file.path(Sys.getenv("LOCALAPPDATA"),"R/win-library",paste(R.version$major,strsplit(R.version$minor,".",fixed=TRUE)[[1]][1],sep=".")),
  file.path(Sys.getenv("LOCALAPPDATA"),"R/win-library/4.5"))
.libPaths(c(.local_libs[dir.exists(.local_libs)], .libPaths()))
CONFIG <- modifyList(SETTINGS, list(pve=.40, n_genes=100L, workers=4L,
  iterations=10L, rho=.8, online_batch_size=10L, seed=123L, online_seed=20261116L,
  output_dir=file.path(.project,"results_slide_prior_informed_em/simulation_pilot")))

spiked_start <- function(zero=.52) {
  w <- rep((1-zero)/16,17); w[DELTA_GRID==0] <- zero; w
}
truth_scenarios <- function() {
  make <- function(dominant=0,recessive=0) {
    w <- make_true_prior(.5) * ((.5-dominant-recessive)/.5)
    w[DELTA_GRID==0] <- .5; w[DELTA_GRID==1] <- dominant
    w[DELTA_GRID== -1] <- recessive; stopifnot(valid_prior(w)); w
  }
  list(smooth=make(), dominant15=make(.15), recessive10=make(0,.10),
       dominant15_recessive10=make(.15,.10))
}
simulate_truth <- function(config, truth) {
  # The established generator is unchanged except for its generating prior.
  e <- new.env(parent=environment(simulate_slider_genes))
  e$make_true_prior <- function(...) truth
  generator <- simulate_slider_genes; environment(generator) <- e
  generator(config)
}
batch_plan <- function(config) {
  set.seed(config$online_seed)
  lapply(seq_len(config$iterations), function(i) {
    order <- sample.int(config$n_genes)
    split(order, ceiling(seq_along(order)/config$online_batch_size))
  })
}
count_update <- function(S, counts, n, rho) {
  stopifnot(all(is.finite(c(S,counts))),all(S>=0),all(counts>=0),n>=1,rho>0,rho<=1)
  (1-rho)*S + rho*counts/n
}
squarem_batch <- function(evaluate,S,indices,rho,alpha_max=10,tolerance=1e-4) {
  calls <- 0L
  ev <- function(s) {calls <<- calls+1L; evaluate(s/sum(s),indices)}
  first <- ev(S); S1 <- count_update(S,first$counts,length(indices),rho)
  at1 <- ev(S1); S2 <- count_update(S1,at1$counts,length(indices),rho)
  at2 <- ev(S2)
  selected <- if(at2$objective>=at1$objective)S2 else S1
  objective <- max(at1$objective,at2$objective)
  r <- S1-S; v <- S2-2*S1+S
  accepted <- FALSE; used <- 1
  if(sum(v^2)>.Machine$double.eps^2) {
    alpha <- min(alpha_max,max(1,sqrt(sum(r^2)/sum(v^2))))
    for(attempt in 0:8) {
      if(alpha<=1+1e-8)break
      proposal <- S+2*alpha*r+alpha^2*v
      # Backtrack; never clip negative sufficient statistics.
      if(all(is.finite(proposal)) && all(proposal>=0) && sum(proposal)>0) {
        extrapolated <- ev(proposal)
        stabilized <- count_update(proposal,extrapolated$counts,length(indices),rho)
        scored <- ev(stabilized)
        if(scored$objective>=objective-tolerance) {
          selected<-stabilized;accepted<-TRUE;used<-alpha;break
        }
        # Bound cost to one evaluated trial; feasibility backtracking is free.
        break
      }
      alpha <- (alpha+1)/2
    }
  }
  list(S=selected,counts=first$counts,calls=calls,accepted=accepted,alpha=used,
       baseline_objective=objective)
}
write_csv <- function(x,path) write.csv(x,path,row.names=FALSE)
run_online_pilot <- function(evaluate, initial, truth, empirical, config, scenario, start) {
  prior <- initial
  monitored <- evaluate(prior)
  # Estimate only the initial total active mass, never its probability shape.
  S <- initial * sum(monitored$counts)/config$n_genes
  if (sum(S)<=0) stop("No active mass")
  plan <- batch_plan(config); history <- weights <- list(); batch_records <- list()
  started <- proc.time()[["elapsed"]];training_fits <- 0L;accepted_trials <- 0L
  for (iteration in 0:config$iterations) {
    d <- file.path(config$output_dir,sprintf("iteration_%03d",iteration),scenario,start)
    if (dir.exists(d)) stop("Refusing to overwrite an existing run: ",d)
    dir.create(d,recursive=TRUE)
    before <- prior
    write_csv(data.frame(slider_value=DELTA_GRID,probability=before),file.path(d,"priors.csv"))
    if (iteration>0) {
      for (b in seq_along(plan[[iteration]])) {
        indices <- plan[[iteration]][[b]]
        old <- prior
        if(identical(config$method,"minibatch SQUAREM")) {
          step <- squarem_batch(evaluate,S,indices,config$rho)
          S <- step$S; batch <- list(counts=step$counts)
          training_fits <- training_fits+step$calls*length(indices)
          accepted_trials <- accepted_trials+as.integer(step$accepted)
        } else {
          batch <- evaluate(prior,indices)
          S <- count_update(S,batch$counts,length(indices),config$rho)
          step <- list(calls=1L,accepted=FALSE,alpha=NA_real_)
          training_fits <- training_fits+length(indices)
        }
        prior <- S/sum(S)
        bd <- file.path(d,"batches",sprintf("batch_%02d",b)); dir.create(bd,recursive=TRUE)
        write_csv(data.frame(gene=sprintf("gene_%03d",indices)),file.path(bd,"manifest.csv"))
        write_csv(data.frame(slider_value=DELTA_GRID,input_prior=old,counts=batch$counts,
          statistics=S,output_prior=prior),file.path(bd,"update.csv"))
        saveRDS(list(iteration=iteration,batch=b,rho=config$rho,genes=indices,
          statistics=S,prior=prior,step=step),file.path(bd,"checkpoint.rds"))
        batch_records[[length(batch_records)+1L]] <- data.frame(scenario=scenario,start=start,
          iteration=iteration,batch=b,rho=config$rho,n_genes=length(indices),
          genes=paste(indices,collapse=","),map_calls=step$calls,accelerated=step$accepted)
      }
      monitored <- evaluate(prior)
    }
    row <- data.frame(scenario=scenario,start=start,iteration=iteration,
      rho=if(iteration>0)config$rho else NA_real_,
      training_gene_fits=training_fits,accelerated_batches=accepted_trials,
      monitoring_gene_fits=(iteration+1)*config$n_genes,
      elbo=monitored$objective,residual=monitored$residual,
      p_zero=prior[DELTA_GRID==0],p_dominant=prior[DELTA_GRID==1],p_recessive=prior[DELTA_GRID== -1],
      l1_truth=sum(abs(prior-truth)),l1_empirical=sum(abs(prior-empirical)),
      seconds=proc.time()[["elapsed"]]-started,status=if(iteration==config$iterations)"pilot_budget" else "checkpoint")
    history[[iteration+1L]] <- row
    weights[[iteration+1L]] <- data.frame(scenario=scenario,start=start,iteration=iteration,
      slider_value=DELTA_GRID,probability=prior,truth=truth,empirical_truth=empirical)
    write_csv(row,file.path(d,"summary.csv"))
    write_csv(weights[[iteration+1L]],file.path(d,"next_priors.csv"))
    write_csv(data.frame(slider_value=DELTA_GRID,counts=monitored$counts),file.path(d,"pooled_counts.csv"))
    saveRDS(list(config=config,statistics=S,prior=prior,monitor=monitored,
      iteration=iteration,scenario=scenario,start=start),file.path(d,"checkpoint.rds"))
    writeLines("Complete",file.path(d,"COMPLETE"))
    message(sprintf("%s / %s: iteration %02d; additive %.3f; dominant %.3f; recessive %.3f; L1 %.3f",
      scenario,start,iteration,row$p_zero,row$p_dominant,row$p_recessive,row$l1_truth))
  }
  list(prior=prior,history=do.call(rbind,history),weights=do.call(rbind,weights),
       batches=do.call(rbind,batch_records))
}
plot_pilot <- function(ans, path) {
  nrows <- ceiling(length(ans$truths)/2)
  png(path,width=1900,height=750*nrows,res=170); on.exit(dev.off())
  par(mfrow=c(nrows,2),mar=c(4,4,3,1),oma=c(1,0,2,0))
  colors <- c("#167B8A","#B55B38")
  for (scenario in names(ans$truths)) {
    fits <- ans$fits[[scenario]]; truth <- ans$truths[[scenario]]
    matplot(DELTA_GRID,cbind(truth,ans$empirical[[scenario]],fits$spike52$prior,fits$spike85$prior),
      type="b",lty=c(1,3,1,1),pch=c(16,1,16,17),col=c("#222222","#888888",colors),
      xlab="Slider (recessive -1 / additive 0 / dominant +1)",ylab="Prior mass",
      ylim=c(0,max(.55,unlist(lapply(fits,`[[`,"prior")))),main=gsub("_"," + ",scenario))
    legend("topleft",c("Generating truth","Realized 400 causal effects","Start: 52% at zero","Start: 85% at zero"),
      col=c("#222222","#888888",colors),lty=c(1,3,1,1),pch=c(16,1,16,17),bty="n",cex=.76)
  }
  method <- if(is.null(ans$config$method))"Online EM"else ans$config$method
  mtext(paste(method,"pilot: 100 genes, PVE 0.40, 10 scans, rho = 0.8"),outer=TRUE,font=2,cex=1.1)
}
plot_trajectories <- function(ans,path) {
  png(path,width=2000,height=400*length(ans$truths),res=160); on.exit(dev.off())
  par(mfrow=c(length(ans$truths),3),mar=c(3,3.5,2,1))
  for (scenario in names(ans$truths)) for (metric in c("p_zero","p_dominant","p_recessive")) {
    a <- ans$fits[[scenario]]$spike52$history; b <- ans$fits[[scenario]]$spike85$history
    delta <- switch(metric,p_zero=0,p_dominant=1,p_recessive= -1)
    truth <- ans$truths[[scenario]][DELTA_GRID==delta]
    matplot(a$iteration,cbind(a[[metric]],b[[metric]]),type="b",lty=1,pch=c(16,17),
      col=c("#167B8A","#B55B38"),ylim=range(c(0,truth,a[[metric]],b[[metric]])),
      xlab="Full scan",ylab="Mass",main=paste(scenario,sub("p_","",metric)))
    abline(h=truth,lty=2,col="#222222")
    if(scenario==names(ans$truths)[1] && metric=="p_zero")
      legend("topright",c("52% start","85% start","Truth"),col=c("#167B8A","#B55B38","#222222"),lty=c(1,1,2),bty="n",cex=.7)
  }
}
run_pilot <- function(config=CONFIG) {
  check_slider_package(config$extra_library); validate_settings(config)
  stopifnot(config$iterations>=1, config$rho>0,config$rho<=1)
  if (length(list.files(config$output_dir,pattern="^iteration_"))) stop("Use a fresh output_dir to preserve earlier results")
  dir.create(config$output_dir,recursive=TRUE,showWarnings=FALSE)
  saveRDS(config,file.path(config$output_dir,"settings.rds"))
  truths <- truth_scenarios(); starts <- list(spike52=spiked_start(.52),spike85=spiked_start(.85))
  definitions <- data.frame(slider_value=DELTA_GRID,starts,truths)
  write_csv(definitions,file.path(config$output_dir,"prior_definitions.csv"))
  cluster <- make_slider_cluster(config)
  if(!is.null(cluster)) on.exit(parallel::stopCluster(cluster),add=TRUE)
  fits <- empirical <- list()
  for (scenario in names(truths)) {
    message("Preparing ",scenario)
    d <- file.path(config$output_dir,"data",scenario);dir.create(d,recursive=TRUE)
    genes <- simulate_truth(config,truths[[scenario]])
    causal <- do.call(rbind,lapply(genes,`[[`,"causal"))
    empirical[[scenario]] <- tabulate(match(causal$delta,DELTA_GRID),nbins=17)/nrow(causal)
    write_csv(causal,file.path(d,"causal_snps.csv"))
    write_csv(do.call(rbind,lapply(genes,`[[`,"diagnostics")),file.path(d,"gene_summary.csv"))
    saveRDS(genes,file.path(d,"simulated_genes.rds"))
    anchors <- lapply(genes,fit_slider_gene,prior=rep(1/17,17),config=config)
    saveRDS(anchors,file.path(d,"shared_uniform_anchors.rds"))
    evaluate <- make_slider_evaluator(genes,anchors,config,cluster)
    fits[[scenario]] <- list()
    for (start in names(starts)) fits[[scenario]][[start]] <- run_online_pilot(
      evaluate,starts[[start]],truths[[scenario]],empirical[[scenario]],config,scenario,start)
  }
  flat <- unlist(fits,recursive=FALSE)
  ans <- list(config=config,truths=truths,empirical=empirical,starts=starts,fits=fits,
    history=do.call(rbind,lapply(flat,`[[`,"history")),
    weights=do.call(rbind,lapply(flat,`[[`,"weights")),batches=do.call(rbind,lapply(flat,`[[`,"batches")))
  ans$summary <- ans$history[ans$history$iteration==config$iterations,]
  for(n in c("history","weights","batches","summary")) write_csv(ans[[n]],file.path(config$output_dir,paste0(n,".csv")))
  saveRDS(ans,file.path(config$output_dir,"comparison.rds"))
  writeLines(capture.output(sessionInfo()),file.path(config$output_dir,"sessionInfo.txt"))
  plot_pilot(ans,file.path(config$output_dir,"prior_comparison.png"))
  plot_trajectories(ans,file.path(config$output_dir,"trajectories.png"))
  print(ans$summary,row.names=FALSE)
  invisible(ans)
}
if (isTRUE(getOption("informed_em.run",TRUE))) informed_em_pilot <- run_pilot()
