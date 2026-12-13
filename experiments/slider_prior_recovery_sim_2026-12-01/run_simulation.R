# RStudio: Source this file. Edit CONFIG below. Native susieRSlidePrior fits.
# To load functions only: options(prior_recovery.run = FALSE) before Source.
# 18,000 genes, one tissue, 1--4 causal SNPs, 15--25% TOTAL PVE per gene.
# No gene filtering. No bootstrap. No fitted-model access to causal identities.
CONFIG <- list(n_genes = 18000L, n_individuals = 500L, n_snps = 100L,
  causal_range = 1:4, pve_range = c(.15, .25), maf_range = c(.20, .45),
  p_zero = .50, left_tail_mass = .20, seed = 20261201L,
  batch_seed = 20261202L, n_updates = 60L, rho = .8, fit_L = 4L,
  start_floor = .001, l1_tol = 1e-5, inner_tol = .001, max_iter = 200L,
  retry_max_iter = 2000L, min_obs = 5L, workers = 12L,
  average_last = 20L, plot_every = 10L, resume = TRUE,
  output_dir = "results_prior_recovery_18000_2026-12-01",
  extra_library = "", display_plots = interactive())

psim_grid <- function() seq(-1, 1, length.out = 17L)
psim_true <- function(cfg) {
  p <- numeric(17); p[9] <- cfg$p_zero
  # Heights 1,...,8 and 8,...,1: strictly positive endpoints, unequal tails.
  p[1:8] <- cfg$left_tail_mass * (1:8)/36
  p[10:17] <- (1-cfg$p_zero-cfg$left_tail_mass) * (8:1)/36
  stopifnot(all(p > 0), abs(sum(p)-1) < 1e-12, all(diff(p[1:9]) >= 0), all(diff(p[9:17]) <= 0))
  p
}
psim_floor <- function(p, eps) eps + (1-17*eps)*p
psim_lse <- function(x) { m <- max(x); m + log(sum(exp(x-m))) }
psim_save <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".writing-", tmpdir = dirname(file)); saveRDS(x, tmp)
  if (!file.rename(tmp, file)) stop("Cannot publish checkpoint: ", file)
}
psim_gene <- function(i, cfg) {
  set.seed(cfg$seed + i)
  n <- cfg$n_individuals; p <- cfg$n_snps
  maf <- runif(p, cfg$maf_range[1], cfg$maf_range[2])
  X <- matrix(rbinom(n*p, 2L, rep(maf, each = n)), n, p)
  # Genotype support only; never select genes/SNPs using association or truth.
  for (j in seq_len(p)) {
    attempt <- 0L
    while (any(tabulate(X[,j]+1L, nbins = 3L) < cfg$min_obs)) {
      attempt <- attempt+1L
      if (attempt > 1000L) stop("Unable to generate supported genotype counts.")
      X[,j] <- rbinom(n, 2, maf[j])
    }
  }
  colnames(X) <- sprintf("snp_%03d", seq_len(p))
  k <- sample(cfg$causal_range, 1L); target <- runif(1, cfg$pve_range[1], cfg$pve_range[2])
  causal <- sample.int(p, k); delta_index <- sample.int(17, k, replace = TRUE, prob = psim_true(cfg))
  delta <- psim_grid()[delta_index]
  Z <- X[, causal, drop = FALSE]
  Z <- Z + sweep(1*(Z == 1), 2, delta, `*`)
  Z <- scale(Z)
  beta <- sample(c(-1,1), k, replace = TRUE)
  beta <- beta * sqrt(target/var(drop(Z %*% beta)))
  signal <- drop(Z %*% beta)
  noise <- rnorm(n, sd = sqrt(1-target))
  list(X = X, y = signal+noise,
    truth = data.frame(gene = i, snp = causal, delta_index, delta,
      beta_standardized = beta, n_causal = k, target_pve = target),
    design = data.frame(gene = i, n_causal = k, target_pve = target,
      genetic_variance = var(signal), noise_variance = var(noise), phenotype_variance = var(signal+noise)))
}
psim_fit <- function(gene, prior, L, cfg, tol) {
  args <- list(X = gene$X, y = gene$y, L = L, standardize = FALSE, intercept = TRUE,
    delta_grid = psim_grid(), delta_prior = prior, min_obs = cfg$min_obs,
    estimate_prior_variance = TRUE, estimate_residual_variance = TRUE,
    estimate_prior_method = "EM", max_iter = cfg$max_iter, tol = tol,
    coverage = NULL, cache_heterozygotes = TRUE, verbose = FALSE)
  warnings <- character()
  fit <- withCallingHandlers(suppressMessages(do.call(susieRSlidePrior::susie, args)), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  retried <- !isTRUE(fit$converged)
  if (retried) {
    args$model_init <- fit; args$max_iter <- cfg$retry_max_iter
    fit <- withCallingHandlers(suppressMessages(do.call(susieRSlidePrior::susie, args)), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    })
  }
  if (!isTRUE(fit$converged)) stop("Gene fit failed to converge even after retry.")
  if (any(fit$delta_forced) || !is.finite(fit$sigma2) || fit$sigma2 <= 0 ||
      any(!is.finite(fit$V)) || any(fit$V < 0) || !is.finite(tail(fit$elbo, 1))) stop("Invalid native fit.")
  fit$call <- NULL; attr(fit, "retried") <- retried; attr(fit, "warnings") <- unique(warnings)
  fit
}
psim_stats <- function(gene) {
  X <- scale(gene$X, center = TRUE, scale = FALSE)
  H <- scale(1*(gene$X == 1), center = TRUE, scale = FALSE)
  yy <- gene$y-mean(gene$y)
  xx <- colSums(X*X); hh <- colSums(H*H); xh <- colSums(X*H)
  list(X = X, H = H, y = yy, ss = vapply(psim_grid(), function(d) xx+2*d*xh+d*d*hh, numeric(ncol(X))))
}
psim_likelihood <- function(stats, residual, sigma2, V) {
  xy <- drop(crossprod(stats$X, residual)); hy <- drop(crossprod(stats$H, residual))
  tt <- vapply(psim_grid(), function(d) xy+d*hy, numeric(length(xy)))
  den <- sigma2 + V*stats$ss
  bf <- .5*(V*tt^2/(sigma2*den)-log1p(V*stats$ss/sigma2))
  apply(bf, 2, psim_lse)-log(length(xy))
}
psim_counts <- function(fit) {
  z <- fit$delta_prior_counts
  stopifnot(is.matrix(z), ncol(z) == 17L, all(is.finite(z)), all(z >= 0))
  z[rep(fit$V, length.out = nrow(z)) == 0, ] <- 0
  z
}
psim_worker_l1 <- function(i) {
  cfg <- PSIM_CFG; gene <- psim_gene(i, cfg)
  tm <- system.time(f <- psim_fit(gene, rep(1/17,17), 1L, cfg, cfg$l1_tol))["elapsed"]
  st <- psim_stats(gene); logL <- psim_likelihood(st, st$y, f$sigma2, f$V)
  list(gene = i, logL = logL, truth = gene$truth, design = gene$design,
    diagnostics = data.frame(gene = i, seconds = unname(tm), V = f$V, sigma2 = f$sigma2,
      niter = f$niter, retried = attr(f, "retried"), warning_count = length(attr(f, "warnings"))))
}
psim_worker_multi <- function(i, current, starts) {
  cfg <- PSIM_CFG; gene <- psim_gene(i, cfg); st <- psim_stats(gene)
  ans <- lapply(names(current), function(method) {
    tm1 <- system.time(f1 <- psim_fit(gene, starts[[method]], 1L, cfg, cfg$l1_tol))["elapsed"]
    refreshed <- psim_likelihood(st, st$y, f1$sigma2, f1$V)
    tm <- system.time(f <- psim_fit(gene, current[[method]], cfg$fit_L, cfg, cfg$inner_tol))["elapsed"]
    counts <- psim_counts(f); active <- which(rep(f$V, length.out = nrow(counts)) > 0)
    # Final partial residuals are frozen for this diagnostic. Do not multiply
    # these single-effect likelihoods and call it the full gene evidence.
    contributions <- st$X %*% t(f$alpha*f$mu) + st$H %*% t(f$alpha*f$mu_delta)
    residual <- st$y-rowSums(contributions)
    conditional <- if (length(active)) t(vapply(active, function(ell)
      psim_likelihood(st, residual+contributions[,ell], f$sigma2, rep(f$V, length.out=nrow(counts))[ell]), numeric(17))) else matrix(numeric(),0,17)
    list(counts = colSums(counts), refreshed = refreshed, conditional = conditional,
      diagnostics = data.frame(gene = i, method, seconds_multi = unname(tm), seconds_l1_refresh = unname(tm1),
        niter = f$niter, active = length(active), sigma2 = f$sigma2, elbo = tail(f$elbo,1),
        retried = attr(f,"retried"), warning_count = length(attr(f,"warnings"))))
  })
  names(ans) <- names(current); list(gene = i, methods = ans)
}
psim_basis <- function(unimodal = FALSE) {
  if (!unimodal) return(diag(17))
  components <- expand.grid(left = 0:8, right = 0:8)
  B <- matrix(0, 17, 81)
  for (k in 1:81) { j <- (9-components$left[k]):(9+components$right[k]); B[j,k] <- 1/length(j) }
  B
}
psim_mix <- function(logL, unimodal = FALSE) {
  B <- psim_basis(unimodal)
  L <- exp(logL-apply(logL,1,max)) %*% B
  n <- nrow(L); m <- ncol(L); a <- rep(1/m,m)
  active <- if (unimodal) c(1L,m) else seq_len(m)
  if (unimodal) { a[] <- 0; a[active] <- .5 }
  ctrl <- mixsqp::mixsqp_control_default(); ctrl$verbose <- FALSE; ctrl$convtol.sqp <- 1e-9
  ctrl$maxiter.sqp <- 1000L; ctrl$tol.svd <- 0
  for (iter in 1:(2*m)) {
    f <- mixsqp::mixsqp(L[,active,drop=FALSE], x0 = a[active], control = ctrl)
    if (!grepl("^converged",f$status)) stop("Mixture fit did not converge: ", f$status)
    a[] <- 0; a[active] <- f$x/sum(f$x)
    q <- drop(L %*% a); grad <- colMeans(L/q); lambda <- sum(a*grad)
    gap <- max(c(grad-lambda, abs(a*(grad-lambda))))
    if (gap < 1e-6) break
    add <- which.max(grad)
    if (add %in% active) stop("Mixture KKT check failed: ",gap)
    active <- sort(unique(c(which(a > 0), add))); a[add] <- 1e-4; a <- a/sum(a)
  }
  if (gap >= 1e-6) stop("Mixture KKT check failed.")
  p <- drop(B %*% a)
  if (unimodal && (any(diff(p[1:9]) < -1e-10) || any(diff(p[9:17]) > 1e-10))) stop("Zero-mode constraint failed.")
  list(prior = p, kkt_gap = gap, loglik = sum(log(drop(exp(logL-apply(logL,1,max)) %*% p)))+sum(apply(logL,1,max)))
}
psim_metrics <- function(p, truth, realized) {
  p <- unname(p)
  c(tv_true = sum(abs(p-truth))/2, tv_realized = sum(abs(p-realized))/2,
    rmse_true = sqrt(mean((p-truth)^2)), p_zero = p[9],
    p_tail_03 = sum(p[abs(psim_grid()) > .3]), n_below_1e6 = sum(p < 1e-6),
    kl_true = if (any(p == 0)) Inf else sum(truth*log(truth/p)))
}
psim_tables <- function(priors, truth, realized) {
  do.call(rbind, lapply(names(priors), function(name) data.frame(method = name,
    t(psim_metrics(priors[[name]], truth, realized)), row.names = NULL)))
}
psim_plot <- function(result, out, display = FALSE) {
  library(ggplot2)
  truth <- data.frame(delta = psim_grid(), probability = result$truth, method = "Generating prior")
  realized <- data.frame(delta = psim_grid(), probability = result$realized, method = "Realized causal effects")
  rows <- function(priors) do.call(rbind, lapply(names(priors), function(k)
    data.frame(delta = psim_grid(), probability = priors[[k]], method = k)))
  draw <- function(priors, title, file, caption = "") {
    d <- rbind(rows(priors), truth, realized)
    colors <- c(setNames(grDevices::hcl.colors(length(priors), "Dark 3"), names(priors)),
      "Generating prior"="black", "Realized causal effects"="grey55")
    d$marker <- ifelse(d$probability < 1e-6, "Below 1e-6", "At least 1e-6")
    p <- ggplot(d, aes(delta, probability, color = method, group = method)) +
      geom_line(linewidth=.7) + geom_point(aes(shape=marker), size=1.8) +
      scale_color_manual(values=colors) +
      scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none") +
      labs(title=title, x="Slider value", y="Prior probability", color=NULL, caption=caption) +
      theme_bw(base_size=12) + theme(legend.position="bottom", legend.box="vertical") +
      guides(color=guide_legend(ncol=2))
    ggsave(file.path(out,paste0(file,".png")), p, width=10,height=7,dpi=160)
    ggsave(file.path(out,paste0(file,".pdf")), p, width=10,height=7)
    if(display) print(p)
    p
  }
  plots <- list(initial = draw(result$initial, "L=1 prior estimates: estimated variances then frozen", "initialization"))
  for (method in names(result$starts)) {
    selected <- result$priors[startsWith(names(result$priors), paste0(method, ":"))]
    online <- selected[grepl("Start|Online|Pooled|Average", names(selected))]
    cheap <- selected[grepl("Refreshed|Frozen", names(selected))]
    if(length(online)) plots[[method]] <- draw(online, paste(method,"initialization: one-pass refinement"), paste0("online_",method),
      "Pooled and averaged estimates reuse the same fits; only the initialization is shape-constrained.")
    if(length(cheap)) plots[[paste0(method,"_cheap")]] <- draw(cheap, paste(method,"initialization: inexpensive alternatives"),paste0("cheap_",method),
      "Frozen multi-effect fits optimize a partial-residual surrogate, not full gene evidence.")
  }
  if (nrow(result$history)) {
    p <- ggplot(result$history, aes(batch,tv_true,color=estimator,linetype=start)) + geom_line(linewidth=.7) +
      labs(x="Minibatch update (300 genes per batch in the full run)",y="Total variation distance to generating prior",color=NULL,linetype="L=1 start",
        title="Prior recovery during one pass",caption="Truth is used for evaluation only. rho = 0.8; no repeated genes within the pass.") + theme_bw(base_size=12) +theme(legend.position="bottom")
    ggsave(file.path(out,"recovery_trajectory.png"),p,width=10,height=6,dpi=160)
    ggsave(file.path(out,"recovery_trajectory.pdf"),p,width=10,height=6)
    plots$trajectory <- p
  }
  invisible(plots)
}
psim_run <- function(cfg = CONFIG) {
  if(nzchar(cfg$extra_library)) .libPaths(c(cfg$extra_library,.libPaths()))
  for(p in c("susieRSlidePrior","mixsqp","ggplot2")) if(!requireNamespace(p,quietly=TRUE)) stop("Install ",p)
  stopifnot(cfg$n_genes %% cfg$n_updates == 0, cfg$fit_L >= max(cfg$causal_range),
    cfg$rho>0,cfg$rho<=1,cfg$start_floor>0,cfg$start_floor<1/17)
  truth <- psim_true(cfg); out <- cfg$output_dir
  dir.create(file.path(out,"checkpoints"),recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,winslash="/",mustWork=TRUE)
  scientific <- cfg[setdiff(names(cfg),c("workers","resume","output_dir","display_plots","extra_library","plot_every"))]
  versions <- sapply(c("susieRSlidePrior","mixsqp"),function(p) as.character(packageVersion(p)))
  manifest <- list(config=scientific, versions=versions, code_version=1L)
  mf <- file.path(out,"manifest.rds")
  if(file.exists(mf)) { if(!identical(readRDS(mf),manifest)) stop("Output directory belongs to another configuration.") }
  else psim_save(manifest,mf)
  Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
  cluster <- if(cfg$workers>1) parallel::makePSOCKcluster(cfg$workers, outfile=file.path(out,"workers.log"), rscript_args="--vanilla", master="127.0.0.1", setup_timeout=30) else NULL
  if(!is.null(cluster)) on.exit(parallel::stopCluster(cluster),add=TRUE)
  functions <- ls(envir=environment(psim_run), pattern="^psim_")
  if(!is.null(cluster)) {
    parallel::clusterExport(cluster,functions,envir=environment(psim_run))
    parallel::clusterCall(cluster,function(paths,cfg) {
      .libPaths(paths); PSIM_CFG <<- cfg
      NULL
    },.libPaths(),cfg)
    # sourceCpp touches shared cache files even when the binary is already built.
    # Load workers sequentially to avoid concurrent reads/writes of that cache.
    if(!is.null(cfg$fast_cpp)) for(worker in seq_along(cluster)) {
      parallel::clusterCall(cluster[worker],function(cfg) {
        Rcpp::sourceCpp(cfg$fast_cpp, cacheDir=cfg$fast_cache, env=.GlobalEnv)
        NULL
      },cfg)
    }
  } else assign("PSIM_CFG",cfg,envir=environment(psim_run))
  apply_genes <- function(ids,fun,...) if(is.null(cluster)) lapply(ids,fun,...) else parallel::parLapplyLB(cluster,ids,fun,...)
  started <- proc.time()["elapsed"]
  set.seed(cfg$batch_seed); batches <- split(sample.int(cfg$n_genes),rep(seq_len(cfg$n_updates),each=cfg$n_genes/cfg$n_updates))
  psim_save(batches,file.path(out,"batches.rds"))
  l1 <- vector("list",cfg$n_updates)
  for(b in seq_along(batches)) {
    file <- file.path(out,"checkpoints",sprintf("l1_%03d.rds",b))
    l1[[b]] <- if(cfg$resume && file.exists(file)) readRDS(file) else {
      z <- apply_genes(batches[[b]],psim_worker_l1); psim_save(z,file); z
    }
    message("L1 ",b,"/",cfg$n_updates,"; elapsed ",round(proc.time()["elapsed"]-started)," s")
  }
  l1 <- unlist(l1,recursive=FALSE); logL <- do.call(rbind,lapply(l1,`[[`,"logL"))
  causal <- do.call(rbind,lapply(l1,`[[`,"truth")); design <- do.call(rbind,lapply(l1,`[[`,"design"))
  realized <- tabulate(causal$delta_index,nbins=17)/nrow(causal)
  diagnostics_l1 <- do.call(rbind,lapply(l1,`[[`,"diagnostics"))
  initial <- list(NPMLE=psim_mix(logL,FALSE)$prior, Unimodal0=psim_mix(logL,TRUE)$prior)
  starts <- lapply(initial,psim_floor,eps=cfg$start_floor)
  result <- list(config=cfg,truth=truth,realized=realized,initial=initial,starts=starts,
    priors=setNames(starts,paste0(names(starts),": Start")),history=data.frame(),causal=causal,design=design)
  write.csv(causal,file.path(out,"causal_effects.csv"),row.names=FALSE)
  write.csv(design,file.path(out,"gene_design.csv"),row.names=FALSE)
  write.csv(diagnostics_l1,file.path(out,"l1_diagnostics.csv"),row.names=FALSE)
  psim_save(list(gene=vapply(l1,`[[`,integer(1),"gene"),logL=logL,diagnostics=diagnostics_l1),file.path(out,"l1_likelihoods.rds"))
  psim_plot(result,out,FALSE)
  current <- starts
  # Initial expected effect count is L, not an oracle count of causal SNPs.
  S <- lapply(starts,function(p) cfg$fit_L*p)
  pooled <- lapply(starts,function(p) rep(0,17)); trajectories <- lapply(starts,function(p) matrix(numeric(),0,17))
  refresh <- frozen <- diag_multi <- setNames(vector("list",length(starts)),names(starts))
  histories <- list()
  for(b in seq_along(batches)) {
    file <- file.path(out,"checkpoints",sprintf("multi_%03d.rds",b))
    if(cfg$resume && file.exists(file)) {
      saved <- readRDS(file)
      if(!isTRUE(all.equal(saved$input_prior,current,tolerance=0))) stop("Minibatch checkpoint prior mismatch.")
      z <- saved$results
    } else {
      z <- apply_genes(batches[[b]],psim_worker_multi,current=current,starts=starts)
      psim_save(list(input_prior=current,results=z),file)
    }
    for(method in names(starts)) {
      zz <- lapply(z,function(x) x$methods[[method]])
      C <- Reduce(`+`,lapply(zz,`[[`,"counts"))
      S[[method]] <- (1-cfg$rho)*S[[method]]+cfg$rho*C/length(z)
      current[[method]] <- S[[method]]/sum(S[[method]])
      pooled[[method]] <- pooled[[method]]+C
      trajectories[[method]] <- rbind(trajectories[[method]],current[[method]])
      avg <- colMeans(tail(trajectories[[method]],cfg$average_last))
      pool <- pooled[[method]]/sum(pooled[[method]])
      for(estimator in c("Online","Pooled","Average")) {
        p <- switch(estimator,Online=current[[method]],Pooled=pool,Average=avg)
        result$priors[[paste0(method,": ",estimator)]] <- p
        histories[[length(histories)+1L]] <- data.frame(start=method,estimator,batch=b,
          t(psim_metrics(p,truth,realized)),row.names=NULL)
      }
      refresh[[method]][[b]] <- do.call(rbind,lapply(zz,`[[`,"refreshed"))
      frozen[[method]][[b]] <- do.call(rbind,lapply(zz,`[[`,"conditional"))
      diag_multi[[method]][[b]] <- do.call(rbind,lapply(zz,`[[`,"diagnostics"))
    }
    message("Multi ",b,"/",cfg$n_updates,"; TV: ",paste(names(current),sprintf("%.4f",sapply(current,function(p) sum(abs(p-truth))/2)),collapse="; "),
      "; elapsed ",round(proc.time()["elapsed"]-started)," s")
    if(b %% cfg$plot_every == 0 || b==cfg$n_updates) {
      result$history <- do.call(rbind,histories); result$completed_updates <- b
      psim_save(result,file.path(out,"running_result.rds")); psim_plot(result,out,FALSE)
    }
  }
  for(method in names(starts)) {
    refresh[[method]] <- do.call(rbind,refresh[[method]]); frozen[[method]] <- do.call(rbind,frozen[[method]])
    result$priors[[paste0(method,": Refreshed L1")]] <- psim_mix(refresh[[method]],method=="Unimodal0")$prior
    result$priors[[paste0(method,": Frozen multi NPMLE")]] <- psim_mix(frozen[[method]],FALSE)$prior
    result$priors[[paste0(method,": Frozen multi Unimodal0")]] <- psim_mix(frozen[[method]],TRUE)$prior
    diag_multi[[method]] <- do.call(rbind,diag_multi[[method]])
  }
  result$priors <- c(setNames(initial,paste0(names(initial),": Raw L1")), result$priors)
  result$metrics <- psim_tables(result$priors,truth,realized)
  result$diagnostics_l1 <- diagnostics_l1; result$diagnostics_multi <- do.call(rbind,diag_multi)
  result$trajectories <- trajectories; result$elapsed_this_invocation <- unname(proc.time()["elapsed"]-started)
  result$complete <- TRUE
  psim_save(list(refreshed_l1=refresh,frozen_multi=frozen),file.path(out,"alternative_likelihoods.rds"))
  psim_save(result,file.path(out,"result.rds"))
  write.csv(result$metrics,file.path(out,"metrics.csv"),row.names=FALSE)
  write.csv(result$history,file.path(out,"history.csv"),row.names=FALSE)
  write.csv(result$diagnostics_multi,file.path(out,"multi_diagnostics.csv"),row.names=FALSE)
  write.csv(do.call(rbind,lapply(names(result$priors),function(k) data.frame(method=k,delta=psim_grid(),probability=result$priors[[k]]))),file.path(out,"priors.csv"),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  psim_plot(result,out,cfg$display_plots)
  print(result$metrics,row.names=FALSE); message("Saved simulation: ",out)
  invisible(result)
}

if(isTRUE(getOption("prior_recovery.run",TRUE))) prior_recovery_result <- psim_run(CONFIG)
