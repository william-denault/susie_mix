# Model fitting for paired GTEx-LD simulations. See script/sim/sim_workhorse.R
# for the original benchmark. No method receives the causal SNPs or true delta.

# The original scan, isolated package installations and Slurm workers can
# have different .libPaths(). Look for an exact version before installing.
sd_library_dirs <- function() {
  markers <- c("results_slide_prior_smooth_em_2026-11-19/environment/library.path",
               "experiments/slider_l1_initialization/run_susie_2026-11-19/environment/library.path",
               "data/slider_enrichment_coloc/environment/gwas_R42/library.path")
  saved <- unlist(lapply(markers[file.exists(markers)],readLines,n=1L,warn=FALSE))
  user <- Sys.getenv("USER")
  dirs <- c(Sys.getenv("SLIDER_R_LIBRARY"),saved,
            file.path("small_delta_rcc","library",paste0("R-",getRversion(),"-",R.version$platform)),
            path.expand("~/R/frozen_slider_001_R42"),
            path.expand("~/R/x86_64-pc-linux-gnu-library/4.2"),
            if (nzchar(user)) file.path("/scratch/midway3",user,
              "slider_prior_informed_midway3_packages_2026-11-17_baseline/r_library"),
            "workflows/slider_prior_informed_em/r_library",
            "workflows/slider_online_015_025/r_library/susieR_0.16.6_R4.2",
            Sys.getenv("SUSIER_LIBRARY"),.libPaths())
  dirs <- unlist(strsplit(trimws(dirs),.Platform$path.sep,fixed=TRUE),use.names=FALSE)
  dirs <- dirs[nzchar(dirs) & dir.exists(dirs)]
  unique(normalizePath(dirs,winslash="/"))
}

sd_find_version <- function(paths,pkg,version) {
  roots <- unique(paths[nzchar(paths)])
  libs <- roots[file.exists(file.path(roots,pkg,"Meta","package.rds"))]
  versions <- vapply(libs,function(lib)
    read.dcf(file.path(lib,pkg,"DESCRIPTION"),fields="Version")[1,1],"")
  libs[versions==version]
}

# On Midway, prepending ~/R/.../4.2 can pair a new ggplot2 with an old
# scales. Test each candidate in a separate R process so that a failed
# namespace load cannot contaminate the next attempt or the actual fits.
sd_choose_libraries <- function(slider,susie,need_data_table) {
  frozen <- Sys.getenv("SUSIE_ANALYSIS_R_LIBRARY",path.expand("~/R/frozen_slider_001_R42"))
  frozen <- frozen[nzchar(frozen) & dir.exists(frozen)]
  system <- c(.Library.site,.Library)
  choices <- list(c(slider,system), c(slider,frozen,system),
                  c(frozen,slider,system), c(slider,.libPaths()))
  choices <- unique(lapply(choices,function(paths) {
    paths <- c(susie,paths)
    unique(normalizePath(paths[dir.exists(paths)],winslash="/"))
  }))
  check <- tempfile(fileext=".R")
  on.exit(unlink(check))
  writeLines(c(
    ".libPaths(commandArgs(TRUE),include.site=FALSE)",
    "for (p in c('ggplot2','scales')) {",
    "  path <- find.package(p)",
    "  ver <- read.dcf(file.path(path,'DESCRIPTION'),fields='Version')[1,1]",
    "  message(p,' ',ver,' from ',path)",
    "}",
    "loadNamespace('susieRSlidePrior')",
    "stopifnot(getNamespaceVersion('susieRSlidePrior')=='0.3.0')",
    if (length(susie)) "stopifnot(getNamespaceVersion(loadNamespace('susieR'))=='0.14.2')",
    if (need_data_table) "loadNamespace('data.table')"
  ),check)
  exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  errors <- character()
  for (paths in choices) {
    log <- suppressWarnings(system2(exe,c("--vanilla",shQuote(check),shQuote(paths)),
                                    stdout=TRUE,stderr=TRUE))
    if (is.null(attr(log,"status"))) {
      message(paste(grep("^(scales|ggplot2) ",log,value=TRUE),collapse="\n"))
      return(paths)
    }
    errors <- c(errors,paste(c(paste(paths,collapse=.Platform$path.sep),log),collapse="\n"))
  }
  stop("No compatible R libraries. Set SUSIE_ANALYSIS_R_LIBRARY to a working ",
       "ggplot2/scales library. Fresh R checks:\n",paste(errors,collapse="\n\n"))
}

sd_install_susie <- function(bundle,lib,paths) {
  src <- file.path(bundle,"vendor","susieR_0.14.2.tar.gz")
  if (!file.exists(src) || unname(tools::md5sum(src))!="5c0d772a65d97eb25cc7aa21760261de")
    stop("Missing or changed susieR 0.14.2 source. Extract the complete RCC bundle.")
  if (file.exists(file.path(lib,"susieR")))
    stop("Unexpected package in the private library ",lib,". Extract a fresh copy of the bundle.")
  dir.create(lib,recursive=TRUE,showWarnings=FALSE,mode="0700")
  lib <- normalizePath(lib,winslash="/",mustWork=TRUE)
  message("Installing bundled susieR 0.14.2 offline in ",lib)
  old <- Sys.getenv(c("R_LIBS","R_LIBS_USER","R_LIBS_SITE"),unset=NA_character_)
  on.exit({
    if (anyNA(old)) Sys.unsetenv(names(old)[is.na(old)])
    if (any(!is.na(old))) do.call(Sys.setenv,as.list(old[!is.na(old)]))
  })
  Sys.setenv(R_LIBS=paste(unique(c(lib,paths)),collapse=.Platform$path.sep),
             R_LIBS_USER=lib,R_LIBS_SITE=lib)
  windows <- .Platform$OS.type=="windows"
  exe <- file.path(R.home("bin"),if (windows) "Rcmd.exe" else "R")
  cmd <- c(if (!windows) "CMD","INSTALL","--no-multiarch","--no-docs","--no-help",
           "--no-demo","--no-html","-l",lib,src)
  status <- system2(exe,vapply(cmd,shQuote,""))
  if (status!=0L || !length(sd_find_version(lib,"susieR","0.14.2")))
    stop("Offline setup failed. See R CMD INSTALL output above. Libraries searched:\n",
         paste(paths,collapse="\n"))
  lib
}

sd_load_models <- function(bundle=NULL,setup=FALSE,libraries=NULL,need_data_table=FALSE) {
  # Workers only use paths from the successful submission. Never install
  # during an array job or change the user's R startup configuration.
  if (!is.null(libraries)) {
    if (!all(dir.exists(libraries))) stop("A library from the submission is unavailable: ",
        paste(libraries[!dir.exists(libraries)],collapse=", "))
    .libPaths(libraries,include.site=FALSE)
  } else {
    private <- if (!is.null(bundle)) file.path(bundle,"library",
        paste0("R-",getRversion(),"-",R.version$platform)) else character()
    paths <- sd_library_dirs()
    slider <- sd_find_version(paths,"susieRSlidePrior","0.3.0")
    if (!length(slider)) stop("Cannot find susieRSlidePrior 0.3.0. Set SLIDER_R_LIBRARY ",
       "to the directory containing the original scan package. Searched:\n",paste(paths,collapse="\n"))
    susie <- head(sd_find_version(c(private,Sys.getenv("SUSIER_LIBRARY"),paths),
                                 "susieR","0.14.2"),1L)
    base <- sd_choose_libraries(slider[1],susie,need_data_table)
    if (!length(susie) && setup && length(private))
      susie <- sd_install_susie(bundle,private,base)
    if (!length(susie)) stop("Cannot find susieR 0.14.2. Run preflight from the updated bundle.")
    .libPaths(unique(c(susie,base)),include.site=FALSE)
  }
  expected <- c(susieR="0.14.2",susieRSlidePrior="0.3.0")
  for (pkg in names(expected)) {
    suppressPackageStartupMessages(loadNamespace(pkg))
    found <- as.character(getNamespaceVersion(pkg))
    if (found!=expected[[pkg]]) stop(pkg," ",found," was loaded, expected ",
      expected[[pkg]],". Start a fresh Rscript --vanilla process.")
    message(pkg," ",found," from ",getNamespaceInfo(pkg,"path"))
  }
  if (!all(c("delta_grid","delta_prior","min_obs") %in% names(formals(susieRSlidePrior::susie))))
    stop("Use the fixed-prior susieRSlidePrior 0.3.0 installation from the GTEx scan.")
  expected
}

# A sampled minimum below the cutoff rules out a whole CS, but a sampled
# minimum above the cutoff does not certify it. Complete the minimum for
# every surviving large CS. Blocks bound memory even at dense GTEx loci.
# For Slider, reconstruct each component's own fitted columns in precisely
# the form used by susieRSlidePrior 0.3.0 get_cs.slide_individual().
sd_exact_min <- function(X, ids, delta = NULL, threshold = .5, block = 128L) {
  columns <- function(j) {
    G <- X[, j, drop = FALSE]
    if (is.null(delta)) return(G)
    G + sweep(1 * (G == 1), 2, delta[j], "*")
  }
  batches <- split(ids, ceiling(seq_along(ids) / block))
  value <- 1
  for (i in seq_along(batches)) {
    A <- columns(batches[[i]])
    for (j in seq_len(i)) {
      B <- if (j == i) A else columns(batches[[j]])
      value <- min(value, abs(cor(A, B)))
      if (!is.finite(value)) stop("Invalid CS correlation in a fitted predictor.")
      if (value < threshold) return(value)   # early exit only for rejected sets
    }
  }
  value
}

sd_check_purity <- function(fit, X, common, slider = FALSE) {
  s <- fit$sets
  large <- which(lengths(s$cs) > common$n_purity)
  if (!length(large)) return(fit)
  p <- s$purity[, "min.abs.corr"]
  for (i in large) {
    delta <- if (slider) fit$delta[s$cs_index[i], ] else NULL
    p[i] <- sd_exact_min(X, s$cs[[i]], delta, common$min_abs_corr)
  }
  keep <- which(p >= common$min_abs_corr)
  keep <- keep[order(p[keep], decreasing = TRUE)]
  # The mean and median from the initial screen are not full-set estimates.
  s$purity[large, ] <- NA_real_
  s$purity$min.abs.corr <- p
  s$purity <- s$purity[keep, , drop = FALSE]
  s$cs_index <- s$cs_index[keep]
  s$cs <- s$cs[keep]
  s$coverage <- vapply(seq_along(s$cs), function(i)
    sum(fit$alpha[s$cs_index[i], s$cs[[i]]]), numeric(1))
  fit$sets <- s
  if (slider) fit$delta_cs <- NULL # use alpha_delta and retained cs_index
  fit
}

# All additive SNPs have passed the common genotype QC. Recessive and dominant
# predictors have their own count and variance filters. Use the default uniform
# prior over retained SNP-coding pairs, as in the previous simulations.
sd_mix_fit <- function(X, y, common, min_count, snp_first = FALSE) {
  n <- nrow(X)
  rec <- colSums(X == 2)
  dom <- colSums(X >= 1)
  r <- which(rec >= min_count & rec < n)
  d <- which(dom >= min_count & dom < n)
  map <- c(seq_len(ncol(X)), r, d)
  Z <- cbind(X, X[,r,drop=FALSE] == 2, X[,d,drop=FALSE] >= 1)
  colnames(Z) <- paste0("predictor_", seq_len(ncol(Z)))
  # Check the fixed initial weights before combining alternative codings by SNP.
  flat <- rep(1 / ncol(Z), ncol(Z))
  fit <- do.call(susieR::susie, c(list(X = Z, y = y, prior_weights = flat), common))
  stopifnot(isTRUE(all.equal(as.numeric(fit$pi), flat, tolerance = 1e-12)))
  fit <- sd_check_purity(fit, Z, common)
  if (snp_first) {
    coding <- rep(c("additive","recessive","dominant"), c(ncol(X),length(r),length(d)))
    bio <- mix_snp_fit(fit, map, coding, X, coverage = common$coverage,
                       min_abs_corr = common$min_abs_corr, early_stop = TRUE)
    # Keep the old selection on the identical fit for a paired sensitivity analysis.
    old <- susieR::susie_get_cs(fit, coverage=common$coverage, use_rfast=FALSE)$cs
    old <- lapply(old, function(j) sort(unique(as.integer(map[j]))))
  }

  # Purity and the 95% sets are calculated on the fitted coding columns.
  # Map their members to distinct biological SNPs *after* selection.
  sets <- fit$sets
  sets$cs <- lapply(sets$cs, function(j) unique(map[j]))
  # Combine coding mass within each component before calculating each SNP PIP.
  # The additive block comes first, fixing the order of groups in rowsum().
  fit$alpha <- t(rowsum(t(fit$alpha), map, reorder = FALSE))
  colnames(fit$alpha) <- colnames(X)
  pip <- susieR::susie_get_pip(fit)
  names(pip) <- colnames(X)
  legacy <- list(sets = sets, alpha = fit$alpha, pip = pip, V = fit$V,
                 sigma2 = fit$sigma2, elbo = fit$elbo, niter = fit$niter, converged = fit$converged)
  if (!snp_first) return(legacy)
  stopifnot(max(abs(legacy$alpha-bio$alpha)) < 1e-10,
            max(abs(as.numeric(legacy$pip)-as.numeric(bio$pip))) < 1e-8)
  legacy$all_cs <- old
  bio$legacy <- legacy
  bio
}

# Return biological-SNP indices and PIPs for all three fits. The Slider fit
# retains alpha_delta[component, SNP, grid] for CS and SNP sign diagnostics.
sd_fit_models <- function(X, y, prior, settings = list()) {
  s <- modifyList(list(L = 10L, standardize = TRUE, estimate_prior_method = "optim",
                       min_obs = 5L, coverage = .95, min_abs_corr = .5,
                       n_purity = 100L, max_iter = 1000L, tol = 1e-3, mix = TRUE),
                  settings)
  grid <- seq(-1, 1, length.out = 17L)
  stopifnot(is.matrix(X), is.numeric(X), nrow(X) == length(y), ncol(X) > 0L,
            all(X %in% 0:2), is.numeric(y), all(is.finite(y)), var(y) > 0,
            is.numeric(prior), length(prior) == length(grid),
            all(is.finite(prior) & prior >= 0), abs(sum(prior) - 1) < 1e-6,
            s$n_purity >= 2L, s$n_purity == as.integer(s$n_purity),
            is.logical(s$mix), length(s$mix) == 1L, !is.na(s$mix))
  storage.mode(X) <- "double"
  if (is.null(colnames(X))) colnames(X) <- paste0("snp_", seq_len(ncol(X)))
  y <- as.numeric(y)
  common <- list(L = min(s$L, ncol(X)), standardize = s$standardize,
                 estimate_prior_method = s$estimate_prior_method, coverage = s$coverage,
                 min_abs_corr = s$min_abs_corr, n_purity = s$n_purity,
                 max_iter = s$max_iter, tol = s$tol)
  xy <- c(list(X = X, y = y), common)
  additive <- do.call(susieR::susie, xy)
  # The fixed prior can be uniform or tissue-specific. Never round true deltas.
  if (identical(s$profile, "uniform"))
    stopifnot(all(prior == 1/length(grid)), isTRUE(s$mix))
  slider <- do.call(susieRSlidePrior::susie,
                    c(xy, list(min_obs = s$min_obs, delta_grid = grid,
                               delta_prior = as.numeric(prior / sum(prior)))))
  additive$call <- slider$call <- NULL
  stopifnot(identical(dim(slider$alpha_delta), c(dim(slider$alpha), length(grid))),
            all(slider$delta_grid == grid), length(slider$delta_forced) == ncol(X))
  if (identical(s$profile, "uniform"))
    stopifnot(isTRUE(all.equal(as.numeric(slider$delta_prior), rep(1/17,17), tolerance=1e-12)),
              isTRUE(all.equal(as.numeric(slider$pi), rep(1/ncol(X),ncol(X)), tolerance=1e-12)))
  models <- list(additive = sd_check_purity(additive, X, common),
                 slider = sd_check_purity(slider, X, common, slider = TRUE))
  if (s$mix) models$mix <- sd_mix_fit(X, y, common, s$min_obs, isTRUE(s$mix_snp_first))
  for (f in models) {
    stopifnot(length(f$pip) == ncol(X), all(is.finite(f$pip)),
              all(f$pip >= -1e-8 & f$pip <= 1 + 1e-8),
              length(f$sets$cs_index) == length(f$sets$cs),
              all(unlist(f$sets$cs, use.names = FALSE) %in% seq_len(ncol(X))))
  }
  models
}
