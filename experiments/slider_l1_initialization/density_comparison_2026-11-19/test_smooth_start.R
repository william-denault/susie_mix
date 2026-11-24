# Local fixture validation. No RCC data or workflow state is modified.
script <- "experiments/slider_l1_initialization/density_comparison_2026-11-19/load_smooth_start.R"
expr <- parse(script)
stopifnot(identical(vapply(expr[1:3], function(e) as.character(e[[2]]), character(1)),
                    c("root", "p_cutoff", "floor_divisor")))
fixture <- readRDS("tmp/density_validation_d0243ba9469a/native_comparison/density_comparison.rds")
work <- tempfile("smooth_floor_validation_", "tmp"); dir.create(work)
directory <- file.path(work,"density_comparison/all_genes_20261119_120000")
dir.create(directory,recursive=TRUE)
# Include exact zeros to test the guaranteed bound, rather than just positivity.
first <- fixture$weights$model == "Smooth" & fixture$weights$tissue == fixture$settings$tissues[1]
fixture$weights$fitted_mass[first] <- c(rep(0,8),1,rep(0,8))
fixture$weights$starting_weight[first] <- .95*fixture$weights$fitted_mass[first]+.05/17
saveRDS(fixture,file.path(directory,"density_comparison.rds"))
# A newer file at a different p cutoff must not be selected.
other <- file.path(work,"density_comparison/p_lt_1e-03_20261119_130000")
dir.create(other)
wrong <- fixture; wrong$settings$p_cutoff <- 1e-3
saveRDS(wrong,file.path(other,"density_comparison.rds"))
pdf(file.path(work,"printed_plots.pdf"))
for (divisor in c(5,10)) {
  e <- new.env(parent=globalenv())
  e$root <- work; e$p_cutoff <- NULL; e$floor_divisor <- divisor
  eval(expr[-(1:3)],envir=e)
  stopifnot(abs(e$prior[1,1]-1/(17*divisor)) < 1e-14,
    abs(e$prior[1,9]-(1-1/divisor+1/(17*divisor))) < 1e-14,
    max(abs(rowSums(e$prior)-1)) < 1e-14,
    identical(e$comparison$settings$p_cutoff,NULL))
  csv <- read.csv(paste0(e$prefix,".csv"))
  stopifnot(identical(names(csv),c("tissue",sprintf("w_%02d",1:17))),
    max(abs(as.matrix(csv[,-1])-e$prior)) < 1e-14)
  saved <- readRDS(paste0(e$prefix,".rds"))
  stopifnot(identical(saved$prior,e$prior), identical(saved$delta_grid,seq(-1,1,length.out=17)))
}
dev.off()
e$p_cutoff <- 1e-2
err <- tryCatch(eval(expr[-(1:3)],envir=e),error=identity)
stopifnot(inherits(err,"error"),grepl("No saved comparison",conditionMessage(err)))
fixture$diagnostics$accepted[fixture$diagnostics$model=="Smooth"][1] <- FALSE
saveRDS(fixture,file.path(directory,"density_comparison.rds"))
e$p_cutoff <- NULL
err <- tryCatch(eval(expr[-(1:3)],envir=e),error=identity)
stopifnot(inherits(err,"error"),grepl("Smooth fits unavailable",conditionMessage(err)))
cat("PASS: 10%/20% blends, exact lower bounds, no double blend, normalized exports, cutoff selection, rejected-fit handling and plots.\n")
cat("Artifacts:",work,"\n")
