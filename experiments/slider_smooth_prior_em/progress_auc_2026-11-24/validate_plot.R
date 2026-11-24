script <- "output/plot_slider_progress_auc_2026-11-24.R"
expr <- parse(script)
helper <- which(vapply(expr,function(z)is.call(z) && identical(z[[1]],as.name("<-")) &&
  identical(z[[2]],as.name("tail_probability_auc")),logical(1)))
stopifnot(length(helper)==1L)
eval(expr[[helper]])
x <- seq(-1,1,length.out=17)
thresholds <- c(0,.01,.125,.35,.5,.99,1,1.1)
near <- function(a,b)stopifnot(max(abs(a-b))<1e-12)
# Analytic checks at grid and non-grid thresholds, plus boundaries.
near(vapply(thresholds,function(t)tail_probability_auc(x,rep(1,17),t),numeric(1)),
     pmax(0,1-thresholds))
near(vapply(thresholds,function(t)tail_probability_auc(x,1-abs(x),t),numeric(1)),
     pmax(0,1-thresholds)^2)
near(vapply(thresholds,function(t)tail_probability_auc(x,pmax(x,0),t),numeric(1)),
     pmax(0,1-thresholds^2))
near(tail_probability_auc(x,rep(1,17),.35),tail_probability_auc(x,rep(1/17,17),.35))
reject <- function(value)stopifnot(inherits(tryCatch({force(value);NULL},error=identity),"error"))
reject(tail_probability_auc(x,rep(0,17),.5))
reject(tail_probability_auc(x,rep(1,17),-.1))
reject(tail_probability_auc(x,rep(NA_real_,17),.5))
reject(tail_probability_auc(rev(x),rep(1,17),.5))
cat("PASS: uniform, triangular and asymmetric analytic tails; off-grid boundaries; scale invariance; invalid-input checks.\n")

# Exercise the complete script against the supplied local history, without editing it.
# The local snapshot is from pass 000, so select all passes only for this test.
run <- new.env(parent=globalenv())
work <- tempfile("auc_plot_",tmpdir="tmp");dir.create(work)
png(file.path(work,"plot_%02d.png"),width=1800,height=1200,res=150)
for (z in expr) {
  if(is.call(z) && identical(z[[1]],as.name("<-"))) {
    name <- as.character(z[[2]])
    if(length(name)==1L && name=="root") {run$root <- normalizePath("temp",winslash="/");next}
    if(length(name)==1L && name=="plot_iterations") {run$plot_iterations <- 0:3;next}
    if(length(name)==1L && name=="tissues_to_plot") {run$tissues_to_plot <- "Adipose Tissue";next}
  }
  eval(z,envir=run)
}
dev.off()
stopifnot(all(run$latest_tail_mass$tail_mass>=0 & run$latest_tail_mass$tail_mass<=1))
cat("PASS: complete plotting script executed; latest tissue estimates stay in [0,1].\n")
cat("Preview folder:",normalizePath(work,winslash="/"),"\n")
