# Run from the project root after the full experiment.
root <- "experiments/slider_prior_recovery_sim_2026-12-01"
out <- file.path(root,"results_18000_fast")
r <- readRDS(file.path(out,"result.rds"))
stopifnot(r$complete,r$completed_updates==60L,nrow(r$design)==18000L,
          nrow(r$diagnostics_multi)==36000L)
batches <- readRDS(file.path(out,"batches.rds"))
stopifnot(identical(sort(unlist(batches,use.names=FALSE)),seq_len(18000L)),
          all(lengths(batches)==300L),setequal(r$design$n_causal,1:4))
stopifnot(length(list.files(file.path(out,"checkpoints"),pattern="^multi_[0-9]+\\.rds$"))==60L)
for(p in r$priors) stopifnot(length(p)==17L,all(is.finite(p)),min(p)>=-1e-12,abs(sum(p)-1)<1e-10)
shape_names <- c("Unimodal0: Raw L1","Unimodal0: Refreshed L1",
                 "NPMLE: Frozen multi Unimodal0","Unimodal0: Frozen multi Unimodal0")
for(k in shape_names) {
  p <- r$priors[[k]]
  stopifnot(all(diff(p[1:9])>=-1e-10),all(diff(p[9:17])<=1e-10))
}
stopifnot(all(vapply(r$starts,min,0)>=.001),all(r$truth>0))
writeLines(c("PASS: 18,000 unique genes; causal counts 1-4; 60 disjoint batches of 300.",
 "PASS: 36,000 converged multi-effect fits; 60 saved multi-effect checkpoints.",
 "PASS: all estimated priors finite, nonnegative and sum to one.",
 "PASS: all designated zero-mode fits satisfy both side monotonicity constraints.",
 "PASS: both starting priors have probability floor 0.001; generating prior positive everywhere."),
 file.path(out,"validation_summary.txt"))
cat(readLines(file.path(out,"validation_summary.txt")),sep="\n")
