a <- commandArgs(TRUE)
p <- normalizePath(a[1], winslash="/", mustWork=TRUE)
b <- file.path(p, "workflows/slider_online_015_025")
plan <- read.csv(file.path(b, "stages.csv"), stringsAsFactors=FALSE)
warm <- file.path(p, "results_slide_prior_em/iteration_024/results/warm.rds")
prior <- file.path(p, "results_slide_prior_em/iteration_024/priors.csv")
latest <- data.frame(gene=paste0("gene", 1:18263), path=warm, priors=prior,
                     md5=unname(tools::md5sum(warm)), iteration=24L)
priors <- data.frame(tissue=c("Kidney", "Muscle"), probability=c(1,1))
st <- list(stage=4L, latest=latest, priors=priors)
saveRDS(st, file.path(b,"state.rds"))
saveRDS(list(genes=latest$gene), file.path(b,"model.rds"))
for (j in 1:4) {
  d <- file.path(b, plan$directory[j])
  dir.create(d, recursive=TRUE, showWarnings=FALSE)
  write.csv(priors, file.path(d,"history.csv"), row.names=FALSE)
}
d <- file.path(b, plan$directory[5])
dir.create(d, recursive=TRUE, showWarnings=FALSE)
x <- list(stage=5L, warm=latest[1:299,],
          previous_state_md5=unname(tools::md5sum(file.path(b,"state.rds"))))
saveRDS(x, file.path(d,"input.rds"))
write.csv(priors, file.path(d,"start_history.csv"), row.names=FALSE)
