# Run from the project root with an extracted bundle. No GTEx genotypes required.
folder <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "delta_paired"
for(f in c("design","genotypes","paired","uniform","metrics","summaries"))
  source(file.path(folder,paste0(f,".R")))
p <- paired_reference(folder)
p$design <- paired_design(p$settings)
stopifnot(nrow(p$design)==140, nrow(p$loci)==400, nrow(p$priors)==21,
          !any(p$loci$prior_tissue=="Kidney"),sum(p$loci$reassigned)==23L)
# Check both reporting paths on the archived records. A duplicate reference
# arm stands in for NPMLE and must be ignored by the archive comparison.
original <- readRDS(p$reference$file)
test <- lapply(original,function(z) {
  n <- subset(z,method=="slider")
  z$method[z$method=="slider"] <- "uniform"
  a <- rbind(z,n)
  a[order(a$rep_id,a$cell),]
})
for (pilot in c(FALSE,TRUE)) {
  if (pilot) {
    p$loci <- p$loci[1:2,]
    p$design <- paired_design(p$settings,TRUE)
    test <- lapply(test,function(z)subset(z,rep_id<3 & cell %in% p$design$cell))
  }
  compare_archived(p,test$performance,test$effects,tempdir())
  a <- read.csv(file.path(tempdir(),"archived_uniform_checks.csv"))
  stopifnot(all(a$paired_datasets==if(pilot) 14 else 49600),all(a$changed_cs==0),
            all(a$changed_covered==0),all(a$changed_recoveries==0),
            all(a$max_abs_causal_pip_change==0))
}
message("Archive alignment checks passed.")
