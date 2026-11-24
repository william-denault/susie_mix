# Check the shipped smoke validator against the actual native fit outputs.
source(file.path(bundle,"check_smoke.R"));check_native_smoke(root)
stopifnot(all(x$row_metadata$fit_method=="susie_slider_L1_EM"),all(x$row_metadata$fit_converged))
# A row from the old optimizer must never pass the new report's checks.
gene_file <- file.path(root,"genes/gene_000001/gene_likelihoods.rds")
receipt_file <- file.path(root,"genes/gene_000001/DONE.tsv")
original_gene <- readBin(gene_file,"raw",n=file.info(gene_file)$size)
original_receipt <- readBin(receipt_file,"raw",n=file.info(receipt_file)$size)
bad <- readRDS(gene_file);bad$fit_method <- "legacy_L1_direct_ML";saveRDS(bad,gene_file)
rc <- read.delim(receipt_file);rc$likelihood_md5 <- ia_md5(gene_file)
write.table(rc,receipt_file,sep="\t",quote=FALSE,row.names=FALSE)
reject(make_report(root,report,"smoke"))
writeBin(original_gene,gene_file);writeBin(original_receipt,receipt_file)
# A legacy completed tissue checkpoint is also rejected on attempted reuse.
cpfile <- file.path(root,"genes/gene_000001/checkpoint.rds")
original_cp <- readBin(cpfile,"raw",n=file.info(cpfile)$size)
cp <- readRDS(cpfile);cp$tissues[[1]]$summary$fit_method <- "legacy_L1_direct_ML"
saveRDS(cp,cpfile);reject(e$worker(1L));writeBin(original_cp,cpfile)
