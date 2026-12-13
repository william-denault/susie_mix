.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
root <- "experiments/slider_prior_recovery_sim_2026-12-01"
rows <- list()
for(b in 1:5) {
  a <- readRDS(file.path(root,"results_18000/checkpoints",sprintf("multi_%03d.rds",b)))
  z <- readRDS(file.path(root,"results_18000_fast/checkpoints",sprintf("multi_%03d.rds",b)))
  stopifnot(identical(vapply(a$results,`[[`,integer(1),"gene"),vapply(z$results,`[[`,integer(1),"gene")))
  for(method in c("NPMLE","Unimodal0")) {
    errors <- vapply(seq_along(a$results),function(i) {
      x <- a$results[[i]]$methods[[method]]; y <- z$results[[i]]$methods[[method]]
      c(count=max(abs(x$counts-y$counts)),refresh=max(abs(x$refreshed-y$refreshed)),
        conditional=max(abs(x$conditional-y$conditional)),sigma=abs(x$diagnostics$sigma2-y$diagnostics$sigma2),
        elbo=abs(x$diagnostics$elbo-y$diagnostics$elbo))
    },numeric(5))
    rows[[length(rows)+1]] <- data.frame(batch=b,method,t(apply(errors,1,max)))
  }
}
table <- do.call(rbind,rows); print(table)
stopifnot(all(as.matrix(table[,3:ncol(table)])<1e-6))
write.csv(table,file.path(root,"batch_backend_validation.csv"),row.names=FALSE)
cat("PASS: 1,500 actual genes x two paths matched between native and fast backends.\n")
