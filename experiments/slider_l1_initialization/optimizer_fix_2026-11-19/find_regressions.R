baseline <- "experiments/slider_l1_initialization/dist/slider_l1_initialization_midway3_2026-11-19/l1_core.R"
source(baseline)
dir.create("tmp/l1_optimizer_regressions",recursive=TRUE,showWarnings=FALSE)
found <- integer()
for(seed in 1:350) {
  set.seed(193000+seed)
  n <- c(55L,80L,140L,300L)[1+seed%%4];p <- c(25L,100L,300L)[1+seed%%3]
  X <- matrix(rbinom(n*p,2,rep(runif(p,.06,.45),each=n)),n,p)
  if(seed%%3==0)X[,2:5] <- X[,1]
  colnames(X) <- paste0("s",seq_len(p))
  beta <- c(0,.05,.2,.5,1)[1+seed%%5]
  y <- beta*(X[,1]+c(-.75,0,.25,.75)[1+seed%%4]*(X[,1]==1))+rnorm(n)
  s <- l1_statistics(X,y)
  ans <- tryCatch(l1_fit_variances(s),error=identity)
  if(inherits(ans,"error")) {
    saveRDS(list(seed=seed,s=s,error=conditionMessage(ans)),sprintf("tmp/l1_optimizer_regressions/case_%03d.rds",seed))
    found <- c(found,seed);cat("OLD FAILURE",seed,conditionMessage(ans),"\n");flush.console()
  }
  if(length(found)>=8L)break
}
cat("Reproduced failures:",paste(found,collapse=","),"\n")
