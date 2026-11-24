# Each exported column also agrees with the actual package at a point-mass delta
# prior, using frozen variances and the uniform prior on every SNP.
set.seed(7501);X <- matrix(rbinom(90*15,2,.3),90,15);colnames(X) <- paste0("q",1:15)
y <- .8*(X[,4]+.5*(X[,4]==1))+rnorm(90)
column_test <- suppressMessages(l1_scan(X,y))
for(k in seq_along(l1_grid())) {
  delta_prior <- rep(0,17);delta_prior[k] <- 1
  frozen <- suppressMessages(susieRSlidePrior::susie(X,y,L=1,standardize=FALSE,min_obs=0,
    prior_weights=rep(1/ncol(X),ncol(X)),
    scaled_prior_variance=column_test$row$V/var(y),residual_variance=column_test$row$sigma2,
    estimate_prior_variance=FALSE,estimate_residual_variance=FALSE,
    delta_grid=l1_grid(),delta_prior=delta_prior,max_iter=20,tol=1e-8,coverage=NULL))
  stopifnot(abs(as.numeric(frozen$lbf)-column_test$row[[l1_columns("log_BF_")[k]]])<1e-8)
}
cat("PASS: each of 17 gene-level likelihood columns matches the actual package with frozen variances.\n")
