# Research verification, not a production fitter or cluster launcher.
#
# For one selected component per gene, holding all other q factors and all
# variances fixed, the profiled ELBO is (up to a constant)
#   sum_g log(sum_k B[g,k] pi[k]) + sum_k C[k] log(pi[k]),
# where C contains posterior slider counts of EVERY unselected active factor.
# With pi = A %*% theta, this is exactly mixsqp on rbind(B %*% A, A),
# with weights c(rep(1,G), C). A=I gives a free grid prior.
#
# This script computes the full Gaussian ELBO independently from its expected
# squared residuals and categorical/normal KLs. It checks the profile identity,
# ascent, forced-additive SNPs, exactly zero variances, a smooth prior family,
# variance M-steps, and the reduction to the L=1 likelihood fit.
# Sources: Wang et al. (2020), Appendix B, https://pmc.ncbi.nlm.nih.gov/articles/PMC10201948/
#          https://stephenslab.github.io/mixsqp/reference/mixsqp.html

stopifnot(requireNamespace("mixsqp", quietly=TRUE))
outdir <- "experiments/slider_l10_mixsqp_elbo_2026-11-20"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
grid <- seq(-1, 1, length.out=17L)
K <- length(grid)
lse <- function(x) { m <- max(x); if(!is.finite(m)) return(m); m+log(sum(exp(x-m))) }
near <- function(x,y,tol=2e-8) stopifnot(max(abs(x-y)) < tol)

make_gene <- function(seed, L=10L, forced=FALSE, zeros=FALSE) {
  set.seed(seed)
  n <- 70L; p <- 12L
  G <- matrix(rbinom(n*p,2,.35),n,p)
  # Correlated candidates exercise cross-component residual coupling.
  copy <- runif(n) < .85
  G[copy,2] <- G[copy,1]
  Gc <- scale(G,center=TRUE,scale=FALSE)
  Hc <- scale(1*(G==1),center=TRUE,scale=FALSE)
  fixed <- if(forced) c(3L,7L) else integer()
  states <- do.call(rbind,lapply(seq_len(p),function(j) {
    kk <- if(j %in% fixed) 0L else seq_len(K)
    data.frame(j=j,k=kk)
  }))
  delta <- ifelse(states$k==0L,0,grid[pmax(1L,states$k)])
  Z <- Gc[,states$j,drop=FALSE] + sweep(Hc[,states$j,drop=FALSE],2,delta,"*")
  y <- 1.4*(Gc[,1]+.5*Hc[,1]) - 1.2*(Gc[,5]-.75*Hc[,5]) + rnorm(n)
  y <- y-mean(y)
  V <- rep(.35,L)
  if(zeros && L>2L) V[3:L] <- 0
  list(G=G,Z=Z,xx=colSums(Z^2),y=y,n=n,p=p,L=L,states=states,
       V=V,sigma2=1.1,base=rep(1/p,nrow(states)),q=vector("list",L))
}

state_prior <- function(g,pi) {
  pr <- g$base
  use <- g$states$k>0
  pr[use] <- pr[use]*pi[g$states$k[use]]
  pr
}

factor_from <- function(g,l,pi,r) {
  if(g$V[l]==0) return(list(a=numeric(ncol(g$Z)),mu=numeric(ncol(g$Z)),
    s=numeric(ncol(g$Z)),f=numeric(g$n),second=0))
  V <- g$V[l]; t <- drop(crossprod(g$Z,r))
  s <- V*g$sigma2/(g$sigma2+V*g$xx)
  mu <- V*t/(g$sigma2+V*g$xx)
  logbf <- .5*(V*t^2/(g$sigma2*(g$sigma2+V*g$xx))-log1p(V*g$xx/g$sigma2))
  loga <- log(state_prior(g,pi))+logbf
  a <- exp(loga-lse(loga))
  list(a=a,mu=mu,s=s,f=drop(g$Z%*%(a*mu)),second=sum(a*(s+mu^2)*g$xx))
}

initialize <- function(g,pi) {
  for(l in seq_len(g$L)) {
    if(g$V[l]==0) g$q[[l]] <- factor_from(g,l,pi,g$y) else {
      a <- state_prior(g,pi)
      g$q[[l]] <- list(a=a,mu=rep(0,length(a)),s=rep(g$V[l],length(a)),
                      f=numeric(g$n),second=sum(a*g$V[l]*g$xx))
    }
  }
  # Ordinary sequential IBSS supplies a realistic, feasible initial q.
  for(pass in 1:3) for(l in seq_len(g$L)) {
    other <- Reduce(`+`,lapply(g$q[-l],`[[`,"f"),init=numeric(g$n))
    g$q[[l]] <- factor_from(g,l,pi,g$y-other)
  }
  g
}

erss <- function(g) {
  fitted <- Reduce(`+`,lapply(g$q,`[[`,"f"))
  sum((g$y-fitted)^2)+sum(vapply(g$q,function(q)q$second-sum(q$f^2),numeric(1)))
}

gene_elbo <- function(g,pi) {
  # R's pi constant is shadowed by the prior argument; use acos(-1).
  ans <- -.5*(g$n*log(2*acos(-1)*g$sigma2)+erss(g)/g$sigma2)
  prior <- state_prior(g,pi)
  for(l in which(g$V>0)) {
    q <- g$q[[l]]; use <- q$a>0
    catkl <- sum(q$a[use]*(log(q$a[use])-log(prior[use])))
    normkl <- .5*sum(q$a*((q$s+q$mu^2)/g$V[l]-1+log(g$V[l]/q$s)))
    ans <- ans-catkl-normkl
  }
  ans
}
elbo <- function(genes,pi) sum(vapply(genes,gene_elbo,numeric(1),pi=pi))

counts <- function(g,l) {
  ans <- numeric(K)
  if(g$V[l]==0) return(ans)
  for(k in seq_len(K)) ans[k] <- sum(g$q[[l]]$a[g$states$k==k])
  ans
}

profile_rows <- function(genes,l) {
  B <- matrix(NA_real_,length(genes),K)
  C <- numeric(K); residuals <- vector("list",length(genes))
  for(i in seq_along(genes)) {
    g <- genes[[i]]
    residuals[[i]] <- g$y-Reduce(`+`,lapply(g$q[-l],`[[`,"f"),init=numeric(g$n))
    for(h in setdiff(seq_len(g$L),l)) C <- C+counts(g,h)
    if(g$V[l]==0) { B[i,] <- 1; next }
    V <- g$V[l]; t <- drop(crossprod(g$Z,residuals[[i]]))
    logbf <- .5*(V*t^2/(g$sigma2*(g$sigma2+V*g$xx))-log1p(V*g$xx/g$sigma2))
    logs <- vapply(seq_len(K),function(k) {
      # Forced-additive states have prior-independent mass. On the simplex
      # their contribution can be repeated in every column of the B row.
      use <- g$states$k %in% c(0L,k)
      lse(log(g$base[use])+logbf[use])
    },numeric(1))
    B[i,] <- exp(logs-max(logs))
  }
  list(B=B,C=C,residuals=residuals)
}

profile_value <- function(B,C,pi) {
  use <- C>0
  sum(log(drop(B%*%pi)))+sum(C[use]*log(pi[use]))
}

solve_profile <- function(B,C,A,theta) {
  use <- C>0
  M <- rbind(B%*%A,A[use,,drop=FALSE])
  w <- c(rep(1,nrow(B)),C[use])
  # The package needs its numerical epsilon when SQP trial steps hit the zero
  # entries in count rows. Acceptance below uses the EXACT unregularized
  # objective; epsilon is not added to the model prior or the ELBO.
  fit <- mixsqp::mixsqp(M,w=w,x0=theta,control=list(verbose=FALSE,tol.svd=0,eps=1e-15,
    convtol.sqp=1e-10,convtol.activeset=1e-12,zero.threshold.solution=0,
    zero.threshold.searchdir=0,maxiter.sqp=2000L))
  stopifnot(grepl("^converged",fit$status),all(fit$x>=0),abs(sum(fit$x)-1)<1e-8)
  theta_new <- fit$x/sum(fit$x)
  old <- profile_value(B,C,drop(A%*%theta))
  new <- profile_value(B,C,drop(A%*%theta_new))
  # An actual implementation should reject/retry a decreasing solver result.
  stopifnot(new>=old-2e-8)
  list(theta=theta_new,gain=new-old)
}

update_block <- function(genes,l,A,theta) {
  pi_old <- drop(A%*%theta)
  old <- elbo(genes,pi_old)
  prof <- profile_rows(genes,l)
  # Profiling at the old prior can only improve the selected factors.
  old_profile_genes <- genes
  for(i in seq_along(genes)) old_profile_genes[[i]]$q[[l]] <-
    factor_from(genes[[i]],l,pi_old,prof$residuals[[i]])
  old_profile <- elbo(old_profile_genes,pi_old)
  stopifnot(old_profile>=old-2e-8)
  solution <- solve_profile(prof$B,prof$C,A,theta)
  pi_new <- drop(A%*%solution$theta)
  for(i in seq_along(genes)) genes[[i]]$q[[l]] <-
    factor_from(genes[[i]],l,pi_new,prof$residuals[[i]])
  new <- elbo(genes,pi_new)
  # This is the central independent identity, including the other nine KLs.
  near(new-old_profile,solution$gain)
  stopifnot(new>=old-2e-8)
  list(genes=genes,theta=solution$theta,old=old,new=new,
       profile_gain=solution$gain,identity_error=abs(new-old_profile-solution$gain))
}

update_variances <- function(genes,pi) {
  old <- elbo(genes,pi)
  for(i in seq_along(genes)) {
    g <- genes[[i]]
    # Exact fixed-q M-steps. V=0 factors remain collapsed at zero here.
    for(l in which(g$V>0)) {
      q <- g$q[[l]]; g$V[l] <- sum(q$a*(q$s+q$mu^2))
    }
    g$sigma2 <- erss(g)/g$n
    genes[[i]] <- g
  }
  new <- elbo(genes,pi)
  stopifnot(new>=old-2e-8)
  list(genes=genes,old=old,new=new)
}

# A concrete counterexample: omitting the unselected-factor prior terms
# sets pi[2]=0 although those factors assign nine units of mass to state 2.
toyB <- matrix(c(100,1),1,2); toyC <- c(0,9)
toy <- solve_profile(toyB,toyC,diag(2),c(.5,.5))
near(toy$theta,c(1/11,10/11),tol=1e-6)
stopifnot(is.infinite(profile_value(toyB,toyC,c(1,0))))

# L=1 reduces to the existing gene likelihood mixture: C is exactly zero.
g1 <- lapply(1:5,function(i)initialize(make_gene(80+i,L=1L),rep(1/K,K)))
p1 <- profile_rows(g1,1L); stopifnot(all(p1$C==0))
b1 <- update_block(g1,1L,diag(K),rep(1/K,K))
direct <- solve_profile(p1$B,numeric(K),diag(K),rep(1/K,K))
near(b1$theta,direct$theta)

# Full trajectories use actual L=10 models, not independent residual rows.
identity <- diag(K)
smooth <- outer(grid,seq(-1,1,length.out=9),function(x,m)dnorm(x,m,.3))
smooth <- sweep(smooth,2,colSums(smooth),"/")
cases <- list(free=list(A=identity,forced=FALSE,zeros=FALSE),
              forced_and_zero=list(A=identity,forced=TRUE,zeros=TRUE),
              smooth=list(A=smooth,forced=TRUE,zeros=FALSE))
history <- list(); summary <- list(); h <- 0L
for(name in names(cases)) {
  case <- cases[[name]]; A <- case$A; theta <- rep(1/ncol(A),ncol(A))
  genes <- lapply(1:6,function(i)initialize(make_gene(130+i,L=10L,
    forced=case$forced,zeros=case$zeros),drop(A%*%theta)))
  # Explicit all-null gene: ten retained slots, every row is flat, no counts.
  if(case$zeros) {
    genes[[6]]$V[] <- 0
    genes[[6]] <- initialize(genes[[6]],drop(A%*%theta))
    pp <- profile_rows(list(genes[[6]]),1L)
    stopifnot(all(pp$B==1),all(pp$C==0))
  }
  # A simpler exact M-step exists for a fixed smooth mixture basis: its rows
  # are A and its weights are all posterior slider counts. With A=I this
  # reduces to ordinary count normalization, so it adds no acceleration.
  if(name=="smooth") {
    C_all <- Reduce(`+`,lapply(genes,function(g)
      Reduce(`+`,lapply(seq_len(g$L),function(l)counts(g,l)))))
    pure <- solve_profile(matrix(numeric(),0,K),C_all,A,theta)
    old <- elbo(genes,drop(A%*%theta))
    new <- elbo(genes,drop(A%*%pure$theta))
    near(new-old,pure$gain)
    stopifnot(new>=old-2e-8)
  }
  start <- elbo(genes,drop(A%*%theta))
  for(pass in 1:5) {
    for(l in 1:10) {
      u <- update_block(genes,l,A,theta); genes <- u$genes; theta <- u$theta
      h <- h+1L
      history[[h]] <- data.frame(case=name,pass=pass,block=l,kind="profile",
        before=u$old,after=u$new,gain=u$new-u$old,
        profile_gain=u$profile_gain,identity_error=u$identity_error)
    }
    u <- update_variances(genes,drop(A%*%theta)); genes <- u$genes
    h <- h+1L
    history[[h]] <- data.frame(case=name,pass=pass,block=NA_integer_,kind="variance",
      before=u$old,after=u$new,gain=u$new-u$old,
      profile_gain=NA_real_,identity_error=NA_real_)
  }
  summary[[name]] <- data.frame(case=name,genes=length(genes),L=10,
    blocks=50,variance_steps=5,initial_elbo=start,final_elbo=elbo(genes,drop(A%*%theta)))
}
history <- do.call(rbind,history); summary <- do.call(rbind,summary)
write.csv(history,file.path(outdir,"elbo_history.csv"),row.names=FALSE)
write.csv(summary,file.path(outdir,"validation_summary.csv"),row.names=FALSE)

# Independent ELBO accounting agrees with an actual native L=10 slider fit.
# This optional check does not alter or patch the installed package.
if(requireNamespace("susieRSlidePrior",quietly=TRUE)) {
  g <- make_gene(471,L=10L); pp <- rep(1/K,K)
  fit <- susieRSlidePrior::susie(g$G,g$y,L=10L,standardize=FALSE,intercept=TRUE,
    min_obs=0L,delta_grid=grid,delta_prior=pp,prior_weights=rep(1/g$p,g$p),
    scaled_prior_variance=.35/var(g$y),residual_variance=g$sigma2,
    estimate_prior_variance=FALSE,estimate_residual_variance=FALSE,
    max_iter=2000L,tol=1e-8,coverage=NULL,verbose=FALSE)
  stopifnot(isTRUE(fit$converged),nrow(fit$alpha)==10L)
  g$V <- fit$V; g$sigma2 <- fit$sigma2
  for(l in 1:10) {
    ij <- cbind(g$states$j,g$states$k)
    a <- fit$alpha_delta[l,,][ij]; mu <- fit$mu_grid[l,,][ij]
    s <- fit$mu2_grid[l,,][ij]-mu^2
    g$q[[l]] <- list(a=a,mu=mu,s=s,f=drop(g$Z%*%(a*mu)),
      second=sum(a*(s+mu^2)*g$xx))
  }
  native_error <- abs(gene_elbo(g,pp)-tail(fit$elbo,1))
  near(gene_elbo(g,pp),tail(fit$elbo,1),tol=1e-7)
  u <- update_block(list(g),1,diag(K),pp)
  native <- data.frame(package_version=as.character(utils::packageVersion("susieRSlidePrior")),
    L=10,converged=fit$converged,native_elbo=tail(fit$elbo,1),
    independent_elbo=gene_elbo(g,pp),absolute_difference=native_error,
    block_gain=u$new-u$old)
  write.csv(native,file.path(outdir,"native_validation.csv"),row.names=FALSE)
  cat("PASS: native L=10 ELBO difference",native_error,"; block gain",u$new-u$old,"\n")
} else cat("SKIP: optional native-package ELBO comparison (package unavailable).\n")

print(summary,row.names=FALSE)
cat("Minimum individual step gain:",min(history$gain),"\n")
cat("Maximum profile/full-ELBO identity error:",max(history$identity_error,na.rm=TRUE),"\n")
cat("PASS: 150 L=10 profile blocks and 15 variance steps, L=1 reduction,\n",
    "zero components, an all-null gene, forced additive SNPs, a smooth basis,\n",
    "and a counterexample to omitting the nine frozen-factor prior terms.\n")
