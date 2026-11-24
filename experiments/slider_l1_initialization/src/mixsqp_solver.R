# Check all grid points, including those with zero fitted weight.
# delta0_weight is a Dirichlet parameter: 1 = ML; 10 = nine pseudo-counts.
# Maximize sum_i log(sum_k L[i,k]*w[k]) + (delta0_weight-1)*log(w[delta0_index]).
l1_mixsqp_fit <- function(logL, delta0_index=NULL, delta0_weight=1) {
    if(!is.numeric(delta0_weight)||length(delta0_weight)!=1L||
       !is.finite(delta0_weight)||delta0_weight<1)
      stop("delta0_weight must be a finite number >= 1 (1 disables regularization)")
    if(!is.matrix(logL)||!is.numeric(logL)||nrow(logL)<1L||ncol(logL)<2L||
       anyNA(logL)||any(!is.finite(apply(logL,1,max))))
      stop("logL must be a numeric matrix with at least one row, two columns, and a finite maximum in every row")
    L <- exp(sweep(logL, 1, apply(logL, 1, max), "-"))
    row_weights <- rep(1,nrow(L))
    if(delta0_weight>1) {
      if(!is.numeric(delta0_index)||length(delta0_index)!=1L||
         !is.finite(delta0_index)||delta0_index!=as.integer(delta0_index)||
         delta0_index<1L||delta0_index>ncol(L))
        stop("delta0_index must identify the delta = 0 column of logL")
      # A weighted one-hot likelihood row contributes exactly rho*log(w_delta0).
      # Use the scaled likelihood matrix directly so these zeros remain exact.
      pseudo <- rep(0,ncol(L));pseudo[delta0_index] <- 1
      L <- rbind(L,pseudo)
      row_weights <- c(row_weights,delta0_weight-1)
    }
    normalized_row_weights <- row_weights/sum(row_weights)
    uniform <- rep(1/ncol(L), ncol(L))
    start <- uniform
    attempts <- list()
    for (attempt in 1:3) {
      control <- list(tol.svd = 0, eps = 0, verbose = FALSE)
      if (attempt > 1) control <- c(control, list(
        convtol.sqp = 1e-12, convtol.activeset = 1e-14,
        zero.threshold.solution = 0, zero.threshold.searchdir = 1e-14,
        maxiter.sqp = 5000L, maxiter.activeset = 200L, numiter.em = 25L))
      if (attempt == 3) start <- uniform
      fit <- tryCatch(mixsqp::mixsqp(L, w = row_weights, x0 = start,
                                     control = control), error = identity)
      gap <- complementarity <- Inf
      accepted <- FALSE
      status <- if (inherits(fit, "error")) conditionMessage(fit) else fit$status
      if (!inherits(fit, "error")) {
        w <- fit$x
        valid <- length(w) == ncol(L) && all(is.finite(w)) &&
          all(w >= 0) && abs(sum(w) - 1) < 1e-8
        if (valid) {
          q <- drop(L %*% w)
          if (all(is.finite(q)) && all(q > 0)) {
            # The full-grid KKT check must use the SAME penalized objective.
            g <- colSums((L / q) * normalized_row_weights)
            lambda <- sum(w * g)
            gap <- max(0, g - lambda)
            complementarity <- max(abs(w * (g - lambda)))
            accepted <- isTRUE(grepl("^converged", status)) &&
              gap < 1e-5 && complementarity < 1e-5
          }
          start <- (w + 1e-6)/sum(w + 1e-6) # Starting point only.
        }
      }
      attempts[[attempt]] <- list(fit = fit, gap = gap,
        complementarity = complementarity, accepted = accepted)
      if (accepted) break
    }
    list(fit = fit, accepted = accepted, status = status,
         gap = gap, complementarity = complementarity, attempts = attempts,
         delta0_index = delta0_index, delta0_weight = delta0_weight,
         delta0_pseudocount = delta0_weight-1)
  }

