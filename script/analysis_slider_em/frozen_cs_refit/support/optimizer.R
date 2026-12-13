# Exact likelihood checks and recovery for frozen 17-point prior optimization.
# The original extraction scripts are intentionally not modified.
fc_basis <- function(grid,unimodal) {
  if(length(grid)!=17L||max(abs(grid-seq(-1,1,length.out=17)))>1e-12)stop("Expected the saved 17-point slider grid.")
  if(!unimodal)return(diag(17))
  ab<-expand.grid(a=1:9,b=9:17);B<-matrix(0,17,nrow(ab))
  for(k in seq_len(ncol(B)))B[ab$a[k]:ab$b[k],k]<-1/(ab$b[k]-ab$a[k]+1)
  B
}
fc_kkt <- function(L,a) {
  u<-drop(L%*%a)
  if(any(!is.finite(u))||any(u<=0))return(list(gap=Inf,objective=-Inf,u=u,gradient=rep(NA_real_,ncol(L))))
  g<-drop(crossprod(L,1/u))/nrow(L);lambda<-sum(a*g)
  list(gap=max(c(0,g-lambda,abs(a*(g-lambda)))),objective=mean(log(u)),u=u,gradient=g)
}
fc_exchange <- function(L,a,tol=1e-6,maxiter=2000L) {
  # Pairwise mass transfer with an exact one-dimensional concave line search.
  # It can reactivate zero weights and is independent of mixsqp's stopping test.
  a<-pmax(a,0);a<-a/sum(a);last<-fc_kkt(L,a)
  for(iter in seq_len(maxiter)) {
    if(last$gap<tol)return(list(a=a,kkt=last,iterations=iter-1L))
    j<-which.max(last$gradient);positive<-which(a>0)
    k<-positive[which.min(last$gradient[positive])]
    if(j==k)break
    v<-L[,j]-L[,k];bound<-a[k]
    derivative<-function(t) {
      den<-last$u+t*v
      if(any(den<=0))return(-Inf)
      mean(v/den)
    }
    d0<-derivative(0)
    if(!is.finite(d0)||d0<=0)break
    step<-if(derivative(bound)>=0)bound else
      uniroot(derivative,c(0,bound),f.lower=d0,f.upper=derivative(bound),tol=1e-14,maxiter=150L)$root
    if(!is.finite(step)||step<=0)break
    proposal<-a;proposal[j]<-proposal[j]+step;proposal[k]<-max(0,proposal[k]-step)
    proposal<-proposal/sum(proposal);next_kkt<-fc_kkt(L,proposal)
    if(!is.finite(next_kkt$objective)||next_kkt$objective<last$objective-1e-13)break
    a<-proposal;last<-next_kkt
  }
  list(a=a,kkt=last,iterations=iter)
}
fc_fit <- function(M,grid,unimodal=FALSE,zero_pseudocount=2L,kkt_tol=1e-6) {
  if(!is.matrix(M)||!nrow(M)||ncol(M)!=17L||any(!is.finite(M))||any(M<0)||any(rowSums(M)<=0))
    stop("Invalid recovered likelihood matrix.")
  stopifnot(length(zero_pseudocount)==1L,is.finite(zero_pseudocount),zero_pseudocount>=0,
            zero_pseudocount==floor(zero_pseudocount),is.finite(kkt_tol),kkt_tol>0)
  B<-fc_basis(grid,unimodal);n_real<-nrow(M)
  if(zero_pseudocount>0)M<-rbind(M,diag(17)[rep(9L,zero_pseudocount),,drop=FALSE])
  L<-(M/apply(M,1,max))%*%B;m<-ncol(L)
  active<-if(unimodal)c(1L,m)else seq_len(m)
  a<-rep(0,m);a[active]<-1/length(active);best<-list(a=a,kkt=fc_kkt(L,a))
  attempts<-list();solver<-"mixsqp";n_exchange<-0L
  # Start with the unperturbed objective; a tiny stabilization is a fallback,
  # never a substitute for the exact KKT check on the original likelihoods.
  for(eps in c(0,1e-12)) {
    ctrl<-list(verbose=FALSE,tol.svd=0,eps=eps,convtol.sqp=1e-12,convtol.activeset=1e-12,
      zero.threshold.solution=1e-12,maxiter.sqp=2000L,maxiter.activeset=200L)
    for(generation in seq_len(m+1L)) {
      warnings<-character()
      fit<-tryCatch(withCallingHandlers(mixsqp::mixsqp(L[,active,drop=FALSE],x0=a[active],control=ctrl),
        warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=identity)
      if(inherits(fit,"error")) {
        attempts[[length(attempts)+1L]]<-data.frame(eps,columns=length(active),status=conditionMessage(fit),gap=NA_real_,warnings=paste(warnings,collapse="; "))
        break
      }
      candidate<-rep(0,m);candidate[active]<-pmax(fit$x,0);candidate<-candidate/sum(candidate)
      kk<-fc_kkt(L,candidate)
      attempts[[length(attempts)+1L]]<-data.frame(eps,columns=length(active),status=fit$status,gap=kk$gap,warnings=paste(warnings,collapse="; "))
      if(is.finite(kk$objective)&&kk$objective>=best$kkt$objective-1e-14)best<-list(a=candidate,kkt=kk)
      a<-candidate
      if(kk$gap<kkt_tol)break
      add<-which.max(kk$gradient)
      if(!length(add)||add%in%active)break
      active<-sort(unique(c(which(a>0),add)));a[add]<-1e-4;a<-a/sum(a)
    }
    if(best$kkt$gap<kkt_tol)break
    a<-best$a;active<-sort(unique(c(which(a>0),which.max(best$kkt$gradient))))
  }
  if(best$kkt$gap>=kkt_tol) {
    polished<-fc_exchange(L,best$a,tol=kkt_tol)
    best<-list(a=polished$a,kkt=polished$kkt);n_exchange<-polished$iterations;solver<-"mixsqp + exact pairwise recovery"
  }
  history<-if(length(attempts))do.call(rbind,attempts)else data.frame()
  if(!is.finite(best$kkt$gap)||best$kkt$gap>=kkt_tol) {
    problem<-structure(list(message=sprintf("Exact KKT check failed: gap=%.9g, required < %.9g; %d recovery iterations.",
      best$kkt$gap,kkt_tol,n_exchange),call=NULL,attempts=history,prior=drop(B%*%best$a),kkt_gap=best$kkt$gap),
      class=c("fc_optimizer_error","error","condition"))
    stop(problem)
  }
  p<-drop(B%*%best$a)
  stopifnot(all(is.finite(p)),all(p>=0),abs(sum(p)-1)<1e-10)
  if(unimodal)stopifnot(all(diff(p[1:9])>=-1e-10),all(diff(p[9:17])<=1e-10))
  list(prior=p,kkt_gap=best$kkt$gap,kkt_tolerance=kkt_tol,
    objective=sum(log(drop(M%*%p))),zero_pseudocount=zero_pseudocount,unimodal=unimodal,
    n_components=n_real,solver=solver,exchange_iterations=n_exchange,attempts=history,
    objective_gap_bound=nrow(M)*best$kkt$gap)
}
