// Restricted, sufficient-statistic implementation for this simulation only:
// centered hard calls, all SNPs slider-eligible, uniform SNP prior, no null SNP,
// no CS computation, no standardization, Gaussian effects, EM variance updates.
// Mirrors susieRSlidePrior 0.3.0's two SER evaluations per coordinate and ELBO stop.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

struct SER {
  arma::vec coef, counts, alpha, mu, mud;
  double b2, quad, lin, lbf;
};
SER ser(const arma::mat& ss, const arma::vec& t, const arma::vec& prior,
        double V, double sigma) {
  int p=ss.n_rows, K=17;
  arma::mat lw(p,K), means(p,K), second(p,K);
  double mx=-arma::datum::inf;
  for(int k=0;k<K;k++) {
    double d=-1.0+k/8.0;
    for(int j=0;j<p;j++) {
      double tj=t[j]+d*t[p+j], den=sigma+V*ss(j,k);
      means(j,k)=V*tj/den;
      second(j,k)=V*sigma/den+means(j,k)*means(j,k);
      lw(j,k)=log(prior[k])-log((double)p)+.5*(V*tj*tj/(sigma*den)-log1p(V*ss(j,k)/sigma));
      mx=std::max(mx,lw(j,k));
    }
  }
  arma::mat q=arma::exp(lw-mx); double normal=arma::accu(q); q/=normal;
  SER r; r.coef.zeros(2*p); r.counts.zeros(K); r.alpha.zeros(p); r.mu.zeros(p); r.mud.zeros(p);
  r.b2=r.quad=r.lin=0; r.lbf=mx+log(normal);
  for(int k=0;k<K;k++) {
    double d=-1.0+k/8.0;
    for(int j=0;j<p;j++) {
      double w=q(j,k), a=w*means(j,k), b=w*second(j,k);
      r.coef[j]+=a; r.coef[p+j]+=d*a; r.counts[k]+=w; r.alpha[j]+=w;
      r.b2+=b; r.quad+=b*ss(j,k); r.lin+=a*(t[j]+d*t[p+j]);
    }
  }
  for(int j=0;j<p;j++) if(r.alpha[j]>0) {
    r.mu[j]=r.coef[j]/r.alpha[j]; r.mud[j]=r.coef[p+j]/r.alpha[j];
  }
  return r;
}

// [[Rcpp::export]]
Rcpp::List fast_slider_stats_cpp(const arma::mat& X, const arma::vec& y) {
  int n=X.n_rows,p=X.n_cols;
  arma::mat W(n,2*p);
  for(int j=0;j<p;j++) for(int i=0;i<n;i++) {
    W(i,j)=X(i,j); W(i,p+j)=(X(i,j)==1.0)?1.0:0.0;
  }
  W.each_row()-=arma::mean(W,0);
  arma::vec cy=y-arma::mean(y);
  arma::mat gram=W.t()*W;
  arma::vec xy=W.t()*cy;
  return Rcpp::List::create(Rcpp::_["gram"]=gram,Rcpp::_["xy"]=xy,
    Rcpp::_["yy"]=arma::dot(cy,cy),Rcpp::_["n"]=n);
}

// [[Rcpp::export]]
Rcpp::List fast_slider_fit_cpp(const arma::mat& gram,const arma::vec& xy,
  double yy,int n,const arma::vec& prior,int L,int maxiter,double tol) {
  int p=gram.n_rows/2;
  if(prior.n_elem!=17 || arma::any(prior<=0) || std::abs(arma::accu(prior)-1)>1e-8)
    Rcpp::stop("Fast fit requires a positive normalized 17-point prior.");
  arma::mat ss(p,17);
  for(int k=0;k<17;k++) for(int j=0;j<p;j++) {
    double d=-1.0+k/8.0;
    ss(j,k)=gram(j,j)+2*d*gram(j,p+j)+d*d*gram(p+j,p+j);
  }
  arma::mat co(2*p,L,arma::fill::zeros),alpha(L,p),mu(L,p),mud(L,p),counts(L,17);
  arma::vec total(2*p,arma::fill::zeros), V(L), KL(L,arma::fill::zeros),quad(L,arma::fill::zeros);
  V.fill(.2*yy/(n-1)); double sigma=yy/(n-1),prev=-arma::datum::inf;
  std::vector<double> objectives; bool converged=false; int iter=0;
  for(iter=0;iter<maxiter;iter++) {
    for(int l=0;l<L;l++) {
      total-=co.col(l);
      arma::vec t=xy-gram*total;
      SER first=ser(ss,t,prior,V[l],sigma);
      V[l]=first.b2;
      SER r=ser(ss,t,prior,V[l],sigma);
      co.col(l)=r.coef; total+=co.col(l); quad[l]=r.quad;
      KL[l]=-r.lbf+(2*r.lin-r.quad)/(2*sigma);
      alpha.row(l)=r.alpha.t(); mu.row(l)=r.mu.t(); mud.row(l)=r.mud.t(); counts.row(l)=r.counts.t();
    }
    double er=yy-2*arma::dot(total,xy)+arma::as_scalar(total.t()*gram*total)+arma::accu(quad);
    for(int l=0;l<L;l++) er-=arma::as_scalar(co.col(l).t()*gram*co.col(l));
    double objective=-n/2.0*log(2*arma::datum::pi*sigma)-er/(2*sigma)-arma::accu(KL);
    objectives.push_back(objective);
    double change=objective-prev;
    if(iter>0 && change>=0 && change<tol) { converged=true; break; }
    prev=objective; sigma=er/n;
    if(!std::isfinite(sigma) || sigma<=0) Rcpp::stop("Invalid residual variance.");
  }
  return Rcpp::List::create(Rcpp::_["alpha"]=alpha,Rcpp::_["mu"]=mu,Rcpp::_["mu_delta"]=mud,
    Rcpp::_["delta_prior_counts"]=counts,Rcpp::_["V"]=V,Rcpp::_["sigma2"]=sigma,
    Rcpp::_["elbo"]=objectives,Rcpp::_["niter"]=std::min(iter+1,maxiter),
    Rcpp::_["converged"]=converged,Rcpp::_["delta_forced"]=Rcpp::LogicalVector(p,false));
}
