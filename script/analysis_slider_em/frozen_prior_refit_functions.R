# Saved-coordinate likelihood reconstruction. Requires no genotype/expression data.
# These are likelihoods at each component's last saved coordinate update, not
# guaranteed to equal a fresh evaluation using every final partial residual.
fpr_basis <- function(grid, unimodal=TRUE) {
  if(!unimodal) return(diag(length(grid)))
  z <- which(grid==0)
  if(length(z)!=1L || is.unsorted(grid,strictly=TRUE)) stop("Grid must increase and contain zero once.")
  ab <- expand.grid(a=seq_len(z),b=z:length(grid))
  B <- matrix(0,length(grid),nrow(ab))
  for(k in seq_len(nrow(ab))) B[ab$a[k]:ab$b[k],k] <- 1/(ab$b[k]-ab$a[k]+1)
  B
}

fpr_extract <- function(fit) {
  grid <- as.numeric(fit$delta_grid); pold <- as.numeric(fit$delta_prior)
  if(length(grid)!=17L || max(abs(grid-seq(-1,1,length.out=17)))>1e-12 ||
     length(pold)!=17L || any(!is.finite(pold)) || any(pold<=0) || abs(sum(pold)-1)>1e-8)
    stop("Need the actual saved, strictly positive 17-point prior; zero-prior columns cannot be recovered.")
  a <- fit$alpha; q <- fit$delta_prior_counts
  if(!is.matrix(a) || !is.matrix(q) || nrow(q)!=nrow(a) || ncol(q)!=17L ||
     any(!is.finite(a)) || any(a<0) || any(abs(rowSums(a)-1)>1e-7) ||
     any(!is.finite(q)) || any(q<0)) stop("Invalid alpha/count arrays.")
  V <- rep(fit$V,length.out=nrow(a))
  if(!length(fit$V) || !length(fit$V)%in%c(1L,nrow(a)) || any(!is.finite(V)) || any(V<0)) stop("Invalid effect variances.")
  forced <- fit$delta_forced; input_p <- fit$input_p
  if(!is.logical(forced) || length(forced)!=ncol(a) || anyNA(forced) ||
     length(input_p)!=1L || !is.finite(input_p) || input_p<1 || input_p>ncol(a) || input_p!=floor(input_p))
    stop("Missing forced-additive/null SNP metadata.")
  free <- !forced & seq_len(ncol(a))<=input_p
  free_mass <- rowSums(a[,free,drop=FALSE]); fixed_mass <- rowSums(a[,!free,drop=FALSE])
  keep <- which(V>0)
  if(length(keep) && max(abs(rowSums(q[keep,,drop=FALSE])-free_mass[keep]))>1e-7)
    stop("Free-slider counts disagree with SNP posterior masses.")
  # At the old prior, fixed_mass + sum_j pold[j]*(q[j]/pold[j]) = 1.
  # Absorb the prior-independent term into each column because sum(pnew)=1.
  M <- sweep(q[keep,,drop=FALSE],2,pold,`/`)+fixed_mass[keep]
  if(length(keep) && (any(!is.finite(M)) || any(M<0) || max(abs(drop(M%*%pold)-1))>1e-7))
    stop("Reconstructed rows fail old-prior evidence check.")
  list(M=M,grid=grid,old_prior=pold,component=keep,
       diagnostics=data.frame(component=seq_len(nrow(a)),V=V,
         used=V>0,free_mass=free_mass,fixed_mass=fixed_mass,
         zero_free_entries=rowSums(q==0),converged=isTRUE(fit$converged)))
}

fpr_fit <- function(M,grid,unimodal=TRUE,zero_pseudocount=0) {
  if(!is.matrix(M) || !nrow(M) || ncol(M)!=length(grid) || any(!is.finite(M)) || any(M<0) || any(rowSums(M)<=0))
    stop("Invalid recovered likelihood matrix.")
  if(length(zero_pseudocount)!=1L || !is.finite(zero_pseudocount) || zero_pseudocount<0 ||
     zero_pseudocount!=floor(zero_pseudocount)) stop("Pseudocount must be a nonnegative integer.")
  B <- fpr_basis(grid,unimodal)
  if(zero_pseudocount>0) {
    z <- matrix(0,zero_pseudocount,length(grid));z[,which(grid==0)] <- 1
    M <- rbind(M,z)
  }
  L <- (M/apply(M,1,max))%*%B
  m <- ncol(L);a <- rep(1/m,m)
  active <- if(unimodal)c(1L,m)else seq_len(m)
  if(unimodal) {a[]<-0;a[active]<-.5}
  ctrl <- mixsqp::mixsqp_control_default();ctrl$verbose<-FALSE
  ctrl$convtol.sqp<-1e-12;ctrl$convtol.activeset<-1e-12
  ctrl$zero.threshold.solution<-1e-12;ctrl$maxiter.sqp<-2000L;ctrl$tol.svd<-0
  for(iter in seq_len(2*m)) {
    f <- mixsqp::mixsqp(L[,active,drop=FALSE],x0=a[active],control=ctrl)
    if(!grepl("^converged",f$status))stop("mixsqp did not converge: ",f$status)
    a[]<-0;a[active]<-f$x/sum(f$x)
    grad<-colMeans(L/drop(L%*%a));lambda<-sum(a*grad)
    gap<-max(c(grad-lambda,abs(a*(grad-lambda))))
    if(gap<1e-6)break
    add<-which.max(grad)
    if(add%in%active) {
      ctrl$convtol.sqp<-1e-14;ctrl$numiter.em<-0L
    } else {
      active<-sort(unique(c(which(a>0),add)));a[add]<-1e-4;a<-a/sum(a)
    }
  }
  if(gap>=1e-6)stop("KKT check failed.")
  p<-drop(B%*%a);z<-which(grid==0)
  if(unimodal && (any(diff(p[seq_len(z)])< -1e-10)||any(diff(p[z:length(p)])>1e-10)))stop("Unimodality check failed.")
  list(prior=p,kkt_gap=gap,objective=sum(log(drop(M%*%p))),
    zero_pseudocount=zero_pseudocount,unimodal=unimodal)
}

fpr_run <- function(s) {
  for(p in c("mixsqp","ggplot2"))if(!requireNamespace(p,quietly=TRUE))stop("Install ",p)
  ctx <- sem_context(list(project_dir=s$project_dir,results_root=s$results_root,iteration=s$iteration,
    baseline_dir="results",summary_root=s$output_dir,high_purity=.5))
  files<-sem_files(ctx)
  out<-sem_path(s$output_dir,ctx$project_dir)
  if(dir.exists(out))stop("Output already exists. Choose a new output_dir to avoid mixing analyses.")
  dir.create(out,recursive=TRUE)
  meta<-sem_metadata(ctx,files);meta$refit_settings<-s
  meta$likelihood_definition<-"Recovered last-coordinate likelihood ratios, including fixed forced/null mass."
  saveRDS(meta,file.path(out,"metadata.rds"))
  rows<-old<-audit<-errors<-list();all_M<-list()
  for(i in seq_along(files)) {
    cp<-tryCatch(sem_read_gene(files[i],ctx),error=function(e)e)
    if(inherits(cp,"error")) {
      errors[[length(errors)+1L]]<-data.frame(file=basename(files[i]),tissue="",error=conditionMessage(cp));next
    }
    gene<-attr(cp,"gene")
    for(tissue in names(cp)) {
      if(!is.null(s$tissues)&&!tissue%in%s$tissues)next
      f<-cp[[tissue]]$fit_slide_prior
      if(is.null(f)) {
        audit[[length(audit)+1L]]<-data.frame(gene,tissue,status=paste0("no_fit:",cp[[tissue]]$status %||fpr% "missing"));next
      }
      if(s$converged_only&&!isTRUE(f$converged)) {
        audit[[length(audit)+1L]]<-data.frame(gene,tissue,status="excluded_iteration_cap");next
      }
      a<-tryCatch(fpr_extract(f),error=function(e)e)
      if(inherits(a,"error")) {
        errors[[length(errors)+1L]]<-data.frame(file=basename(files[i]),tissue,error=conditionMessage(a));next
      }
      all_M[[tissue]][[length(all_M[[tissue]])+1L]]<-a$M
      rows[[length(rows)+1L]]<-data.frame(gene,tissue,a$diagnostics)
      old[[length(old)+1L]]<-data.frame(gene,tissue,delta=a$grid,prior=a$old_prior)
      audit[[length(audit)+1L]]<-data.frame(gene,tissue,status=if(isTRUE(f$converged))"converged"else"iteration_cap")
    }
    if(i%%250L==0L)message("Read ",i,"/",length(files)," gene files")
  }
  write.csv(sem_bind(audit),file.path(out,"fit_audit.csv"),row.names=FALSE)
  write.csv(sem_bind(errors),file.path(out,"errors.csv"),row.names=FALSE)
  if(length(errors))stop("Invalid or incomplete source fits: inspect errors.csv. No priors were fitted.")
  sem_assert_snapshot(meta,ctx)
  if(!length(all_M))stop("No eligible saved fits.")
  diag<-sem_bind(rows);old<-sem_bind(old)
  write.csv(diag,file.path(out,"component_audit.csv"),row.names=FALSE)
  grid<-seq(-1,1,length.out=17);fits<-prior_rows<-list()
  for(tissue in names(all_M)) {
    M<-do.call(rbind,all_M[[tissue]])
    if(!nrow(M))next
    fits[[tissue]]<-list(NPMLE=fpr_fit(M,grid,FALSE,s$zero_pseudocount),
                       Unimodal0=fpr_fit(M,grid,TRUE,s$zero_pseudocount))
    for(method in names(fits[[tissue]]))prior_rows[[length(prior_rows)+1L]]<-
      data.frame(tissue,method,delta=grid,probability=fits[[tissue]][[method]]$prior)
    all_M[[tissue]]<-M
  }
  if(!length(fits))stop("All fitted components have zero variance.")
  d<-do.call(rbind,prior_rows)
  write.csv(d,file.path(out,"refitted_priors.csv"),row.names=FALSE)
  saveRDS(list(fits=fits,likelihoods=all_M,component_audit=diag,source_priors=old,metadata=meta),file.path(out,"refit.rds"))
  d$marker<-ifelse(d$probability<1e-6,"Below 1e-6","At least 1e-6")
  p<-ggplot2::ggplot(d,ggplot2::aes(delta,probability,color=method,group=method))+
    ggplot2::geom_line(linewidth=.6)+ggplot2::geom_point(ggplot2::aes(shape=marker),size=1.2)+
    ggplot2::facet_wrap(~tissue,ncol=4,scales="free_y")+
    ggplot2::scale_shape_manual(values=c("Below 1e-6"=16,"At least 1e-6"=17),guide="none")+
    ggplot2::scale_color_manual(values=c(NPMLE="#D55E00",Unimodal0="#0072B2"))+
    ggplot2::labs(x="Slider value",y="Prior probability",color=NULL,
      title="Refit to saved-coordinate likelihoods",
      caption="Dots: below 1e-6; triangles: otherwise. Saved gene fits and variances remain unchanged.")+
    ggplot2::theme_bw()+ggplot2::theme(legend.position="bottom")
  h<-max(4,2.4*ceiling(length(fits)/4))
  ggplot2::ggsave(file.path(out,"refitted_priors.png"),p,width=14,height=h,dpi=160)
  ggplot2::ggsave(file.path(out,"refitted_priors.pdf"),p,width=14,height=h)
  if(s$display_plots)print(p)
  message("Saved read-only refit: ",out)
  invisible(list(fits=fits,priors=d,output_dir=out))
}
`%||fpr%` <- function(x,y)if(is.null(x))y else x
