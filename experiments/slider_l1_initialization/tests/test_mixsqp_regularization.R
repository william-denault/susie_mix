# Run from the repository root with mixsqp, ggplot2 and ashr installed.
source("output/fit_l1_prior_regularized.R")
reject <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
near <- function(x,y,tol=1e-6)stopifnot(max(abs(x-y))<tol)

# Known memberships give a closed-form Dirichlet MAP, including fractional rho.
counts <- c(15,10,25)
logL <- log(diag(3)[rep(1:3,counts),])
for(alpha in c(1,1.5,2,10)) {
  result <- l1_mixsqp_fit(logL,2,alpha)
  expected <- (counts+c(0,alpha-1,0))/(sum(counts)+alpha-1)
  stopifnot(result$accepted,result$gap<1e-5,result$complementarity<1e-5)
  near(result$fit$x,expected)
}

# Compare with ashr's independent wrapper and the former unpenalized call.
set.seed(819)
L <- matrix(runif(400,.01,1),100,4)
rho <- 2.7
result <- l1_mixsqp_fit(log(L),3,1+rho)
reference <- ashr::mixSQP(L,prior=c(1,1,1+rho,1),
  control=list(tol.svd=0,eps=0,convtol.sqp=1e-12))
stopifnot(result$accepted,reference$converged)
near(result$fit$x,reference$pihat,1e-5)
plain <- l1_mixsqp_fit(log(L))
old <- mixsqp::mixsqp(log(L),log=TRUE,x0=rep(.25,4),
  control=list(tol.svd=0,eps=0,verbose=FALSE))
stopifnot(plain$accepted)
near(plain$fit$x,old$x)
shifted <- l1_mixsqp_fit(log(L)+seq(-1000,1000,length.out=nrow(L)),3,1+rho)
near(shifted$fit$x,result$fit$x)

# Check the gradient directly in the original objective, independently of augmentation.
w <- result$fit$x
g <- colSums(L/drop(L%*%w));g[3] <- g[3]+rho/w[3]
g <- g/(nrow(L)+rho)
stopifnot(max(0,g-sum(w*g))<1e-5,max(abs(w*(g-sum(w*g))))<1e-5)
reject(l1_mixsqp_fit(log(L),3,.5))
reject(l1_mixsqp_fit(log(L),delta0_weight=2))
reject(l1_mixsqp_fit(log(L),9,2))

# A previously inactive delta=0 component gains mass; other inactive components
# remain valid boundary solutions and are included in the KKT check.
dominated <- matrix(rep(c(1,.2,.1),each=20),20,3)
unregularized <- l1_mixsqp_fit(log(dominated))
regularized <- l1_mixsqp_fit(log(dominated),2,10)
stopifnot(unregularized$accepted,regularized$accepted,
  unregularized$fit$x[2]<1e-7,regularized$fit$x[2]>0,regularized$fit$x[3]<1e-7)
near(regularized$fit$x[2],9/(.8*(20+9)))

# End-to-end exported likelihood fixture, with delta=0 deliberately reordered.
dir.create("tmp",showWarnings=FALSE)
work <- tempfile("l1_regularization_",tmpdir=normalizePath("tmp",winslash="/"))
results <- file.path(work,"run/reports/full/likelihoods")
dir.create(results,recursive=TRUE)
file.copy("experiments/slider_l1_initialization/src/likelihood_helpers.R",results)
grid <- seq(-1,1,length.out=17)[c(1,2,9,3:8,10:17)]
labels <- c(rep(1,8),rep(3,3),rep(17,6))
BF <- matrix(-60,24,17)
BF[cbind(seq_along(labels),labels)] <- 60
make_fixture <- function(tissue,logBF) {
  ids <- paste0(tissue,"_",seq_len(nrow(logBF)))
  if(!nrow(logBF))ids <- character()
  rownames(logBF) <- ids
  metadata <- data.frame(row_id=ids,V=rep(1,length(ids)),
    neg_log10_min_p_additive=rep(if(tissue=="Empty")0 else 8,length(ids)))
  x <- list(tissue=tissue,log_L=logBF,log_BF=logBF,L=exp(logBF),
    log_scale=rep(0,length(ids)),log_null=rep(0,length(ids)),
    delta_grid=grid,row_metadata=metadata)
  saveRDS(x,file.path(results,paste0(tissue,".rds")))
}
make_fixture("Informative",BF)
make_fixture("Flat",matrix(0,4,17))
make_fixture("Empty",matrix(0,1,17)) # Removed by the gene-level p-value filter.
write.csv(data.frame(tissue=c("Informative","Flat","Empty"),
  rds=paste0(c("Informative","Flat","Empty"),".rds")),
  file.path(results,"tissue_index.csv"),row.names=FALSE)

# Capture expected messages for flat/empty tissues; prevent the printed plot
# from creating Rplots.pdf in the repository root.
pdf(file.path(work,"printed_plots.pdf"))
for(include_null in c(FALSE,TRUE)) {
  warnings <- character()
  fit <- withCallingHandlers(fit_l1_prior(results,p_cutoff=1e-5,include_null=include_null,delta0_weight=10),
    warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
  stopifnot(any(grepl("no likelihood information",warnings)),
    any(grepl("Some priors unavailable",warnings)),
    grepl("delta0_weight_10$",fit$outdir))
  d <- fit$diagnostics
  stopifnot(all(d$accepted[1:2]),!d$accepted[3],
    identical(d$informative_over_delta,c(TRUE,FALSE,FALSE)),
    all(d$n_genes==c(24,4,0)),all(d$delta0_weight==10))
  wi <- subset(fit$weights,tissue=="Informative")
  expected <- numeric(17);expected[c(1,3,17)] <- c(8,12,6)/26
  near(wi$weight,expected,1e-5)
  near(wi$null_weight,if(include_null)7/33 else 0,1e-5)
  near(subset(fit$weights,tissue=="Flat" & delta==0)$weight,1)
  stopifnot(all(is.na(subset(fit$weights,tissue=="Empty")$weight)))
  stored <- readRDS(file.path(fit$outdir,"mixsqp_fits.rds"))
  stopifnot(stored$delta0_weight==10,stored$delta0_pseudocount==9,
    stored$fits[[1]]$result$delta0_index==3+as.integer(include_null),
    nrow(read.csv(file.path(fit$outdir,"mixsqp_weights.csv")))==51,
    file.exists(file.path(fit$outdir,"mixsqp_by_tissue.pdf")),
    file.exists(file.path(fit$outdir,"mixsqp_by_tissue.png")))
}
ml <- suppressWarnings(fit_l1_prior(results,p_cutoff=1e-5,delta0_weight=1))
stopifnot(ml$diagnostics$accepted[1],!any(ml$diagnostics$accepted[2:3]),
  !grepl("delta0_weight",ml$outdir))
expected <- numeric(17);expected[c(1,3,17)] <- c(8,3,6)/17
near(subset(ml$weights,tissue=="Informative")$weight,expected,1e-5)
dev.off()
cat("PASS: closed-form MAP, fractional pseudo-counts, ashr agreement, ML compatibility,\n",
  "row scaling, penalized KKT, inactive grid points, reordered delta=0, explicit null,\n",
  "flat/empty tissues, output metadata and plot export.\nFixture: ",work,"\n",sep="")
