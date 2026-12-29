# Standalone checks on the original GTEx export. Usage: Rscript --vanilla this.R 07
args <- commandArgs(TRUE)
stopifnot(length(args)==1L,grepl("^[0-9]+$",args))
base <- "summary/analysis"
out <- file.path(base,paste0("case_review_66323625_",args[1]))
stopifnot(!dir.exists(out))
source("script/analysis/case_studies/paired_inputs_06.R")
x <- load_case_export(file.path(base,"case_inputs_04_66323625"),
                      file.path(base,"paired_panels_66323625_06"))
m <- x$members; z <- x$regional; p <- x$points; s <- x$sets
# D measures position on the plotted response scale. It is neither delta nor a test.
# A deleted observation changes one of the three group means only.
desc <- do.call(rbind,lapply(seq_len(nrow(s)),function(i) {
  r <- s[i,]
  t <- p[p$gene==r$gene & p$tissue==r$tissue & p$cs==r$cs,]
  stopifnot(all(t$lead_snp==r$lead_snp))
  g <- split(t$expression,t$genotype)
  means <- vapply(g,mean,0.0); med <- vapply(g,median,0.0); n <- lengths(g)
  w <- c(-.5,1,-.5)
  D <- sum(w*means)
  loo <- unlist(lapply(1:3,function(j) D+w[j]*(means[j]-g[[j]])/(n[j]-1)))
  stopifnot(length(loo)==nrow(t),all(n>=2))
  data.frame(gene=r$gene,tissue=r$tissue,lead=r$bp,n0=n[1],n1=n[2],n2=n[3],
    mean0=means[1],mean1=means[2],mean2=means[3],step01=means[2]-means[1],
    step12=means[3]-means[2],mean_gap=D,median_gap=sum(w*med),
    min_loo=min(loo),max_loo=max(loo),delta=r$lead_delta_mean,snp_lfsr=r$lead_lfsr,
    cs_lfsr=r$cs_lfsr,forced=r$lead_delta_forced,scan_converged=r$converged,
    outside_homozygotes=means[2]<min(means[c(1,3)]) || means[2]>max(means[c(1,3)]),
    row.names=NULL)
}))
# Descriptive, post-selection, additive marginal slope. No test of model choice.
itg <- p[p$gene=="ITGAD",]
stopifnot(nrow(itg)==140L,all(itg$tissue=="Liver"),
          all(z$pip[z$gene=="ITGAD" & z$model=="additive"]==0))
fit <- lm(expression~genotype,itg)
slope <- unname(coef(fit)[2])
direct <- cov(itg$genotype,itg$expression)/var(itg$genotype)
stopifnot(abs(direct-slope)<1e-10)
it <- data.frame(n=nrow(itg),slope=slope,ols_se=summary(fit)$coefficients[2,2],
                 additive_nonzero_pips=sum(z$pip[z$gene=="ITGAD" & z$model=="additive"]!=0))
# CS count sensitivity uses each saved model's own purity. No re-fitting.
counts <- do.call(rbind,lapply(seq_len(nrow(x$audit)),function(i) {
  a <- x$audit[i,]; r <- m[m$gene==a$gene & m$tissue==a$tissue & m$lead,]
  do.call(rbind,lapply(c(-1,.49,.5,.7,.8,.9),function(q) {
    data.frame(gene=a$gene,tissue=a$tissue,cutoff=if(q<0)"all" else as.character(q),
      additive=sum(r$model=="additive" & r$purity>q),
      npmle=sum(r$model=="npmle" & r$purity>q))
  }))
}))
ranks <- do.call(rbind,lapply(which(m$lead),function(i) {
  a <- m[i,]
  h <- m[m$gene==a$gene & m$tissue==a$tissue & m$model==a$model & m$cs==a$cs,]
  h <- h[order(-h$pip),]
  other <- z[z$gene==a$gene & z$tissue==a$tissue & z$model!=a$model & z$snp==a$snp,]
  stopifnot(nrow(other)==1L,abs(a$pip-h$pip[1])<1e-10)
  data.frame(gene=a$gene,tissue=a$tissue,model=a$model,cs=a$cs,lead=a$bp,
             purity=a$purity,size=nrow(h),lead_pip=a$pip,other_model_pip=other$pip,
             n_equal_top=sum(abs(h$pip-a$pip)<1e-10),
             runner_up=h$bp[2],runner_pip=h$pip[2],gap=a$pip-h$pip[2])
}))
stopifnot(nrow(desc)==19,nrow(ranks)==32,nrow(counts)==60)
dir.create(out,mode="0700")
for (nm in c("desc","it","counts","ranks")) {
  dest <- c(desc="observed_contrasts",it="itg_marginal",counts="purity_sensitivity",ranks="lead_rankings")
  write.csv(get(nm),file.path(out,paste0(dest[nm],".csv")),row.names=FALSE,na="")
}
print(it)
print(transform(desc,lo=round(min_loo,3),hi=round(max_loo,3),
    mean=round(mean_gap,3),med=round(median_gap,3))[,c("gene","tissue","lead","mean","med","lo","hi","outside_homozygotes")])

