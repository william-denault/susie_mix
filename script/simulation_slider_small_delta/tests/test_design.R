# Independent checks of phenotype generation, CS mapping and margins.
file <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
root <- dirname(dirname(normalizePath(file)))
for (name in c("design","metrics","summaries")) source(file.path(root,paste0(name,".R")))
s <- sd_settings()
cells <- sd_design(s)
stopifnot(nrow(cells)==92, nrow(cells)*s$n_rep==36800,
          all(table(cells$k,cells$scenario)[,1:5]==4))
set.seed(3314)
X <- matrix(rbinom(500*10,2,.29),500)
g <- list(X=X,eligible=1:10)
a <- sd_draw(g,1,s)
b <- sd_draw(g,2,s)
stopifnot(all(a$signs == -b$signs),all(a$mix==b$mix))
for(i in seq_len(nrow(cells))) {
  cell <- cells[i,]
  z <- sd_simulate(X,a,cell)
  stopifnot(!anyDuplicated(z$truth),all(abs(z$delta)%in%s$magnitudes),
            length(z$delta)==cell$k,
            abs(var(z$y-sqrt(1-cell$pve)*a$noise)-cell$pve)<1e-9,
            length(unique(abs(z$delta)))==if (cell$scenario=="mixed") cell$k else 1L)
}
# Separate the number of recovered variants, sets, and covered sets.
truth <- list(truth=1:3,delta=c(.1,-.2,.35),beta_sign=c(-1,1,-1),maf=rep(.31,3))
fit <- list(pip=c(.90,.9,.5,.6),sets=list(cs=list(c(1L,2L),1L,4L,3L),
    cs_index=1:4,purity=data.frame(min.abs.corr=c(.76,1,1,.5))))
f <- sd_score(fit,"additive",truth)
stopifnot(with(f$performance,n_cs==3 && covered==2 && recovered==2 && recovered90==1))
fit$sets <- list()
none <- sd_score(fit,"additive",truth)
stopifnot(none$performance$n_cs==0,none$performance$n_truth==3,!any(none$effects$recovered))
sign_test <- sd_delta_score(c(.01,.06,.93),c(-1,0,1))
stopifnot(abs(sign_test[1]-.07)<1e-12,sign_test[2]==1)
rat <- sd_ratio(c(1,1,0,1),c(1,1,1,1),c(1,1,2,2))
stopifnot(sd_interval(rat)[1]==.75,sd_interval(rat)[2]==.25,
          sd_interval(rat,rat)[2]==0)
message("Passed design, coverage, power, zero-CS, lfsr and paired uncertainty tests.")
