# Run from susie_mix. Deterministic test of sign selection and paired ratios.
source("script/sim/partial_sign_summary.R")
d <- expand.grid(prior=c("unimodal","npmle"),arm=c("raw","gtex"),rep=1:4,
  beta=c(-2,-1,1,2),truth=c(-1,-.5,-.25,0,.25,.5,1),stringsAsFactors=FALSE)
d$cs <- TRUE
d$call <- abs(d$beta)==2 & (d$arm=="raw" | d$beta*d$truth>0)
d$bhat <- d$beta
d$sd_y <- 2
d$dhat <- d$truth
# Correctly inferred, directionally selected effects at magnitude 0.25.
# At magnitude 0.5 also make one sign error across 8 normalized calls per prior.
i <- with(d, arm=="gtex" & rep==2 & beta==2 & truth==.5)
d$dhat[i] <- -.5
a <- partial_sign_summary(d)
u <- subset(a$by_beta,arm=="gtex" & abs_beta==2 & abs_delta==.5)
weak <- subset(a$by_beta,abs_beta==1)
stopifnot(all(weak$n_calls==0),all(is.na(weak$pct_same_calls)),
          all(u$n_trials==16),all(u$n_calls==8),all(u$n_delta_errors==1),
          all(u$n_beta_errors==0),all(u$pct_true_same_calls==100),
          all(u$pct_same_calls==87.5),all(u$pct_same_all==43.75),
          all(u$call_pct_true_same==100),all(u$call_pct_true_opposite==0))
b <- subset(a$paired,abs_delta==.5 & abs_beta==2)
stopifnot(all(b$n_both==8),all(b$n_raw_only==8),all(b$n_gtex_only==0),
          all(b$n_same_to_opposite==1),all(b$change_pp==37.5),
          all(b$mcse_pp==12.5))
f <- subset(a$by_fitted_beta,abs_delta==.5 & arm=="gtex")
stopifnot(all(f$n_signed_calls[f$bin==5]==8L),
          all(f$n_same_calls[f$bin==5]==7L),
          all(f$n_signed_all[f$bin==3]==16L),
          all(is.na(f$pct_same_calls[f$bin<5])))
# Beta-zero trials are excluded. The paired join is order independent.
d2 <- rbind(d,transform(d[1:2,],beta=0,truth=NA_real_,bhat=0,dhat=NA_real_,call=FALSE))
set.seed(123)
p <- partial_sign_summary(d2[sample.int(nrow(d2)),])
stopifnot(isTRUE(all.equal(a,p)),
          inherits(try(partial_sign_summary(d[-1,]),silent=TRUE),"try-error"))
message("Partial dominance summary checks passed.")
