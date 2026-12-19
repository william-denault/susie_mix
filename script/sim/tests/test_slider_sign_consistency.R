# From the project root, Rscript --vanilla script/sim/tests/test_slider_sign_consistency.R
source("script/analysis/slider_sign_consistency.R")
leads <- data.frame(tissue=c("Brain","Brain","Brain","Ovary","Blood","Nerve","Nerve"),
   beta=c(-1,1,-1,1,1,0,-1),lead_delta_mean=c(-1,-1,1,1,-1,1,1),
   lead_delta_forced=c(rep(FALSE,6),TRUE),lead_lfsr=c(.049,.099,.06,.10,.50,.08,0))
g <- gtex_sign_consistency(leads,out=NULL)
z <- subset(g$pooled,group=="All")
stopifnot(identical(z$cutoff,c(.05,.10,.50)),all(z$n_signed==c(1,3,4)),
          z$calls[2]==4,z$nn[2]==1,z$pn[2]==1,z$np[2]==1,z$pp[2]==0,
          z$pct_beta_neg_if_delta_neg[2]==50, z$pct_beta_neg_if_delta_pos[2]==100,
          is.na(z$pct_beta_neg_if_delta_pos[1]),z$gap_pp[3]==0)
# Two negative-negative normalized pairs. Only one stays negative-negative
# on the original sample. In the other draws, 3 out of 4 comparisons do.
x <- expand.grid(arm=c("raw","gtex"),rep=1:3,stringsAsFactors=FALSE)
x$prior <- "unimodal"
x$cell <- 1
x$truth <- -.25
x$beta <- -1
x$cs <- TRUE
x$V <- 1
x$bhat <- -1
x$dhat <- ifelse(x$arm=="raw" & x$rep==1,1,-1)
x$lfsr <- ifelse(x$arm=="gtex" & x$rep==3,.10,.04)
s <- simulated_sign_consistency(x,out=NULL)
h <- subset(s$paired,cutoff==.10)
stopifnot(h$gtex_nn==2,h$raw_nn==1,h$raw_nn_also_pass==1,
   h$pct_nn_other_draw==75,h$pct_nn_same_draw==50,h$both_signs_correct==2,
   all.equal(s,simulated_sign_consistency(x[nrow(x):1,],out=NULL))==TRUE)
x$V <- 0
s <- simulated_sign_consistency(x,out=NULL)
stopifnot(all(s$association$n_signed==0),all(is.na(s$paired$pct_nn_other_draw)))
message("Directional sign checks passed.")
