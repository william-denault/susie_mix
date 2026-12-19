# Run from the susie_mix root with Rscript --vanilla.
source("script/sim/slider_sign_recovery.R")

# Opposite signs can both be correct. Flipping both preserves the product
# but must fail the joint check. Include strict cutoffs and unsigned controls.
d <- data.frame(prior = "npmle", arm = "gtex", cs = TRUE, V = 1,
                beta  = c( 1, -1,  1, -1, 1, 1, 0, 1, 1),
                truth = c(-1, -1,  1,  1, 1, 0, NA, 1, 1),
                bhat  = c( 1,  1,  1,  1, 1, 1, 1, 1, 1),
                dhat  = c(-1,  1, -1,  1, 1, 1, 1, 1, 1),
                lfsr  = c(.01,.02,.05,.08,.10,.01,.01,.01,.01))
d$V[8] <- 0
d$cs[9] <- FALSE
r <- slider_sign_recovery(out = NULL, trials = d)
a <- r$overall
stopifnot(all(a$simulated == 7), all(a$called == c(2,4)),
          all(a$beta_correct == c(1,2)), all(a$delta_correct == c(1,2)),
          all(a$both_correct == 1), all(a$both_pct == c(50,25)),
          any(r$by_sign$called == 0),
          all(is.na(r$by_sign$both_pct[r$by_sign$called == 0])))
message("Single-SNP sign recovery checks passed.")
