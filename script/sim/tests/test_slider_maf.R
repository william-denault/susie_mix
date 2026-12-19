# Run from susie_mix. Tests require no real donor-level data or refitting.
source("script/analysis/slider_lead_maf.R")
source("script/sim/run_slider_maf.R")
check_maf <- function() {
  root <- tempfile()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  dir.create(file.path(root, "npmle"), recursive = TRUE)
  tissue <- c("Brain", "Prostate", "Ovary", "Testis", "Vagina", "Blood")
  d <- data.frame(gene = paste0("test",1:6), tissue, cs_number = 1L,
    component = 1L, lead_snp = paste0("chr1_",1:6,"000000_A_T_b38_A"),
    lead_index = 1L, lead_pip = .75, lead_delta_forced = c(FALSE,FALSE,FALSE,FALSE,TRUE,FALSE),
    lead_delta_mean = c(.2,-.3,.8,.2,0,-.6), lead_lfsr = c(.01,.049,.05,.1,1,.025),
    lead_n0 = c(75,53,45,19,80,6), lead_n1 = c(20,36,40,52,16,18))
  d$lead_n2 <- 100 - d$lead_n0 - d$lead_n1
  saveRDS(list(results=d,audit=data.frame(n_cs=rep(1,6)), errors=data.frame(),
          metadata=list(progress=list(complete=TRUE), settings=list(results_root="npmle"))),
          file.path(root,"npmle","delta_summary.rds"))
  cache <- transform(d, beta = c(1,1,-1,1,-1,-1))[6:1, ]
  dat <- slider_maf_data("npmle","full",root,cache)
  stopifnot(dat$counted_af[6] == .85, dat$maf[6] == .15, dat$beta[6] == -1)
  result <- slider_lead_maf("npmle", "full", root, cache, out = root)
  a <- subset(result$overall, group == "All")
  stopifnot(all(a$leads==6), all(a$estimable==5), all(a$calls==c(3,4)),
            all(a$negative==2), isTRUE(all.equal(a$pct_same, c(200/3,50))))
  # Calls-only inputs must never masquerade as all-lead denominators.
  dat <- transform(subset(dat, lead_lfsr < .05),source="calls",maf_basis="fitted")
  selected <- maf_summary(maf_annotate(dat),.05)$overall
  stopifnot(all(is.na(selected$pct_called_estimable)), all(is.na(selected$leads)),
            inherits(try(maf_summary(maf_annotate(dat),.10),silent=TRUE),"try-error"))
  # One eligible draw at 0.2, no eligible draws at 0.05.
  z <- expand.grid(prior=c("npmle","unimodal"), arm=c("raw","gtex"),
                   rep=1L, beta=c(-1,1), truth=-1:1, stringsAsFactors=FALSE)
  z <- transform(z,maf=.2,n0=63L,n1=29L,n2=8L,cs=TRUE,V=1,lfsr=.05,
                 bhat=beta,dhat=truth)
  z$lfsr[z$truth==1] <- .01
  audit <- data.frame(maf=c(.05,.2,.2),rep=c(1L,1L,2L),global_pass=TRUE,
                      eligible=c(FALSE,TRUE,FALSE),n0=c(90,63,70),n1=c(10,29,28),n2=c(0,8,2))
  write.csv(audit,file.path(root,"eligibility.csv"),row.names=FALSE)
  saveRDS(z,file.path(root,"trials.rds"))
  r <- maf_sim_summary(root,plots=FALSE)$rates
  e <- subset(r,maf==.2 & truth_group=="nonadditive" & cutoff==.05)
  stopifnot(all(e$pct_all==25), all(e$pct_eligible==50), all(e$pct_both_correct==100),
            all(e$mean_abs_true_beta_all==1), all(e$mean_abs_true_beta_called==1),
            all(is.na(r$mean_abs_true_beta_called[r$calls==0])),
            all(is.na(r$pct_eligible[r$maf==.05])), all(is.na(r$both_correct[r$truth_group=="additive"])))
  # Perfect recovery of opposite signs still counts against sign agreement.
  p <- pool_maf_calls(r)
  h <- subset(p, truth_group=="nonadditive" & cutoff==.05)
  a <- subset(p, truth_group=="additive")
  stopifnot(nrow(p)==16L, nrow(h)==4L, all(h$estimable==4), all(h$calls==2),
            all(h$same_sign==1), all(h$pct_same==50), all(h$both_correct==2),
            all(is.na(a$both_correct)), all(is.na(a$pct_both_correct)),
            all(is.na(a$pct_same[a$calls==0])), all(a$pct_same[a$calls>0]==0))
  # Unequal MAF strata are pooled by the number of calls, not by percentages.
  pair <- rbind(e, transform(e, maf=.3, calls=3, same_sign=3, both_correct=2))
  h <- pool_maf_calls(pair)
  stopifnot(all(h$calls==5), all(h$pct_same==80), all(h$pct_both_correct==80))
  message("MAF checks passed.")
}
check_maf()
