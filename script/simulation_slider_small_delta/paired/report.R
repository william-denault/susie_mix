# Results for four fits of each phenotype. "slider" is the NPMLE arm.
# Align rows before contrasting methods, never rely on checkpoint order.
sd_paired_align <- function(x, effect = FALSE) {
  methods <- c("additive", "mix", "slider", "uniform")
  id <- c("rep_id", "cell", if (effect) "causal")
  truth <- c(id, "block", "k", "pve", "scenario", if (effect) c("delta","beta_sign","maf"))
  stopifnot(setequal(x$method, methods), all(x$block == ceiling(x$rep_id/2)))
  arms <- lapply(split(x, x$method)[methods], function(d) {
    d <- d[do.call(order, d[id]), ]
    rownames(d) <- NULL
    d
  })
  ref <- arms$additive
  stopifnot(!anyDuplicated(ref[id]),
            all(vapply(arms, function(d) identical(d[truth],ref[truth]), logical(1))))
  arms
}

# Normal intervals use the same paired replicate blocks for both arms.
# Keep separate denominators, since coverage is conditional on retained sets.
sd_paired_contrast <- function(x, y, label) {
  stopifnot(identical(rownames(x$z), rownames(y$z)))
  result <- as.list(100 * sd_interval(x,y))
  names(result) <- paste0(label, c("_pp","_se_pp","_lo95_pp","_hi95_pp"))
  result
}

sd_paired_metrics <- function(arms, by_pve) {
  a <- arms$additive
  key <- if (by_pve) interaction(a$scenario,a$pve,drop=TRUE) else a$scenario
  sd_bind(lapply(split(seq_len(nrow(a)),key), function(i) {
    measure <- function(metric,num,den) {
      r <- lapply(arms, function(d) sd_ratio(d[[num]][i],d[[den]][i],d$block[i]))
      n <- r$slider
      u <- r$uniform
      ref <- r$additive
      m <- r$mix
      data.frame(scenario=a$scenario[i[1]], pve=if (by_pve) a$pve[i[1]] else "all",
                 metric, purity_gt=.5, datasets=length(i), blocks=n$blocks,
                 npmle_num=n$a, npmle_den=n$b, npmle_pct=100*n$value,
                 uniform_num=u$a, uniform_den=u$b, uniform_pct=100*u$value,
                 additive_pct=100*ref$value, mix_pct=100*m$value,
                 sd_paired_contrast(n,u,"npmle_minus_uniform"),
                 sd_paired_contrast(n,ref,"npmle_minus_additive"),
                 sd_paired_contrast(u,ref,"uniform_minus_additive"),
                 sd_paired_contrast(m,ref,"mix_minus_additive"), row.names=NULL)
    }
    rbind(measure("power","recovered","n_truth"),measure("coverage","covered","n_cs"))
  }))
}

# Count a call only when the true SNP was recovered. Denominator = all
# simulated causal SNPs. A call at true zero is a false positive, with no sign.
sd_paired_calls <- function(arms, by_pve) {
  a <- arms$additive
  architecture <- ifelse(a$scenario=="mixed","mixed","common")
  key <- interaction(architecture,abs(a$delta),if (by_pve) a$pve else rep(0,nrow(a)),drop=TRUE)
  sd_bind(lapply(split(seq_len(nrow(a)),key), function(i) {
    magnitude <- abs(a$delta[i[1]])
    one <- function(level, threshold) {
      rate <- function(d) {
        called <- d$recovered[i] & d[[paste0(level,"_lfsr")]][i] < threshold
        stopifnot(!anyNA(called))
        sd_ratio(as.integer(called),rep(1L,length(i)),d$block[i])
      }
      n <- rate(arms$slider)
      u <- rate(arms$uniform)
      data.frame(architecture=architecture[i[1]], magnitude,
                 pve=if (by_pve) a$pve[i[1]] else "all",
                 type=if (magnitude==0) "false_call" else "detection",
                 level, lfsr_lt=threshold, n_true=length(i), blocks=n$blocks,
                 npmle_called=n$a, npmle_pct=100*n$value,
                 uniform_called=u$a, uniform_pct=100*u$value,
                 sd_paired_contrast(n,u,"npmle_minus_uniform"), row.names=NULL)
    }
    rbind(one("cs",.05),one("cs",.10),one("snp",.05),one("snp",.10))
  }))
}

sd_paired_report <- function(performance, effects, output, folder, full=TRUE) {
  p <- sd_paired_align(performance)
  e <- sd_paired_align(effects,TRUE)
  a <- p$additive
  j <- rep(seq_len(nrow(a)),a$k)
  stopifnot(all(a$k==a$n_truth), nrow(e$additive)==length(j),
            all(a$rep_id[j]==e$additive$rep_id), all(a$cell[j]==e$additive$cell),
            all(e$additive$causal==sequence(a$k)))
  for (m in names(p)) {
    stopifnot(all(p[[m]]$recovered==rowsum(as.integer(e[[m]]$recovered),j,reorder=FALSE)[,1]))
  }
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  csv <- function(x,path,name) write.csv(x,file.path(path,paste0(name,".csv")),row.names=FALSE)
  csv(rbind(sd_paired_metrics(p,FALSE),sd_paired_metrics(p,TRUE)),output,"paired_power_coverage")
  csv(rbind(sd_paired_calls(e,FALSE),sd_paired_calls(e,TRUE)),output,"paired_delta_calls")
  if (full) {
    source(file.path(folder,"15_small_delta.R"),local=TRUE)
    source(file.path(folder,"16_small_delta_by_pve.R"),local=TRUE)
  }
  # Each arm reuses the same additive and MIX results. Within these folders
  # "slider" always refers to the prior printed above that arm's figure.
  for (m in c("slider","uniform")) {
    tag <- if (m=="slider") "npmle" else "uniform"
    label <- if (m=="slider") "Slider with NPMLE prior" else "Slider with uniform prior"
    path <- file.path(output,tag)
    dir.create(path,showWarnings=FALSE)
    arm <- function(x) {
      d <- x[[m]]
      d$method <- "slider"
      sd_bind(list(x$additive,x$mix,d))
    }
    perf <- arm(p)
    eff <- arm(e)
    saveRDS(list(performance=perf,effects=eff),file.path(path,"replicates.rds"))
    csv(sd_performance(perf,TRUE),path,"pooled")
    csv(sd_performance(perf),path,"by_causal_count_and_pve")
    z <- sd_effect_table(eff)
    z$direction[z$delta==0] <- NA_character_
    detection <- function(extra=character()) {
      d <- sd_detection(z,extra)
      zero <- d$magnitude==0
      if (any(zero))
        d[zero,c("snp_correct","snp_wrong","snp_correct_pct","snp_sign_accuracy_pct")] <- NA
      d$type <- ifelse(zero,"false_call","detection")
      d
    }
    csv(detection(),path,"delta_detection")
    csv(detection(c("k","pve")),path,"delta_by_causal_count_and_pve")
    if (any(z$delta!=0)) csv(sd_detection(z[z$delta!=0,],"direction"),path,"delta_by_sign")
    if (full) {
      plots <- file.path(path,"figures")
      small_delta_by_pve(path,plots,folder,slider_prior=label)
      small_delta_by_pve(path,plots,folder,slider_prior=label,causal_count=1)
      small_delta_by_pve(path,plots,folder,slider_prior=label,by_sign=TRUE)
    }
  }
  invisible(output)
}
