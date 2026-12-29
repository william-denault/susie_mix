# Reconcile the historical uniform-prior figure and the matched MIX rerun.
source("script/simulation_slider_small_delta/summaries.R")
u49_base <- "output/slider_small_delta/paired_snp_full/summary"
u49_paths <- c("output/slider_small_delta/uniform_full/summary/replicates.rds",
    file.path(u49_base,c("replicates.rds","mix_comparison.rds","mix_purity_contrasts.csv")),
    "summary/simulation/native_purity/pooled.csv")
u49_cuts <- c(50,60,70,80,90,95,99)
u49_data <- function() {
  stopifnot(unname(tools::md5sum(u49_paths[1]))=="3e75a331110f32ef61bbdad4110830aa")
  old <- readRDS(u49_paths[1])$performance
  replay <- readRDS(u49_paths[2])$performance
  mix <- readRDS(u49_paths[3])
  ready <- function(x) {
    x <- x[x$cell<=124,]
    x <- x[order(x$rep_id,x$cell),]
    stopifnot(nrow(x)==49600L,!anyDuplicated(x[c("rep_id","cell")]),
       all(x$scenario!="0.00"),sum(x$scenario=="mixed")==4800,
       all(x$block==ceiling(x$rep_id/2)),all(x$n_truth==x$k),sum(x$n_truth)==126400)
    x
  }
  old <- lapply(split(old,old$method),ready)
  replay <- lapply(split(replay,replay$method),ready)
  dosage <- lapply(split(mix$dosage,mix$dosage$method),ready)
  coding <- ready(mix$coding_first)
  ref <- old$additive
  for(x in c(old,replay,dosage,list(coding))) for(key in c("rep_id","cell","block","pve","scenario","k"))
    stopifnot(all(x[[key]]==ref[[key]]))
  for(n in grep("^(n_cs|covered|recovered)",names(ref),value=TRUE)) {
    suffix <- sub("^[^0-9]+","",n)
    col <- paste0(sub("[0-9]+$","",n),"_gt",if(nzchar(suffix))suffix else "50")
    stopifnot(all(ref[[n]]==replay$additive[[n]]),all(ref[[n]]==dosage$additive[[col]]),
              all(old$mix[[n]]==coding[[n]]),all(old$slider[[n]]==replay$uniform[[n]]))
  }
  message("Verified all three historical methods per phenotype at seven thresholds.")
  list(susie=ref,mix_native=old$mix,uniform_native=old$slider,
       mix_coding_dosage=dosage$mix_coding_first,mix_snp=dosage$mix,uniform_dosage=dosage$uniform)
}

u49_summary <- function() {
  arms <- u49_data()
  ref <- arms$susie
  pairs <- list(c("mix_coding_dosage","mix_native"),c("mix_snp","mix_coding_dosage"),
                c("uniform_native","mix_native"),c("uniform_dosage","mix_snp"))
  keys <- expand.grid(k=c("pooled",1:4),cut=u49_cuts,stringsAsFactors=FALSE)
  rows <- lapply(seq_len(nrow(keys)),function(j) {
    k <- keys$k[j]
    cut <- keys$cut[j]
    i <- which(k=="pooled" | ref$k==k)
    rates <- lapply(arms,function(x) {
      suffix <- if("n_cs_gt50" %in% names(x)) paste0("_gt",cut) else if(cut==50) "" else cut
      getn <- function(name) x[[paste0(name,suffix)]][i]
      list(power=sd_ratio(getn("recovered"),ref$k[i],ref$block[i]),
           coverage=sd_ratio(getn("covered"),getn("n_cs"),ref$block[i]))
    })
    one <- function(m,b) {
      a <- rates[[m]]
      power <- 100*sd_interval(a$power,rates[[b]]$power)
      cov <- 100*sd_interval(a$coverage,rates[[b]]$coverage)
      data.frame(k,purity_gt=cut/100,method=m,reference=b,datasets=length(i),
        recovered=a$power$a,causal=a$power$b,covered=a$coverage$a,sets=a$coverage$b,
        power_pct=100*a$power$value,coverage_pct=100*a$coverage$value,
        gain_pp=power[1],lo95=power[3],hi95=power[4],coverage_gain_pp=cov[1],
        coverage_lo95=cov[3],coverage_hi95=cov[4],row.names=NULL)
    }
    do.call(rbind,c(lapply(names(rates),one,b="susie"),lapply(pairs,function(p) one(p[1],p[2]))))
  })
  z <- do.call(rbind,rows)
  base <- subset(z,k=="pooled" & reference=="susie")
  hist <- read.csv(u49_paths[5])
  x <- subset(base,method %in% c("susie","mix_native","uniform_native"))
  stopifnot(all(hist$method==rep(c("additive","mix","slider"),7)),
      all(x$purity_gt==hist$purity_gt),all(x$recovered==hist$recovered),all(x$sets==hist$n_cs),
      all(x$covered==hist$covered),max(abs(x$gain_pp-hist$gain_pp))<1e-9)
  expected <- c(65.83,69.44,70.77,62.04,64.10,67.45,57.72,57.94,63.61,
                48.20,45.73,54.20,36.52,32.82,42.09)
  stopifnot(all(round(x$power_pct[x$purity_gt %in% c(.5,.7,.8,.9,.95)],2)==expected))
  ctrl <- subset(read.csv(u49_paths[4]),pool=="original_cells" & rule!="all" & right=="additive")
  for (m in c(mix_snp="mix",uniform_dosage="uniform",mix_coding_dosage="mix_coding_first")) {
    name <- switch(m,mix="mix_snp",uniform="uniform_dosage",mix_coding_first="mix_coding_dosage")
    y <- base[base$method==name,]
    b <- ctrl[ctrl$left==m & ctrl$metric=="power",]
    stopifnot(nrow(b)==7,all(y$recovered==b$left_num),max(abs(y$lo95-b$lo95_pp))<1e-9,
              all(y$covered==ctrl$left_num[ctrl$left==m & ctrl$metric=="coverage"]))
  }
  message("Matched the 15 displayed powers and the RCC common-dosage controls.")
  z
}
