#!/usr/bin/env Rscript
# Run from susie_mix. Supply a fresh ID, e.g. Rscript --vanilla
# script/figure_manuscript/08_s40_checks.R s40_66106005_02
# Descriptive sensitivity checks on all NPMLE SNP-level calls in S40.
# No refitting. Recurrent means called in at least two distinct tissues.

s40_checks <- function(run) {
  stopifnot(length(run)==1L, grepl("^[a-zA-Z0-9_-]+$",run))
  out <- file.path("summary","analysis",run)
  if (file.exists(out)) stop("Choose an unused ID. Found ",out)
  fig <- "output/figure_manuscript"
  src <- c(
    "script/figure_manuscript/08_s40_checks.R",
    "script/figure_manuscript/08_s40_npmle.R",
    file.path(fig,"s40_npmle","slider_lead_effects_npmle.rds"),
    file.path(fig,"s40_npmle","sign_counts.csv"),
    file.path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/plot",
              "slider_lead_lfsr_lt_0.05","selected_cs.csv"),
    "output/slider_expression/npmle/gene_tissue.csv",
    file.path(fig,"sharing","recurrent_leads.csv"),
    file.path(fig,"sharing","eligibility.csv"))
  stopifnot(all(file.exists(src)))
  source(src[2],local=TRUE)
  d <- s40_data(src[3])$leads
  counts <- s40_counts(d)
  stopifnot(identical(read.csv(src[4]),rbind(counts$pooled,counts$tissue)))
  x <- d[d$called,]

  # The counted allele is part of the stored SNP ID. Retain the lead of
  # each component, without a lead PIP threshold or restriction to paired fits.
  x$pair <- paste(x$gene,x$lead_snp,sep="\r")
  stopifnot(!anyDuplicated(x[c("pair","tissue")]))
  x$recurrent <- duplicated(x$pair) | duplicated(x$pair,fromLast=TRUE)
  id <- c("gene","tissue","cs_number","component","lead_snp")
  a <- read.csv(src[5])
  stopifnot(!anyDuplicated(a[id]),nrow(a)==nrow(x),all(a$purity>.5))
  x <- merge(x,a[c(id,"lead_n0","lead_n1","lead_n2")],by=id,all.x=TRUE)
  cols <- c("gene","tissue","n","zero_fraction")
  header <- names(read.csv(src[6],nrows=0L))
  expn <- read.csv(src[6],colClasses=ifelse(header %in% cols,NA_character_,"NULL"))
  stopifnot(!anyDuplicated(expn[c("gene","tissue")]))
  x <- merge(x,expn,by=c("gene","tissue"),all.x=TRUE)
  stopifnot(nrow(x)==1727L,all(x$n==x$lead_n0+x$lead_n1+x$lead_n2),
            all(x$zero_fraction>=0 & x$zero_fraction<=1))
  x$adequate <- pmin(x$lead_n0,x$lead_n1,x$lead_n2)>=10
  stopifnot(all(x$adequate==(x$lead_n2>=10)),min(x$lead_n2)==5)

  # Compare exact gene, allele-coded SNP and tissue membership against the
  # paper's S39 all-fit sharing table, including the sign of every call.
  eligibility <- subset(read.csv(src[8]),method=="npmle")
  hits <- subset(read.csv(src[7]),method=="npmle" & rule=="all" & cutoff==.05)
  r <- split(x[x$recurrent,],x$pair[x$recurrent])
  ids <- paste(hits$gene,hits$snp,sep="\r")
  stopifnot(eligibility$evaluable_gene_snp==3049L,nrow(hits)==180L,
            !anyDuplicated(ids),setequal(names(r),ids),sum(hits$n_sig)==680L)
  for (i in seq_len(nrow(hits))) {
    z <- r[[ids[i]]]
    stopifnot(nrow(z)==hits$n_sig[i],all(z$same),
              setequal(z$tissue,strsplit(hits$tissues[i],", ",fixed=TRUE)[[1]]),
              sum(z$delta>0)==hits$positive[i],sum(z$delta<0)==hits$negative[i],
              length(unique(sign(z$delta)))==1L)
  }

  # In this export concordance is constant within every called gene-SNP.
  # Count each pair once within each stratum. A pair can occur in both
  # tissue groups, so their distinct-pair totals need not sum to the pooled total.
  tabulate_group <- function(z,group,rule) {
    stopifnot(!anyNA(z$same),!length(intersect(z$pair[z$same],z$pair[!z$same])))
    pair <- z[!duplicated(z$pair),]
    data.frame(group,rule,calls=nrow(z),same=sum(z$same),opposite=sum(!z$same),
      same_pct=100*mean(z$same),pairs=nrow(pair),same_pairs=sum(pair$same),
      same_pair_pct=100*mean(pair$same))
  }
  groups <- list(all_27=rep(TRUE,nrow(x)),highlighted_four=x$four,other_23=!x$four)
  rules <- list(all_calls=rep(TRUE,nrow(x)),recurrent_across_27=x$recurrent,
                single_tissue_across_27=!x$recurrent,
                at_least_10_each_genotype=x$adequate,two_copy_5_to_9=!x$adequate,
                two_copy_5=x$lead_n2==5,
                zero_fraction_gt_half=x$zero_fraction>.5,
                no_zero_counts=x$zero_fraction==0,
                no_zeros_and_10_each=x$zero_fraction==0 & x$adequate)
  tab <- do.call(rbind,lapply(names(groups),function(k)
    do.call(rbind,lapply(names(rules),function(j)
      tabulate_group(x[groups[[k]] & rules[[j]],],k,j)))))
  stopifnot(identical(subset(tab,rule=="all_calls")$same_pairs,c(1082L,47L,1053L)),
            identical(subset(tab,rule=="all_calls")$pairs,c(1227L,149L,1096L)),
            identical(subset(tab,rule=="at_least_10_each_genotype")$same,c(1456L,36L,1420L)),
            identical(subset(tab,rule=="at_least_10_each_genotype")$calls,c(1509L,51L,1458L)))
  discordant <- subset(x,four & !same)
  stopifnot(nrow(discordant)==102L,all(discordant$beta>0 & discordant$delta<0),
            sum(discordant$lead_n2<10)==87L,sum(discordant$zero_fraction>.5)==95L)
  stopifnot(dir.create(out,recursive=TRUE))
  write.csv(tab,file.path(out,"s40_checks.csv"),row.names=FALSE)
  write.csv(data.frame(path=src,md5=unname(tools::md5sum(src))),
            file.path(out,"inputs.csv"),row.names=FALSE)
  writeLines(c(R.version.string,
    "S40, NPMLE. Calls use lead-SNP delta lfsr < 0.05. Concordance compares signs of posterior means.",
    "The four highlighted tissues are ovary, prostate, uterus and vagina. Testis belongs to the other 23.",
    "Recurrence uses all 27 tissues, exact gene and allele-coded SNP. Group-specific pairs may overlap.",
    "All 680 calls at 180 recurrent pairs are distinct gene-SNP-tissue records and agree with S39.",
    "Genotype groups count copies of the globally minor allele. Zero fraction refers to raw counts.",
    "Filters are descriptive checks on existing fits. A gene-tissue expression value applies to every lead."),
    file.path(out,"README.txt"))
  print(tab,row.names=FALSE)
  invisible(tab)
}
if (sys.nframe()==0L) s40_checks(commandArgs(trailingOnly=TRUE))
