# Regression checks for the verified GTEx run and the top-SNP switch estimand.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
source("script/analysis/colocalization/slider_coloc.R")
# Both winners must be unique. A tied eQTL lead alone does not exclude a pair.
d <- data.table(gene=letters[1:5],locus=letters[1:5],
                additive_H4=c(.80,.95,.94,.79,.90), slider_H4=c(.82,.9,.9,.83,.78),
                switched=c(TRUE,NA,FALSE,TRUE,TRUE),changed_lead=c(NA,TRUE,FALSE,TRUE,TRUE))
d[,':='(min_H4=pmin(additive_H4,slider_H4),delta_H4=slider_H4-additive_H4)]
z <- co_counts(d,.8)
stopifnot(z$both_supported==3,z$supported_unique_tops==2,z$supported_switches==1,
          z$gain==1,z$loss==1,z$switch_rate==.5,is.na(co_counts(d,.99)$switch_rate))
run <- "slider_fit_npmle_unimod/summaries/followup/both/94cfcce881b98d68571164dbf11a29c1"
if (dir.exists(run)) {
  out <- co_collect(run)
  a <- out$matched_summary[method=="npmle" & scope=="all_reported" & trait=="all" & threshold==.8]
  g <- a[lead_group=="all"]
  stopifnot(g$assessed==4059,g$unique_tops==4056,g$switches==202,g$both_supported==102,
            g$supported_unique_tops==100,g$supported_switches==3,g$gain==0,g$loss==4,
            sum(a[lead_group!="all"]$supported_unique_tops)==g$supported_unique_tops,
            a[lead_group=="changed"]$supported_unique_tops==7)
  s <- out$primary_switches
  stopifnot(identical(s$gene,c("DDO","TMEM184A","TADA2A")), all(s$changed_lead),
            all(s$switch_unimodal_all_reported & s$switch_npmle_purity_gt_0.5 & s$switch_unimodal_purity_gt_0.5),
            all(s$additive_top_pp>s$slider_top_pp_under_additive),
            all(s$slider_top_pp>s$additive_top_pp_under_slider),
            s[gene=="DDO", additive_runner_up_pp > slider_top_pp_under_additive],
            abs(s[gene=="DDO",slider_candidate_gain]-.155126257225898)<1e-10,
            nrow(out$primary_changed_leads)==7,nrow(out$primary_unmatched)==10,
            out$primary_unmatched[class=="new",gene]=="ITGAD")
  original <- fread(file.path(run,"all_reported","coloc_switches.csv"))
  o <- original[method=="npmle" & comparison=="matched"]
  keys <- c(co_keys,"additive_cs","slider_cs","additive_top_snp","slider_top_snp")
  stopifnot(fsetequal(o[,..keys],out$primary_all_switches[,..keys]))
  message("PASS verified counts, rankings, annotations of lead changes and recurrence")
}
message("PASS H4 cutoff, ties, gains and losses")
