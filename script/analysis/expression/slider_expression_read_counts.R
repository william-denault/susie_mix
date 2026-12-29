# Local sensitivity plot only. The older summary contains unscaled mean
# reads, not donor CPM. Never write these files into the RCC results folder.
# Run from the susie_mix project root.
source("script/analysis/slider_expression.R")
destination <- "output/slider_expression_read_counts"
old <- read.csv("results_em/iteration_018/descriptive_results/cs_agreement/region_audit.csv",
                colClasses=c("character","character","numeric","numeric",rep("NULL",5),
                             "integer",rep("NULL",15)))
check(!anyDuplicated(key(old)),"Duplicates in the raw-count source.")
build <- function(method) {
  root <- file.path("slider_fit_npmle_unimod/summaries",method,"vs_susie1.0")
  ag <- readRDS(file.path(root,"agreement_summary.rds"))
  audit <- read.csv(file.path(root,"plot/slider_selection_audit.csv"))
  hits <- read.csv(file.path(root,"plot/slider_cs_lfsr_lt_0.05/selected_cs.csv"))
  check(isTRUE(ag$metadata$progress$complete) && audit$n_delta_errors==0 &&
        audit$n_cs_lfsr05==nrow(hits) && all(hits$cs_lfsr<.05),"Incomplete case export.")
  sig <- function(x) paste(key(x),x$cs,x$lead_snp,sep="\r")
  a <- subset(ag$results,slider_status=="ok" & slider_converged,
              select=c(gene,tissue,n_slider,n_cs_slider))
  b <- subset(ag$cs,model=="slider" & converged)
  ix <- match(key(b),key(a))
  check(!anyDuplicated(key(a)) && !anyNA(ix) && all(tabulate(ix,nrow(a))==a$n_cs_slider) &&
        !anyDuplicated(sig(b)) && all(sig(hits[hits$converged,]) %in% sig(b)),
        "Incomplete credible set export.")
  b$hit <- sig(b) %in% sig(hits)
  b <- subset(b,purity>.5)
  id <- match(key(b),key(a))
  a$n_hp <- tabulate(id,nrow(a))
  a$hit <- tabulate(id[b$hit],nrow(a))>0
  a <- a[a$n_hp>0,]
  hist <- old[match(key(a),key(old)),]
  valid <- is.finite(hist$mean_count) & hist$mean_count>=0 &
           !is.na(hist$n_ind) & hist$n_ind==a$n_slider
  a$mean_reads <- hist$mean_count
  audit <- data.frame(method,eligible=nrow(a),matched=sum(valid),hits=sum(a$hit),
                      matched_hits=sum(a$hit[valid]),missing_count=sum(!is.finite(a$mean_reads)),
                      n_mismatch=sum(a$n_slider!=hist$n_ind,na.rm=TRUE))
  print(audit)
  a <- a[valid,]
  get_rates <- function(w,name) {
    q <- quintile(w$mean_reads,w$tissue)
    data.frame(analysis=name,rates(w$tissue,q,w$hit))
  }
  b$mean_reads <- a$mean_reads[match(key(b),key(a))]
  b <- b[is.finite(b$mean_reads),]
  r <- rbind(get_rates(a,"primary"),get_rates(b,"per_CS"))
  print(subset(r,tissue=="All"))
  dir <- file.path(destination,method)
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  save_csv(r,dir,"quintile_rates")
  save_csv(a,dir,"eligible_pairs")
  audit
}
coverage <- do.call(rbind,lapply(c("unimodal","npmle"),build))
save_csv(coverage,destination,"coverage")
writeLines(c("Local preview using mean read counts before library-size adjustment.",
             "Expression source: results_em/iteration_018/descriptive_results/cs_agreement/region_audit.csv",
             "Current high-purity Slider results, matched on gene, tissue and sample count.",
             "Coverage and missing pairs are documented in coverage.csv.",
             "Run slider_expression.R on RCC for all available pairs and CPM."),
           file.path(destination,"legacy_read_counts.txt"))
plot_comparison(destination,reads=TRUE)
