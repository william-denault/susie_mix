# From the project root: Rscript --vanilla script/analysis_slider_npmle_unimod/tests/test_case_selection.R
source("slider_fit_npmle_unimod/runtime/slider_em_utils.R")
source("slider_fit_npmle_unimod/runtime/agreement_plot_functions.R")
source("script/analysis_slider_npmle_unimod/case_selection.R")
source("script/analysis_slider_npmle_unimod/case_pipeline.R")

for (method in case_methods) {
  # Two high-purity Slider sets per region, plus a third at the excluded boundary.
  # The equal-count and fewer-count regions qualify through just one of the sets.
  regions <- data.frame(gene = "ABCD", tissue = c("Heart","Thyroid","Liver","Lung","Skin"),
    n_cs_additive = c(2L, 3L, 1L, NA_integer_, 2L), n_cs_slider = 3L,
    status = c(rep("comparable",3), "fit_unavailable","comparable"), sample_check = "unavailable")
  make <- function(model, sizes) {
    i <- rep(seq_len(nrow(regions)), sizes)
    k <- sequence(sizes)
    data.frame(gene=regions$gene[i], tissue=regions$tissue[i], model=model, cs=paste0("L",k),
               lead_snp=paste0("rs",k), purity=ifelse(model == "slider" & k == 3L, .5, .94))
  }
  d <- make("slider", regions$n_cs_slider)
  a <- make("additive", c(2,3,1,0,2))
  files <- data.frame(gene="ABCD",file="gene_000001.rds",status="included")
  settings <- list(results_root=method, results_dir=file.path(method,"iteration_001/results"),
                   iteration="iteration_001",baseline_dir="results",gene_index=files)
  meta <- list(settings=settings,progress=list(complete=TRUE),files=files)
  agr <- list(metadata=c(meta,list(source_summary=meta)),results=regions,cs=rbind(a,d))
  d$cs_lfsr <- d$lead_lfsr <- .05
  d$cs_lfsr[d$tissue == "Heart" & d$cs == "L1"] <- .01
  d$lead_lfsr[d$tissue == "Thyroid" & d$cs == "L2"] <- .03
  d$cs_lfsr[d$tissue == "Lung" & d$cs == "L3"] <- .02
  delta <- list(metadata=meta, files=files, results=d)
  ans <- cs_select_cases(delta, agr, method)
  z <- ans$cases[match(regions$tissue[1:4], ans$cases$tissue), ]
  stopifnot(nrow(ans$cases)==4, nrow(ans$cs)==12, all(z$n_cs_slider==2L),
            identical(z$count_pattern,c("2_vs_2","3_vs_2","1_vs_2",NA_character_)),
            identical(z$cs_targets,c("rs1","","","rs3")),
            identical(z$lead_targets,c("","rs2","","")),
            identical(z$count_targets,c("","","rs1;rs2","")),
            sum(ans$cs$cs_lfsr05)==2L, sum(ans$cs$lead_lfsr05)==1L,
            !any(ans$cs$tissue=="Skin"), sum(ans$cs$count_target)==2L)
  pages <- case_books(ans$cases)
  stopifnot(nrow(pages)==4L, setequal(pages$focus,c("rs1","rs2","rs1;rs2","rs3")))
  # A genuine discrepancy still has to be rejected.
  bad <- agr
  bad$results$n_cs_slider[1] <- 1L
  stopifnot(inherits(try(cs_select_cases(delta,bad,method),silent=TRUE),"try-error"))
  cat("PASS",method,"- all sibling sets retained, page targets and purity counts correct\n")
}
