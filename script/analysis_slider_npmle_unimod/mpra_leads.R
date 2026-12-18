#!/usr/bin/env Rscript
# Descriptive feasibility check. Saved CS summaries do not establish unique leads.
source("script/analysis_slider_npmle_unimod/followup.R")
source(file.path(fu_code, "followup_inventory.R"))

mpra_saved_leads <- function(input, out) {
  assays <- fu_manifest(input, "annotations", NULL, c("Blood","Liver"), "mpra_annotations.csv")
  results <- list()
  for (method in fu_methods) {
    cs <- fi_inventory(method, leads = TRUE)
    for (k in seq_along(fu_scopes)) for (j in seq_len(nrow(assays))) {
      row <- assays[j, ]
      d <- cs[[k]]
      d <- d[d$tissue == row$tissue & d$class != "unpaired", ]
      x <- fu_read(row$path, c("snp","value"))
      stopifnot(!anyDuplicated(x$snp), all(x$value %in% 0:1))
      ids <- ff_snp_id(d$lead_snp)
      hit <- x$value[match(ids, x$snp)]
      groups <- list(comparable = rep(TRUE, nrow(d)), shared = d$class == "shared",
                     changed_lead = d$changed_lead, additional = d$additional,
                     new = d$class == "new", non_overlapping = d$class == "non_overlapping")
      observed <- d$pair[!is.na(hit) & !is.na(d$pair)]
      both <- observed[duplicated(observed)]
      for (group in names(groups)) for (model in c("additive","slider")) {
        if (model == "additive" && group %in% c("additional","new")) next
        i <- which(groups[[group]] & d$model == model)
        results[[length(results)+1L]] <- data.frame(
          method, scope = fu_scopes[k], annotation = row$annotation, tissue = row$tissue, group, model,
          cs = length(i), measured = sum(!is.na(hit[i])), hits = sum(hit[i], na.rm = TRUE),
          unique_measured_snps = length(unique(ids[i][!is.na(hit[i])])),
          both_measured = if (group %in% c("shared","changed_lead")) sum(d$pair[i] %in% both) else NA_integer_)
      }
    }
  }
  fu_csv(data.table::rbindlist(results), file.path(out, "saved_lead_coverage.csv"))
}
if (sys.nframe() == 0L) mpra_saved_leads(Sys.getenv("FU_INPUT", "data/slider_enrichment_coloc"),
                                         "output/slider_mpra_check")
