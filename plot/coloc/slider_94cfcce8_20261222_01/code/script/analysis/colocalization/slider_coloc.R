# Post-process verified component-level coloc results without changing the source run.
# This script uses data.table. The report driver loads it before sourcing this file.
co_scopes <- c("all_reported", "purity_gt_0.5")
co_keys <- c("method", "gene", "tissue", "locus", "trait", "signal")

co_attach_fits <- function(m, p) {
  # Include the GWAS signal and the eQTL component. A gene alone can have many of both.
  stopifnot(all(m$comparison == "matched"), all(m$same_pair), all(m$status == "ok"))
  for (side in c("additive","slider")) {
    rhs <- p[model == side & class == "shared" & status == "ok"]
    k <- c(co_keys, "cs")
    stopifnot(!anyDuplicated(rhs, by=k))
    link <- setNames(c(co_keys, paste0(side, "_cs")), k)
    i <- rhs[m, on=link, which=TRUE]
    stopifnot(length(i) == nrow(m), !anyNA(i), !anyDuplicated(i))
    x <- rhs[i]
    stopifnot(identical(x$top_snp, m[[paste0(side,"_top_snp")]]),
              all(abs(x$H4 - m[[paste0(side,"_H4")]]) < 1e-10),
              all(abs(x$top_pp - m[[paste0(side,"_top_pp")]]) < 1e-10),
              all(x$top_pp >= x$runner_up_pp - 1e-10),
              all((x$n_top == 1L) == !is.na(x$top_snp)))
    if (side == "additive") {
      m[, ':='(pair=x$pair, n_common=x$n_common, jaccard=x$jaccard, gwas_bf_mass=x$gwas_bf_mass)]
    } else {
      stopifnot(all(x$pair == m$pair), all(x$n_common == m$n_common),
                all(abs(x$gwas_bf_mass - m$gwas_bf_mass) < 1e-9))
    }
    for (field in c("converged","purity","lead_alpha","lead_tied","alpha_mass",
                    "eqtl_bf_mass","n_top","runner_up_pp","H3")) {
      set(m, j=paste0(side,"_",field), value=x[[field]])
    }
    set(m, j=paste0(side,"_margin"), value=x$top_pp-x$runner_up_pp)
  }
  m[, ':='(lead_group=fcase(is.na(changed_lead),"tied", changed_lead,"changed", default="same"),
           min_H4=pmin(additive_H4,slider_H4),
           slider_candidate_gain=slider_top_pp-slider_top_pp_under_additive,
           additive_candidate_loss=additive_top_pp-additive_top_pp_under_slider)]
  stopifnot(identical(m$switched, m$additive_top_snp != m$slider_top_snp),
            all(is.na(m$changed_lead) == (m$additive_lead_tied | m$slider_lead_tied)),
            all(abs(m$slider_H4-m$additive_H4-m$delta_H4)<1e-9))
  m
}

co_counts <- function(d, cutoff) {
  # Do not condition the denominator on having observed a switch.
  unique_top <- !is.na(d$switched)
  both <- d$min_H4 >= cutoff
  ok <- both & unique_top
  sw <- d$switched %in% TRUE
  list(assessed=nrow(d), unique_tops=sum(unique_top), switches=sum(sw),
       both_supported=sum(both), tied_top_supported=sum(both & !unique_top),
       supported_unique_tops=sum(ok), supported_switches=sum(ok & sw),
       switch_rate=if (any(ok)) mean(sw[ok]) else NA_real_,
       gain=sum(d$slider_H4 >= cutoff & d$additive_H4 < cutoff),
       loss=sum(d$slider_H4 < cutoff & d$additive_H4 >= cutoff),
       increased=sum(d$delta_H4>0), decreased=sum(d$delta_H4<0),
       supported_genes=uniqueN(d$gene[ok]), supported_loci=uniqueN(d$locus[ok]))
}

co_summaries <- function(x, h) {
  # Treat all fits as converged. Keep the original flags solely for provenance.
  rbindlist(lapply(unique(c(h,0.5,0.7,0.9,0.95)), function(u) {
    a <- x[,co_counts(.SD,u),by=.(method,scope)]
    a[,':='(trait="all",lead_group="all")]
    b <- x[,co_counts(.SD,u),by=.(method,scope,lead_group)][,trait:="all"]
    by_trait <- x[,co_counts(.SD,u),by=.(method,scope,trait)][,lead_group:="all"]
    rbindlist(list(a,b,by_trait),use.names=TRUE)[,threshold:=u]
  }))
}

co_load_scope <- function(run, sc, h, totals) {
  read <- function(name) fread(file.path(run,sc,paste0(name,".csv")),na.strings="NA")
  p <- read("coloc_pairs")
  raw <- read("coloc_changes")
  m <- co_attach_fits(raw[comparison=="matched" & status=="ok"], p)
  m[,scope:=sc]
  stopifnot(nrow(p)==totals$coloc_pairs, sum(p$status=="ok")==totals$coloc_assessed,
            all((p$status=="ok")==is.finite(p$H4)), all((m$min_H4>=h)==(m$transition=="both")),
            sum(m$min_H4>=h & m$switched %in% TRUE)==totals$supported_matched_switches,
            all(m[!is.na(switched),supported_switch==(min_H4>=h & switched)]))
  # Reconcile every trait with the original follow-up, including ties and exclusions.
  audit <- read("coloc_change_summary")[group=="all" & comparison=="matched"]
  sums <- co_summaries(m,h)
  check <- sums[threshold==h & trait!="all" & lead_group=="all"]
  for (nm in c("assessed","unique_tops","both_supported","supported_unique_tops",
               "supported_switches","switches","gain","loss")) {
    stopifnot(all(audit[[nm]] == check[audit,on=.(method,trait)][[nm]]))
  }
  ranks <- m[switched==TRUE]
  setorder(ranks, method, -min_H4, -slider_margin, gene, tissue)
  ranks[,rank_within_scope:=seq_len(.N),by=method]
  tags <- read("switch_annotations")[comparison=="matched"]
  stopifnot(!anyDuplicated(tags,by=c(co_keys,"additive_cs","slider_cs","annotation")))
  tags[,scope:=sc]
  groups <- read("coloc_summary")
  # Rates here have one denominator per model. No matched inference for a new CS.
  classes <- groups[,.(attempted=sum(n),assessed=sum(assessed),supported=sum(supported)),
                    by=.(method,model,group)]
  classes[,':='(scope=sc,support_rate=fifelse(assessed>0,supported/assessed,NA_real_))]
  supported <- p[status=="ok" & H4>=h]
  supported[,scope:=sc]
  setorder(supported,method,model,class,-H4)
  list(matched=m, matched_switches=ranks, switch_annotations=tags, matched_summary=sums,
       cs_counts=classes, supported_signals=supported, cs_by_trait=groups[,scope:=sc],
       coverage=read("coloc_audit")[,scope:=sc],
       change_audit=read("coloc_change_summary")[,scope:=sc],
       best_per_gwas_signal=raw[comparison=="best_per_gwas_signal" &
                                  status=="ok" & (transition!="neither" | switched==TRUE)][,scope:=sc])
}

co_collect <- function(run) {
  settings <- fread(file.path(run,"settings.csv"))
  totals <- fread(file.path(run,"run_summary.csv"))
  h <- settings$h4_threshold
  stopifnot(length(h)==1L, is.finite(h), h>0, h<=1, setequal(totals$scope,co_scopes),
            !anyDuplicated(totals$scope), all(totals$coloc_assessed>0))
  scopes <- lapply(co_scopes,function(sc) co_load_scope(run, sc, h, totals[scope==sc]))
  tabs <- setNames(lapply(names(scopes[[1]]),function(nm)
    rbindlist(lapply(scopes,'[[',nm), use.names=TRUE)),names(scopes[[1]]))
  tabs$primary_switches <- tabs$matched_switches[scope=="all_reported" & method=="npmle" & min_H4>=h]
  tabs$primary_all_switches <- tabs$matched_switches[scope=="all_reported" & method=="npmle"]
  tabs$primary_changed_leads <- tabs$matched[scope=="all_reported" & method=="npmle" &
                                 min_H4>=h & !is.na(switched) & changed_lead==TRUE][order(-switched,-min_H4)]
  # A repeated count alone cannot establish that the same variant pair recurs.
  identity_cols <- c("gene","tissue","trait","signal","additive_top_snp","slider_top_snp")
  hit <- tabs$matched_switches[min_H4>=h]
  for (prior in c("npmle","unimodal")) for (sc in co_scopes) {
    selected <- hit[method==prior & scope==sc]
    match_ids <- selected[tabs$primary_switches,on=identity_cols,which=TRUE,mult="first"]
    set(tabs$primary_switches,j=paste0("switch_",prior,"_",sc),value=!is.na(match_ids))
  }
  first <- c("gene","tissue","trait","signal","additive_top_snp","slider_top_snp",
             "additive_H4","slider_H4","additive_top_pp","additive_top_pp_under_slider",
             "slider_top_pp_under_additive","slider_top_pp","slider_candidate_gain",
             "additive_margin","slider_margin","additive_lead","slider_lead","changed_lead")
  for (nm in c("primary_switches","primary_all_switches","primary_changed_leads"))
    setcolorder(tabs[[nm]],first)
  tabs$primary_h4_changes <- tabs$matched[scope=="all_reported" & method=="npmle" &
                                          transition %in% c("gain","loss")][order(-abs(delta_H4))]
  tabs$primary_unmatched <- tabs$supported_signals[scope=="all_reported" & method=="npmle" &
                      model=="slider" & class %in% c("new","non_overlapping","unmatched_overlap")]
  tabs$settings <- settings
  tabs$run_summary <- totals
  tabs
}
