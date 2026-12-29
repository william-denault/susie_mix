#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
Sys.umask("0077")
bundle <- "mix18_followup"
source("enrich_segdup/run_iteration18.R")
for (s in c("slider_em_utils","agreement_functions"))
  source(file.path("slider_fit_npmle_unimod/runtime",paste0(s,".R")))
for (s in c("followup_fits","followup_coloc","followup_inputs"))
  source(file.path("script/analysis_slider_npmle_unimod",paste0(s,".R")))
for (s in c("analysis","slider_reader","mpra","segdup"))
  source(file.path("enrich_segdup",paste0(s,".R")))
for (s in c("inputs","cs","member","assay","extras","cache","mix_coloc","mix_summary","mask"))
  source(file.path(bundle,paste0(s,".R")))

sub_write <- function(x,path) {
  tmp <- tempfile(tmpdir=dirname(path))
  saveRDS(x,tmp)
  stopifnot(!file.exists(path),file.rename(tmp,path))
}
sub_meta <- function(root) {
  plan <- readRDS(file.path(root,"cache/plan.rds"))
  stopifnot(identical(plan$key,sub_key),identical(plan$version,unname(tools::md5sum(file.path(bundle,"SHA256SUMS")))))
  plan
}

sub_prepare <- function(root,workers) {
  audit <- file.path(root,"tables/audit")
  sub_preflight()
  sub_require(sub_paths())
  files <- unique(c(sub_static(),sub_paths(),mix18_bed_spec()$sources,e18_mpra_spec(sub_run)$sources))
  signatures <- unname(tools::md5sum(files))
  stopifnot(!anyNA(signatures))
  fwrite(data.table(file=files,md5=signatures),file.path(audit,"inputs.csv"))
  input <- fread(file.path(sub_tab,"input_hashes.csv"))
  stopifnot(all(unname(tools::md5sum(input$path))==input$md5))
  sets <- sub_sets()
  print(sets[,.(sets=.N,remaining=sum(n_dup==0)),by=model])
  sub_write(sets,file.path(root,"cache/sets.rds"))
  meta <- sub_coloc_plan(audit)
  stopifnot(all(meta$ids %in% fread("results_em/iteration_018/manifest.csv")$gene))
  meta$workers <- workers
  meta$key <- sub_key
  meta$version <- unname(tools::md5sum(file.path(bundle,"SHA256SUMS")))
  sub_write(meta,file.path(root,"cache/plan.rds"))
  writeLines(c(paste("Parent",sub_key),paste("GWAS",sub_archive),paste("Enrichment",sub_run),
    paste("MIX coloc genes",length(meta$ids)),paste("Workers",workers),
    paste("Release",meta$version),capture.output(sessionInfo())),file.path(audit,"provenance.txt"))
  message("Prepared ",length(meta$ids)," genes with reported signals and GWAS evidence.")
}

sub_pilot <- function(root) {
  cfg <- em_analysis_context(".",18L)
  meta <- sub_meta(root)
  audit <- file.path(root,"tables/audit")
  eligible <- meta$regions[n_mix>0 & n_additive>0,unique(gene)]
  gold <- fread(file.path(sub_archive,"purity_gt_0.5","coloc_changes.csv"),
                select=c("gene","status","comparison","additive_H4"))
  prefer <- gold[comparison=="matched" & status=="ok" & additive_H4>=.8,unique(gene)]
  pilot <- head(intersect(unique(c("DDO","TADA2A","TMEM184A",prefer,eligible)),eligible),5L)
  stopifnot(length(pilot)>0)
  trial <- mx_analyze(meta,pilot,cfg)
  audit_bf <- trial$coloc_pairs[,.(pairs=.N),by=.(gene,scope,model,lbf_status,status)]
  fwrite(audit_bf,file.path(audit,"pilot.csv"))
  if (!any(audit_bf$scope=="purity_gt_0.5" & audit_bf$model=="mix" &
           audit_bf$lbf_status=="ok" & audit_bf$status=="ok"))
    stop("No assessed high-purity MIX H4. See pilot.csv. No PIP substitution.")
  if (NROW(trial$coloc_changes)) {
    four <- mc18_four(trial$coloc_changes,sub_archive)$four_model_matched
    if (NROW(four) && any(four$scope=="purity_gt_0.5"))
      invisible(mx_mask_join(four[scope=="purity_gt_0.5"],trial))
  }
  message("Pilot passed for ",paste(pilot,collapse=", "),". Planned genes ",length(meta$ids))
}

sub_enrich <- function(root,which) {
  sub_meta(root)
  sets <- readRDS(file.path(root,"cache/sets.rds"))
  final <- file.path(root,"tables",which)
  if (dir.exists(final)) return(message("Keeping completed ",which))
  out <- tempfile(pattern=which,tmpdir=file.path(root,"cache"))
  mpra <- e18_mpra_reader(e18_mpra_spec(sub_run))
  if (which=="cs") {
    ans <- cs_stratified(sets,sub_deltas(),sub_run,out,low_mask=TRUE)
    sx_report(ans$membership,sets,sub_agreement,sub_tab,sub_mix,mpra,out)
  } else if (which=="recurrence") {
    member_report(sets,out,mpra=mpra)
    member_cs_leads(sets,sub_deltas(),out,mpra)
  }
  else stop("Unknown report.")
  stopifnot(!file.exists(final), file.rename(out,final))
  message("Results in ",final)
}

sub_batch <- function(root,id) {
  meta <- sub_meta(root)
  k <- seq_along(meta$ids)
  ids <- meta$ids[(k-1L)%%meta$workers==id-1L]
  stopifnot(length(ids)>0L)
  cfg <- em_analysis_context(".",18L)
  path <- file.path(root,"cache",sprintf("worker_%03d.rds",id))
  if (!file.exists(path)) {
    r <- mx_analyze(meta,ids,cfg)
    stopifnot(setequal(r$regions$gene,ids),nrow(r$regions)==2*sum(meta$regions$gene %in% ids))
    sub_write(list(ids=ids,version=meta$version,key=sub_key,rows=r),path)
  }
  message("Completed task ",id,"   genes ",length(ids))
}

sub_report <- function(root) {
  meta <- sub_meta(root)
  x <- lapply(seq_len(meta$workers),function(i) {
    a <- readRDS(file.path(root,"cache",sprintf("worker_%03d.rds",i)))
    stopifnot(identical(a$key,sub_key),identical(a$version,meta$version),
              identical(a$ids,meta$ids[(seq_along(meta$ids)-1L)%%meta$workers==i-1L]))
    a$rows
  })
  rows <- mx_bind(x)
  stopifnot(!anyDuplicated(rows$regions,by=c("gene","tissue","scope")),
            nrow(rows$regions)==2*nrow(meta$regions),
            sum(rows$regions[scope=="all_reported",n_mix])==sum(meta$regions$n_mix_before_purity),
            sum(rows$regions[scope=="purity_gt_0.5",n_mix])==sum(meta$regions$n_mix))
  out <- file.path(root,"tables/coloc")
  r <- mc18_summary(rows,out,sub_archive,meta$settings)
  stopifnot(nrow(rows$masked_pairs)==nrow(rows$coloc_pairs),
            all(rows$masked_pairs$n_common<=rows$coloc_pairs$n_common))
  fwrite(rows$masked_pairs,file.path(out,"no_segdup_coloc_pairs.csv"),na="NA")
  if (NROW(rows$masked_changes))
    fwrite(rows$masked_changes,file.path(out,"no_segdup_coloc_changes.csv"),na="NA")
  # Separate dropping affected CSs from recomputing posteriors on clean SNPs.
  if (NROW(r$four_model_matched) && any(r$four_model_matched$scope=="purity_gt_0.5")) {
    d <- copy(r$four_model_matched[scope=="purity_gt_0.5"])
    z <- readRDS(file.path(root,"cache/sets.rds"))
    key <- c("gene","tissue","cs")
    delta <- sub_deltas()
    d[,all_sets_clean:=TRUE]
    for (m in e18_models) {
      req <- d[,.(gene,tissue,cs=get(paste0(m,"_cs")))]
      hit <- z[model==m][req,on=key]
      stopifnot(nrow(hit)==nrow(d),!anyNA(hit$n_dup))
      d[,all_sets_clean:=all_sets_clean & hit$n_dup==0L]
      if (m %in% sub_priors) {
        dat <- delta[method==m][req,on=key]
        stopifnot(!anyNA(dat$cs_lfsr))
        for (v in c("cs_lfsr","cs_delta_mean")) set(d,j=paste0(m,"_",v),value=dat[[v]])
      }
    }
    d <- mx_mask_join(d,rows)
    fwrite(d,file.path(out,"four_model_delta_and_mask.csv"),na="NA")
    fwrite(mx_mask_summary(d,fc_settings(meta$settings)$h4_threshold),
           file.path(out,"four_model_mask_summary.csv"),na="NA")
  }
  print(r$bf_audit)
  message("Colocalization complete in ",out)
}

sub_main <- function(args) {
  step <- args[1]
  if (step=="preflight") return(sub_preflight())
  root <- args[2]
  if (!dir.exists(root)) stop("Expected run folder")
  if (step=="prepare") sub_prepare(root,as.integer(args[3]))
  else if (step=="pilot") sub_pilot(root)
  else if (step=="worker") sub_batch(root,as.integer(args[3]))
  else if (step=="coloc") sub_report(root)
  else if (step %in% c("cs","recurrence")) sub_enrich(root,step)
  else stop("Unknown task ",step)
}
if (sys.nframe()==0L) sub_main(commandArgs(TRUE))
