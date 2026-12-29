#!/usr/bin/env Rscript
# From the project root, pass the combined follow-up directory and an unused output path.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
options(stringsAsFactors=FALSE)
code <- c("script/analysis/colocalization/slider_coloc.R",
          "script/analysis_slider_npmle_unimod/enrichment_report/figures.R",
          "script/plot/functions/coloc_figures.R", "script/plot/coloc/explorer.R",
          "script/plot/coloc/report.R")
for (f in head(code,-1L)) source(f)

co_pages <- function(tabs) {
  h <- tabs$settings$h4_threshold
  s <- tabs$matched_summary
  primary <- co_prim(s)[threshold==h]
  overview <- primary[trait=="all" & lead_group=="all"]
  d <- tabs$primary_switches
  sections <- list()
  add <- function(nm,fn) sections[[nm]] <<- fn
  chunk <- function(d,n) split(d,ceiling(seq_len(nrow(d))/n))
  pieces <- if (nrow(d)) chunk(d,3L) else list(d)
  for (k in seq_along(pieces)) local({
    z <- pieces[[k]]
    suffix <- if (k==1) "" else paste0("_",k)
    add(paste0("primary_switches",suffix),function() co_switch_plot(z,overview,h))
    if (nrow(z)) add(paste0("snp_ranking",suffix),function() co_detail(z,co_prim(tabs$switch_annotations)))
  })
  add("switch_frequency",function() co_frequency(primary,h))
  changed <- chunk(tabs$primary_changed_leads,8L)
  for (k in seq_along(changed)) local({
    z <- changed[[k]]
    add(paste0("changed_leads",if(k==1) "" else paste0("_",k)),function() co_changed_leads(z,h))
  })
  add("h4_support",function() co_h4(co_prim(tabs$matched),h,tabs$primary_h4_changes))
  add("credible_set_classes",function() co_classes(tabs$cs_counts[method=="npmle"],h))
  extra <- chunk(tabs$primary_unmatched,11L)
  for (k in seq_along(extra)) local({
    z <- extra[[k]]
    add(paste0("unmatched_signals",if(k==1) "" else paste0("_",k)),function() co_unmatched(z,h))
  })
  add("sensitivity",function() co_stability(s,h,d))
  sections
}

co_render <- function(pages,dest) {
  plotone <- function(draw, path, kind) {
    if (kind=="png") png(path,width=12.6,height=8.84,units="in",res=180,type="cairo")
    else pdf(path,width=12.6,height=8.84,useDingbats=FALSE)
    on.exit(dev.off())
    draw()
  }
  plotone(function() for (draw in pages) draw(),file.path(dest,"coloc_report.pdf"),"pdf")
  for (nm in names(pages)) for (kind in c("png","pdf"))
    plotone(pages[[nm]],file.path(dest,"figures",paste(nm,kind,sep=".")),kind)
}

co_main <- function(args) {
  if (length(args)!=2L) stop("Usage: Rscript --vanilla script/plot/coloc/report.R VERIFIED_ROOT NEW_OUTPUT")
  root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
  pointer <- file.path(root,"latest_verified.txt")
  if (file.exists(pointer)) {
    pick <- readLines(pointer,warn=FALSE)
    stopifnot(length(pick)==1L)
    root <- normalizePath(pick,winslash="/",mustWork=TRUE)
  }
  if (file.exists(file.path(dirname(root),"SYNTHETIC.txt"))) stop("Use a verified GTEx run")
  dest <- args[2]
  if (file.exists(dest)) stop("Provide an unused output directory")
  stopifnot(requireNamespace("jsonlite",quietly=TRUE), capabilities("cairo"))
  inputs <- c("run_summary.csv","settings.csv",unlist(lapply(co_scopes,function(sc)
    file.path(sc,paste0(c("coloc_pairs","coloc_changes","coloc_change_summary",
                          "coloc_audit","coloc_summary","switch_annotations"),".csv")))))
  tabs <- co_collect(root)
  pages <- co_pages(tabs)
  stopifnot(dir.create(dest,recursive=TRUE))
  for (sub in c("figures","code","tables")) stopifnot(dir.create(file.path(dest,sub)))
  for (nm in names(tabs)) fwrite(tabs[[nm]],file.path(dest,"tables",paste0(nm,".csv")),na="NA")
  co_render(pages,dest)
  coloc_explorer(tabs$matched_switches,tabs$settings$h4_threshold,dest,basename(root))
  for (f in c(code,"script/analysis/tests/test_slider_coloc.R")) {
    dir.create(file.path(dest,"code",dirname(f)),recursive=TRUE,showWarnings=FALSE)
    stopifnot(file.copy(f,file.path(dest,"code",f)))
  }
  guide <- "script/plot/coloc/README.md"
  if (file.exists(guide)) stopifnot(file.copy(guide,dest))
  writeLines(c(paste("Source run",basename(root)),paste("Created UTC",format(Sys.time(),tz="UTC")),
               "All fits treated as converged. Input convergence flags retained as recorded.",
               "Input MD5",paste(inputs,tools::md5sum(file.path(root,inputs))),
               "Script MD5",paste(code,tools::md5sum(code)),capture.output(sessionInfo())),
             file.path(dest,"provenance.txt"))
  message("Rendered ",length(pages)," figures and ",nrow(tabs$primary_switches),
          " supported NPMLE switches in ",dest)
}
co_main(commandArgs(trailingOnly=TRUE))
