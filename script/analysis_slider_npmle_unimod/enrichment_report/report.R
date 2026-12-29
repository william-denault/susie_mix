#!/usr/bin/env Rscript
# Rscript --vanilla report.R VERIFIED_RUN NEW_OUTPUT_DIRECTORY
this <- sub("^--file=", "", grep("^--file=", commandArgs(),value=TRUE)[1])
code <- dirname(normalizePath(this, winslash="/", mustWork=TRUE))
modules <- c("lead_difference.R","summaries.R","figures.R","profiles.R","overview.R","index.R")
for (f in modules) source(file.path(code,f),local=TRUE)
options(stringsAsFactors=FALSE, scipen=30)
if (requireNamespace("data.table",quietly=TRUE)) data.table::setDTthreads(1L)
chunks <- function(x,n) if(length(x)) split(x,ceiling(seq_along(x)/n)) else list()

er_pages <- function(d,m) {
  e <- d$effect[d$effect$method==m,,drop=FALSE]
  if (!nrow(e)) stop("No summary estimates for ",m)
  pooled <- e[e$tissue=="All tissues",,drop=FALSE]
  binary <- er_order(unique(e$annotation[e$binary]))
  regular <- binary[!grepl("^mpra_",binary)]
  nonbinary <- er_order(unique(e$annotation[!e$binary]))
  sets <- c(chunks(binary,7),chunks(nonbinary,1))
  list_of_pages <- list()
  add <- function(key, tracks, title, profile=NULL, tissues=NULL, effects=pooled) {
    label <- paste(d$scope,m,key,sep="_")
    sub <- sum(vapply(list_of_pages,function(x) x$key == key,logical(1)))
    if (sub) label <- paste0(label,"_",sub+1)
    list_of_pages[[length(list_of_pages)+1L]] <<- list(key=key, tracks=unname(tracks),
      title=title, file=label, m=m, scope=d$scope, effects=effects, profile=profile,
      tissues=tissues,binary=all(tracks %in% binary),mass=d$settings$min_annotation_mass[1])
  }
  for (key in names(er_questions)) {
    q <- er_questions[[key]]
    for (tracks in sets) {
      if (key=="coverage") {
        conditional <- d$groups[d$groups$method==m & d$groups$n_full<d$groups$n_score, ]
        tracks <- intersect(tracks,unique(conditional$annotation))
      }
      if (!length(tracks)) next
      rows <- pooled$question %in% q[[1]] & pooled$annotation %in% tracks
      if (!any(rows & is.finite(pooled$estimate))) next
      add(key,tracks,q[[3]])
    }
  }
  if (nrow(d$pip)) {
    z <- d$pip[d$pip$method==m & d$pip$tissue=="All tissues",]
    labs <- er_order(unique(z$annotation))
    for (v in c(chunks(labs[!grepl("^mpra_",labs)],3),chunks(labs[grepl("^mpra_",labs)],2))) {
      if (length(v)) add("pip",v,paste("PIP profiles  / ",paste(er_name(v),collapse=", ")),profile=z)
    }
  }
  if (nrow(d$mpra)) {
    z <- d$mpra[d$mpra$method==m, ]
    for (v in chunks(er_order(unique(z$annotation)),4))
      add("mpra",v,"MPRA hit rates for distinct variants",profile=z[z$annotation %in% v,])
  }
  for (v in chunks(regular,3)) {
    tissues <- sort(unique(e$tissue[e$tissue!="All tissues" & e$annotation %in% v]))
    for (tt in chunks(tissues,30)) {
      if(length(tt)) add("heat",v,"Tissue patterns",tissues=tt,effects=e)
    }
  }
  list_of_pages
}

er_draw <- function(p) {
  switch(p$key,overview=er_overview(p),pip=er_pip(p),mpra=er_mpra(p),heat=er_heat(p),er_draw_question(p))
  if (identical(Sys.getenv("ER_DEMO"), "1"))
    er_txt(594,37,"SYNTHETIC EXAMPLE",15,rust,TRUE,.5)
}
er_render <- function(pages, dest) {
  if (!length(pages)) stop("No plottable enrichment estimates")
  folder <- file.path(dest,"figures")
  dir.create(folder)
  can_png <- isTRUE(capabilities("cairo")) && isTRUE(capabilities("png"))
  if (!can_png) message("Cairo PNG is unavailable. Using vector PDF only.")
  open_pdf <- function(path) pdf(path, width=12.6, height=8.6, pointsize=12,
                                family="Helvetica",useDingbats=FALSE, title="GTEx functional enrichment")
  open_pdf(file.path(dest,"enrichment_report.pdf"))
  book <- dev.cur()
  for (i in seq_along(pages)) {
    p <- pages[[i]]
    p$i <- i
    p$total <- length(pages)
    path <- file.path(folder,p$file)
    message("Drawing ",p$file)
    er_draw(p)
    open_pdf(paste0(path,".pdf"))
    er_draw(p)
    dev.off()
    if (can_png) {
      ready <- tryCatch({
        png(paste0(path,".png"), width=12.6, height=8.6, units="in", res=200,
            type="cairo",pointsize=12)
        TRUE
      },error=function(e) {message(conditionMessage(e)); FALSE})
      if (ready) {
        er_draw(p)
        dev.off()
      } else can_png <- FALSE
    }
    dev.set(book)
  }
  dev.off()
}

er_main <- function(args) {
  if (length(args)!=2L) stop("Usage: Rscript --vanilla report.R VERIFIED_RUN NEW_OUTPUT_DIRECTORY")
  run <- normalizePath(args[1],winslash="/",mustWork=TRUE)
  if (file.exists(file.path(run,"latest_verified.txt"))) {
    pointer <- readLines(file.path(run,"latest_verified.txt"),warn=FALSE)
    stopifnot(length(pointer)==1L)
    run <- normalizePath(pointer,mustWork=TRUE,winslash="/")
  }
  if (file.exists(file.path(dirname(run),"SYNTHETIC.txt"))) Sys.setenv(ER_DEMO="1")
  totals <- er_read(run,"run_summary",c("scope","genes","comparable","scored_rows"))
  settings <- er_read(run,"settings",c("bootstrap","seed","min_annotation_mass"))
  if (!setequal(totals$scope,names(er_scopes)) || anyDuplicated(totals$scope) ||
      !isTRUE(totals$scored_rows[totals$scope=="all_reported"]>0) || nrow(settings)!=1L)
    stop("Expected a complete verified enrichment or combined run")
  dest <- args[2]
  if (file.exists(dest) || !dir.create(dest,recursive=TRUE)) stop("Provide an unused output directory")
  dir.create(file.path(dest,"tables"))
  for (nm in c("run_summary.csv","settings.csv","inputs.csv","annotations.csv")) {
    path <- file.path(run,nm)
    if (file.exists(path)) stopifnot(file.copy(path, file.path(dest,"tables")))
  }
  dir.create(file.path(dest,"code"))
  stopifnot(all(file.copy(file.path(code,c("report.R",modules,"README.md")),file.path(dest,"code"))))
  writeLines(c(paste("Source run",basename(run)),paste("Created UTC",format(Sys.time(),tz="UTC")),
               capture.output(sessionInfo())), file.path(dest,"provenance.txt"))
  ds <- lapply(names(er_scopes), function(s) {
    message("Reading ",s)
    er_load(run,s,dest,settings)
  })
  pooled <- er_bind(lapply(ds, function(d) d$effect[d$effect$tissue=="All tissues", ]))
  er_csv(pooled,file.path(dest,"tables","pooled_effects.csv"))
  pages <- list()
  for (method in names(er_methods)) for (d in ds) {
    if (method == "npmle") pages <- c(pages, er_overview_page(d))
    if (method %in% d$methods) pages <- c(pages, er_pages(d,method))
  }
  er_render(pages,dest)
  er_index(dest,ds,pages,totals,basename(run))
  message("Completed ",length(pages)," figures for verified run ",basename(run))
}
er_main(commandArgs(trailingOnly=TRUE))
