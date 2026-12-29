#!/usr/bin/env Rscript
# Build a compact R redraw kit for GTEx genome-wide figures.
# From susie_mix run Rscript --vanilla script/analysis/credible_sets/export_manuscript_summary.R 03
# The exporter uses data.table for the large source scans. All drawings use base R.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
args <- commandArgs(TRUE)
stopifnot(length(args)==1,grepl("^[[:alnum:]_-]+$",args[1]))
dest <- file.path("plot/analysis",paste0("manuscript_summary_",args[1]))
if(dir.exists(dest)) stop("Choose a new suffix")
kit <- file.path(dest,"kit")
code <- file.path(kit,"R")
data <- file.path(kit,"data")
dir.create(code,recursive=TRUE)
dir.create(data,recursive=TRUE)
base <- "script/figure_manuscript"
original <- "output/figure_manuscript"
follow <- "summary/analysis/gtex_figures_visual_65958480_01"
mix <- "summary/analysis/mix18_65958480_v3"
priority <- "slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0"
inputs <- character()
take <- function(x) {
  stopifnot(all(file.exists(x)))
  inputs <<- unique(c(inputs,x))
  x
}
copy_file <- function(from,to) {
  dir.create(dirname(to),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(take(from),to))
}
# Keep the source of drawing functions only. The independent script needs
# no simulation code, EM metadata, file inventories or stored fitted objects.
emit <- function(old, file, keep, changes=NULL, preamble=NULL) {
  path <- take(file.path(base,old))
  obj <- parse(path, keep.source=TRUE,encoding="UTF-8")
  id <- vapply(obj,function(x) if(is.call(x) && identical(x[[1]],as.name("<-")))
    as.character(x[[2]]) else "", character(1))
  rows <- match(keep,id)
  if(anyNA(rows)) stop(old,": missing ",paste(keep[is.na(rows)],collapse=" "))
  parts <- vapply(attr(obj,"srcref")[rows],function(r)paste(as.character(r),collapse="\n"),character(1))
  s <- paste(parts,collapse="\n\n")
  if(length(changes)) for(k in names(changes)){
    if(!grepl(k,s,fixed=TRUE)) stop(old,": anchor missing ",k)
    s <- gsub(k,changes[[k]],s,fixed=TRUE)
  }
  path <- file.path(code,paste0(file,".R"))
  writeLines(c(paste("# Adapted drawing functions from",old),preamble,s),path,useBytes=TRUE)
  invisible(parse(path,encoding="UTF-8"))
}
load_old <- function(file) {
  e <- new.env(parent=globalenv())
  source(take(file.path(base,file)),local=e,encoding="UTF-8")
  e
}
to_csv <- function(x,file) {
  path <- file.path(data,paste0(file,".csv"))
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  write.csv(as.data.frame(x),path,row.names=FALSE)
}

for(n in c("priors/prior_weights","agreement/agreement_cs_counts",
           "agreement/agreement_panel_rates","expression/bins",
           "expression/expression_bands","expression/expression_supplement_curves",
           "sharing/correlations","sharing/recurrence_by_tissue_count","sharing/shared_lead_signs")){
  f <- paste0(n,".csv")
  copy_file(file.path(original,f),file.path(data,f))
}
jac <- fread(take(file.path(original,"agreement/agreement_jaccard.csv")),select=c("method","jaccard"))
to_csv(jac,"agreement/agreement_jaccard")

# S39b is a descriptive example chosen using the same 351 tissue pairs
# shown in panel a. No selection of individual points by significance or PIP.
sh <- load_old("04_sharing.R")
corr <- read.csv(file.path(data,"sharing/correlations.csv"))
all <- subset(corr,method=="npmle" & rule=="all")
top <- subset(all,n>=150)
top <- top[order(-top$r,-top$n),]
stopifnot(nrow(all)==351,top$tissue_x[1]=="Adipose Tissue",top$tissue_y[1]=="Breast")
lead_path <- file.path(priority,"plot/multi_tissue_slider")
invisible(take(file.path(lead_path,c("high_purity_members.csv","extraction_errors.csv"))))
leads <- sh$read_shared_leads("npmle")
d <- subset(leads,status=="ok")
tissue <- split(d,d$tissue)
pair <- function(a,b) sh$match_shared_leads(tissue,c(a,b))
m <- pair("Blood Vessel","Nerve")
s <- pair(top$tissue_x[1],top$tissue_y[1])
stopifnot(nrow(m)==307,nrow(s)==190,length(unique(s$gene))==186,
          abs(cor(s$x,s$y)-top$r[1])<1e-12,sum(s$lfsr_x<.05 & s$lfsr_y<.05)==18)
to_csv(data.frame(method="npmle",rule="all",rbind(m,s)),"sharing/scatter")
# Document selection and leave-one-gene-out sensitivity separately.
loo <- vapply(unique(s$gene),function(g)with(s[s$gene!=g,],cor(x,y)),numeric(1))
write.csv(data.frame(candidates=nrow(top),genes=186,leads=nrow(s),
        pearson=cor(s$x,s$y),spearman=cor(s$x,s$y,method="spearman"),
        leave_gene_min=min(loo),leave_gene_max=max(loo)),file.path(dest,"sharing_selection.csv"),row.names=FALSE)

s40 <- load_old("08_s40_npmle.R")
invisible(take(file.path(priority,"plot/slider_lead_lfsr_lt_0.05/selected_cs.csv")))
l <- s40$s40_data(take(s40$s40_default()))$leads
stopifnot(nrow(l)==25588,sum(l$called)==1727)
to_csv(l[c("tissue","beta","delta","called","four","signed","same")],"direction/leads")
copy_file(file.path(follow,"histogram.csv"),file.path(data,"histogram.csv"))
for(f in c("distance/tss.csv","distance/lead_changes.csv",
           "sharing/cs_recurrence.csv","sharing/correlation_summary.csv"))
  copy_file(file.path(follow,f),file.path(data,f))
dist <- load_old("22_lead_distance.R")
paths <- dist$lead_sources()
invisible(take(unlist(paths)))
d <- dist$read_leads(paths)
to_csv(d$slider[method=="npmle" & !lead_tied & is.finite(distance),.(paper_class,distance)],
       "distance/slider")
to_csv(d$matched[method=="npmle" & changed_lead==TRUE,.(lead_distance_bp)],"distance/matched")
to_csv(d$nearest[method=="npmle" & strict==TRUE,.(separation)],"distance/nearest")
for(f in c("counts","origin","coding","matches","enrichment","called_difference",
           "matched_enrichment","precursor_pairs","fixed_coloc","screen_detail")) {
  name <- paste0(f,".csv")
  copy_file(file.path(mix,name),file.path(data,"mix",name))
}

emit("01_priors.R","priors", c("prior_grid","prior_cols","prior_palette","prior_ink","prior_grey",
     "prior_rule","prior_symbols","prior_cut","prior_table","prior_col","prior_canvas","prior_text",
     "prior_key","prior_row_labels","prior_heat","prior_scatter","rank_prior_tails","prior_ranking",
     "plot_prior_supplement"), c("data = prior_input()"="data"))
emit("02_agreement.R","agreement",c("agreement_methods","agreement_ink","agreement_rule","agreement_cols",
     "agreement_palette","agreement_input","plot_agreement_counts","plot_agreement_jaccard",
     "plot_agreement_enrichment"),c('stop("Run make_agreement_tables() before plotting.")'='stop("Missing ",path)'),
     'agreement_out <- file.path(src,"agreement")')
emit("03_expression.R","expression",c("expr_col","expr_ink","plot_expression_panel",
     "plot_expression_supplement"),c("x = read_expression_bins()"="x","curves=expression_curves(x)"="curves"))
emit("04_sharing.R","sharing",c("sharing_methods","sharing_col","plot_sharing_panel",
     "plot_sharing_matrix","plot_recurrence_panel","plot_shared_signs","plot_sharing_supplement"),
     c("Shared leads in brain and nerve"="Shared leads in adipose tissue and breast",
       "6.1, 6.65, 2.3, 3.1"="5.95, 4.35, 3.8, 2.15",
       "cex.axis = .77)"="cex.axis = .72, gap.axis=0)",
       'grconvertY(.952,from="nfc")'='grconvertY(.875,from="nfc")',
       'cex = 1.05, col = ifelse'='cex = .95, col = ifelse'),
     c('sharing_dir <- file.path(src,"sharing")',
       'sharing_pairs <- list(c("Blood Vessel","Nerve"), c("Adipose Tissue","Breast"))'))
emit("06_gtex_figure.R","design",c("plot_gtex_design","panel_title"))
emit("08_s40_npmle.R","direction",c("s40_four","s40_counts","s40_draw"))
emit("19_delta_distribution.R","histogram",c("priors","ink","grey","grid","cols","num","title_panel","hist_panel"))
emit("20_mix18_followup.R","mix",c("model_cols","model_text","model_shapes","ink","muted","rule","masks",
    "tracks","nfmt","lab","title_at","key","scale_x","x_grid","page","plot_mix18_comparison",
    "forest_data","plot_mix18_enrichment","plot_mix18_coloc","render_mix18"),
    c("input=review_dir,output=figure_dir"="input,output"))
emit("21_lead_sharing.R","recurrence",c("colours","masks","plot_lead_sharing"),
    c("file=share_pdf"="file",
      "tables$correlation_summary[method==prior[j]][match(ids,view)]"=
        "subset(tables$correlation_summary,method==prior[j])\n    d <- d[match(ids,d$view),]",
      "tables$cs_recurrence[cutoff==.05]"="subset(tables$cs_recurrence,cutoff==.05)",
      "tab[method==prior[j]][order(mask,min_pip)]"="subset(tab,method==prior[j])\n    d <- d[order(d$mask,d$min_pip),]",
      "tab[min_pip==0][order(mask,method)]"="subset(tab,min_pip==0)\n  d <- d[order(d$mask,d$method),]"))
emit("22_lead_distance.R","distance","lead_plot",c(
    'd$slider[method=="npmle" & !lead_tied & is.finite(distance)]'='d$slider',
    't[paper_class==g,distance]'='t$distance[t$paper_class==g]',
    'tables$tss[method=="npmle" & scope==scope_i]'='subset(tables$tss,method=="npmle" & scope==scope_i)',
    'd$matched[method=="npmle" & changed_lead==TRUE,lead_distance_bp]'='d$matched$lead_distance_bp',
    'd$nearest[method=="npmle" & strict==TRUE,separation]'='d$nearest$separation',
    'tables$lead_changes[method==v][match(c("called","other"),contrast)]'=
      'subset(tables$lead_changes,method==v)\n    a <- a[match(c("called","other"),a$contrast),]'))
copy_file("script/plot/functions/manuscript_summary.R", file.path(code,"layout.R"))
copy_file("script/plot/analysis/manuscript_summary.R", file.path(kit,"draw.R"))
invisible(take("script/analysis/credible_sets/export_manuscript_summary.R"))
write.csv(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),
    file.path(dest,"inputs.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))
message("Kit ready in ",kit)

