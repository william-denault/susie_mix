# Rscript --vanilla R/cases.R <data directory> <destination>
args <- commandArgs(trailingOnly=TRUE)
kit <- file.exists("R/cases/panels.R")
src <- if(kit) "data/cases" else "summary/analysis/paired_panels_66277124_04"
obs <- if(length(args)>0) args[1] else if(kit) "data/observations" else src
dest <- if(length(args)>1) args[2] else if(kit) "figures/gtex" else "plot/analysis/paired_panels_66277124_04"
stopifnot(file.exists(file.path(obs,"regional.csv")))
source(if(kit) "R/cases/panels.R" else "script/plot/functions/paired_cases_04.R",encoding="UTF-8")
tab <- function(key,where=src) read.csv(file.path(where,paste0(key,".csv")),stringsAsFactors=FALSE)
sets <- tab("sets"); sets$lead_delta_forced <- as.logical(sets$lead_delta_forced)
co <- tab("coloc"); forest <- tab("forest"); refits <- tab("refits")
peaks <- tab("lead_intervals")
ptdata <- if(file.exists(file.path(obs,"points.csv"))) tab("points",obs) else NULL
regional <- tab("regional",obs); members <- tab("members",obs)
members$lead <- as.logical(members$lead)
# Older exports can contain extra regions. Only draw the current panel list.
if ("snp" %in% names(regional)) {
  selected <- unique(sets$gene)
  ptdata <- ptdata[ptdata$gene %in% selected,]
  members <- members[members$gene %in% selected,]
  regional <- regional[regional$gene %in% selected,]
}
stopifnot(all(is.finite(ptdata$expression)),all(regional$pip>=0 & regional$pip<=1),
          !anyNA(members$lead),nrow(sets)==23)
if("snp" %in% names(regional)) {
  stopifnot(file.exists(file.path(obs,"COMPLETE")),nrow(regional)==72830,nrow(ptdata)==7795)
  message("Using the original Midway observations and model PIPs.")
} else if(is.null(ptdata)) {
  aggregate_boxes <- tab("boxes",obs)
  stopifnot(nrow(aggregate_boxes)==69, nrow(regional)==69458)
  message("Aggregate edition. Boxplots omit individual observations.")
} else {
  stopifnot(nrow(regional)==69458,nrow(ptdata)==7325)
  message("Preview from archived plot coordinates. See README.")
}
z <- merge(sets,members[members$model=="npmle" & members$lead & members$purity>.5,],
           by=c("gene","tissue","cs","bp"))
stopifnot(nrow(z)==23,all(z$snp==z$lead_snp),max(abs(z$pip-z$lead_pip))<1e-5)
stems <- c("itgad","tsks","cyp4f11","tpsd1","tekt3","fam118a","znf205","tcerg1l","kiaa1549l","rgs11","cks1b")
paths <- file.path(dest,paste0("case_",stems,".pdf"))
if(any(file.exists(paths))) stop("Choose an empty destination.")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
set.seed(39127)
liver_page()
skin_page()
multi_page("CYP4F11")
tps_page()
single_page("TEKT3","Prostate",c(15.32,15.60),seq(15.35,15.55,.05),
            "A four-SNP set near the recessive boundary")
single_page("FAM118A","Thyroid",c(45.29,45.43),seq(45.30,45.42,.03),
            "The same pair spans 76,488 bp with dosage r² = 0.887")
single_page("ZNF205","Blood",c(3.092,3.173),seq(3.10,3.16,.02),
            "The lead shifts 42,327 bp into a pooled DNase peak")
single_page("TCERG1L","Thyroid",c(131.14,131.218),seq(131.15,131.21,.02),
            "Two leads 97 bp apart form separate pairs    /    Dosage r² = 0.079")
single_page("KIAA1549L","Heart",c(33.375,33.381),c(33.376,33.378,33.380),
            "A strong departure at an unchanged singleton")
rgs_page()
single_page("CKS1B","Liver",c(154.821,154.835),c(154.823,154.828,154.833),
            "A liver singleton supported by both slider priors")
stopifnot(all(file.exists(paths)))



