# Rscript --vanilla R/cases.R <original Midway export> <output folder>
args <- commandArgs(trailingOnly=TRUE)
kit <- file.exists("R/cases/panels.R")
src <- if(kit) "data/cases" else "summary/analysis/paired_panels_66323625_07"
obs <- if(length(args)>0) args[1] else if(kit) "data/observations" else "summary/analysis/case_inputs_04_66323625"
dest <- if(length(args)>1) args[2] else if(kit) "figures/gtex" else "plot/analysis/paired_panels_66323625_07"
source(if(kit) "R/cases/inputs.R" else "script/analysis/case_studies/paired_inputs_06.R",encoding="UTF-8")
source(if(kit) "R/cases/panels.R" else "script/plot/functions/paired_cases_07.R",encoding="UTF-8")
tab <- function(key) read.csv(file.path(src,paste0(key,".csv")),stringsAsFactors=FALSE)
dat <- load_case_export(obs,src)
sets <- dat$sets
ptdata <- dat$points
regional <- dat$regional
members <- dat$members
ld <- dat$ld
co <- tab("coloc"); forest <- tab("forest"); refits <- tab("refits")
status <- tab("forest_status")
status <- status[status$model=="npmle",]
forest <- merge(forest,status[c("gene","tissue","converged")],by=c("gene","tissue"),sort=FALSE)
forest$converged <- as.logical(forest$converged)
stopifnot(nrow(forest)==24L, sum(!forest$converged)==10L)
variant_annotations <- tab("variant_annotations")
peaks <- tab("lead_intervals")
bounds <- tab("dosage_r2")
min_r2 <- function(g) {
  value <- unique(na.omit(bounds$r2_lower_bound[bounds$gene==g]))
  stopifnot(length(value)==1L)
  value
}
stems <- c("itgad","tsks","cyp4f11","tpsd1","tekt3","fam118a","znf205","tcerg1l")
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
            sprintf("The same pair spans 76,488 bp with dosage r² = %.3f",
                    lead_r2(ld,"FAM118A","Thyroid",45335169,45411657)))
single_page("ZNF205","Blood",c(3.092,3.173),seq(3.10,3.16,.02),
            sprintf("The lead shifts 42,327 bp into a pooled DNase peak    /    Lead r² = %.3f",
                    lead_r2(ld,"ZNF205","Blood",3116586,3158913)))
single_page("TCERG1L","Thyroid",c(131.14,131.218),seq(131.15,131.21,.02),
            sprintf("Two leads 97 bp apart form separate pairs    /    Dosage r² = %.3f",
                    lead_r2(ld,"TCERG1L","Thyroid",131203047,131203144)))
stopifnot(all(file.exists(paths)))
