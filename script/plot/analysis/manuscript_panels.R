# From the standalone folder run Rscript --vanilla draw.R figures
# In the project run Rscript --vanilla script/plot/analysis/manuscript_panels.R 01
args <- commandArgs(trailingOnly=TRUE)
local_kit <- file.exists("panels.R") && file.exists("data/sets.csv")
if(local_kit) {
  src <- "data"
  dest <- if(length(args)) args[1] else "figures"
  source("panels.R",encoding="UTF-8")
} else {
  stopifnot(length(args)==1,grepl("^[0-9]+$",args[1]))
  run <- paste0("manuscript_panels_66277124_",args[1])
  src <- file.path("summary/analysis",run)
  dest <- file.path("plot/analysis",run)
  source("script/plot/functions/manuscript_panels.R",encoding="UTF-8")
}
stopifnot(capabilities("cairo"),!length(list.files(dest)))
if(!dir.exists(dest)) dir.create(dest,recursive=TRUE)
tab <- function(n) read.csv(file.path(src,paste0(n,".csv")),stringsAsFactors=FALSE)
sets <- tab("sets"); boxes <- tab("boxes"); background <- tab("background")
marks <- tab("marks"); forest <- tab("forest"); co <- tab("coloc"); refits <- tab("refits")
marks$lead <- as.logical(marks$lead)
sets$lead_delta_forced <- as.logical(sets$lead_delta_forced)
stopifnot(nrow(sets)==25,nrow(boxes)==75,nrow(forest)==39,nrow(marks)==156)
liver_page()
skin_page()
multi_page("CYP4F11")
single_page("TEKT3","Prostate",c(15.32,15.60),seq(15.35,15.55,.05),
            "A four-SNP set near the recessive boundary")
single_page("FAM118A","Thyroid",c(45.29,45.43),seq(45.30,45.42,.02),
            "rs2350629 leads a pair spanning 76,488 bp")
single_page("ZNF205","Blood",c(3.092,3.173),seq(3.10,3.17,.01),
            "One lead accounts for most of the support in a seven-SNP set")
multi_page("MDGA1")
single_page("TCERG1L","Thyroid",c(131.14,131.218),seq(131.15,131.21,.01),
            "Two leads 97 bp apart belong to separate pairs")
single_page("TPSD1","Small Intestine",c(1.222,1.268),seq(1.23,1.26,.01),
            "rs8051930 is the sole member of the retained set")
stopifnot(length(list.files(dest,pattern="[.]pdf$"))==9)

