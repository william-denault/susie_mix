#!/usr/bin/env Rscript
# Rscript script/figure_manuscript/25_case_loci.R plot/manuscript/my_cases
# Or, from the extracted portable folder, Rscript 25_case_loci.R my_cases
# The only inputs are aggregate tables. Base R with Cairo, no fitted objects.
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "case_figures"
if (dir.exists(out) || file.exists(out)) stop("Choose a fresh output directory")
stopifnot(capabilities("cairo"))
portable <- file.exists("case_loci.R") && dir.exists("data")
source(if (portable) "case_loci.R" else "script/plot/functions/case_loci.R")
read <- function(f) read.csv(f, stringsAsFactors=FALSE, check.names=FALSE, na.strings=c("", "NA"))
if (portable) {
  d <- setNames(lapply(list.files("data", "[.]csv$", full.names=TRUE), read),
                sub("[.]csv$", "", list.files("data", "[.]csv$")))
} else {
  tab <- function(dir,name) read(file.path("summary/analysis",paste0(dir,"_65958480_01"),paste0(name,".csv")))
  tps <- read("summary/analysis/gtex_portfolio_65958480_02/models.csv")
  itg <- tab("itg_review","tissues")
  d <- list(focus=tab("cyp4f11","focus"), primary=tab("cyp4f11","shared_lead"),
            secondary=tab("cyp4f11_concordance","secondary"),
            tps=subset(tps,gene=="TPSD1" & tissue=="Small Intestine"),
            itg=subset(itg,npmle_role=="singleton"))
}
z <- d$focus
pos <- function(x) as.integer(sub("^[^_]+_([0-9]+)_.*","\\1",x))
variants <- function(s) strsplit(s,";",fixed=TRUE)[[1]]
for (a in list(z,d$tps)) for (j in seq_len(nrow(a))) {
  v <- variants(a$members[j])
  stopifnot(length(unique(v))==a$n_snps[j],a$lead_snp[j] %in% v)
}
for (prior in c("npmle","unimodal")) {
  T3 <- subset(z,model==prior & tissue=="Thyroid" & cs=="L3")
  A2 <- subset(z,model==prior & tissue=="Adrenal Gland" & cs=="L2")
  stopifnot(nrow(T3)==1,nrow(A2)==1,pos(T3$lead_snp)==15917047,
            T3$lead_snp==A2$lead_snp,A2$lead_delta_forced,A2$lead_n2==4,
            all(variants(T3$members) %in% variants(A2$members)),
            T3$n_snps==2,A2$n_snps==if(prior=="npmle") 25 else 27)
  for (row in list(T3,A2)) for (m in c("additive","mix")) {
    v <- z$members[z$model==m & z$tissue==row$tissue]
    stopifnot(length(v)>0,!any(variants(row$members) %in% unlist(strsplit(v,";",fixed=TRUE))))
  }
  p <- subset(d$primary,method==prior)
  stopifnot(nrow(p)==20,length(unique(p$tissue))==20,all(pos(p$snp)==15934939),
            all(p$donors==p$n0+p$n1+p$n2), all(p$delta_mean<0),
            sum(p$lfsr<.05)==if(prior=="npmle") 13 else 14)
  for (t in c("Thyroid","Adrenal Gland","Small Intestine")) {
    a <- subset(z,tissue==t & model=="additive")
    b <- subset(z,tissue==t & model==prior)
    stopifnot(sum(a$purity>.5)+1==sum(b$purity>.5))
    if (t=="Small Intestine")
      stopifnot(a$lead_snp==b$lead_snp,a$n_snps==27,a$purity<.5,
                all(variants(b$members) %in% variants(a$members)))
  }
}
a <- subset(d$tps,model=="additive")
b <- subset(d$tps,model!="additive")
stopifnot(nrow(a)==1,a$n_snps==4,a$n_dup==3,all(b$n_snps==1),all(b$n_dup==0),
          all(pos(a$lead_snp)-pos(b$lead_snp)==1992),all(b$lead_snp %in% variants(a$members)),
          all(b$cs_lfsr<.001),nrow(d$itg)==4, all(d$itg$unimodal_role=="singleton"),
          all(d$itg$npmle_H4>.9999),sum(d$itg$npmle_lfsr<.05 & d$itg$unimodal_lfsr<.05)==1,
          with(subset(d$itg,tissue=="Liver"),n==140 && additive_reported==0 && unimodal_lfsr<.05))
dir.create(out,recursive=TRUE)
if (!portable) {
  dir.create(file.path(out,"data"))
  for (name in names(d)) write.csv(d[[name]],file.path(out,"data",paste0(name,".csv")),row.names=FALSE)
  file.copy(c("script/figure_manuscript/25_case_loci.R","script/plot/functions/case_loci.R"),out)
}
# Edit dimensions, palette or labels in case_loci.R. Each device gets the same drawing.
render <- function(name,h,draw) {
  f <- file.path(out,name)
  for (type in c("pdf","png")) {
    if(type=="pdf") cairo_pdf(paste0(f,".pdf"),width=552/72,height=h/72,pointsize=12)
    else png(paste0(f,".png"),width=552/72,height=h/72,units="in",res=300,type="cairo",pointsize=12)
    tryCatch({case_frame(h); draw()},finally=dev.off())
  }
}
render("CYP4F11",281,function() cyp_map(z,275,standalone=TRUE))
render("case_loci",485,function() {
  cyp_map(z,477)
  tps_map(d$tps,217)
  itg_forest(d$itg,109)
})
render("cyp_tissues",493,function() cyp_tissues(d$primary,d$secondary))
# A standalone version of the requested panel, with every marker embedded.
f <- file.path(out,"CYP4F11.R")
writeLines(c("# Source this file in R or RStudio to draw the figure in the Plots pane.",
             "# Rscript CYP4F11.R my_figure produces my_figure.pdf and my_figure.png.",
             "# Base R with Cairo. Input is the archived GTEx v8 CYP4F11 focus table.",
             "# To hide adrenal MIX, set standalone=FALSE in draw_cyp below.",
             "draw_cyp <- function() {case_frame(281); cyp_map(d,275,standalone=TRUE)}"),f)
dump(c("ink","slate","pale","green","violet","blue","rust","pos","variants",
       "case_frame","label","heading","bp","prob","headers","linecol","member_row","cyp_map"),
     file=f,append=TRUE)
fields <- c("tissue","model","cs","lead_snp","lead_pip","n_snps","purity","members",
            "contains_15917047","contains_15934939")
write("d <-",f,append=TRUE)
write(capture.output(dput(z[z$model %in% c("additive","npmle") |
                             (z$tissue=="Adrenal Gland" & z$model=="mix" & z$cs=="L2"),fields])),f,append=TRUE)
write(c("if (interactive()) {", "  draw_cyp()", "} else {",
        "  arg <- commandArgs(TRUE)",
        "  stem <- if(length(arg)) arg[1] else 'CYP4F11_figure'",
        "  stopifnot(!any(file.exists(paste0(stem,c('.pdf','.png')))))",
        "  cairo_pdf(paste0(stem,'.pdf'),width=552/72,height=281/72,pointsize=12)",
        "  draw_cyp(); invisible(dev.off())",
        "  png(paste0(stem,'.png'),width=552/72,height=281/72,units='in',res=300,type='cairo',pointsize=12)",
        "  draw_cyp(); invisible(dev.off())", "}"),f,append=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
message("Verified three figures in ",out)
