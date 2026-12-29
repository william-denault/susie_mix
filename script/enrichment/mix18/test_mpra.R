#!/usr/bin/env Rscript
# Run from the project root. If present, also check the old MPRA report
# against the 88 cached cell-line / hit-definition / chromosome tracks.
suppressPackageStartupMessages(library(data.table))
engine <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(engine,"slider_reader.R"))
source(file.path(engine,"mpra.R"))

out <- tempfile()
dir.create(out)
ids <- paste0("chr1_",1:4,"_A_G_b38_A")
keys <- e18_slider_names(ids)
labs <- unlist(lapply(names(e18_mpra_types),e18_mpra_tracks),use.names=FALSE)
write.csv(data.frame(annotation=labs,format="variants",build="GRCh38",missing="unknown",
                     tissue=rep(names(e18_mpra_types),each=2L)),file.path(out,"annotations.csv"),row.names=FALSE)
for (ch in 1:22) {
  folder <- file.path(out,"tracks",ch)
  dir.create(folder,recursive=TRUE)
  for (i in 1:4) {
    z <- if(ch==1) list(key=keys[c(1,2,4)],value=c(1L,as.integer(i%%2==0),0L)) else NULL
    saveRDS(z,file.path(folder,paste0(i,".rds")))
  }
}
read <- e18_mpra_reader(e18_mpra_spec(out))
a <- read(ids,"Blood")
stopifnot(is.null(read(ids,"Brain")),identical(row.names(a),ids),
          is.na(read("chr1_1_G_A_b38_G","Liver")[1,1]),
          identical(unname(a[,1]),c(1L,0L,NA_integer_,0L)))
keep <- c(TRUE,FALSE,TRUE,TRUE)
fit <- function(pip,q=c(.65,.35,0,0)) {
  list(pip=setNames(pip,ids),alpha=rbind(rep(.25,4),q),sets=list(cs=list(1:2)),
       cs_summary=data.frame(component=1:2,retained=c(FALSE,TRUE)))
}
f <- fit(c(.2,.95,1,0))
m <- fit(c(1,0,0,0),c(.5,.5,0,0))
s <- f
s$alpha <- s$alpha[2,,drop=FALSE]
fits <- list(additive=f,mix=m,npmle=s,unimodal=s)
one <- e18_mpra_pair(fits,a,keep)
stopifnot(nrow(one$mpra_hits)==3L,!any(one$mpra_hits$mix_lead),
          sum(one$mpra_hits$npmle_lead)==1L,!any(one$mpra_hits$additive_member_clean_cs))
for (i in names(fits)) {
  fits[[i]]$sets$cs <- NULL
  fits[[i]]$pip <- setNames(c(.93,0,1,.95),sub("38_A","38_G",ids))
}
two <- e18_mpra_pair(fits,read(names(fits$mix$pip),"Blood"),keep)
three <- e18_mpra_pair(fits,read(names(fits$mix$pip),"Liver")*NA,keep)
stopifnot(nrow(three$mpra_hits)==0L,identical(names(one),names(three)))
g <- data.table(gene=c("a","b","c","d"),tissue=c("Blood","Blood","Liver","Blood"),
                n_common_snps=4L,matched=c(TRUE,TRUE,TRUE,FALSE))
rows <- lapply(setNames(names(one),names(one)),function(k) {
  rbindlist(lapply(seq_len(nrow(g)),function(i) {
    x <- list(one,two,three,one)[[i]][[k]]
    data.frame(gene=rep(g$gene[i],nrow(x)),tissue=rep(g$tissue[i],nrow(x)),x)
  }))
})
b <- e18_mpra_report(rows,g,out)
p <- fread(file.path(out,"mpra_pip.csv"))
cs <- fread(file.path(out,"mpra_cs.csv"))
u <- fread(file.path(out,"mpra_unique_variants.csv"))
stopifnot(nrow(u)==3L,all(u$genes==2),u[snp==keys[1],additive]==.93,
          b[annotation==labs[1] & mask=="all",measured_occurrences]==6L,
          b[annotation==labs[1] & mask=="all",unassayed_occurrences]==2L,
          b[annotation==labs[1] & mask=="all",background]==1/3,
          b[annotation==labs[2] & mask=="all",background]==2/3,
          b[annotation==labs[1] & mask=="no_segdup",background]==.5,
          all(is.na(b[tissue=="Liver",background])),
          p[annotation==labs[1] & model=="additive" & selection==">=0.90" & mask=="all",measured]==3L,
          p[annotation==labs[1] & model=="additive" & selection==">=0.90" & mask=="no_segdup",measured]==2L,
          p[annotation==labs[1] & model=="mix" & selection=="1" & mask=="all",fold]==3,
          cs[annotation==labs[1] & model=="additive" & selection=="member" & mask=="no_segdup",measured]==1L,
          cs[annotation==labs[1] & model=="additive" & selection=="member_clean_cs",measured]==0L,
          all(is.na(cs[model=="mix" & selection=="lead",fraction])))
blank <- e18_mpra_report(rows,g[tissue=="Liver"],out)
stopifnot(all(blank$measured_variants==0L),all(is.na(blank$background)))

pointer <- "slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt"
if (file.exists(pointer)) {
  run <- trimws(readLines(pointer,warn=FALSE)[1])
  file <- file.path(run,"all_reported","mpra_unique_variants.csv")
  if (file.exists(file)) {
    read <- e18_mpra_reader(e18_mpra_spec(run))
    old <- fread(file)
    for (t in names(e18_mpra_types)) for (label in e18_mpra_tracks(t)) {
      d <- old[tissue==t & annotation==label]
      for (m in unique(d$method)) {
        y <- d[method==m]
        v <- read(y$snp,t)[,label]
        stopifnot(length(v)>0,all(v==y$hit))
        message(m," ",label," matched ",sum(v),"/",length(v)," hits")
      }
    }
  }
}
message("MPRA checks passed.")
