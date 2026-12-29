# Base R. Test the historical and zero-control denominators separately.
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
folder <- dirname(dirname(normalizePath(file)))
engine <- if (file.exists(file.path(folder,"metrics.R"))) folder else dirname(folder)
source(file.path(engine,"metrics.R"))
source(file.path(engine,"summaries.R"))
source(file.path(folder,"mix_compare.R"))
d <- expand.grid(rep_id=1:4,cell=c(1L,125L),KEEP.OUT.ATTRS=FALSE)
d <- transform(d,k=1L,n_truth=1L,pve=.1,block=ceiling(rep_id/2),
               scenario=ifelse(cell==1L,"0.05","0.00"))
arm <- function(n,legacy=FALSE) {
  x <- d
  for(s in if(legacy) c("","60","70","80","90","95","99") else
                    c("_all","_gt50","_gt60","_gt70","_gt80","_gt90","_gt95","_gt99")) {
    empty <- grepl("99$",s)
    x[[paste0("n_cs",s)]] <- as.integer(!empty)
    x[[paste0("recovered",s)]] <- as.integer(!empty & (x$cell==125 | x$rep_id<=n))
    x[[paste0("covered",s)]] <- x[[paste0("recovered",s)]]
  }
  x
}
a <- list(additive=arm(1),mix=arm(4),mix_coding_first=arm(3),slider=arm(2),uniform=arm(1))
old <- arm(2,TRUE)
v <- sd_mix_contrasts(a,old)
z <- subset(v,metric=="power" & rule=="gt50" & left=="mix" & right=="mix_coding_native")
stopifnot(identical(z$datasets,c(8L,4L,4L)), all(z$left_den==z$datasets),
          all(z$gain_pp==c(25,50,0)),
          !any(v$rule=="all" & v$left=="mix_coding_native"),
          all(is.na(v$gain_pp[v$metric=="coverage" & v$rule=="gt99"])))
u <- subset(v,pool=="original_cells" & metric=="power" & rule=="gt50" &
            left=="mix" & right=="mix_coding_first")
stopifnot(nrow(u)==1L,u$gain_pp==25,abs(u$lo95_pp+24)<1e-10,abs(u$hi95_pp-74)<1e-10)
stopifnot(inherits(try(sd_mix_contrasts(a,old[8:1,]),silent=TRUE),"try-error"))
message("Paired MIX contrasts, uncertainty, empty coverage and alignment checks passed.")
