# Usage from the project root: Rscript --vanilla .../preview.R bundle new_output
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
src <- args[1]
dest <- args[2]
for(f in c("inputs.R","estimates.R","scores.R")) source(file.path(src,f))
p <- read_pairs(src)
tracks <- read_peaks(src)
obs <- lead_preview(p,tracks)
v <- preview_summary(obs)
cols <- c("method","mask","stratum","pairs","additive_n","slider_n","gains","losses","delta_pp","lo","hi")
print(v[v$stratum %in% c("lfsr01","lfsr05","all"),cols])
stopifnot(!file.exists(dest),dir.create(dest,recursive=TRUE))
write.csv(obs,file.path(dest,"lead_pairs.csv"),row.names=FALSE,na="")
write.csv(v,file.path(dest,"lead_summary.csv"),row.names=FALSE)
files <- c("changed.csv","tracks/manifest.csv","tracks/sources.csv","inputs.R","scores.R","estimates.R","preview.R")
write.csv(data.frame(file=files,md5=unname(tools::md5sum(file.path(src,files)))),
          file.path(dest,"inputs.csv"),row.names=FALSE)