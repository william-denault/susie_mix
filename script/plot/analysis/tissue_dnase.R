# From the project root, point to summary.csv from an unpacked review and a fresh PDF.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,file.exists(args[1]),!file.exists(args[2]))
source("script/plot/functions/dnase_switches.R")
plot_dnase_switches(read.csv(args[1],stringsAsFactors=FALSE),args[2])
