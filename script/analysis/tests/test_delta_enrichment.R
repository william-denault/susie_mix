# Run from the analysis root with the directory produced by delta_enrichment.R.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
source("script/analysis/slider/delta_groups.R")
z <- data.table(gene=rep(letters[1:6],each=2),locus="chr1_1",snp="chr1_111_A_C_b38_A",
                tissue=rep(c("Blood","Liver"),6),lead=FALSE,status="ok",lfsr=.049,
                direction=rep(c("positive","negative"),each=2,length.out=12L),pip=.5)
z[5,lfsr:=.05]
z[7,status:="forced_delta_zero"]
z[9,pip:=.499]
z[11,direction:="positive"]
u <- de_recur(z)
stopifnot(nrow(u)==5L,u[gene=="a",group]=="positive",u[gene=="b",group]=="negative",
          u[gene=="c",group]=="other",u[gene=="f",group]=="mixed",
          nrow(de_recur(z,.5))==4L,inherits(try(de_recur(rbind(z,z[1])),silent=TRUE),"try-error"))
u[,variant:=snp]
stopifnot(de_unique(u)$group=="mixed")
# An identical per-block difference must give a degenerate paired interval.
v <- CJ(locus=letters[1:8],group=c("positive","negative","other"))
v[,':='(gene=locus,annotation="track",baseline=.1,
        value=match(locus,letters)/20 + .2*(group=="positive"))]
a <- de_summary(v,"npmle","test","cs","excess")
r <- a[group=="positive" & comparator=="negative"]
stopifnot(nrow(r)==1L,abs(r$low_pp-20)<1e-8,abs(r$high_pp-20)<1e-8)
args <- commandArgs(TRUE)
if(length(args)) {
  loadtab <- function(nm) fread(file.path(args[1],paste0(nm,".csv")),na.strings="NA")
  d <- loadtab("cs_estimates")[method=="npmle" & annotation=="dnase_cluster_pooled"]
  m <- loadtab("member_estimates")[method=="npmle" & annotation=="dnase_cluster_pooled"]
  h <- d[population=="comparable" & is.na(comparator)]
  stopifnot(sum(h$units)==25875,h[group=="positive",units]==759,h[group=="negative",units]==548,
            abs(h[group=="positive",estimate_pp]-14.307)<.001,
            sum(d[population=="no_duplicated_member" & is.na(comparator),units])==19833,
            d[population=="previous_overlap",units]==1552,
            sum(d[population=="matched" & is.na(comparator),units])==23265)
  c <- loadtab("cs_counts")[method=="npmle"]
  stopifnot(sum(c[paper_class=="new",cs])==325,sum(c[paper_class=="additional",cs])==2209,
            sum(c[paper_class=="new" & group!="other",cs])==96)
  w <- m[is.na(comparator)]
  check <- function(s,u,n,k) {
    z <- w[population==s & analysis_unit==u]
    stopifnot(z[group=="any",units]==k,sum(z[group!="any",units])==n,
              sum(z[!group %chin% c("any","other"),units])==k)
  }
  check("full","gene_snp",126900,3935)
  check("full","unique_snp",101461,3577)
  check("comparable","gene_snp",103231,3098)
  check("lead_only","gene_snp",3049,180)
  check("pip_ge_05","gene_snp",806,80)
  stopifnot(w[population=="full" & analysis_unit=="unique_snp" & group=="mixed",units]==170)
}
message("PASS sign calls, exact cutoffs, tissue counts, variant conflict, joint bootstrap and supplied run checks")
