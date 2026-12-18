# From the project root: Rscript --vanilla script/analysis_slider_npmle_unimod/tests/test_finemap_gwas.R
source("script/analysis_slider_npmle_unimod/finemap_gwas.R")
source("script/analysis_slider_npmle_unimod/followup_inputs.R")
stopifnot(requireNamespace("data.table", quietly = TRUE),
          requireNamespace("susieR", quietly = TRUE))
data.table::setDTthreads(1L)
Sys.unsetenv(c("GWAS_LD_BFILE","GWAS_LD_KEEP","GWAS_SCREEN_P","GWAS_MAX_S",
               "GWAS_MIN_LD_FRAC","GWAS_MAX_SNPS"))
set.seed(901)
cfg <- gm_config()
root <- tempfile("gwastest-")
ld <- file.path(root,"derived/ld")
stats <- file.path(root,"derived/gwas","trait")
run <- file.path(root,"run")
for (d in c(ld,stats,run)) dir.create(d, recursive = TRUE)
stopifnot(file.create(file.path(ld,"chr1.READY"), file.path(stats,"READY")))
bfile <- file.path(ld,"chr1")
n <- 263L
p <- 320L
pos <- seq_len(p)*100L
x <- matrix(rbinom(n*p,2,.26), n, p)
x[,30] <- x[,10]
x[3:4,30] <- NA
x[1:100,222] <- NA
x[,151] <- 0
x[,297] <- 1
flip <- seq_len(p) %% 2 == 0
a1 <- ifelse(flip,"A","G")
a2 <- ifelse(flip,"G","A")
# Shuffle BIM order to test alignment with reference alleles and BED offsets.
ord <- sample.int(p)
bim <- data.frame(chr = 1L, id = paste0("rs",1:p), cm = 0L, pos, a1, a2)
data.table::fwrite(bim[ord, ], paste0(bfile,".bim"), sep = "\t", col.names = FALSE)
fam <- data.frame(0L, paste0("sample",1:n), 0L,0L,0L,-9L)
data.table::fwrite(fam, paste0(bfile,".fam"), sep = " ", col.names = FALSE)
# Encode independently as PLINK BED, with the synthetic final byte padded.
to_bed <- function(m, dest) {
  m <- rbind(m, matrix(2, (-nrow(m)) %% 4, ncol(m)))
  b <- c(3L,2L,0L)[as.integer(m)+1L]
  b[is.na(b)] <- 1L
  bytes <- as.vector(4^(0:3) %*% matrix(b, nrow = 4))
  writeBin(as.raw(c(108,27,1,bytes)), dest)
}
raw <- x
raw[, flip] <- 2 - raw[, flip]
to_bed(raw[,ord], paste0(bfile, ".bed"))
stopifnot(identical(gm_decode[,221], c(2,0,NA_real_,0)))
ref <- gm_reference(bfile, "", "1", cfg)
stopifnot(identical(gm_dosage(ref, ref$bim$record), raw))
keep <- file.path(root,"subset.keep")
writeLines(c("#FID IID", paste(0,paste0("sample",n:14))), keep)
subref <- gm_reference(bfile, keep, "1", cfg)
stopifnot(identical(gm_dosage(subref, ref$bim$record), raw[n:14, ]))

y <- x[,11]*1.2 + x[,52] + rnorm(n)
z <- apply(x,2,function(u) {
  if (!sd(u,na.rm=TRUE)) return(0)
  summary(lm(y~u))$coefficients[2,3]
})
g <- data.table::data.table(chromosome=1L, position=pos, effect_allele="G", other_allele="A",
  beta=z*.01, se=.01, p=.8, n=n, eaf=.26, info=NA_real_, log_bf=NA_real_)
g$n[4] <- 120
g$effect_allele[5] <- "T"
g$eaf[7] <- .65
g$info[17] <- .15
g$position[70] <- pos[69]
g$position[91] <- pos[91]+1
g0 <- gm_clean(g, "1", cfg)
stopifnot(nrow(g0) == p-4, !any(g0$position %in% pos[c(5,17,69)]))
d <- gm_align(g0, ref$bim, "1", ref, cfg)
stopifnot(ncol(d$x) == p-9, all(d$d$ref_flipped == flip[match(d$d$position,pos)]),
          !any(d$d$position %in% pos[c(7,222,151,297)]))
want <- x[,match(d$d$position,pos)]
want[is.na(want[,match(pos[30],d$d$position)]),match(pos[30],d$d$position)] <- mean(x[,30],na.rm=TRUE)
stopifnot(max(abs(crossprod(d$x)-cor(want))) < 1e-12)
for (zz in list(rnorm(ncol(d$x)), d$d$beta/d$d$se, rep(0,ncol(d$x))))
  stopifnot(abs(gm_mismatch(zz,d$x,n) - susieR::estimate_s_rss(zz,crossprod(d$x),n)) < 1e-5)
# One window contains both peaks, one misses them, one has no variants.
targets <- data.frame(gene=c("A","B","C"), chromosome=1L, start=c(1,12001,40000),
                      end=c(32000,32000,50000), region_id=c("r1","r2","r3"))
data.table::fwrite(targets, file.path(run, "targets.csv"))
stats_file <- file.path(stats,"chr1.tsv")
data.table::fwrite(g[.N:1],stats_file,sep="\t",na="NA")
a <- gm_worker(root,run,"trait","1",1,2)
b <- gm_worker(root,run,"trait","1",2,2)
stopifnot(identical(a$gene,c("A","C")), identical(a$status,c("ok","no_variants")),
          b$status == "below_screen", a$n_cs[1] >= 2, a$n_analyzed[1] == p-10,
          b$n_window == 200, a$n_window[1] == p)
obj <- readRDS(a$path[1])
zbf <- fu_gwas_rds(a$path[1])
leads <- colnames(obj$alpha)[max.col(obj$alpha)]
stopifnot(nrow(zbf) == a$n_cs[1] * (p-10), all(is.finite(zbf$lbf)),
          all(c("chr1_1100_A_G_b38","chr1_5200_A_G_b38") %in% zbf$snp),
          all(c("1:1100:A:G","1:5200:A:G") %in% leads),
          all(abs(rowSums(obj$alpha) - 1) < 1e-8))
stamp <- file.info(a$path[1])$mtime
stopifnot(identical(gm_worker(root,run,"trait","1",1,2), a), file.info(a$path[1])$mtime == stamp)
gm_worker(root,run,"trait","2")
stopifnot(nrow(data.table::fread(file.path(run, "audit/trait/chr2_worker1.csv"))) == 0L)

# A stringent screen is optional. A zero Z window has no reported signal.
no <- data.table::copy(g)
no$beta <- 0
all_cfg <- cfg
all_cfg$screen_p <- 1
attempt <- function(g, b=ref$bim, c=all_cfg)
  gm_region(gm_audit(targets[1, ],"trait",c),g,b,ref,c,file.path(root,"no"))
stopifnot(attempt(no)$status=="no_gwas_cs", attempt(g,ref$bim[1:120])$status=="low_ld_coverage")
bad <- data.table::copy(g)
top <- which.max(abs(z))
bad$n[top] <- 3
stopifnot(attempt(bad)$status == "top_missing_after_n_qc",
  attempt(g,ref$bim[-top])$status == "top_missing_after_ld_qc")
discordant <- data.table::copy(g)
discordant$beta <- .01 * rnorm(nrow(discordant))
stopifnot(attempt(discordant)$status == "ld_inconsistent")
invisible(capture.output(err <- try(suppressMessages(
  gm_worker(root,run,"trait","1",1,2,cfg=all_cfg)), silent=TRUE)))
stopifnot(inherits(err,"try-error"),
          data.table::fread(file.path(run,"audit/trait/chr1_worker1.csv"))$status[1]=="error")
cat("PASS BED decoding, LD orientation, null-MLE diagnostic, native SuSiE RSS, QC, restart and coloc input\n")
