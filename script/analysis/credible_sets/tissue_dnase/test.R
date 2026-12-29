# Run inside the extracted tissue_dnase folder. No scan or Slurm needed.
source("test_inputs.R")
source("scores.R")
source("estimates.R")
source("report.R")
# Synthetic checkpoint fixture includes a permuted SNP map and out-of-set mass.
r$id <- 1:2
r$cs_lfsr <- c(.01,.1)
tracks <- list(Skin=ctx$pooled,Other=list(chr1=list(start=124,end=125)))
u <- score_window(x[[1]],r[1,],tracks)
raw <- subset(u,annotation=="matched" & endpoint=="posterior" & adjustment=="raw")
stopifnot(nrow(u)==36L,nrow(raw)==2L,abs(raw$a[1]-.28)<1e-9,
          abs(raw$b[1]-.565)<1e-9,abs(raw$b[2]-.565/.985)<1e-9,
          abs(raw$a[2]-.28/.99)<1e-9,
          abs(subset(u,mask=="all" & annotation=="exclusive" &
                     endpoint=="posterior" & adjustment=="raw")$a-.26)<1e-9)
v <- score_window(x[[2]],r[2,],tracks)
stopifnot(nrow(v)==12L,all(v$adjustment=="raw"))
td_validate(rbind(u,v),r,tracks)
r$clean[1] <- FALSE
r$tissue[1] <- "Missing"
w <- score_window(x[[1]],r[1,],tracks)
stopifnot(nrow(w)==6,all(w$annotation=="pooled"),all(w$mask=="all"))
# Local expectation subtracts the fraction of peaks across all SNPs within each cell.
a <- adjust_scores(cbind(peak=c(0,1,0,0,1,0,1,1,0,1,0,0)),
                   rep(c(5000,100),each=6),rep(c(.05,.08,.06,.3,.4,.4),2))
stopifnot(all(abs(a$stratified[1:6,1]-c(-1/3,2/3,-1/3,0,.5,-.5))<1e-9),
          abs(sum(a$spline))<1e-9,all(a$support[1:6]==c(3,3,3,1,2,2)))
z <- data.frame(id=1:4,gene=LETTERS[1:4],tissue="Skin",locus=c(1,1,2,3),
                cs_lfsr=c(.01,.04,.2,.05),a=0,b=c(.1,.2,.2,-.1))
stopifnot(abs(contrast_rows(z)$low_minus_other_pp-10)<1e-8,
          abs(summary_rows(z)$delta_pp[1]-10)<1e-8)
# Check every frozen TSS and reproduce the lead preview and pooled controls.
if(file.exists("changed.csv")) {
  p <- read_pairs(".")
  tss <- vapply(seq_len(nrow(p)),function(i)td_tss(p[i,]),numeric(1))
  stopifnot(sum(is.na(tss))==4L)
  atlas <- read_peaks(".")
  z <- preview_summary(lead_preview(p,atlas))
  sel <- subset(z,stratum=="lfsr05")
  stopifnot(all(sel$pairs==c(50,34,45,31)),all(sel$additive_n==4),
            all(sel$slider_n==c(5,4,5,4)))
  test <- list()
  for (mask in c("all","no_segdup")) for (endpoint in c("posterior","lead")) {
    if(mask=="no_segdup" && endpoint=="posterior") next
    q <- subset(p,clean | mask=="all")
    field <- if(endpoint=="lead") "peak" else "full_A"
    q$a <- as.numeric(q[[paste0("additive_",field)]])
    q$b <- as.numeric(q[[paste0("slider_",field)]])
    y <- td_group(q,"method",summary_rows)
    y$mask <- mask
    y$endpoint <- endpoint
    test[[paste(mask,endpoint)]] <- y
  }
  for (endpoint in c("lead","posterior")) {
    col <- if(endpoint=="lead") "lead" else "mass"
    v <- read.csv(paste0("reference_",col,".csv"))
    est <- if(endpoint=="lead") v$delta_pp else v$estimate_pp
    for (z in test) if(z$endpoint[1]==endpoint) {
      scope <- if(z$mask[1]=="all") "primary" else "no_segdup"
      i <- which(v$scope==scope)
      j <- match(paste(v$method[i],v$stratum[i]),paste(z$method,z$stratum))
      stopifnot(max(abs(est[i]-z$delta_pp[j]))<1e-7)
    }
  }
}
message("Scoring checks passed")
