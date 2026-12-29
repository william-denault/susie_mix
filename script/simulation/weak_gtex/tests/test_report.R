# Known answers for the full design, with no model fitting or GTEx data.
file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
folder <- dirname(dirname(normalizePath(file)))
for (name in c("grid","design","score","report")) source(file.path(folder,paste0(name,".R")))
data.table::setDTthreads(1L)
d <- wg_design()
grid <- wg_score_grid()
n <- if("--large" %in% commandArgs(TRUE)) 400L else 6L
g <- grid[rep(seq_len(10L),3L),]
g$method <- rep(c("additive","zero","npmle"),each=10L)
x <- g[rep(seq_len(30L),n*nrow(d)),]
x$rep_id <- rep(seq_len(n),each=30L*nrow(d))
x$cell <- rep(rep(d$cell,each=30L),n)
k <- d$k[x$cell]
positive <- k>0
new <- x$method=="npmle" & positive & k==1 &
    (x$rep_id%%4L==1L | x$rep_id%%4L==2L) & d$magnitude[x$cell]>.2
x$n_cs <- as.integer(x$cut==0 | new | (k>=2 & x$cut<.9))
x$recovered <- x$covered <- as.integer(positive & x$n_cs>0)
x$gained <- as.integer(new & x$cut>0)
x$lost <- x$called05 <- x$called10 <- 0L
x$size_sum <- x$n_cs
x$gained_no_call05 <- x$gained
x$low_uncalled05_covered <- x$low_pass_raw <- x$overlap_low_only <- x$low_covered <- x$low_smaller <- x$low_subset <- x$gained
x$low_called05 <- x$disjoint <- 0L
t <- wg_aggregate(x,list(design=d))
all_primary <- function(x) with(x,n=="all" & k=="all" & pve=="all" & scenario=="all" &
       rule=="native" & cut==.50 & method=="npmle")
p <- t$metrics[all_primary(t$metrics),]
q <- t$cs_transitions[all_primary(t$cs_transitions),]
r <- t$paired_no_call[all_primary(t$paired_no_call),]
expect <- 3L*2L*length(wg_pve)*sum(seq_len(n)%%4L %in% c(1L,2L))
stopifnot(nrow(p)==1L,nrow(q)==3L,nrow(r)==1L,p$causal==72*length(wg_pve)*n,
  p$datasets==36*length(wg_pve)*n,p$net_cs==expect,p$gained==expect,sum(q$net)==expect,
  sum(q$net_recovered)==expect,abs(p$gain_pp-100*expect/p$causal)<1e-9,
  p$gain_pp_lo<p$gain_pp,p$gain_pp_hi>p$gain_pp,
  r$net==expect,r$change_pp==r$gain_pp,r$net_on_additive_control==0,
  all(is.na(t$metrics$power[t$metrics$scenario=="null"])))
pilot <- wg_design(TRUE)
loc <- data.frame(rep_id=1:6,fit_max_iter=rep(c(100,1000),c(4,2)))
plan <- list(loci=loc,full_loci=data.frame(fit_max_iter=rep(c(100,1000),c(380,20))),design=pilot)
timing <- expand.grid(rep_id=1:6,cell=pilot$cell)
timing$elapsed <- 1
stopifnot(abs(wg_budget(timing,plan,0)$hours-400*nrow(d)/3600)<1e-7)
if(wg_default_id=="pve10_20") stopifnot(nrow(d)==75,sum(d$k)==144,
  all(table(d$pve)==c(3,36,36)),all(d$pve %in% c(0,.10,.20)))
message("Checked ",n*nrow(d)," mock phenotypes, known gain, matched controls, timing and null denominators.")
