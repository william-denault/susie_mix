# Run from susie_mix with Rscript --vanilla script/figure_manuscript/17_near_additive.R
# Compare methods within each experiment. The historical delta=0 simulations
# have different eligibility and purity rules and are never paired to the rerun.
near_additive <- function(root = "output/slider_small_delta",
                          output = file.path(root,"uniform_full","summary","figures")) {
  for (f in c("metrics.R","summaries.R"))
    source(file.path("script/simulation_slider_small_delta",f),local=TRUE)
  codes <- c(SuSiE="additive","SuSiE-slide-prior"="slider","SuSiE-mix"="mix")
  old <- readRDS("plot/sim_plot/summary_cache/replicate_metrics.rds")
  old <- subset(old, scenario=="Additive only" & K %in% 1:4 &
                pve %in% ((1:4)/10) & method %in% names(codes))
  main <- data.frame(rep_id=old$seed,block=old$seed,k=old$K,pve=old$pve,
                     method=unname(codes[old$method]), n_truth=old$n_causal,
                     recovered=old$recovered, n_cs=old$n_cs, covered=old$covered_cs,
                     scenario="0.00", signs="zero", run="main")
  load_run <- function(which_run) {
    d <- readRDS(file.path(root,which_run,"summary","replicates.rds"))
    keep <- c("0.05","0.10")
    p <- subset(d$performance, scenario %in% keep)
    e <- subset(d$effects, scenario %in% keep & method=="additive")
    stopifnot(all(abs(e$delta)==as.numeric(e$scenario)))
    key <- function(x) paste(x$rep_id,x$cell)
    pos <- rowsum(as.integer(e$delta>0),key(e),reorder=FALSE)
    n_pos <- pos[match(key(p),rownames(pos)),1]
    p$signs <- ifelse(p$k==1,"single",ifelse(n_pos==0 | n_pos==p$k,"same","opposite signs present"))
    p$run <- which_run
    rownames(p) <- NULL
    stopifnot(!anyNA(p$signs))
    p[names(main)]
  }
  u <- load_run("uniform_full")
  n <- load_run("previous_full")
  key <- c("scenario","rep_id","pve","k","method","signs","block")
  stopifnot(identical(u[key],n[key]),!anyDuplicated(u[key]),
            all(u$recovered[u$method!="slider"]==n$recovered[n$method!="slider"]))
  # Retain the earlier fitted Slider on exactly the same uniform-run draws.
  s <- n[n$method=="slider",]
  s$method <- "slider_npmle"
  s$run <- "uniform_full"
  d <- rbind(main,u,s)
  compare <- function(x) {
    parts <- split(x,x$method)
    ref <- parts$additive
    sd_bind(lapply(parts,function(y) {
      stopifnot(identical(y[c("rep_id","k","n_truth","block")] |> lapply(unname),
                          ref[c("rep_id","k","n_truth","block")] |> lapply(unname)))
      delta <- y$recovered-ref$recovered
      cs <- y$n_cs-ref$n_cs
      pct <- function(a) 100*sum(a)/sum(y$n_truth)
      interval <- 100*sd_interval(sd_ratio(delta,y$n_truth,y$block))
      data.frame(run=y$run[1],abs_delta=as.numeric(y$scenario[1]),pve=y$pve[1],
                 K=y$count[1], signs=y$group[1], method=y$method[1],
                 datasets=nrow(y), causal=sum(y$n_truth), retained_cs=sum(y$n_cs),
                 coverage_pct=100*sum(y$covered)/sum(y$n_cs),
                 recovered=sum(y$recovered), power_pct=pct(y$recovered),
                 gain_pp=interval[1],lo95_pp=interval[3],hi95_pp=interval[4],
                 net_fewer_cs=sum(delta[cs<0]),net_same_cs=sum(delta[cs==0]),
                 net_more_cs=sum(delta[cs>0]),row.names=NULL)
    }))
  }
  # Pool by number of causal SNPs. Sign-stratified comparisons stay within K.
  d$count <- as.character(d$k)
  d$group <- "all"
  groups <- subset(d,run=="uniform_full" & k>1)
  groups$group <- groups$signs
  all <- rbind(transform(d,count="all"),d,groups)
  fields <- c("run","scenario","pve","count","group")
  ans <- sd_bind(lapply(split(all,interaction(all[fields],drop=TRUE)),compare))
  ans <- ans[order(ans$abs_delta,ans$pve,ans$K,ans$signs,ans$method),]
  # Verify the two published or exported denominator conventions independently.
  hist <- subset(read.csv("publication_plots/figures/metric_summary.csv"),scenario=="Additive only")
  h <- subset(ans,run=="main" & K!="all")
  i <- match(paste(h$pve,h$K,h$method),paste(hist$pve,hist$K,codes[hist$method]))
  stopifnot(!anyNA(i),all(h$recovered==hist$recovered[i]),all(h$causal==hist$n_causal[i]))
  p <- read.csv(file.path(root,"uniform_full","summary","figures","power_by_pve.csv"))
  a <- subset(ans,run=="uniform_full" & K=="all" & method!="slider_npmle")
  i <- match(paste(a$pve,a$abs_delta,a$method),paste(p$pve,p$scenario,p$method))
  stopifnot(!anyNA(i),all(a$recovered==p$numerator[i]),all(a$causal==p$denominator[i]),
            max(abs(a$lo95_pp-100*p$diff_lo[i]),na.rm=TRUE)<1e-8,
            max(abs(a$hi95_pp-100*p$diff_hi[i]),na.rm=TRUE)<1e-8)
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  write.csv(ans,file.path(output,"near_additive.csv"),row.names=FALSE)
  print(subset(ans,K=="all" & abs_delta<=.05,
               select=c(abs_delta,pve,method,retained_cs,recovered,power_pct,gain_pp)),
        row.names=FALSE)
  invisible(ans)
}
if (sys.nframe()==0L) near_additive()
