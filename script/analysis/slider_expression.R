#!/usr/bin/env Rscript
#SBATCH --job-name=slider_expr
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --qos=caslake
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=slider_expr_%j.log

# Does Slider detect non-additivity more often at low expression?
# Base R 4.2+. Run from /project2/mstephens/wdenault/susie_mix
#   module load R/4.2.0
#   sbatch script/analysis/slider_expression.R
# From an RCC R session at the project root:
#   source("script/analysis/slider_expression.R")
#   main()
# The default includes converged fits and capped fits with abs(last_elbo_delta)
# < 1e-3 from output/slider_elbo_all/elbo_increments.csv (slider_elbo_all.R).
# Results go to output/slider_expression_elbo. Existing measurements in
# output/slider_expression are reused when the scan and fitted pairs match.
# Quintiles, outcomes and models are always computed again for a new analysis.
# The default runs both priors. For just NPMLE, use:
#   sbatch script/analysis/slider_expression.R --npmle-only
# To plot BOTH saved priors without loading any scan files:
#   Rscript --vanilla script/analysis/slider_expression.R --plot-only
# Optionally give --out=PATH pointing to the parent of unimodal/ and npmle/.
# This only redraws the saved rates and cannot change the eligibility rule.
# Their quintile_rates.csv files are sufficient. The default two-prior run
# also creates expression_quintiles.png and expression_quintiles_per_cs.png.
# Each prior has its own output folder. Single-prior runs use a suffix on
# the top-level results and run_info files to preserve combined results.
# Interactive compute node: Rscript --vanilla script/analysis/slider_expression.R
# Optional flags: --unimodal-only   --npmle-only   --saved-ids   --demo   --out=PATH
# --saved-ids uses saved fit sample IDs for every gene instead of the faster
# scan donor reconstruction. Neither route reads SNP dosages or reruns Slider.
# The demo is synthetic and writes to a separate directory.
options(stringsAsFactors=FALSE, warn=1)
Sys.umask("0077")
Sys.setenv(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")

key <- function(x) paste(x$gene, x$tissue, sep="\r")
check <- function(ok, why) if (!isTRUE(ok)) stop(why, call.=FALSE)
need <- function(x, names_required, label) {
  bad <- setdiff(names_required, names(x))
  check(!length(bad), paste(label, "missing", paste(bad, collapse=", ")))
}
save_csv <- function(x, dir, name) {
  write.csv(x, file.path(dir, paste0(name, ".csv")), row.names=FALSE, na="")
}

# Keep the original convergence flags in both the fit and CS tables.
elbo_cutoff <- 1e-3
fit_rule <- "converged_or_abs_last_elbo_delta_lt_0.001"
read_columns <- function(path, fields) {
  check(file.exists(path),paste("Missing",path))
  hdr <- names(read.csv(path,nrows=0L))
  check(all(names(fields) %in% hdr),paste(path,"lacks",paste(setdiff(names(fields),hdr),collapse=", ")))
  types <- rep("NULL",length(hdr))
  types[match(names(fields),hdr)] <- fields
  read.csv(path,colClasses=types,stringsAsFactors=FALSE)
}

read_increments <- function(path) {
  check(file.exists(path),paste("Missing",path,"- run slider_elbo_all.R first."))
  x <- read_columns(path,c(method="character",index="integer",gene="character",
                            tissue="character",n_cs="integer",last_elbo_delta="numeric"))
  check(all(x$method %in% c("unimodal","npmle")),"Unrecognized method in ELBO increments.")
  split(x,x$method)
}

match_increments <- function(a, x, method) {
  cap <- which(!a$converged)
  delta <- rep(NA_real_,nrow(a))
  if (!length(cap) && !NROW(x)) return(delta)
  k <- if (NROW(x)) match(key(a)[cap], key(x)) else integer()
  check(NROW(x)==length(cap) && !anyNA(k) && !anyDuplicated(k) &&
          all(x$method[k]==method) && all(a$index[cap]==x$index[k]) &&
          all(a$n_cs[cap]==x$n_cs[k]) && all(is.finite(x$last_elbo_delta[k])),
        paste(method,"ELBO rows must match every capped gene-tissue pair exactly once,",
              "with the same gene index, CS count and a finite final increment."))
  delta[cap] <- x$last_elbo_delta[k]
  delta
}

# Only reuse expression summaries from this scan. All selection and CS
# information still comes from the current delta summaries and ELBO table.
cached_expression <- function(m, a, method) {
  root <- "output/slider_expression"
  f <- file.path(root,method,"gene_tissue.csv")
  info <- file.path(root,c(paste0("run_info_",method,".txt"),"run_info.txt"))
  info <- info[file.exists(info)]
  if (!file.exists(f) || !length(info)) return(NULL)
  latest <- info[which.max(file.mtime(info))]
  if (!identical(readLines(latest,n=1L,warn=FALSE),paste("Scan",m$run_id))) return(NULL)
  metrics <- c("n","mean_cpm","median_cpm","mean_reads","zero_fraction","fraction_ge6")
  x <- read_columns(f,c(gene="character",tissue="character",index="integer",
                         converged="logical",n_cs="integer",
                         setNames(rep("numeric",length(metrics)),metrics)))
  k <- match(key(a),key(x))
  check(nrow(x)==nrow(a) && !anyNA(k) && !anyDuplicated(k) &&
          all(x$index[k]==a$index) && all(x$converged[k]==a$converged) &&
          all(x$n_cs[k]==a$n_cs) && all(is.na(a$expected_n) | x$n[k]==a$expected_n) &&
          all(is.finite(as.matrix(x[metrics]))) && all(x$n>0),
        paste("Cached gene-tissue measurements disagree with the scan in",f))
  message("Reusing expression measurements from ",f)
  x[c("gene","tissue",metrics)]
}

read_scan <- function(home, method, m) {
  folder <- file.path(home, "summaries", method)
  s <- readRDS(file.path(folder,"delta_summary.rds"))
  check(isTRUE(s$metadata$progress$complete) && !NROW(s$errors),
        paste(method,"delta summary incomplete or has errors. Inspect delta_errors.csv."))
  check(identical(basename(s$metadata$settings$results_root), method) &&
        setequal(s$metadata$settings$gene_index$gene, m$genes$gene),
        paste("Unexpected results root or gene index for", method))
  a <- as.data.frame(s$audit)
  d <- as.data.frame(s$results)
  need(a,c("gene","tissue","file","status","converged","n_cs"),"fit audit")
  need(d,c("gene","tissue","cs","converged","purity","cs_lfsr","lead_pip",
           "cs_forced_mass","lead_delta_forced","lead_n0","lead_n1","lead_n2"),"delta summary")
  check(!anyDuplicated(key(a)) && all(a$status %in% c("ok","tissue_skipped")),
        "Duplicate gene/tissue pair or failed fit audit.")
  check(nrow(a)==nrow(m$genes)*length(m$tissues) &&
        all(a$gene %in% m$genes$gene) && all(a$tissue %in% m$tissues),
        "Fit audit does not cover the manifest grid.")
  n_grid <- nrow(a)
  a <- a[a$status=="ok", c("gene","tissue","file","converged","n_cs")]
  a$index <- m$genes$index[match(a$gene,m$genes$gene)]
  check(all(a$file==sprintf("gene_%06d.rds",a$index)) && !anyNA(a$converged),
        "Gene filenames or convergence flags do not match.")
  k <- match(key(d),key(a))
  check(!anyNA(k) && !anyDuplicated(paste(k,d$cs)) &&
        all(tabulate(k,nrow(a))==a$n_cs) && all(d$converged==a$converged[k]),
        "Not all reported credible sets match an audited fit.")
  # Use the full Slider population. The agreement file is only a sample-size check.
  af <- file.path(folder,"vs_susie1.0","agreement_summary.rds")
  a$expected_n <- NA_integer_
  if (file.exists(af)) {
    ag <- readRDS(af)
    check(isTRUE(ag$metadata$progress$complete) &&
          identical(ag$metadata$source_summary$files,s$metadata$files),
          "Agreement and delta summaries describe different scans.")
    b <- as.data.frame(ag$results)
    b <- b[b$slider_status %in% "ok",]
    check(!anyDuplicated(key(b)),"Duplicate fit in agreement sample audit.")
    a$expected_n <- b$n_slider[match(key(a),key(b))]
  }
  list(fits=a, sets=d, skipped=n_grid-nrow(a))
}

# scan_core.R::ia_pheno intersects donors, keeps the FIRST sample per donor
# in SMTS and then applies missingness QC. The scan filters SNPs, not donors.
expression_data <- function(home, m, a, method, use_saved) {
  cp <- file.path(m$cache,"inputs","covariates.rds")
  check(identical(unname(tools::md5sum(cp)),unname(m$proof$covariates)),
        "Covariate cache differs from manifest.")
  cv <- as.data.frame(readRDS(cp))
  need(cv,c("SAMPID","SUBJID","SMTS","SEX","total_read_count"), "covariates")
  sample_order <- as.character(cv$SAMPID)
  donor <- as.character(cv$SUBJID)
  check(!anyDuplicated(sample_order),"Duplicate SAMPID.")
  tissue_rows <- split(seq_len(nrow(cv)),as.character(cv$SMTS))
  fam <- file.path(m$ready$datadir,"GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam")
  use_saved <- use_saved || length(fam)!=1L || !file.exists(fam) || anyNA(a$expected_n)
  if (!use_saved) {
    ids <- read.table(fam,header=FALSE,quote="",comment.char="",colClasses="character")[,2]
    check(!anyDuplicated(ids) && !anyNA(ids),"Invalid genotype donor list.")
    chosen <- lapply(tissue_rows,function(j) {
      j <- j[!duplicated(donor[j]) & donor[j] %in% ids]
      j[is.finite(cv$total_read_count[j]) & cv$total_read_count[j]>0 & !is.na(cv$SEX[j])]
    })
  }
  message(if(use_saved) "Reading fitted sample IDs for each gene." else
          "Reconstructing fitted donors from the scan's .fam file and first tissue sample.")
  files <- split(seq_len(nrow(a)),a$file)
  # Verify the same expression cache used by the production worker.
  proof <- m$proof$gene_files
  if (!is.null(proof)) {
    first <- vapply(files,function(j) j[1],integer(1))
    ii <- match(a$index[first],proof$index)
    fi <- file.info(file.path(m$cache,"inputs","genes",names(files)))
    check(!anyNA(ii) && all(fi$size==proof$size[ii]) &&
          all(as.numeric(fi$mtime)==proof$mtime[ii]),
          "Expression cache files differ from the frozen scan manifest.")
  }
  metrics <- c("n","mean_cpm","median_cpm","mean_reads","zero_fraction","fraction_ge6")
  out <- matrix(NA_real_,nrow(a),length(metrics),dimnames=list(NULL,metrics))
  checked <- character()
  for (i in seq_along(files)) {
    f <- names(files)[i]
    ii <- files[[i]]
    gene <- a$gene[ii[1]]
    path <- file.path(m$cache, "inputs", "genes", f)
    x <- readRDS(path)
    check(identical(as.character(x$metadata$gene),gene) &&
          x$metadata$index==a$index[ii[1]] && identical(x$sample_ids,sample_order) &&
          length(x$count)==nrow(cv), paste("Expression identity mismatch for",gene))
    # Validate stored fit IDs and mean read counts for the first available
    # gene in every tissue. With --saved-ids this is done for all pairs.
    verify <- use_saved || any(!a$tissue[ii] %in% checked)
    if (verify) {
      z <- readRDS(file.path(home,"current",method,"iteration_001","results",f))
      check(isTRUE(z$complete) && z$gene==gene && identical(z$method,method) &&
            identical(unname(tools::md5sum(path)),unname(z$input_md5)),
            paste("Input or fit mismatch for",gene))
    }
    for (j in ii) {
      tissue <- a$tissue[j]
      if (verify) {
        v <- z$tissues[[tissue]]
        fitted <- as.character(v$sample_ids)
        check(length(fitted)==v$n && !anyDuplicated(fitted) && length(fitted)>0,
              paste("Invalid saved IDs",gene,tissue))
      }
      if (use_saved) {
        r <- tissue_rows[[tissue]]
        r <- r[match(fitted,donor[r])]
      } else {
        r <- chosen[[tissue]]
        r <- r[is.finite(x$count[r])]
      }
      y <- x$count[r]
      if (anyNA(r) || !length(r) || any(!is.finite(y) | y<0) ||
          (!is.na(a$expected_n[j]) && length(r)!=a$expected_n[j]) ||
          (verify && (!identical(unname(donor[r]),unname(fitted)) ||
            !isTRUE(all.equal(as.numeric(mean(y)),as.numeric(v$mean_read),tolerance=1e-8))))) {
        stop("Sample/count mismatch for ",gene," / ",tissue,". Check inputs or use --saved-ids.")
      }
      cpm <- 1e6*y/cv$total_read_count[r]
      out[j,] <- c(length(r),mean(cpm),median(cpm),mean(y),mean(y==0),mean(y>=6))
    }
    if (verify) { checked <- union(checked,a$tissue[ii]); rm(z) }
    if (i %% 1000L==0L) message("Expression genes ",i," / ",length(files))
  }
  check(all(is.finite(out)),"Missing expression measurements.")
  cbind(a[c("gene","tissue")],as.data.frame(out))
}

# For each tissue, use midranks so that ties never get split across quintiles.
# In sensitivity analyses ranks are recomputed in the specified denominator.
quintile <- function(x,tissue) {
  r <- ave(x,tissue,FUN=function(y) (rank(y,ties.method="average")-.5)/length(y))
  as.integer(pmin(5L,1L+floor(5*r)))
}
# Tissue fixed effects. Collapse the binomial likelihood by tissue and
# quintile for speed; restore individual scores for the gene sandwich SE.
estimate <- function(gene,tissue,q,y,contrast) {
  out <- data.frame(contrast=contrast,n=0L,genes=0L,tissues=0L,
    OR=NA_real_,lo95=NA_real_,hi95=NA_real_,p=NA_real_,status="insufficient information")
  keep <- if (contrast=="Q1_vs_Q5") q %in% c(1,5) else rep(TRUE,length(q))
  z <- data.frame(gene=gene[keep],t=as.character(tissue[keep]),q=q[keep],y=as.integer(y[keep]))
  if (!nrow(z)) return(out)
  # Tissues with no outcome or no exposure variation do not inform a slope.
  varying <- function(x) as.integer(min(x)<max(x))
  z <- z[ave(z$y,z$t,FUN=varying)==1L & ave(z$q,z$t,FUN=varying)==1L,]
  n <- nrow(z)
  if (!n) return(out)
  out$n <- n
  out$genes <- G <- length(unique(z$gene))
  out$tissues <- length(unique(z$t))
  if (G<3L) return(out)
  group <- (as.integer(factor(z$t))-1L)*5L + z$q
  first <- !duplicated(group)
  b <- data.frame(t=factor(z$t[first]),lower=5-z$q[first])
  if (contrast=="Q1_vs_Q5") b$lower <- b$lower/4
  idx <- match(group,group[first])
  b$n <- tabulate(idx,nrow(b))
  b$yes <- tabulate(idx[z$y==1L],nrow(b))
  form <- if (out$tissues>1) cbind(yes,n-yes) ~ lower + t else cbind(yes,n-yes) ~ lower
  fit <- suppressWarnings(glm(form,family=binomial(),data=b))
  X <- model.matrix(fit)
  p <- fitted(fit)
  if (!fit$converged || fit$rank<ncol(X) || n<=ncol(X) ||
      any(p<=1e-9 | p>=1-1e-9)) {
    out$status <- "sparse or separated"
    return(out)
  }
  info <- crossprod(X,X*(b$n*p*(1-p)))
  if (rcond(info)<1e-12) return(out)
  influence <- as.vector(X %*% solve(info)[,"lower"])[idx]*(z$y-p[idx])
  S <- rowsum(influence,z$gene,reorder=FALSE)
  se <- sqrt(sum(S^2)*G/(G-1)*(n-1)/(n-ncol(X)))
  if (!is.finite(se) || se<=0) return(out)
  beta <- unname(coef(fit)["lower"])
  out$OR <- exp(beta)
  out$lo95 <- exp(beta-qnorm(.975)*se)
  out$hi95 <- exp(beta+qnorm(.975)*se)
  out$p <- 2*pnorm(-abs(beta/se))
  out$status <- "ok"
  out
}

rates <- function(t,q,y) {
  nt <- as.integer(factor(t))
  id <- (nt-1L)*5L+q
  N <- tabulate(id,5L*max(nt))
  E <- tabulate(id[y],length(N))
  by_tissue <- data.frame(tissue=rep(levels(factor(t)),each=5L),quintile=1:5,
                          total=N,positive=E)
  all_t <- data.frame(tissue="All",quintile=1:5,
                      total=rowSums(matrix(N,5L)),positive=rowSums(matrix(E,5L)))
  r <- rbind(all_t,by_tissue)
  r$percent <- ifelse(r$total>0,100*r$positive/r$total,NA_real_)
  r
}

analyze <- function(scan, expr, method, dir) {
  dir.create(dir,showWarnings=FALSE,recursive=TRUE)
  a <- scan$fits
  d <- scan$sets
  k <- match(key(a),key(expr))
  check(!anyNA(k) && !anyDuplicated(key(expr)) && length(k)==nrow(expr),
        "Different fitted gene/tissue grids. Check prior and expression sources.")
  a <- cbind(a,expr[k,setdiff(names(expr),c("gene","tissue")),drop=FALSE])
  check(all(is.na(a$expected_n) | a$n==a$expected_n),"Sample count disagreement.")
  pos <- match(key(d),key(a))
  check(!anyNA(pos) && all(d$lead_n0+d$lead_n1+d$lead_n2==a$n[pos]),
        "Genotype totals disagree with the expression sample sizes.")
  check(all(is.finite(d$purity)),"Cannot classify CSs with unavailable purity.")
  hp <- d$purity>.50
  check(all(is.finite(d$cs_lfsr[hp]) & d$cs_lfsr[hp]>=0 & d$cs_lfsr[hp]<=1),
        "Unscored high-purity CS found. Check delta summaries.")
  hit <- hp & d$cs_lfsr<.05
  supported <- hp & d$cs_forced_mass<.05 & !d$lead_delta_forced &
               pmin(d$lead_n0,d$lead_n1,d$lead_n2)>=10
  check(!anyNA(supported),"Missing forced-mass or genotype fields.")
  counts <- function(mask) tabulate(pos[mask],nrow(a))
  a$n_hp <- counts(hp)
  a$n_positive <- counts(hit)
  a$n_supported <- counts(supported)
  a$n_supported_positive <- counts(supported & hit)
  a$positive <- a$n_positive>0
  cv <- a$converged
  check(length(a$last_elbo_delta)==nrow(a) && all(is.finite(a$last_elbo_delta[!cv])),
        paste("Missing final ELBO changes for",method))
  a$included_cap <- !cv & abs(a$last_elbo_delta)<elbo_cutoff
  use <- cv | a$included_cap
  a$eligible_fit <- use
  primary <- use & a$n_hp>0
  check(any(primary), paste("No eligible high-purity results for",method))
  a$primary_quintile <- NA_integer_
  a$primary_quintile[primary] <- quintile(a$mean_cpm[primary],a$tissue[primary])
  save_csv(a,dir,"gene_tissue")
  summary <- data.frame(method=method,skipped=scan$skipped,fitted=nrow(a),
             converged=sum(cv),included_caps=sum(a$included_cap),excluded_caps=sum(!use),
             eligible_fits=sum(use),high_purity_sets=sum(a$n_hp[use]),
             positive_sets=sum(a$n_positive[use]),eligible_pairs=sum(primary),
             added_pairs=sum(primary & !cv),added_positive_pairs=sum(primary & !cv & a$positive),
             positive_pairs=sum(a$positive[primary]),percent=100*mean(a$positive[primary]))
  save_csv(summary,dir,"counts")
  tables <- models <- list()
  record <- function(name,rows,event,metric="mean_cpm") {
    if (!length(rows)) return(invisible(NULL))
    y <- event
    check(length(y)==length(rows) && !anyNA(y),"Missing outcome or invalid denominator.")
    tissue <- a$tissue[rows]
    q <- quintile(a[[metric]][rows],tissue)
    r <- rates(tissue,q,y)
    rule <- if (name %in% c("converged_only","all_converged")) "converged_only" else
      if (name %in% c("convergence","eligibility","include_iteration_caps")) "all_fitted" else fit_rule
    tables[[name]] <<- data.frame(analysis=name,r,fit_rule=rule)
    fit <- do.call(rbind,lapply(c("Q1_vs_Q5","per_quintile_lower"),function(test)
      estimate(a$gene[rows],tissue,q,y,test)))
    models[[name]] <<- data.frame(method=method,analysis=name,metric=metric,
           total=length(rows),positive=sum(y),fit)
  }
  pairs <- function(name,mask,event=a$positive,metric="mean_cpm")
    record(name,which(mask),event[mask],metric)
  pairs("primary",primary)
  pairs("all_eligible",use)
  pairs("any_high_purity_CS",use,a$n_hp>0)
  pairs("convergence",rep(TRUE,nrow(a)),cv)
  pairs("eligibility",rep(TRUE,nrow(a)),use)
  pairs("converged_only",cv & a$n_hp>0)
  pairs("all_converged",cv)
  pairs("one_CS",primary & a$n_hp==1L)
  pairs("few_zeros",primary & a$zero_fraction<=.20)
  pairs("read_support",primary & a$fraction_ge6>=.20)
  pairs("median_CPM",primary,metric="median_cpm")
  pairs("supported_genotypes",use & a$n_supported>0,a$n_supported_positive>0)
  pairs("include_iteration_caps",a$n_hp>0)
  for (t in c("Brain","Blood Vessel"))
    pairs(gsub(" ","_",t),primary & a$tissue==t)
  # Count each CS once in this sensitivity analysis, retaining gene clusters.
  j <- which(hp & use[pos])
  record("per_CS",pos[j],hit[j])
  tab <- do.call(rbind,tables)
  model <- do.call(rbind,models)
  save_csv(tab,dir,"quintile_rates")
  save_csv(model,dir,"odds_ratios")
  b <- a[primary,]
  by_bin <- function(group) do.call(rbind,lapply(split(seq_len(nrow(b)),group),function(ii)
    data.frame(n=length(ii),positive=sum(b$positive[ii]),percent=100*mean(b$positive[ii]),
               median_mean_cpm=median(b$mean_cpm[ii]),median_zero_fraction=median(b$zero_fraction[ii]))))
  z <- cut(b$zero_fraction,c(-Inf,0,.20,.50,.80,Inf),
           labels=c("0%","(0%,20%]","(20%,50%]","(50%,80%]","(80%,100%]"))
  zeros <- by_bin(z)
  save_csv(data.frame(zero_fraction=rownames(zeros),zeros),dir,"zero_fraction")
  lim <- do.call(rbind,lapply(split(b,b$tissue),function(x) {
    do.call(rbind,lapply(split(x,x$primary_quintile),function(v)
      data.frame(tissue=v$tissue[1],q=v$primary_quintile[1],min_cpm=min(v$mean_cpm),
                 median_cpm=median(v$mean_cpm),max_cpm=max(v$mean_cpm),n=nrow(v))))
  }))
  save_csv(lim,dir,"primary_cpm_ranges")
  plot_rates(tab,method,dir)
  line <- function(name) {
    s <- tab[tab$analysis==name & tab$tissue=="All",]
    w <- model[model$analysis==name & model$contrast=="Q1_vs_Q5",]
    if (!nrow(s)) return(paste(name,"no eligible observations"))
    paste0(name,"  |  low Q1 ",s$positive[1],"/",s$total[1]," (",sprintf("%.2f",s$percent[1]),
           "%), high Q5 ",s$positive[5],"/",s$total[5]," (",sprintf("%.2f",s$percent[5]),
           "%). ",if(w$status=="ok") sprintf("OR %.3f (95%% CI %.3f to %.3f), P = %.3g",
           w$OR,w$lo95,w$hi95,w$p) else w$status)
  }
  report <- c(paste("Slider expression analysis /",method),
    sprintf("Non-additive calls in %d/%d eligible gene-tissue pairs with a high-purity CS (%.2f%%).",
            summary$positive_pairs,summary$eligible_pairs,summary$percent),
    sprintf("Included %d capped fits in the primary analysis, with %d non-additive calls.",
            summary$added_pairs,summary$added_positive_pairs),
    vapply(names(tables),line,character(1)),"",
    "Q1 is the lowest expression fifth within each tissue and analysis population.",
    "An eligible fit converged or reached its iteration cap with abs(last_elbo_delta) < 0.001.",
    "The primary denominator requires an eligible fit with at least one CS of min |r| > 0.50.",
    "A positive pair has at least one such CS with CS-level delta lfsr < 0.05.",
    "All_eligible includes zero-CS fits. Convergence measures the original stopping rule.",
    "Converged_only repeats the primary analysis using formally converged fits.",
    "Include_iteration_caps includes every fit with a high-purity CS regardless of ELBO.",
    "Mean CPM is computed per donor before rank normalization, without gene-length adjustment.",
    "Few_zeros keeps genes detected in >=80% of fitted donors. Read_support requires",
    "at least 6 reads in >=20% of donors. Supported_genotypes requires >=10 per",
    "lead genotype, an unforced lead and <5% forced CS posterior mass.",
    "Odds ratios use tissue fixed effects and gene-clustered sandwich standard errors.",
    "OR above 1 means a higher detection rate at lower expression. Raw percentages are pooled.",
    "Only tissues with variation in both outcome and exposure contribute to model estimates.",
    "NPMLE and all secondary contrasts are sensitivity checks on the same scan.",
    "These are detection rates, not estimates of the biological prevalence of non-additivity.")
  writeLines(report,file.path(dir,"summary.txt"))
  message(paste(report[1:4],collapse="\n"))
  model
}

plot_rates <- function(tab,method,dir) {
  if (.Platform$OS.type!="windows" && !capabilities("cairo")) {
    message("Cairo unavailable. Rates are in quintile_rates.csv.")
    return(invisible(NULL))
  }
  types <- c("primary","all_eligible","any_high_purity_CS","convergence")
  titles <- c("Non-additive among eligible high-purity eQTLs","Non-additive among eligible fits",
              "Any high-purity eQTL among eligible fits","Convergence and eligibility among all fitted pairs")
  png(file.path(dir,"expression_rates.png"),width=1800,height=1320,res=150,
      type=if(capabilities("cairo")) "cairo" else "windows")
  on.exit(dev.off(),add=TRUE)
  par(mfrow=c(2,2),mar=c(3.4,4,2.8,.8),oma=c(2.5,.4,2.8,.4),
      mgp=c(2.3,.7,0),las=1,fg="#395361",col.axis="#395361",col.lab="#243E54")
  for(i in seq_along(types)) {
    a <- tab[tab$analysis==types[i] & tab$tissue=="All",]
    ymax <- if(i==4L) 116 else max(c(.01,a$percent),na.rm=TRUE)*1.25
    plot(1:5,a$percent,type="n",ylim=c(0,ymax),xlim=c(.6,5.4),xaxt="n",
         xlab="",ylab="Percent",bty="l",main=titles[i],cex.main=1.05,col.main="#16364A")
    axis(1,at=1:5,labels=c("Low","Q2","Q3","Q4","High"))
    abline(h=axTicks(2),col="#E1E8EC")
    lines(1:5,a$percent,type="o",lwd=2.3,pch=19,cex=1.35,col=if(i==1) "#00786F" else "#366092")
    text(1:5,a$percent,labels=sprintf("%.2f%%",a$percent),
         pos=if(i==4L) 1 else 3,cex=.85,col="#16364A")
    if (i==4L) {
      pct <- tab$percent[tab$analysis=="eligibility" & tab$tissue=="All"]
      lines(1:5,pct,type="o",lwd=2.3,pch=17,cex=1.35,col="#00786F",lty=2)
      text(1:5,pct,labels=sprintf("%.2f%%",pct),pos=3,cex=.85,col="#00786F")
      legend("bottom",c("Formally converged    ","Eligible"),horiz=TRUE,bty="n",
             pch=c(19,17),lty=1:2,lwd=2,col=c("#366092","#00786F"),cex=.85)
    }
  }
  mtext(paste("Slider  / ",method," /  Expression and non-additive detections"),
        outer=TRUE,side=3,font=2,line=.6,cex=1.12,col="#16364A")
  mtext("Eligible fits converged or reached the iteration cap with |final ELBO change| < 0.001.",
        outer=TRUE,side=1,line=0,cex=.85)
  mtext("Mean counts per million before normalization, ranked within tissue for each panel. Each observation is a gene-tissue pair.",
        outer=TRUE,side=1,line=1.2,cex=.85)
}

# Replot from the two small quintile_rates.csv files alone. Keep the denominators
# and within-tissue ranks of each prior. Pool counts rather than tissue percentages.
comparison_data <- function(path) {
  load_one <- function(method) {
    f <- file.path(path,method,"quintile_rates.csv")
    check(file.exists(f),paste("Missing",f,"- run both priors or set --out to the folder containing both."))
    a <- read.csv(f,stringsAsFactors=FALSE)
    need(a,c("analysis","tissue","quintile","total","positive"),f)
    a <- a[a$analysis %in% c("primary","per_CS"),]
    # Previously exported tables and the raw-read preview used converged fits only.
    if (!"fit_rule" %in% names(a)) a$fit_rule <- "converged_only"
    check(any(a$analysis=="primary") && !anyNA(a$tissue) &&
          all(a$quintile %in% 1:5) && !anyDuplicated(a[c("analysis","tissue","quintile")]) &&
          all(is.finite(a$total) & a$total>=0 & a$total==floor(a$total) &
              a$positive>=0 & a$positive<=a$total & a$positive==floor(a$positive)),
          paste("Invalid counts or duplicate bins in",f))
    for (r in split(a,a$analysis)) {
      totals <- r[r$tissue=="All",]
      other <- r[r$tissue!="All",]
      check(nrow(totals)==5 && nrow(other)>0 && all(table(other$tissue)==5L),
            paste("Expected Q1 to Q5 for every tissue in",f))
      for (field in c("total","positive"))
        check(all(totals[[field]][order(totals$quintile)]==
                    tapply(other[[field]],other$quintile,sum)),
              paste("Overall and tissue",field,"counts disagree in",f))
    }
    a$method <- method
    a$percent <- ifelse(a$total>0,100*a$positive/a$total,NA_real_)
    a[c("analysis","method","tissue","quintile","positive","total","percent","fit_rule")]
  }
  d <- rbind(load_one("unimodal"),load_one("npmle"))
  check(length(unique(d$fit_rule))==1L && all(d$fit_rule %in% c(fit_rule,"converged_only")),
        "The rate tables have different or unknown eligibility rules. Recompute both priors together.")
  d
}

# One pooled panel plus all tissue panels, also cropped to the pooled panel alone.
# The local raw-read preview has a distinct output folder and caption.
draw_quintiles <- function(d,file,overall=FALSE,reads=FALSE) {
  methods <- c("unimodal","npmle")
  per_cs <- identical(unique(d$analysis),"per_CS")
  tissues <- sort(setdiff(unique(d$tissue),"All"))
  ncols <- min(4L,length(tissues))
  nrows <- ceiling(length(tissues)/ncols)
  W <- 1120
  H <- if (overall) 448 else 494+169*nrows
  if (grepl("[.]svg$",file)) {
    svg(file,width=W/72,height=H/72,pointsize=10,bg="white")
  } else {
    png(file,width=2*W,height=2*H,res=144,pointsize=10,bg="white",
        type=if(capabilities("cairo")) "cairo" else "windows")
  }
  on.exit(dev.off(),add=TRUE)
  par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,family="sans",lend="round")
  plot.new()
  plot.window(xlim=c(0,W),ylim=c(H,0))
  ink <- "#112E45"; muted <- "#476174"; rule <- "#D8E3EB"
  pal <- c("#006B86","#C14D16")
  label <- function(x,y,s,size=11,col=ink,bold=FALSE,align=0)
    text(x,y,s,adj=c(align,.5),col=col,font=if(bold) 2 else 1,cex=size/10)
  line <- function(x1,y1,x2,y2,col=rule,lwd=1) segments(x1,y1,x2,y2,col=col,lwd=lwd)
  mark <- function(x,y,i,s=1) points(x,y,pch=c(21,23)[i],bg=pal[i],col="white",lwd=1,cex=s)
  stamp <- function(x,y,i) {
    lines(c(x,x+32),rep(y,2),col=pal[i],lwd=2.6,lty=c(1,2)[i])
    mark(x+16,y,i,1.37)
    label(x+42,y,c("Unimodal","NPMLE")[i],12,pal[i],TRUE)
  }
  fmt <- function(n) formatC(n,format="d",big.mark=",")
  vals <- function(t,i) {
    r <- d[d$tissue==t & d$method==methods[i],]
    r[match(1:5,r$quintile),]
  }
  ymax <- function(x,k) {
    top <- max(c(1,x),na.rm=TRUE)
    steps <- c(.25,.5,1,1.5,2,2.5,3,4,5,6,8,10,12,15,20,25,30,35)
    min(100,k*min(steps[steps*k>=top]))
  }
  axis_max <- ymax(d$percent[d$tissue!="All"],4)
  plot_one <- function(t,x,y,w,h,big=FALSE) {
    hi <- if(big) ymax(d$percent[d$tissue=="All"],4) else axis_max
    steps <- seq(0,hi,length.out=5)
    if (!big) steps <- steps[c(1,3,5)]
    yy <- function(v) y+h*(1-v/hi)
    for(v in steps) {
      line(x,yy(v),x+w,yy(v),if (v==0) "#9FB6C5" else rule)
      label(x-9,yy(v),paste0(v,"%"),if(big) 11 else 9.5,muted,align=1)
    }
    xs <- x+seq(.055,.945,length.out=5)*w
    label(xs,y+h+if(big) 21 else 15,if(big) c("Q1  Low","Q2","Q3","Q4","Q5  High") else paste0("Q",1:5),
          if(big) 11 else 9.5,muted,align=.5)
    for (i in 1:2) {
      r <- vals(t,i)
      xp <- xs+(2*i-3)*if(big) 4.2 else 2.85
      yp <- yy(r$percent)
      lines(xp,yp,col=pal[i],lwd=if(big) 3 else 2,lty=c(1,2)[i])
      mark(xp,yp,i,if(big) 1.6 else 1.07)
    }
  }
  metric <- if(reads) "mean raw read count" else "mean counts per million (CPM)"
  units <- if(per_cs) "credible sets" else "gene-tissue pairs"
  tag <- if(reads) "PREVIEW   /   EARLIER RAW READ COUNTS" else "GTEx   /   LIBRARY-SIZE ADJUSTED"
  label(34,26,paste("SLIDER    /   ",tag),11,if(reads) "#9C441E" else pal[1],TRUE)
  stamp(827,29,1); stamp(974,29,2)
  label(34,61,"Non-additive detections by expression quintile",24,ink,TRUE)
  desc <- if(per_cs) "Share of high-purity credible sets with CS-level delta lfsr < 0.05." else
    "Share of eligible gene-tissue pairs with at least one high-purity CS passing delta lfsr < 0.05."
  label(35,91,paste(desc,"Q1 has the lowest expression."),12.4,muted)
  line(34,111,W-34,111)
  label(35,136,"All tissues pooled",16,ink,TRUE)
  label(614,136,"Detections / eligible",13,ink,TRUE)
  plot_one("All",86,167,468,163,TRUE)
  label(617,163,"Quintile",11,muted,TRUE)
  label(863,163,"Unimodal",11,pal[1],TRUE,1)
  label(1075,163,"NPMLE",11,pal[2],TRUE,1)
  for(q in 1:5) {
    y <- 193+35*(q-1)
    if(q%%2==1L) rect(606,y-16,1086,y+16,col="#F1F6F8",border=NA)
    label(618,y,paste0("Q",q),11.8,ink,TRUE)
    for (i in 1:2) {
      r <- vals("All",i)[q,]
      end <- c(863,1075)[i]
      ok <- is.finite(r$percent)
      label(end-74,y,if(ok) paste(fmt(r$positive),"/",fmt(r$total)) else "No data",11.3,muted,align=1)
      label(end,y,if(ok) sprintf("%.2f%%",r$percent) else "-",12,pal[i],TRUE,1)
    }
  }
  if (!overall) {
    line(34,376,W-34,376)
    label(35,401,"By tissue",16,ink,TRUE)
    label(W-35,401,paste0("n = eligible ",units," for Unimodal / NPMLE. All tissue panels share one scale."),
          11,muted,align=1)
    step <- (W-52)/ncols
    for (j in seq_along(tissues)) {
      t <- tissues[j]
      x <- 34+((j-1)%%ncols)*step
      y <- 432+((j-1)%/%ncols)*169
      totals <- vapply(1:2,function(i) sum(vals(t,i)$total,na.rm=TRUE),numeric(1))
      label(x,y,t,12.5,ink,TRUE)
      label(x+step-17,y,paste0("n = ",paste(fmt(totals),collapse=" / ")),9.5,muted,align=1)
      plot_one(t,x+35,y+23,step-57,98)
    }
  }
  line(34,H-61,W-34,H-61)
  eligibility <- if (identical(unique(d$fit_rule),fit_rule))
    "Fits converged or reached the iteration cap with |final ELBO change| < 0.001." else
    "Only formally converged fits are included."
  label(35,H-40,paste0("Quintiles use ",metric," within each tissue and prior. High purity requires min |r| > 0.50. ",eligibility),11,muted)
  label(35,H-19,if(reads) "Preview restricted to pairs matched to earlier expression summaries by gene, tissue and sample size. Raw counts are not adjusted for library size." else
    "Overall percentages pool counts across tissues. Points are offset horizontally to show overlaps. Blank points indicate empty quintiles.",10.6,muted)
}

plot_comparison <- function(path, reads=FALSE) {
  d <- comparison_data(path)
  save_csv(d,path,"expression_quintiles")
  png_ok <- .Platform$OS.type=="windows" || capabilities("cairo")
  if (!png_ok) {
    message("PNG device unavailable. Use --plot-only on a computer with Cairo using the two quintile_rates.csv files.")
    return(invisible(NULL))
  }
  for (type in c("primary","per_CS")) {
    sub <- d[d$analysis==type,]
    if (length(unique(sub$method))!=2L) next
    stem <- file.path(path,if(type=="primary") "expression_quintiles" else "expression_quintiles_per_cs")
    draw_quintiles(sub,paste0(stem,".png"),reads=reads)
    draw_quintiles(sub,paste0(stem,"_overall.png"),overall=TRUE,reads=reads)
    if (capabilities("cairo")) draw_quintiles(sub,paste0(stem,".svg"),reads=reads)
    message("Overall and tissue comparison written to ",normalizePath(paste0(stem,".png")))
  }
}

demo_data <- function() {
  set.seed(3101)
  a <- expand.grid(gene=sprintf("G%04d",1:1200),tissue=c("Brain","Blood Vessel","Other"),
                   stringsAsFactors=FALSE)
  N <- nrow(a)
  x <- rnorm(N)
  expr <- data.frame(a,n=200L,mean_cpm=exp(x),median_cpm=pmax(0,exp(x)-.5),
                     mean_reads=20*exp(x),zero_fraction=plogis(-2*x-2),fraction_ge6=plogis(x))
  a$converged <- runif(N)<.9
  a$last_elbo_delta <- NA_real_
  a$last_elbo_delta[!a$converged] <- rep_len(c(-.0001,.0009,.001,-.01),sum(!a$converged))
  a$expected_n <- 200L
  a$n_cs <- rbinom(N,2,plogis(-.6+.45*x))
  idx <- rep(seq_len(N),a$n_cs)
  d <- a[idx,c("gene","tissue","converged")]
  d$cs <- sequence(a$n_cs)
  d$purity <- runif(nrow(d),.45,1)
  d$cs_lfsr <- ifelse(runif(nrow(d))<plogis(-2.7-.7*x[idx]),.01,.50)
  d$lead_n0 <- 90L; d$lead_n1 <- 80L; d$lead_n2 <- 30L
  d$lead_delta_forced <- FALSE
  d$cs_forced_mass <- runif(nrow(d),0,.08)
  list(scan=list(fits=a,sets=d,skipped=0L),expr=expr)
}

main <- function(args=character()) {
  priors <- c("unimodal","npmle")
  flags <- paste0("--",priors,"-only")
  opts <- c("--demo",flags,"--saved-ids","--plot-only")
  check(all(args %in% opts | startsWith(args,"--out=")),"Unknown flag. See script header.")
  selected <- flags %in% args
  check(sum(selected)<=1L,"Choose one prior flag or omit both to run both priors.")
  methods <- if (any(selected)) priors[selected] else priors
  demo <- "--demo" %in% args
  path <- sub("^--out=","",args[startsWith(args,"--out=")])
  if (!length(path)) path <- "output/slider_expression_elbo"
  check(length(path)==1 && nzchar(path),"Use one nonempty output directory.")
  if ("--plot-only" %in% args) {
    check(!any(selected) && !demo && !"--saved-ids" %in% args,
          "Use --plot-only with the two existing rate tables and an optional --out=PATH.")
    plot_comparison(path,reads=file.exists(file.path(path,"legacy_read_counts.txt")))
    return(invisible(NULL))
  }
  if (demo) {
    z <- demo_data()
    m <- analyze(z$scan,z$expr,"SYNTHETIC",file.path(path,"demo"))
    test <- m[m$analysis=="primary" & m$contrast=="Q1_vs_Q5",]
    check(test$OR>1 && test$lo95>1,"Unexpected demo result.")
    message("Synthetic test passed. These numbers are not GTEx findings.")
    return(invisible(NULL))
  }
  home <- normalizePath("slider_fit_npmle_unimod",mustWork=TRUE)
  manifest <- readRDS(file.path(home,"current","manifest.rds"))
  gate <- readRDS(file.path(home,"current","SCAN_COMPLETE.rds"))
  check(isTRUE(gate$complete) && identical(manifest$run_id,gate$run_id) &&
        gate$n_genes==nrow(manifest$genes),"Scan incomplete or manifest mismatch.")
  elbo_file <- file.path("output","slider_elbo_all","elbo_increments.csv")
  increments <- read_increments(elbo_file)
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  combined <- list()
  expr <- NULL
  for (method in methods) {
    message("Loading ",method," from ",home)
    scan <- read_scan(home,method,manifest)
    scan$fits$last_elbo_delta <- match_increments(scan$fits,increments[[method]],method)
    if (is.null(expr) && !"--saved-ids" %in% args) {
      expr <- tryCatch(cached_expression(manifest,scan$fits,method),error=function(e) {
        message("Recomputing expression measurements. ",conditionMessage(e))
        NULL
      })
    }
    if (is.null(expr))
      expr <- expression_data(home,manifest,scan$fits,method,"--saved-ids" %in% args)
    combined[[method]] <- analyze(scan,expr,method,file.path(path,method))
    rm(scan)
    invisible(gc())
  }
  suffix <- if (length(methods)==1L) paste0("_",methods) else ""
  save_csv(do.call(rbind,combined),path,paste0("results",suffix))
  if (length(methods)==2L) plot_comparison(path)
  writeLines(c(paste("Scan",manifest$run_id),paste("Project",getwd()),
               paste("ELBO increments",elbo_file),paste("Primary eligibility",fit_rule),
               paste("Methods",paste(methods,collapse=", ")),capture.output(sessionInfo())),
             file.path(path,paste0("run_info",suffix,".txt")))
  message("Results in ",normalizePath(path))
}
if (sys.nframe()==0L) main(if (interactive()) character() else commandArgs(TRUE))
