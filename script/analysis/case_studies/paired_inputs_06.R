# Read the GTEx export directly. The reference directory supplies estimates and annotations.
# An incomplete export or a display-coordinate table is not an eligible input.
load_case_export <- function(folder, reference) {
  files <- c("COMPLETE","audit.csv","boxes.csv","points.csv","members.csv",
             "regional.csv","r2.csv","inputs.csv","SHA256SUMS")
  if(!all(file.exists(file.path(folder,files))))
    stop("Provide a complete, authorized case_inputs_04 or case_inputs_05 Midway export.")
  job <- readLines(file.path(folder,"COMPLETE"),n=1L)
  stopifnot(grepl("^SLURM job [0-9]+$",job))
  read_table <- function(name,dir=folder)
    read.csv(file.path(dir,paste0(name,".csv")),stringsAsFactors=FALSE)
  sets <- read_table("sets",reference)
  sets$lead_delta_forced <- as.logical(sets$lead_delta_forced)
  key <- function(z,cols) do.call(paste,c(z[cols],list(sep="|")))
  pair <- c("gene","tissue")
  regions <- unique(key(sets,pair))
  selected <- function(name) {
    z <- read_table(name)
    z[key(z,pair) %in% regions,,drop=FALSE]
  }
  a <- selected("audit")
  p <- selected("points")
  b <- selected("boxes")
  m <- selected("members")
  z <- selected("regional")
  ld <- selected("r2")
  stopifnot(length(unique(sets$gene))==8L,length(regions)==10L,nrow(sets)==19L,
            nrow(a)==10L,setequal(key(a,pair),regions),
            nrow(p)==5927L,nrow(b)==57L,nrow(m)==1229L,nrow(z)==56666L,
            all(is.finite(p$expression)),all(p$genotype %in% 0:2),
            all(is.finite(z$pip)),all(z$pip>=0 & z$pip<=1),
            all(!is.na(m$lead)),all(is.finite(ld$r2)),all(ld$r2>=0 & ld$r2<=1),
            setequal(z$model,c("additive","npmle")),all(a$n_regional==2*a$p))
  for(name in c("points","regional","members")) {
    obs <- switch(name,points=p,regional=z,members=m)
    counts <- tabulate(match(key(obs,pair),key(a,pair)),nbins=nrow(a))
    stopifnot(all(counts==a[[paste0("n_",name)]]))
  }
  # Cross-check paired models by variant ID and coordinate, regardless of row order.
  variants <- c(pair,"snp","bp")
  ids <- key(z,variants)
  stopifnot(!anyDuplicated(key(z,c(variants,"model"))),
            setequal(ids[z$model=="additive"],ids[z$model=="npmle"]))
  idx <- match(key(m,c(variants,"model")),key(z,c(variants,"model")))
  stopifnot(!anyNA(idx),max(abs(z$pip[idx]-m$pip))<1e-12)
  cs <- c(pair,"model","cs")
  sizes <- table(key(m,cs))
  stopifnot(length(sizes)==32L,all(as.integer(sizes[key(m,cs)])==m$n_snps),
            nrow(m[m$lead,])==length(sizes),!anyDuplicated(key(m[m$lead,],cs)))
  # Use the original PIPs, membership counts and purities after verifying the scan summaries.
  h <- m[m$model=="npmle" & m$lead & m$purity>.5,]
  ix <- match(key(sets,c(pair,"cs","lead_snp")),key(h,c(pair,"cs","snp")))
  stopifnot(length(ix)==nrow(h),!anyNA(ix),!anyDuplicated(ix))
  h <- h[ix,]
  stopifnot(all(h$bp==sets$bp),all(h$n_snps==sets$n_snps),
            max(abs(h$pip-sets$lead_pip))<1e-8,max(abs(h$purity-sets$purity))<1e-8,
            all(a$npmle_converged[match(key(sets,pair),key(a,pair))]==as.logical(sets$converged)))
  sets$lead_pip <- h$pip
  sets$purity <- h$purity
  sets$n_snps <- h$n_snps
  # Verify exported summaries independently from the original observations.
  groups <- c(pair,"cs","lead_snp","genotype")
  by_g <- split(p$expression,key(p,groups))
  stopifnot(!anyDuplicated(key(b,groups)),setequal(names(by_g),key(b,groups)))
  by_g <- by_g[key(b,groups)]
  calc <- t(vapply(by_g,function(v)
    c(length(v),boxplot.stats(v,do.conf=FALSE,do.out=FALSE)$stats,mean(v)),numeric(7)))
  diff <- max(abs(calc-as.matrix(b[c("n","lo","q1","median","q3","hi","mean")])))
  stopifnot(diff<1e-10)
  for(i in 0:2) {
    ix <- match(paste(key(sets,groups[1:4]),i,sep="|"),key(b,groups))
    stopifnot(all(sets[[paste0("lead_n",i)]]==b$n[ix]))
  }
  # Pairwise dosage correlations come from the genotype matrix. All-set minima
  # refer to a different collection of pairs and retain the original CS estimates.
  ld$bp1 <- as.integer(sub("^chr[^_]+_([0-9]+)_.*","\\1",ld$snp1))
  ld$bp2 <- as.integer(sub("^chr[^_]+_([0-9]+)_.*","\\1",ld$snp2))
  stopifnot(!anyNA(ld$bp1),!anyNA(ld$bp2))
  message(job,": ",length(regions)," regions, ",nrow(m)," CS members, ",nrow(z),
          " PIPs, ",nrow(p)," observations. Maximum box statistic difference ",signif(diff,3))
  list(sets=sets,points=p,members=m,regional=z,ld=ld,audit=a,box_error=diff)
}

lead_r2 <- function(tab,g,t,pos1,pos2) {
  i <- tab$gene==g & tab$tissue==t &
    pmin(tab$bp1,tab$bp2)==min(pos1,pos2) & pmax(tab$bp1,tab$bp2)==max(pos1,pos2)
  stopifnot(sum(i)==1L)
  tab$r2[i]
}

