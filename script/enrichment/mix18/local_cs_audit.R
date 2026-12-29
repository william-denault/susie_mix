#!/usr/bin/env Rscript
# From susie_mix: Rscript --vanilla script/enrichment/mix18/local_cs_audit.R
# Purely post hoc sensitivity analysis on the manuscript's original paired support.
local_cs_audit <- function(root="slider_fit_npmle_unimod/summaries",
                           out="enrichment/comparison/mix18/segdup_local") {
  if (!requireNamespace("data.table",quietly=TRUE)) stop("Install data.table.")
  helper <- "script/generate_summary/susie_mix/mix_tracks.R"
  source(helper,local=TRUE)
  methods <- c("npmle","unimodal")
  spec <- mix18_bed_spec(file.path(root,"followup","enrichment","latest_verified.txt"))
  spec$files <- spec$files["segmental_duplication",,drop=FALSE]
  inputs <- c(helper,spec$sources[1:2],as.vector(spec$files))
  pair <- function(d) paste(d$gene,d$tissue,sep="\r")
  key <- function(d) paste(d$region,d$cs,sep="\r")
  # Keep the zero-CS pairs. Both priors must have exactly the same support
  # and additive memberships before computing a joint region exclusion.
  sets <- list()
  for (m in methods) {
    path <- file.path(root,m,"vs_susie1.0")
    files <- file.path(path,c("agreement_high_purity_counts_by_gene_tissue.csv","agreement_cs.csv"))
    inputs <- c(inputs, files)
    r <- data.table::fread(files[1],select=c("gene","tissue","purity_rule",
          "purity_threshold","n_cs_additive","n_cs_slider"),data.table=FALSE)
    stopifnot(nrow(r)==398256L,!anyDuplicated(pair(r)),
              all(r$purity_rule==">" & r$purity_threshold==.5))
    if (m=="npmle") region_id <- pair(r)
    r <- r[match(region_id,pair(r)),]
    stopifnot(identical(pair(r),region_id))
    x <- data.table::fread(files[2],select=c("gene","tissue","cs","model","n_snps",
            "purity","lead_snp","members"),data.table=FALSE)
    x$region <- match(pair(x),region_id)
    x <- x[which(x$purity>.5 & !is.na(x$region)),]
    a <- x[x$model=="additive",]
    s <- x[x$model=="slider",]
    stopifnot(nrow(x)==nrow(a)+nrow(s),!anyDuplicated(key(a)),!anyDuplicated(key(s)),
              all(tabulate(a$region,nrow(r))==r$n_cs_additive),
              all(tabulate(s$region,nrow(r))==r$n_cs_slider))
    if (m=="npmle") sets$additive <- a else {
      a <- a[match(key(sets$additive),key(a)),]
      stopifnot(all(vapply(names(a),function(k) identical(a[[k]],sets$additive[[k]]),TRUE)))
    }
    sets[[m]] <- s
  }
  original <- c(additive=23895L,npmle=25875L,unimodal=25865L)
  stopifnot(identical(vapply(sets,nrow,1L),original))
  q <- data.table::rbindlist(sets,idcol="method")
  members <- strsplit(q$members,";",fixed=TRUE)
  stopifnot(all(lengths(members)==q$n_snps),all(q$n_snps>0),
            all(mapply(function(ids,lead) lead %in% ids && !anyDuplicated(ids),
                       members,q$lead_snp,USE.NAMES=FALSE)))
  snp <- unlist(members,use.names=FALSE)
  ids <- unique(snp)
  annotate <- mix18_bed_reader(spec)
  hit <- unname(annotate(ids)[,1])
  # Independently count intervals containing each one-base point. BED starts
  # are inclusive and ends exclusive. Match the reported variant position
  # (POS - 1 in zero-based coordinates) rather than the entire CS span.
  chr <- sub("^chr([0-9]+)_.*$","\\1",ids)
  at <- as.numeric(sub("^chr[0-9]+_([0-9]+)_.*$","\\1",ids))-1
  stopifnot(!anyNA(hit),all(chr %in% as.character(1:22)),all(is.finite(at)))
  for (ch in unique(chr)) {
    i <- which(chr==ch)
    track <- readRDS(spec$files[1,ch])
    independent <- findInterval(at[i],sort(track$start)) > findInterval(at[i],sort(track$end))
    stopifnot(identical(hit[i],independent))
  }
  q$lead_segdup <- hit[match(q$lead_snp,ids)]
  q$n_members_segdup <- tabulate(rep(seq_len(nrow(q)),lengths(members))[hit[match(snp,ids)]],
                                  nbins=nrow(q))
  q$any_segdup <- q$n_members_segdup>0
  stopifnot(!anyNA(q$lead_segdup),all(!q$lead_segdup | q$any_segdup))
  affected <- unique(q$region[q$any_segdup])
  q$region_segdup_three <- q$region %in% affected
  compare <- function(m,rule) {
    bad <- switch(rule,
      joint_region=affected,
      pairwise_region=unique(q$region[q$any_segdup & q$method %in% c("additive",m)]),
      integer())
    keep <- switch(rule,
      lead=!q$lead_segdup,
      any_member=!q$any_segdup,
      !(q$region %in% bad))
    count <- function(method) tabulate(q$region[keep & q$method==method],length(region_id))
    a <- count("additive")
    s <- count(m)
    net <- sum(s)-sum(a)
    gain <- sum(pmax(s-a,0L))
    loss <- sum(pmax(a-s,0L))
    stopifnot(net==gain-loss)
    data.frame(rule,prior=m,excluded_regions=length(bad),regions=length(region_id)-length(bad),
         additive=sum(a),slider=sum(s),net=net,gain_pct=100*net/sum(a),
         excluded_additive=unname(original["additive"])-sum(a),
         excluded_slider=unname(original[m])-sum(s),gross_gain=gain,gross_loss=loss,
         more_regions=sum(s>a),fewer_regions=sum(s<a))
  }
  rules <- c("original","lead","any_member","joint_region","pairwise_region")
  counts <- do.call(rbind,lapply(rules,function(rule) do.call(rbind,lapply(methods,compare,rule=rule))))
  by_tissue <- q[,list(original=.N, excluded_lead=sum(lead_segdup),
                  excluded_any=sum(any_segdup), retained_any=sum(!any_segdup),
                  retained_joint=sum(!region_segdup_three)),by=c("tissue","method")]
  stopifnot(sum(by_tissue$original)==sum(original),sum(by_tissue$retained_any)==sum(!q$any_segdup))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  emit <- function(x,name) data.table::fwrite(x,file.path(out,name))
  emit(counts,"counts.csv")
  emit(by_tissue,"by_tissue.csv")
  emit(q[,c("gene","tissue","method","cs","purity","n_snps","lead_snp","lead_segdup",
              "n_members_segdup","any_segdup","region_segdup_three"),with=FALSE],"cs_flags.csv")
  emit(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),"inputs.csv")
  writeLines(c("Post hoc filters on reported GTEx CSs with strict native purity > 0.5.",
    "Original paired regions include zero-CS gene-tissue pairs. No model was refitted.",
    "The same additive sets and gene-tissue pairs were checked for both Slider priors.",
    "lead removes only sets with an annotated lead. any_member removes whole sets if at least one member overlaps.",
    "joint_region drops a gene-tissue pair across all three models for any such CS in any of them.",
    "pairwise_region applies this rule to additive and the named Slider prior only.",
    "A region here is a gene-tissue pair. The filter tests individual high-purity CS member positions,",
    "not the full genomic interval, unreported variants or low-purity CSs.",
    "Gain (%) is 100 times the net change divided by retained additive CSs.",
    sprintf("Distinct GRCh38 member identifiers: %d, segmental duplications: %d, missing: 0.",length(ids),sum(hit)),
    "Point overlap was verified independently using the cumulative counts of BED starts and ends.",
    "Reproduce from the project root with Rscript --vanilla script/enrichment/mix18/local_cs_audit.R"),
    file.path(out,"README.txt"))
  print(counts,row.names=FALSE)
  invisible(counts)
}
if (sys.nframe()==0L) local_cs_audit()
