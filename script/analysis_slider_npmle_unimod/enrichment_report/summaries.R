# Work only with the verified summaries and the columns needed for matched pairs.
er_scopes <- c(all_reported = "All reported CSs", "purity_gt_0.5" = "Purity > 0.5")
er_methods <- c(npmle = "Slider NPMLE", unimodal = "Slider unimodal")
er_tracks <- c(dnase_cluster_pooled = "DNase clusters",
               phastcons_100way_element = "phastCons elements",
               segmental_duplication = "Segmental duplications",
               mpra_k562_tier1 = "K562   /   Tier 1", mpra_k562_tier12 = "K562   /   Tiers 1 + 2",
               mpra_hepg2_tier1 = "HepG2   /   Tier 1", mpra_hepg2_tier12 = "HepG2   /   Tiers 1 + 2")

er_name <- function(x) {
  z <- unname(er_tracks[x])
  ifelse(is.na(z), gsub("_", " ", x, fixed = TRUE), z)
}
er_order <- function(x) c(intersect(names(er_tracks), x), sort(setdiff(x, names(er_tracks))))
er_csv <- function(d, dest) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  write.csv(d, dest, row.names = FALSE, na = "NA")
}
er_read <- function(folder, name, fields = NULL, optional = FALSE) {
  path <- file.path(folder, paste0(name, ".csv"))
  if (optional && (!file.exists(path) || file.size(path) < 2)) return(data.frame())
  if (!file.exists(path)) stop("Missing verified table ", path)
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", "NaN", ""))
  missing <- setdiff(fields, names(d))
  if (length(missing)) stop(path, " lacks columns ", paste(missing, collapse = ", "))
  d
}
er_unique <- function(d, keys, what) {
  if (nrow(d) && (anyNA(d[keys]) || anyDuplicated(d[keys])))
    stop("Missing or duplicate keys in ", what)
}
er_bind <- function(rows) {
  rows <- Filter(nrow, rows)
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Standardise a few scientific contrasts for plotting. The full original
# summary tables are retained alongside these smaller reporting tables.
er_effect <- function(d, label, field, denom, type = "contrast") {
  if (!nrow(d)) return(data.frame())
  group <- type == "group"
  count <- function(prefix, side) d[[paste0(prefix, "_", denom, if (!group) paste0("_", side))]]
  right <- function(prefix) if (group) NA_real_ else count(prefix, "right")
  data.frame(method = d$method, annotation = d$annotation, tissue = d$tissue,
             question = label, metric = field, estimate = d[[field]],
             low = d[[paste0(field, "_low")]], high = d[[paste0(field, "_high")]],
             n_left = count("n", "left"), n_right = right("n"),
             loci_left = count("loci", "left"), loci_right = right("loci"))
}

er_load <- function(run, scope, dest, settings) {
  folder <- file.path(run, scope)
  out <- file.path(dest, "tables", scope)
  base <- c("method", "annotation", "tissue")
  g <- er_read(folder, "enrichment_summary", c(base, "model", "stratum", "binary",
      "excess", "excess_low", "excess_high", "n", "n_score", "loci_score", "mean_mass"))
  x <- er_read(folder, "enrichment_contrasts", c(base, "contrast", "delta_A",
      "delta_lead", "delta_excess", "delta_score", "n_lead_gain", "n_lead_loss", "n_lead_equal"),
      optional = TRUE)
  er_unique(g, c(base, "model", "stratum"), "CS groups")
  er_unique(x, c(base, "contrast"), "CS contrasts")
  binary <- unique(g[c("method", "annotation", "binary")])
  er_unique(binary, c("method", "annotation"), "annotation type")
  if (anyNA(as.logical(binary$binary))) stop("Unrecognised binary indicator in ", folder)
  methods <- intersect(names(er_methods), g$method)
  if (!"npmle" %in% methods) stop("Expected the primary NPMLE comparison in ", folder)
  for (name in c("enrichment_summary", "enrichment_contrasts", "fit_counts", "signal_counts",
                 "pip_annotation_audit", "pip_enrichment", "pip_contrasts", "mpra_hit_rates")) {
    p <- file.path(folder, paste0(name, ".csv"))
    if (file.exists(p)) {
      dir.create(out, recursive = TRUE, showWarnings = FALSE)
      if (!file.copy(p, out)) stop("Failed to copy ", p)
    }
  }
  pip <- mpra <- data.frame()
  if (scope == "all_reported") {
    pip <- er_read(folder, "pip_contrasts", c(base, "bin", "pip_bin", "fold_slider",
         "fold_additive", "measured_slider", "measured_additive", "delta_fold", "delta_low", "delta_high"), TRUE)
    mpra <- er_read(folder, "mpra_hit_rates", c(base, "bin", "model", "fraction", "measured", "hits"), TRUE)
    er_unique(pip, c(base, "bin"), "PIP bins")
    er_unique(mpra, c(base, "bin", "model"), "MPRA bins")
    if (nrow(pip) && any(!pip$bin %in% 1:7)) stop("Unexpected PIP bins")
    if (nrow(mpra) && any(!mpra$bin %in% 1:7 | mpra$hits > mpra$measured)) stop("Invalid MPRA counts")
  }
  groups <- lapply(c("additional","shared","comparable","new","non_overlapping","clean_additional"), function(k)
    er_effect(g[g$model == "slider" & g$stratum == k, ], paste0(k, "_background"), "excess", "score","group"))
  contrast <- function(k, field = "delta_excess", denom = "score", label = k) {
    if (nrow(x)) er_effect(x[x$contrast == k, ], label, field, denom) else data.frame()
  }
  diffs <- lapply(c("slider_vs_additive_comparable", "additional_vs_shared",
       "clean_additional_vs_shared", "new_vs_shared", "non_overlapping_vs_shared",
       "unmatched_overlap_vs_shared", "extra_disjoint_vs_shared"), contrast)
  matched <- lapply(c("paired_shared", "paired_changed_lead", "paired_same_lead",
                  "extra_disjoint_vs_shared_within_region"), contrast, field = "delta_A", denom = "full")
  effects <- er_bind(c(groups, diffs, matched, list(
    contrast("paired_changed_lead", "delta_lead", "lead", "lead_change"),
    contrast("paired_changed_lead", "delta_score", "score", "changed_conditional"),
    contrast("paired_shared", "delta_score", "score", "shared_conditional"))))
  leads <- x[x$contrast == "paired_changed_lead", , drop = FALSE]
  if (nrow(leads)) {
    leads <- leads[c(base, "n_lead_left", "loci_lead_left", "n_lead_gain", "n_lead_loss", "n_lead_equal",
                     "delta_lead", "delta_lead_low", "delta_lead_high")]
    if (any(with(leads, n_lead_gain + n_lead_loss + n_lead_equal != n_lead_left), na.rm = TRUE))
      stop("Changed-lead counts do not reconcile in ", folder)
    er_csv(leads, file.path(out,"lead_gains_and_losses.csv"))
  }
  ld <- er_lead_difference(file.path(folder, "enrichment_pairs.csv"),
                           B = settings$bootstrap[1], seed = settings$seed[1])
  if (nrow(ld)) {
    er_csv(ld, file.path(out, "changed_minus_same.csv"))
    # Validate that the two strata reproduce the saved means and denominators.
    for (k in c("changed", "same")) {
      z <- effects[effects$tissue == "All tissues" & effects$question == paste0("paired_",k,"_lead"), ]
      j <- match(paste(ld$method,ld$annotation), paste(z$method,z$annotation))
      present <- ld[[paste0("n_",k)]] > 0
      if (any(present & (is.na(j) | !is.finite(z$estimate[j]) |
          z$n_left[j] != ld[[paste0("n_",k)]] | abs(z$estimate[j]-ld[[k]]) > 1e-8), na.rm = TRUE))
        stop("Recomputed lead stratum differs from the saved summary for ", k)
    }
    effects <- rbind(effects, data.frame(method=ld$method,annotation=ld$annotation,tissue="All tissues",
      question="changed_minus_same", metric="difference_in_delta_A", estimate=ld$difference,
      low=ld$low, high=ld$high,n_left=ld$n_changed,n_right=ld$n_same,
      loci_left=ld$loci_changed,loci_right=ld$loci_same))
  }
  effects <- merge(effects, binary, by=c("method","annotation"), all.x=TRUE, sort=FALSE)
  effects$binary <- as.logical(effects$binary)
  effects$unit <- ifelse(effects$binary, "percentage points", "annotation units")
  for (v in c("estimate", "low", "high"))
    effects[[paste0("display_",v)]] <- effects[[v]] * ifelse(effects$binary, 100, 1)
  effects$interval <- with(effects, ifelse(!is.finite(estimate), "unavailable",
    ifelse(!is.finite(low) | !is.finite(high), "estimate only",
      ifelse(low > 0, "above zero", ifelse(high < 0, "below zero", "includes zero")))))
  effects$scope <- scope
  er_unique(effects, c(base, "question"), "report estimates")
  er_csv(effects[effects$tissue != "All tissues", ], file.path(out, "tissue_effects.csv"))
  list(scope=scope, methods=methods, effect=effects, groups=g, leads=leads, pip=pip, mpra=mpra,
       paired=nrow(ld)>0, settings=settings)
}
