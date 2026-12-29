#!/usr/bin/env Rscript
# From the susie_mix project root: Rscript --vanilla script/figure_manuscript/01_priors.R
# Base R only. Regenerate after changing the tissue order, labels or colours below.
# For a composite figure: source this script, then call plot_prior_panel().
# The main panel has no title or panel letter. Its top margin is left free.

prior_root <- "slider_fit_npmle_unimod/summaries"
prior_out <- "output/figure_manuscript/priors"
prior_grid <- seq(-1, 1, by = 1/8)
prior_cols <- sprintf("w_%02d", seq_along(prior_grid))
prior_examples <- c("Vagina", "Uterus", "Ovary", "Prostate", "Testis",
                    "Kidney", "Salivary Gland", "Adrenal Gland", "Brain", "Blood")
prior_palette <- c("#F3F6F8", "#B2DEDB", "#53B3AD", "#13797D", "#164466", "#102645")
prior_ink <- "#132C3D"
prior_grey <- "#4A6370"
prior_rule <- "#DBE5E9"
prior_symbols <- c(npmle = "#046B75", unimodal = "#B44617")
prior_cut <- 0.30  # strict tails, first nonzero grid point beyond it is 0.375

# Source and validation -------------------------------------------------------
# These are the saved bootstrap-mean mixing weights used in the fixed-prior
# fits. Check their checksums against the scan, without smoothing or refitting.
read_prior_data <- function(root = prior_root) {
  extract <- function(method) {
    folder <- file.path(root, method, "vs_susie1.0")
    path <- file.path(folder, "plot/additive_1_cs_vs_slider_2_cs/regression_priors.csv")
    w <- read.csv(path, stringsAsFactors = FALSE)
    checksum <- unname(tools::md5sum(path))
    check <- read.csv(file.path(folder, "plot/slider_cs_lfsr_lt_0.05/selected_cs.csv"))
    stopifnot(nrow(check) > 0L, all(c("method","prior_md5") %in% names(check)),
              all(check$method == method), all(check$prior_md5 == checksum),
              setequal(names(w), c("tissue", prior_cols)), !anyDuplicated(w$tissue))
    p <- as.matrix(w[prior_cols])
    stopifnot(all(is.finite(p)), all(p >= 0), max(abs(rowSums(p) - 1)) < 1e-8)

    # n_slider counts distinct genotyped donors after within-tissue phenotype
    # QC. Include every fitted Slider pair, even without a SuSiE comparator.
    f <- file.path(folder, "agreement_counts_by_gene_tissue.csv")
    header <- names(read.csv(f, nrows = 0))
    fields <- c(gene = "character", tissue = "character",
                slider_status = "character", n_slider = "integer")
    stopifnot(all(names(fields) %in% header))
    types <- rep("NULL", length(header))
    types[match(names(fields), header)] <- fields
    a <- read.csv(f, colClasses = types, stringsAsFactors = FALSE)
    a <- a[a$slider_status %in% "ok", ]
    stopifnot(!anyDuplicated(paste(a$gene, a$tissue, sep = "\r")),
              setequal(w$tissue, a$tissue), all(a$n_slider > 0))
    sizes <- split(a$n_slider, a$tissue)[w$tissue]
    # Stop rather than silently substituting a median if donor counts vary.
    stopifnot(all(vapply(sizes, function(x) length(unique(x)) == 1L, logical(1))))
    data.frame(method = method, tissue = w$tissue, donors = unname(vapply(sizes, min, integer(1))),
               fitted_genes = unname(lengths(sizes)), w[prior_cols], prior_md5 = checksum,
               row.names = NULL)
  }
  npmle <- extract("npmle")
  unimodal <- extract("unimodal")
  unimodal <- unimodal[match(npmle$tissue, unimodal$tissue), ]
  stopifnot(identical(npmle$tissue, unimodal$tissue), all(npmle$donors == unimodal$donors),
            all(npmle$fitted_genes == unimodal$fitted_genes))
  rbind(npmle, unimodal)
}

prior_table <- function(x, cutoff = prior_cut) {
  stopifnot(length(cutoff)==1, is.finite(cutoff), cutoff >= 0, cutoff < 1)
  p <- as.matrix(x[prior_cols])
  mass <- function(which_grid) rowSums(p[, which_grid, drop = FALSE])
  mu <- as.vector(p %*% prior_grid)
  data.frame(x[c("method","tissue","donors","fitted_genes")],
             mean_delta = mu, sd_delta = sqrt(as.vector(p %*% prior_grid^2) - mu^2),
             at_zero = mass(prior_grid == 0), within_quarter = mass(abs(prior_grid) <= .25),
             cutoff = cutoff, negative_tail = mass(prior_grid < -cutoff),
             positive_tail = mass(prior_grid > cutoff), both_tails = mass(abs(prior_grid) > cutoff),
             at_minus_one = mass(prior_grid == -1), at_plus_one = mass(prior_grid == 1))
}

prior_input <- function(out = prior_out) {
  f <- file.path(out, "prior_weights.csv")
  if (file.exists(f)) read.csv(f) else read_prior_data()
}

# Drawing helpers -------------------------------------------------------------
# Coordinates are points measured from the top left of the current plot area.
# Percent labels give the actual weights. The square-root colour scale keeps
# rare grid values visible. Zero mass is white.
prior_col <- function(p) {
  stopifnot(min(p) >= 0, max(p) <= .60)
  pal <- colorRampPalette(prior_palette, space = "Lab")(601)
  ifelse(p == 0, "#FFFFFF", pal[1L + round(600 * sqrt(p / .60))])
}

prior_canvas <- function() {
  plot.new()
  size <- 72 * par("pin")
  plot.window(c(0, size[1]), c(size[2], 0), xaxs = "i", yaxs = "i")
  size
}

prior_text <- function(x, y, label, pt = 7, adj = 0, bold = FALSE, col = prior_ink) {
  text(x, y, label, adj = c(adj, .5), cex = pt / (par("ps") * par("cex")),
       font = if (bold) 2 else 1, col = col, xpd = NA)
}

prior_key <- function(left, right, y) {
  stops <- seq(0, 1, length.out = 121)
  xx <- left + (right - left) * stops
  rect(head(xx,-1), y-3, tail(xx,-1)+.05, y+3,
       col = prior_col(.60 * tail(stops,-1)^2), border = NA)
  ticks <- c(0, 1, 5, 15, 30, 60)
  x <- left + (right - left) * sqrt(ticks / 60)
  segments(x, y+3, x, y+5, col = prior_grey, lwd = .55)
  prior_text(x, y+10, ticks, 6.5, .5, col = prior_grey)
}

prior_row_labels <- function(rows, centres, right, top) {
  prior_text(2, top, "Tissue", bold = TRUE)
  prior_text(right, top, expression(italic(n)), adj = 1)
  prior_text(2, centres, rows$tissue)
  prior_text(right, centres, rows$donors, adj = 1, col = prior_grey)
}

prior_heat <- function(rows, left, right, top, bottom) {
  # Each column is an actual grid point, not an interpolated density.
  dx <- (right - left) / length(prior_grid)
  dy <- (bottom - top) / nrow(rows)
  xx <- left + dx * (seq_along(prior_grid) - .5)
  for (i in seq_len(nrow(rows))) {
    y <- top + (i-1) * dy
    rect(xx - dx/2 + .2, y + .3, xx + dx/2 - .2, y + dy - .3,
         col = prior_col(as.numeric(rows[i, prior_cols])), border = NA)
  }
  segments(left, bottom, right, bottom, col = prior_grey, lwd = .65)
  ticks <- seq(1,17,4)
  segments(xx[ticks], bottom, xx[ticks], bottom+2.5, col = prior_grey, lwd = .65)
  prior_text(xx[ticks], bottom+8, c("-1", "-0.5", "0", "0.5", "1"), adj = .5)
  prior_text(mean(xx), bottom+19, expression("Slider parameter"~delta), 8, .5)
}

# Main-text panel, 3.4 by 2.8 inches at 9-point device size.
plot_prior_panel <- function(data = prior_input(), tissues = prior_examples,
                             method = "npmle", top_margin = 1.65) {
  op <- par(mar = c(0, 0, top_margin, 0), family = "sans")
  on.exit(par(op))
  size <- prior_canvas()
  w <- size[1]
  top <- 23
  bottom <- size[2] - 25
  sub <- data[data$method == method, ]
  stopifnot(all(tissues %in% sub$tissue))
  rows <- sub[match(tissues, sub$tissue), ]
  centres <- top + (seq_len(nrow(rows)) - .5) * (bottom - top) / nrow(rows)
  prior_row_labels(rows, centres, 70, 10)
  prior_text(77, 10, "Prior mass (%)", 7, bold = TRUE)
  prior_key(137, w-6, 5)
  prior_heat(rows, 77, w-2, top, bottom)
}

# Supplement. Prior weights, sample sizes and descriptive tail probabilities.
prior_scatter <- function(s, field, left, right, top, bottom, ticks, labels, letter) {
  # Coordinates for labels are specified in donor and percentage units.
  px <- function(n) left + (right-left) * n/550
  py <- function(y) bottom - (bottom-top) * y/max(ticks)
  cut <- unique(s$cutoff)
  heading <- if (field == "negative_tail") bquote("Prior mass at"~delta < -.(cut)~"(%)") else
    bquote("Prior mass at"~delta > .(cut)~"(%)")
  prior_text(left-22, top-18, letter, 10, bold = TRUE)
  prior_text(left, top-18, heading, 8.5)
  segments(left, py(ticks), right, py(ticks), col = prior_rule, lwd = .8)
  prior_text(left-6, py(ticks), ticks, adj = 1, col = prior_grey)
  segments(left, bottom, right, bottom, col = prior_grey, lwd = .7)
  n <- seq(0,500,100)
  segments(px(n), bottom, px(n), bottom+2.5, col = prior_grey, lwd = .65)
  prior_text(px(n), bottom+9, n, adj = .5, col = prior_grey)
  prior_text(mean(c(left,right)), bottom+21, "Donors per tissue", 8, .5)
  a <- s[s$method=="npmle", ]
  b <- s[s$method=="unimodal", ]
  b <- b[match(a$tissue,b$tissue), ]
  x <- px(a$donors)
  y <- py(100*a[[field]])
  y2 <- py(100*b[[field]])
  segments(x, y, x, y2, col = "#9FB1BD", lwd = 1)
  for (i in seq_len(nrow(labels))) {
    j <- match(labels$tissue[i],a$tissue)
    xx <- px(labels$x[i])
    yy <- py(labels$y[i])
    end <- if (xx < x[j]) -1 else 1
    segments(x[j], y[j], xx-2*end, yy, lwd=.65, col="#778B97")
    prior_text(xx, yy, labels$tissue[i], 7, adj=as.integer(end<0))
  }
  points(x, y, pch = 21, col = "white", bg = prior_symbols["npmle"], cex = .85, lwd = .55)
  points(x, y2, pch = 24, col = prior_symbols["unimodal"], bg = NA, cex = .78, lwd = .95)
}

# Keep tissue order fixed across the two estimates. A small vertical offset
# makes near-identical estimates legible without changing their horizontal values.
rank_prior_tails <- function(s) {
  a <- s[s$method=="npmle",]
  a <- a[order(-a$both_tails, a$tissue),]
  b <- s[s$method=="unimodal",]
  b <- b[match(a$tissue,b$tissue),]
  stopifnot(identical(a$tissue,b$tissue), !anyDuplicated(a$tissue),
            max(abs(s$both_tails-s$negative_tail-s$positive_tail)) < 1e-10)
  data.frame(rank=seq_len(nrow(a)), tissue=a$tissue, donors=a$donors,
             cutoff=a$cutoff, npmle_pct=100*a$both_tails, unimodal_pct=100*b$both_tails)
}

prior_ranking <- function(s, left, right, top, bottom) {
  z <- rank_prior_tails(s)
  ticks <- seq(0, 10*ceiling(max(z$npmle_pct,z$unimodal_pct)/10), 10)
  px <- function(v) left+(right-left)*v/max(ticks)
  y <- seq(top+4,bottom-5,length.out=nrow(z))
  prior_text(left-91,top-18,"d",10,bold=TRUE)
  prior_text(left-73,top-18,bquote("Prior mass at"~abs(delta) > .(z$cutoff[1])~"(%)"),8.5)
  segments(px(ticks),top,px(ticks),bottom,col=prior_rule,lwd=.8)
  # The guide is at 5% of the estimated prior, in the same units as px().
  segments(px(5),top,px(5),bottom,col=prior_grey,lty="33",lwd=.95)
  prior_text(left-90,y,z$tissue,7.2)
  prior_text(left-7,y,sprintf("n = %d",z$donors),7.1,adj=1,col=prior_grey)
  segments(px(z$npmle_pct),y-1,px(z$unimodal_pct),y+1,col="#9FB1BD",lwd=1.15)
  points(px(z$npmle_pct),y-1,pch=21,col="white",bg=prior_symbols["npmle"],cex=.88,lwd=.55)
  points(px(z$unimodal_pct),y+1,pch=24,col=prior_symbols["unimodal"],bg=NA,cex=.76,lwd=.95)
  segments(left,bottom,right,bottom,col=prior_grey,lwd=.7)
  labels <- sort(unique(c(ticks,5)))
  prior_text(px(labels),bottom+9,labels,7,.5,col=prior_grey)
  prior_text(mean(c(left,right)),bottom+21,"Prior mass (%)",8,.5)
}

plot_prior_supplement <- function(data = prior_input()) {
  op <- par(mar = rep(0,4), family = "sans", cex = 1)
  on.exit(par(op))
  size <- prior_canvas()
  w <- size[1]
  h <- size[2]
  top <- 45
  bottom <- h-337
  first <- data[data$method=="npmle", ]
  first <- first[order(first$donors), ]
  second <- data[data$method=="unimodal", ]
  second <- second[match(first$tissue,second$tissue), ]
  centres <- top + (seq_len(nrow(first))-.5) * (bottom-top) / nrow(first)
  prior_text(2, 8, "a", 10, bold = TRUE)
  prior_text(16, 9, "Tissue-specific prior distributions", 9, bold = TRUE)
  prior_text(w-217, 7, "Prior mass (%)", 7, bold = TRUE)
  prior_key(w-155, w-7, 5)
  prior_row_labels(first, centres, 72, 36)
  mid <- (w+80)/2
  prior_text((80+mid-8)/2, 36, "NPMLE", 8, .5, TRUE)
  prior_text((mid+8+w-2)/2, 36, "Unimodal", 8, .5, TRUE)
  prior_heat(first, 80, mid-8, top, bottom)
  prior_heat(second, mid+8, w-2, top, bottom)
  # Label representative tissues directly. Change label positions here.
  s <- prior_table(data)
  neg <- data.frame(tissue = c("Vagina","Uterus","Ovary","Adrenal Gland","Blood"),
                    x = c(134,173,62,210,478), y = c(26,20,11,15,9.2))
  pos <- data.frame(tissue = c("Blood","Vagina","Kidney","Liver"),
                    x = c(393,148,124,225), y = c(26,23,17.8,13.7))
  ticks <- seq(0,30,5)
  prior_scatter(s,"negative_tail",24,w/2-23,h-277,h-192,ticks,neg,"b")
  prior_scatter(s,"positive_tail",24,w/2-23,h-136,h-43,ticks,pos,"c")
  prior_ranking(s,w/2+96,w-7,h-277,h-43)
  points(w/2-53,h-7,pch=21,bg=prior_symbols["npmle"],col="white",cex=.85)
  prior_text(w/2-46,h-7,"NPMLE",7.5)
  points(w/2+1,h-7,pch=24,bg="white",col=prior_symbols["unimodal"],cex=.8)
  prior_text(w/2+8,h-7,"Unimodal",7.5)
}

# Files for editing and verification -----------------------------------------
save_prior_figures <- function(root = prior_root, out = prior_out) {
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  x <- read_prior_data(root)
  s <- prior_table(x)
  write.csv(x, file.path(out,"prior_weights.csv"), row.names=FALSE)
  write.csv(s, file.path(out,"prior_summary.csv"), row.names=FALSE)
  write.csv(rank_prior_tails(s),file.path(out,"prior_ranked.csv"),row.names=FALSE)
  render <- function(name, width, height, plotter) {
    for (ext in c("pdf","png")) {
      f <- file.path(out, paste0(name,".",ext))
      if (ext=="pdf") {
        cairo_pdf(f,width=width,height=height,pointsize=9)
      } else {
        png(f,width=width,height=height,units="in",res=220,pointsize=9,
            type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
      }
      tryCatch(plotter(x),finally=dev.off())
    }
  }
  render("prior_main",3.4,2.8,plot_prior_panel)
  render("prior_supplement",7.15,9.25,plot_prior_supplement)
  message("Prior figures and tables written to ",normalizePath(out))
  invisible(x)
}

if (sys.nframe()==0L) save_prior_figures()
