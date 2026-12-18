#!/usr/bin/env Rscript
# Plot the starter-panel lead comparisons after followup_leads.R.
fl_plot <- function(folder = "output/slider_followup_leads") {
  all <- read.csv(file.path(folder, "saved_lead_contrasts.csv"), stringsAsFactors = FALSE)
  tracks <- c(dnase_cluster_pooled = "Pooled DNase clusters",
              phastcons_100way_element = "Conserved elements",
              segmental_duplication = "Segmental duplications")
  labels <- c(slider_comparable = "All comparable CSs", slider_changed = "Changed leads only",
              additional = "All additional CSs", new = "New in a zero-CS region",
              extra_disjoint = "Disjoint extras", within_extra_disjoint = "Disjoint extras, same region")
  colors <- c(npmle = "#006A77", unimodal = "#C0522D")
  textcol <- "#142E43"
  muted <- "#4B6575"
  for (scope in c("purity_gt_0.5", "all_reported")) {
    d <- all[all$scope == scope & all$left %in% names(labels) & all$annotation %in% names(tracks), ]
    if (nrow(d) != 2L * length(labels) * length(tracks)) next
    png(file.path(folder, paste0(scope, ".png")), width = 2070, height = 1170, res = 150, bg = "white")
    par(mar = rep(0,4), xaxs = "i", yaxs = "i", family = "sans", fg = textcol)
    plot.new()
    plot.window(c(0,138), c(0,78))
    txt <- function(x, y, label, size = 1, color = textcol, bold = FALSE, adj = 0)
      text(rep_len(x, length(y)), y, label, cex = size, col = color, font = if (bold) 2 else 1, adj = c(adj, .5))
    txt(3,73.2,"Where do the lead SNPs fall?", 1.76, bold = TRUE)
    rule <- if (scope == "all_reported") "All reported credible sets" else "Minimum absolute correlation above 0.5 in both models"
    txt(3,68.8,paste(rule, "  /  Differences in annotation overlap, percentage points"), 1.07, muted)
    points(c(104,119),c(73,73), pch = c(16,17), col = colors, cex = 1.32)
    txt(105.5,73,"NPMLE",1,colors[1],TRUE)
    txt(120.5,73,"Unimodal",1,colors[2],TRUE)
    segments(3,65,135,65,col = "#C9D5DA")
    txt(3,60.8,"Comparison",1.1,bold = TRUE)
    y <- c(51,45,34,28,22,16)
    rect(2.6,41.9,135.5,54, col = "#EFF5F6", border = NA)
    rect(2.6,13,135.5,37.1, col = "#F5F6F8", border = NA)
    txt(3.5,56.2,"SLIDER MINUS ADDITIVE",.82,muted,TRUE)
    txt(3.5,39.4,"SLIDER EXTRAS MINUS SHARED",.82,muted,TRUE)
    txt(3.5,y,labels,1)
    for (j in seq_along(tracks)) {
      x0 <- 39 + 33*(j-1)
      a <- d[d$annotation == names(tracks)[j], ]
      ticks <- pretty(range(100*c(a$low,a$high,0), finite = TRUE), n = 4)
      scale <- function(p) x0 + 28*(p-min(ticks))/diff(range(ticks))
      txt(x0+14,60.8,tracks[j],1.1,bold = TRUE,adj = .5)
      for (v in ticks) {
        segments(scale(v),13,scale(v),55.2,col = if (v == 0) "#8498A8" else "#DCE4EA",lwd = if(v == 0) 1.6 else .8)
        txt(scale(v),10.5,as.character(v),.85,muted,adj = .5)
      }
      yy <- y[match(a$left,names(labels))] + ifelse(a$method == "npmle", .91, -.91)
      segments(scale(a$low*100),yy,scale(a$high*100),yy,col = colors[a$method],lwd = 2.1)
      points(scale(a$difference*100), yy, pch = ifelse(a$method == "npmle",16,17),col = colors[a$method],cex = 1.04)
    }
    txt(3,6.1,"Bars show 95% bootstrap intervals based on 1 Mb TSS blocks. Each panel has its own scale.",.94,muted)
    txt(3,3.1,"The last row compares means within gene and tissue. Saved leads can include ties. No posterior weighting or local background correction.",.94,muted)
    dev.off()
  }
}

if (sys.nframe() == 0L) fl_plot()
