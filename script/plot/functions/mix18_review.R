# Small self-contained HTML components for local GTEx reports.
esc <- function(x) {
  x <- gsub("&","&amp;",as.character(x),fixed=TRUE)
  x <- gsub("<","&lt;",x,fixed=TRUE)
  gsub(">","&gt;",x,fixed=TRUE)
}
nfmt <- function(x) formatC(x,digits=0,format="f",big.mark=",")
pct <- function(x) sprintf("%.1f%%",100*x)
join <- function(x) paste(x,collapse="")
# Encode only grouped counts. The order matches drawDelta in the HTML template.
delta_cells <- function(d) {
  stopifnot(!anyNA(d),all(d$method %in% c("npmle","unimodal")),
            all(d$paper_class %in% c("shared","additional","new","other_unmatched")),
            all(d$fixed_n<=d$zeros & d$below10+d$zeros<=d$n))
  with(d,paste(sprintf('["%s","%s",%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d]',
       method,paper_class,precursor,paired,low_mix,four,dup,bin,n,zeros,fixed_n,
       below01,below05,below10),collapse=",\n"))
}
tbl <- function(x,headers=names(x),attrs="") {
  stopifnot(ncol(x)==length(headers),nrow(x)>0)
  lines <- vapply(seq_len(nrow(x)),function(i) {
    v <- vapply(x,function(col) as.character(col[i]),"")
    v[is.na(v)] <- "—"
    paste0("<tr>",join(paste0("<td>",esc(v),"</td>")),"</tr>")
  },"")
  paste0('<div class="scroll"><table ',attrs,'><thead><tr>',
         join(paste0("<th>",esc(headers),"</th>")),"</tr></thead><tbody>",join(lines),
         "</tbody></table></div>")
}
bar_rows <- function(keys,values,labels,colours,ceiling=1) {
  stopifnot(all(values>=0 & values<=ceiling))
  join(sprintf('<div class="bar"><strong>%s</strong><div class="track"><i style="width:%.3f%%;background:%s"></i></div><span>%s</span></div>',
               esc(keys),100*values/ceiling,colours,esc(labels)))
}
# Forest rows share an axis across priors, masks and subsets for a given track.
forest <- function(d,labels,lim) {
  pos <- function(x) 100*(x-lim[1])/diff(lim)
  stopifnot(all(d$lower>=lim[1]),all(d$upper<=lim[2]),nrow(d)==length(labels))
  p <- function(x) sprintf("%+.2f",x)
  paste0('<div class="scroll"><div class="forest">',
    '<div class="ci small"><strong>Group</strong><span>Sets</span><div class="axis"><span>',lim[1],
    '</span><span>',lim[2],'</span></div><span>Excess, pp (95% CI)</span></div>',
    join(sprintf(paste0('<div class="ci"><strong>%s</strong><span>%s</span>',
      '<div class="scale"><b style="left:%.3f%%"></b>',
      '<i style="left:%.3f%%;width:%.3f%%"></i><em style="left:%.3f%%"></em></div>',
      '<span>%s (%s, %s)</span></div>'),esc(labels),nfmt(d$sets),pos(0),
      pos(d$lower),pos(d$upper)-pos(d$lower),pos(d$estimate),p(d$estimate),p(d$lower),p(d$upper))),
      '</div></div>')
}
