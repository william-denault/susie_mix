# Regression checks for optional gene-ID fallback. No real data or packages needed.
source("script/analysis_slider_em/frozen_refit_001/pipeline.R")
source_map<-data.frame(gene=c("Exact","Renamed","Ambiguous","Conflict","Absent","NoID",
  "ParX","ParY","SuffixA","SuffixB","Shared1","Shared2"),
  expression_id=c("ID1.2","ID2.2","ID3.2","ID4.2","ID9.1",NA,
    "ENSGX.5","ENSGX.5_PAR_Y","CUSTOM.a","CUSTOM.b","SHARED.1","SHARED.2"))
l1<-data.frame(gene=c("Exact","ExactAlias","Old","Old","A","B","C","C","X","Y","SA","SB","Shared"),
  expression_id=c("ID1.1","ID1.3","ID2.1","ID2.3","ID3.1","ID3.2","ID4.1","ID5.1",
    "ENSGX.3","ENSGX.3_PAR_Y","CUSTOM.a","CUSTOM.b","SHARED.3"))
z<-fr_identity_map(source_map,l1)
expected<-c("ambiguous_expression_id","expression_id","ambiguous_expression_id","ambiguous_expression_id",
  "unmapped_expression_id","missing_expression_id",rep("expression_id",4),rep("ambiguous_expression_id",2))
stopifnot(identical(z$fallback_status,expected),z$fallback_gene[2]=="Old",
  identical(z$fallback_gene[7:10],c("X","Y","SA","SB")),all(is.na(z$fallback_gene[expected!="expression_id"])))
index<-new.env(parent=emptyenv());index[[fr_key("Exact","T")]]<-1L;index[[fr_key("Old","T")]]<-2L
pv<-list(table=data.frame(gene=c("Exact","Old"),log_p=c(-10,NA),neg_log10_p=c(4,NA),p_n=c(100,100)),
  alias=setNames(z$fallback_gene,z$source_gene),alias_reason=setNames(z$fallback_status,z$source_gene),index=index)
stopifnot(fr_p_lookup("Exact","T",pv)$p_match=="exact_gene",
  fr_p_lookup("Renamed","T",pv)$p_match=="missing_valid_p",
  fr_p_lookup("Renamed","OtherTissue",pv)$p_match=="missing_gene_tissue")
for(g in c("Ambiguous","Conflict","Shared1","Shared2")) {
  a<-fr_p_lookup(g,"T",pv)
  stopifnot(a$p_match=="ambiguous_expression_id",is.na(a$neg_log10_p))
  masks<-fr_masks(a$neg_log10_p,list(include_unfiltered=TRUE,p_cutoffs=c(1e-2,1e-4,1e-6)))
  stopifnot(masks$all_genes,!any(unlist(masks[-1])))
}
stopifnot(fr_p_lookup("NoID","T",pv)$p_match=="missing_expression_id",
  fr_p_lookup("Absent","T",pv)$p_match=="unmapped_expression_id")
empty<-fr_identity_map(source_map,l1[FALSE,])
stopifnot(all(is.na(empty$fallback_gene)))
cat("PASS: exact-match precedence, harmless duplicates, ambiguous aliases, missing IDs, PAR_Y and suffix preservation, cohort inclusion.\n")
