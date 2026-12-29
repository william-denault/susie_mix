#!/usr/bin/env Rscript
# Synthetic checks. Optional argument is the original three-trait follow-up directory.
source("script/analysis/slider/coloc_report/report.R")
cfg <- list(p12=1e-5,h4_threshold=.8)
stopifnot(abs(cr_rescale(.8,.5)-2/3)<1e-12,cr_rescale(1,.1)==1,
          is.na(cr_rescale(NA_real_,.1)),is.na(cr_se(0,1)),cr_se(c(0,1),c(1,1))==.5)
# A low-purity additive overlap changes the paper class.
p <- data.table(gene=letters[1:5],tissue="Blood",panel="test",scope=cr_hp,
                model="slider",trait="A",method="npmle",cs="L1",component=1L,n_snps=1L,purity=1,
                class=c("new","new","non_overlapping","non_overlapping","unpaired"),
                n_additive=c(0L,0L,1L,2L,0L),additional=c(TRUE,TRUE,TRUE,FALSE,FALSE),
                H4=c(.95,.7,.99,.8,.9),locus="chr1_1",signal="2",lead_in_common=TRUE,
                n_common=180L,status="ok")
old <- p[,..cr_cs]
old[,degree:=c(0L,1L,0L,0L,NA_integer_)]
p <- cr_classify(p,old,NULL)
stopifnot(identical(p$paper_class,c("new","additional","additional","other_unmatched","unpaired")),
          identical(which(p$low_purity_overlap),2L))
s <- cr_components(p,.8)
stopifnot(s$components[paper_class=="all",assessed]==4L,
          s$components[paper_class=="all",supported]==3L,
          nrow(s$supported)==3L,sum(s$coverage$attempted)==5L)
# Force absent, filtered and tied cases. The denominator for switching includes
# only jointly supported pairs with two unique top SNPs.
d <- data.table(panel="test",trait=c("A","A","A","B","B"),scope=cr_hp,method="npmle",
                locus=c("chr1_1","chr1_2","chr1_2","chr1_1","chr1_1"),
                lead_group=c("changed","same","same","tied","changed"),
                additive_H4=c(.85,.7,.9,NA,.99),slider_H4=c(.81,.9,.7,.81,.99),
                status=c(rep("ok",3),"filtered_component","ok"),
                switched=c(TRUE,FALSE,FALSE,NA,NA))
blocks <- cr_blocks(d,cfg)
plan <- data.table(panel="test",scope=cr_hp,trait=c("A","B","C"),method="npmle")
r <- cr_pool(blocks,plan,cfg)[lead_group=="all"]
x <- r[trait=="__panel__" & fitted_prior==TRUE]
stopifnot(x$attempted==5,x$assessed==4,x$assessed_blocks==2,x$both==2,
          x$gain==1,x$loss==1,x$unique_tops==1,x$switches==1,
          r[trait=="C"&fitted_prior==TRUE,attempted]==0,
          is.na(r[trait=="C"&fitted_prior==TRUE,switch_rate]),
          r[trait=="__panel__"&p12==1e-6,switches]==0,
          all(cr_pool(NULL,plan,cfg)$attempted==0),!nrow(cr_primary(NULL,cfg)))
# Optional RCC metadata uses exact CS identity and leaves additive rows untouched.
work <- tempfile("report_fixture_")
dir.create(file.path(work,"npmle"),recursive=TRUE)
f <- file.path(work,"npmle","delta_summary.rds")
u <- copy(old)
u[,':='(n_snps=1L,purity=1,cs_p_dominant_like=.91,cs_p_recessive_like=.05,
        cs_lfsr=.09,cs_delta_mean=.4)]
saveRDS(list(results=u,metadata=list(progress=list(complete=TRUE))),f)
md <- cr_delta(f)
stopifnot(all(cr_classify(copy(p),old,md)$delta_sign=="positive"))

args <- commandArgs(TRUE)
if(length(args)) {
  lst <- file.path(work,"pilot.tsv")
  cmp <- file.path(work,"report")
  fwrite(data.table(panel="registry",trait=c("ad","crohn","platelet_count","absent"),
                    path=args[1]),lst,sep="\t")
  cr_main(c(lst,cmp))
  get_table <- function(t) fread(file.path(cmp,paste0(t,".csv")),na.strings="NA")
  m <- get_table("matched")[scope==cr_hp & method=="npmle" & trait=="__panel__"&lead_group=="all"]
  m <- m[order(-p12)]
  q <- get_table("components")[scope==cr_hp & method=="npmle" & paper_class=="all"]
  e <- get_table("primary_switches")
  stopifnot(all(m$assessed==3831),all(m$attempted==23041),
            all(m$unique_tops==c(95,78,33)),all(m$switches==c(3,2,0)),
            all(m$unique_top_blocks==c(39,33,22)),
            q[model=="additive",sum(assessed)]==4022,q[model=="slider",sum(assessed)]==4344,
            q[model=="additive",sum(supported)]==106,q[model=="slider",sum(supported)]==115,
            nrow(e)==3,setequal(e$gene,c("DDO","TMEM184A","TADA2A")),
            all(abs(e$slider_candidate_gain-e$slider_top_pp+e$slider_top_pp_under_additive)<1e-8),
            all(e$slider_margin>0), all(e$additive_margin>0),
            file.exists(file.path(cmp,"COMPLETE.txt")),file.info(file.path(cmp,"coloc_report.pdf"))$size>1000,
            inherits(try(cr_main(c(lst,cmp)),silent=TRUE),"try-error"))
}
message("PASS expanded colocalization report tests")
