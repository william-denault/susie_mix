# Offline fixture. Run from the extracted susie_mix project root.
Sys.setenv(FU_METHODS="both",FU_MPRA=0,FU_INPUT="input",FU_OUT="out",FU_BOOTSTRAP="40")
source("script/analysis/slider/expanded_enrichment/analysis.R")
fixture <- function() {
  orig <- getwd()
  tmp <- tempfile("slider_expanded_")
  dir.create(tmp)
  for (f in c(fu_scripts,file.path(fu_code,"followup.R"))) {
    dir.create(dirname(file.path(tmp,f)),recursive=TRUE,showWarnings=FALSE)
    stopifnot(file.copy(f,file.path(tmp,f)))
  }
  setwd(tmp)
  on.exit(setwd(orig))
  dir.create("input")
  h <- file.path(fu_home,"current")
  genes <- data.frame(gene=c("A","B","C"),index=1:3,chromosome=1:3,tss=200)
  m <- list(genes=genes,tissues=c("Blood","Muscle"),run_id="test")
  sem_save(m,file.path(h,"manifest.rds"))
  sem_save(list(complete=TRUE,n_genes=3,run_id="test"),file.path(h,"SCAN_COMPLETE.rds"))
  for(i in 1:3) {
    ids <- paste0("chr",i,"_",101:105,"_G_A_b38")
    model <- function(slider) {
      a <- matrix(if(slider) c(.1,.85,.02,.02,.01) else c(.85,.1,.02,.02,.01),nrow=1)
      colnames(a) <- paste0(ids,"_A")
      f <- list(alpha=a,pip=as.vector(a),lbf_variable=log(a*5)+30,lbf=30,
                pi=rep(.2,5),converged=FALSE,
                sets=if(i==3 && !slider) list(cs=NULL) else
                  list(cs=list(L1=1:2),cs_index=1L,purity=data.frame(min.abs.corr=if(i==2&&!slider) .5 else 1)))
      if(!slider) return(list(susie_add=f,n_ind=20L))
      f$delta_grid <- c(-1,0,1)
      f$delta_forced <- rep(FALSE,5)
      f$alpha_delta <- array(a %o% if(i==1) c(.98,.01,.01) else c(.01,.01,.98),c(1,5,3))
      list(fit_slide_prior=f,status="iteration_cap",snps=colnames(a),n=20L)
    }
    sem_save(list(Blood=model(FALSE),Muscle=model(FALSE)),file.path("results",paste0(genes$gene[i],".rds")))
    for(p in fu_methods) {
      cp <- list(complete=TRUE,gene=genes$gene[i],index=i,method=p,iteration=1L,
                 tissues=list(Blood=model(TRUE),Muscle=model(TRUE)))
      sem_save(cp,file.path(h,p,"iteration_001/results",sprintf("gene_%06d.rds",i)))
    }
  }
  writeLines(paste0("chr",1:3,"\t101\t102"),"input/hits.bed")
  writeLines(paste0("chr",1:3,"\t100\t101"),"input/sham.bed")
  writeLines(c("snp,value","chr1_101_G_A_b38,0","chr1_102_G_A_b38,1","chr3_102_G_A_b38,1"),"input/assay.csv")
  writeLines(c("annotation,tissue,path,format,missing,build",
    "segmental_duplication,*,hits.bed,bed,zero,GRCh38","encode_accessible,Muscle,hits.bed,bed,zero,GRCh38",
    "encode_mismatched,Muscle,sham.bed,bed,zero,GRCh38","siraj_emvar,*,assay.csv,variants,unknown,GRCh38"),
    "input/annotations.csv")
  expanded_main(c("prepare","1","1"))
  expanded_main(c("validate","1","1"))
  expanded_main(c("extract","1","1"))
  p <- readRDS("out/enrichment/plan.rds")
  stamp <- fu_stamp(fu_block_path(p,2,1))
  expanded_main(c("extract","1","1"))
  stopifnot(identical(stamp,fu_stamp(fu_block_path(p,2,1))))
  for(k in 1:2) expanded_main(c("summarize",k,1))
  fu_verify(p,"out/enrichment")
  expanded_review(p,strict=FALSE)
  folder <- file.path(p$dir,"review/primary_npmle_vs_susie1.0")
  sets <- fread(file.path(folder,"slider_sets.csv"))
  leads <- fread(file.path(folder,"changed_leads.csv"))
  multi <- fread(file.path(folder,"recurrent_snps.csv"))
  contrasts <- fread(file.path(folder,"recurrent_contrasts.csv"))
  stopifnot(contrasts[annotation=="siraj_emvar"&cutoff==.05&comparison=="negative_vs_other",n]==2)
  source(file.path(orig,"script/plot/enrichment/slider_expanded.R"))
  expanded_figures(folder)
  stopifnot(file.size(file.path(folder,"enrichment_report.pdf"))>1000)
  strata <- fread(file.path(folder,"strata.csv"))
  stopifnot(sets[paper_class=="new",.N]==2,sets[paper_class=="shared",.N]==2,
            sets[paper_class=="additional",.N]==2,sets[direction=="negative",.N]==2,
            nrow(leads[annotation=="siraj_emvar"])==2,all(leads[annotation=="siraj_emvar",delta_lead]==1),
            all(leads[annotation=="siraj_emvar",is.na(delta_A)]),
            all(abs(leads$observed_change_fraction-1)<1e-8),
            multi[annotation=="siraj_emvar"&cutoff==.05&group=="negative",measured]==2,
            nrow(strata[annotation=="siraj_emvar"&call=="negative"&metric=="component"])>0)
  message("PASS extraction, assay masks, signed recurrence, rematching and restart")
}
fixture()
