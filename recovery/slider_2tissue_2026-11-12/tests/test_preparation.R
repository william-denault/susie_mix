.libPaths(c("tmp/slider_prior_impl/library",.libPaths()))
project<-normalizePath(Sys.getenv("TWO_TEST_PROJECT","tmp/two_tissue_validation"),winslash="/")
source(file.path(project,"code/engine.R"));two_source(project)
dd<-file.path(project,"synthetic_gtex");dir.create(dd,showWarnings=FALSE)
set.seed(912);n<-350;ids<-sprintf("GTEX-%05d",seq_len(n));samples<-paste0(ids,"-A")
cov1<-data.frame(SUBJID=ids,SEX=rep(1:2,length.out=n),AGE="40-49")
cov2<-data.frame(SAMPID=samples,SMTS=rep(c("Kidney","Blood","Muscle"),c(70,150,130)),
 SMTSD=rep(c("Kidney - Cortex","Whole Blood","Muscle - Skeletal"),c(70,150,130)),SMGEBTCHT="b1",SMAFRZE="RNASEQ")
write.table(cov1,file.path(dd,"GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(cov2,file.path(dd,"GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz"),sep="\t",row.names=FALSE,quote=FALSE)
expr<-matrix(rpois(n*10,80),10,n);colnames(expr)<-samples
gct<-data.frame(Name=paste0("ENSG",1:10,".1"),Description=c("T","F","T",paste0("G",4:10)),expr,check.names=FALSE)
ef<-file.path(dd,"GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz")
writeLines(c("#1.2",paste(10,n,sep="\t")),ef)
write.table(gct,ef,sep="\t",row.names=FALSE,quote=FALSE,append=TRUE,col.names=TRUE)
gf<-file.path(dd,"GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv")
write.table(data.frame(ids,ids,0,0,1,-9),paste0(gf,".fam"),row.names=FALSE,col.names=FALSE,quote=FALSE)
gtf<-file.path(dd,"Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz")
writeLines(c("# fixture",'1\thavana\tgene\t1000\t1100\t.\t+\t.\tgene_id "ENSG1"; gene_type "protein_coding"; gene_name "T";',
'1\thavana\tgene\t2000\t2100\t.\t+\t.\tgene_id "ENSG2"; gene_type "protein_coding"; gene_name "F";'),gtf)
source(file.path(project,"code/script/scan_tissue_attempt/slide_prior_em_utils.R"))
weights<-exp(-2*seq(-1,1,.125)^2);weights<-weights/sum(weights)
pr<-data.frame(tissue=c("Kidney","Blood","Muscle"),matrix(rep(weights,each=3),3,17,dimnames=list(NULL,spe_columns())))
pkgs<-c("susieR","susieRSlidePrior","data.table","matrixStats")
m<-list(genes=c("T","F"),map=data.frame(gene="F",expression_id="ENSG2.1",expression_symbol="F",stable_id="ENSG2"),settings=spe_settings(),
 packages=setNames(vapply(pkgs,function(p)as.character(packageVersion(p)),character(1)),pkgs),
 initial_priors=pr,thyroid=weights,tissues=c("Kidney","Blood","Muscle"),datadir=dd,source_stage=196,
 cohorts=list(T=list(Kidney=list(),Blood=list(),Muscle=list()),F=list(Kidney=list(),Blood=list(),Muscle=list())))
m$settings$L<-2L;m$settings$tol<-1e-7
two_save(m,file.path(project,"seed/model.rds"));two_expression(project)
identities<-read.csv(file.path(project,"seed/expression_identity.csv"),colClasses="character")
stopifnot(identities$symbol_matches[identities$gene=="T"]=="2",
 identities$expression_id[identities$gene=="T"]=="ENSG1.1",
 identities$selection[identities$gene=="F"]=="frozen_ensembl_id")
X<-matrix(rbinom(n*8,2,.35),n,8);X[,7]<-0;X[,8]<-0;X[1:4,8]<-1
colnames(X)<-paste0("chr1_",seq_len(8)*100,"_A_C_b38_A")
fake_system<-function(command) {
  prefix<-sub(".* --out ","",command)
  raw<-data.frame(FID=ids,IID=ids,PAT=0,MAT=0,SEX=1,PHENOTYPE=-9,X,check.names=FALSE)
  write.table(raw,paste0(prefix,".raw"),sep="\t",row.names=FALSE,quote=FALSE);0L
}
test_dir<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))))
reference<-readLines(file.path(test_dir,"fixtures/original_workhorse.R"))
modified<-readLines(file.path(project,"code/prepare_gene.R"))
# The comparison implementation retains the entire original expression import.
start<-grep('    prior <- spe_prior',reference,fixed=TRUE)
end<-grep('  fits <- list()',reference,fixed=TRUE)
newstart<-grep('    # Preparation only',modified,fixed=TRUE)
newend<-grep('  fits <- list()',modified,fixed=TRUE)
reference<-c(reference[seq_len(start-1)],modified[newstart:(newend-1)],reference[end:length(reference)])
oldenv<-new.env(parent=globalenv());eval(parse(text=reference),oldenv);oldenv$system<-fake_system
newenv<-new.env(parent=globalenv());sys.source(file.path(project,"code/prepare_gene.R"),newenv);newenv$system<-fake_system
baseargs<-list(target_gene="T",tissue_priors=pr,project_dir=file.path(project,"code"),datadir=dd,
 temp_dir=file.path(project,"cache/plink_test"))
old<-do.call(oldenv$run_slide_prior_gene,baseargs)
new<-do.call(newenv$run_slide_prior_gene,c(baseargs,list(expression_cache=file.path(project,"cache/expression/T.rds"))))
stopifnot(identical(old,new),setequal(names(new),c("Kidney","Blood","Muscle")),new$Kidney$n_ind==70,new$Muscle$n_ind==130,new$Blood$n_ind==150)
d<-file.path(project,"cache/prepared");two_save(list(kind="prepare",genes=c("T","F")),file.path(d,"input.rds"))
for(g in c("T","F")) {
  out<-new
  for(t in names(out)) {
    Z<-out[[t]]$X;delta<-if(g=="T")1.25 else -1.25
    out[[t]]$y<-1.4*(Z[,1]+delta*(Z[,1]==1))+rnorm(nrow(Z),sd=.55)
  }
  two_save(out,file.path(d,"results",paste0(g,".rds")))
  two_save(list(gene=g),file.path(d,"summaries",paste0(g,".rds")))
}
cat("PASS: cached data preparation exactly matches the original workhorse, including sample ordering, normalization, SNP QC and coding.\n")
