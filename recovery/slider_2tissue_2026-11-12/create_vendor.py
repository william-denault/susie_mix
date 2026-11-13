"""Build isolated data-preparation and scheduler snapshots from tested runtime."""
from pathlib import Path
import shutil

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BASE=ROOT/'recovery/slider_online_taper_025_030_2026-11-10/runtime'

def main():
    dst=HERE/'code'; dst.mkdir(exist_ok=True)
    for name in ('minibatch.py','submission_receipts.py','runtime_order.py'):
        shutil.copyfile(str(BASE/name),str(dst/name))
    for name in ('em_utils.R','slide_prior_em_utils.R','workhorse_utils.R','get_gene_annotations.R'):
        p=dst/'script/scan_tissue_attempt'/name;p.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(str(BASE/'script/scan_tissue_attempt'/name),str(p))
    text=(BASE/'script/scan_tissue_attempt/workhorse_slide_prior_em.R').read_text()
    text=text.replace('    previous_result = NULL\n','    previous_result = NULL, expression_cache = NULL\n')
    start=text.index('  cat("Importing covariate data.\\n")')
    end=text.index('  cat(\n    "Found",',start)
    text=text[:start]+'''  # Cached once using the original normalization inputs and sample ordering.
  pheno_gene <- readRDS(expression_cache)
  all_tissues <- levels(droplevels(pheno_gene$SMTS))

'''+text[end:]
    start=text.index('    prior <- spe_prior(tissue_priors, target_tissue)')
    end=text.index('\n  }\n\n  fits <- list()',start)
    text=text[:start]+'''    # Preparation only: no phenotype/genotype transformation is changed.
    storage.mode(geno) <- "integer"
    list(X=geno, y=pheno$y, sample_ids=ids, snps=colnames(geno),
         n_ind=length(ids), n_SNP=ncol(geno), tss=tss,
         mean_read=mean_read, median_read=median_read)
'''+text[end:]
    (dst/'prepare_gene.R').write_text(text,newline='\n')
    cpp=(ROOT/'tmp/slider_prior_impl/src/slider_prior.cpp').read_text()
    cpp=cpp.replace('#include <cpp11.hpp>\n','').replace('[[cpp11::register]]\n','')
    cpp=cpp.replace('SEXP slide_prior_ser_native(', 'extern "C" SEXP two_prior_ser(')
    cpp=cpp.replace('std::abs(REAL(grid_)[k])>1','std::abs(REAL(grid_)[k])>1.5')
    (dst/'two_prior.cpp').write_text(cpp,newline='\n')

if __name__=='__main__':main()
