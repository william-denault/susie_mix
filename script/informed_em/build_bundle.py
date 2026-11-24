"""Build an isolated informed-start RCC run from the tested online runtime."""
import ast, hashlib, shutil, zipfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
BASE=ROOT/'recovery/slider_online_rho08_026_030_2026-11-15/runtime'
DEST=ROOT/'output/slider_prior_informed_em_2026-11-16'

def replace(text,before,after):
    if before not in text:raise AssertionError(before[:150])
    return text.replace(before,after)

def write(path,text):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(text.replace('\r\n','\n').encode())

def build():
    DEST.mkdir(exist_ok=True)
    files=['minibatch.py','engine.R','submission_receipts.py','runtime_order.py',
           'renamed_gene_map.csv','excluded_candidates.csv']
    files += [p.relative_to(BASE).as_posix() for p in (BASE/'script').rglob('*.R')]
    for rel in files:write(DEST/rel,(BASE/rel).read_text(encoding='utf-8-sig'))
    source=(DEST/'minibatch.py').read_text()
    overrides=(HERE/'workflow_functions.py').read_text()
    changes={n.name:ast.get_source_segment(overrides,n) for n in ast.parse(overrides).body if isinstance(n,ast.FunctionDef)}
    nodes=[n for n in ast.parse(source).body if isinstance(n,ast.FunctionDef) and n.name in changes]
    lines=source.splitlines(keepends=True)
    for n in reversed(nodes):lines[n.lineno-1:n.end_lineno]=[changes[n.name]+'\n']
    source=''.join(lines)
    source=replace(source,"BRANCH = SOURCE+'/workflows/slider_online_015_025'","BRANCH = SOURCE+'/workflows/slider_prior_informed_em'")
    source=replace(source,"source_iteration=14))","source_iteration=-1))")
    source=replace(source,"l.add_argument('--handoff',action='store_true')", "l.add_argument('--handoff',action='store_true',help=argparse.SUPPRESS)")
    write(DEST/'minibatch.py',source)

    engine=(DEST/'engine.R').read_text()
    engine=replace(engine,'    sys.source(file.path(code,"script/scan_tissue_attempt",f),globalenv())',
      '    sys.source(file.path(code,"script/scan_tissue_attempt",f),globalenv())\n  sys.source(file.path(code,"fresh_start.R"),globalenv())')
    engine=replace(engine,'if(any(!file.exists(x$warm$path)))','if(x$phase!="bootstrap" && any(!file.exists(x$warm$path)))')
    engine=replace(engine,'if(any(!file.exists(w$path)))','if(row$phase!="bootstrap" && any(!file.exists(w$path)))')
    engine=replace(engine,'  settings<-cfg$settings\n  if(!identical(spe_settings()',
      '  if(x$phase=="bootstrap") return(mb_cold_worker(branch,d,gene,run_gene))\n  settings<-cfg$settings\n  if(!identical(spe_settings()')
    engine=replace(engine,'  if(x$phase=="full") {\n    if(!setequal(genes,cfg$genes))',
      '  if(x$phase=="bootstrap") {\n    if(!setequal(genes,cfg$genes)) stop("Incomplete initialization cohort")\n    S <- as.matrix(x$priors[,spe_columns()]) * (rowSums(counts)/length(cfg$genes))\n    dimnames(S) <- dimnames(counts)\n    updated <- list(S=S,priors=x$priors)\n  } else if(x$phase=="full") {\n    if(!setequal(genes,cfg$genes))')
    engine=replace(engine,'batch=if(x$phase=="full") 0L else x$batch', 'batch=if(x$phase %in% c("full","bootstrap")) 0L else x$batch')
    engine=replace(engine,'  hist$update_method<-if(x$phase=="full")',
      '  hist$update_method<-if(x$phase=="bootstrap")"fixed_prior_initialization" else if(x$phase=="full")')
    engine=replace(engine,'cfg<-readRDS(file.path(branch,"model.rds"));root<-file.path(cfg$source_project,"results_slide_prior_em")',
      'cfg<-readRDS(file.path(branch,"model.rds"));root<-file.path(cfg$source_project,"results_slide_prior_informed_em")')
    engine=replace(engine,'  old<-mb_read(file.path(branch,"original_prior_history.csv"))\n  old$phase<-"full";old$batch<-0L;old$prior_role<-"input";old$stage<-NA_integer_;old$rho<-1\n','')
    engine=replace(engine,'  rows<-list(old)','  rows<-list()')
    engine=replace(engine,'wide$iteration>=15L','wide$iteration>=0L')
    engine=replace(engine,'if(wide$phase[i]=="full") return(0L)','if(wide$phase[i] %in% c("full","bootstrap")) return(0L)')
    engine=replace(engine,'method=if(online)"online"else"full"','method=if(online)"online"else if(p$phase[1]=="bootstrap")"initialization"else"full"')
    begin=engine.index('  if(a[1]=="capture")')
    end=engine.index('  else if(a[1]=="prepare")',begin)
    engine=engine[:begin]+'''  if(a[1]=="fresh_model") mb_fresh_model(a[3])
  else if(a[1]=="fresh_initialize") mb_fresh_initialize(a[3])
'''+engine[end:]
    write(DEST/'engine.R',engine)
    write(DEST/'fresh_start.R',(HERE/'fresh_start.R').read_text())

    fitter=DEST/'script/scan_tissue_attempt/workhorse_slide_prior_em.R'
    code=fitter.read_text()
    code=replace(code,'    previous_result = NULL\n','    previous_result = NULL,\n    frozen_cohort = NULL\n')
    code=replace(code,'    all_tissues <- intersect(all_tissues, tissue_priors$tissue)',
      '    all_tissues <- if(is.null(frozen_cohort)) intersect(all_tissues, tissue_priors$tissue) else names(frozen_cohort)')
    code=replace(code,'  tissue_errors <- if (is.null(previous_result)) list() else\n    attr(previous_result, "tissue_errors", exact = TRUE)',
      '  tissue_errors <- if(!is.null(frozen_cohort)) attr(frozen_cohort,"tissue_errors",exact=TRUE) else if (is.null(previous_result)) list() else\n    attr(previous_result, "tissue_errors", exact = TRUE)')
    code=replace(code,'      if (!is.null(previous_result))\n        em_stop_fit(paste("Previously fitted tissue failed:',
      '      if (!is.null(previous_result) || !is.null(frozen_cohort))\n        em_stop_fit(paste("Previously fitted tissue failed:')
    code=replace(code,'      if (!is.null(previous_result))\n        em_stop_fit(paste("Previously fitted tissue no longer passes data QC:',
      '      if (!is.null(previous_result) || !is.null(frozen_cohort))\n        em_stop_fit(paste("Previously fitted tissue no longer passes data QC:')
    write(fitter,code)
    # Model likelihood, posterior counts, M-step, QC and convergence checks are
    # unchanged. The only fitter change supplies frozen tissue names to a cold fit.
    for name in ['start.sh','status.sh','controller_job','worker_job','ensure_packages.R','README.txt']:
        write(DEST/name,(HERE/name).read_text())
    source_tar=ROOT/'recovery/slider_package_restore_v2_2026-11-16/source/susieR_0.16.6.tar.gz'
    (DEST/'source').mkdir(exist_ok=True)
    shutil.copy2(source_tar,DEST/'source'/source_tar.name)
    for name in ['run_simulation.R','simulation_core.R','run_squarem_pilot.R','summarize_pilots.R']:
        write(DEST/'simulation'/name,(HERE/name).read_text())
    for name in ['summary.csv','prior_definitions.csv','prior_comparison.png','trajectories.png']:
        p=ROOT/'results_slide_prior_informed_em/simulation_pilot'/name
        if p.exists():
            target=DEST/'pilot_results'/name;target.parent.mkdir(exist_ok=True);shutil.copy2(p,target)
    for name in ['summary.csv','prior_comparison.png','trajectories.png']:
        p=ROOT/'results_slide_prior_informed_em/simulation_squarem'/name
        if p.exists():
            target=DEST/'pilot_squarem_results'/name;target.parent.mkdir(exist_ok=True);shutil.copy2(p,target)
    for name in ['pilot_comparison_summary.csv','pilot_comparison_budget_2100.csv','method_comparison.png','starting_prior.csv']:
        p=ROOT/'results_slide_prior_informed_em'/name
        if p.exists():shutil.copy2(p,DEST/name)
    for extra in ['VALIDATION.txt','DECISION.txt']:
        if (HERE/extra).exists():write(DEST/extra,(HERE/extra).read_text())
    if (HERE/'tests').exists():
        for p in (HERE/'tests').rglob('*'):
            if p.is_file() and '__pycache__' not in p.parts:write(DEST/'tests'/p.name,p.read_text())
    manifest=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n'
      for p in sorted(DEST.rglob('*')) if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS',manifest)
    archive=ROOT/'output/slider_prior_informed_em_rcc_2026-11-16.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(DEST.rglob('*')):
            if p.is_file() and '__pycache__' not in p.parts:
                info=zipfile.ZipInfo(DEST.name+'/'+p.relative_to(DEST).as_posix())
                info.create_system=3;info.external_attr=(0o100755 if p.suffix=='.sh' or p.name.endswith('_job') else 0o100644)<<16
                info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    print(archive);print(hashlib.sha256(archive.read_bytes()).hexdigest())

if __name__=='__main__':build()
