"""Build a fresh, smoke-gated actual-SuSiE L=1 scan; never import old fits."""
import ast
import hashlib
from pathlib import Path
import zipfile

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'dist/slider_l1_initialization_midway3_2026-11-19'
RESUME=HERE.parent/'dist/slider_l1_susie_resume_midway3_2026-11-19'
NAME='slider_l1_susie_native_midway3_2026-11-19'
DEST=HERE.parent/'dist'/NAME
ZIP=DEST.parent/'slider_l1_susie_native_midway3_rcc_2026-11-19.zip'
MODEL='susieRSlidePrior_L1_EM_frozen_variances_v1'

def write(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_bytes(data if isinstance(data,bytes) else data.replace('\r\n','\n').encode())

def replace(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)

def build():
    for folder in (BASE,RESUME):
        for line in (folder/'SHA256SUMS').read_text().splitlines():
            digest,name=line.split('  ',1)
            assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==digest,name
    for name in ('baseline_runtime.py','scan_baseline_SHA256SUMS','scan_core.R','resource.R',
                 'prepare.R','likelihood_helpers.R','fit_mixsqp.R'):
        write(DEST/name,(BASE/name).read_bytes())
    write(DEST/'fit_mixsqp.R',(BASE/'fit_mixsqp.R').read_text().replace('/run_2026-11-19/','/run_susie_2026-11-19/'))
    for name in ('susie_fit.R','install_packages.R','install_sources.csv','Makevars.empty','SOURCE_PROVENANCE.json'):
        write(DEST/name,(RESUME/name).read_bytes())
    for p in (RESUME/'source').glob('*.tar.gz'):write(DEST/'source'/p.name,p.read_bytes())
    write(DEST/'runtime/source/susieR_0.16.6.tar.gz',(RESUME/'runtime/source/susieR_0.16.6.tar.gz').read_bytes())
    write(DEST/'scheduler_baseline_SHA256SUMS',(BASE/'SHA256SUMS').read_bytes())
    # The only retained L1 helpers compute sufficient statistics and frozen likelihoods.
    core=(BASE/'l1_core.R').read_text()
    core=core[:core.index('l1_fit_variances <- function')]+core[core.index('l1_placeholder <- function'):]
    core=core.replace('# Exact single-effect regression (SuSiE L=1), averaged over SNP and delta.\n# Variances are estimated once under uniform SNP/delta priors, then frozen.',
      '# Sufficient statistics and frozen-variance likelihood export only.\n# All fitting is in susie_fit.R, which calls susieRSlidePrior::susie(L=1).')
    write(DEST/'l1_core.R',core)
    for name in ('load_slider.R','environment.R','prepare_environment.sh'):
        s=(RESUME/name).read_text()
        s=s.replace('file.path(repair_code,"environment/library.path")','file.path(root,"environment/library.path")')
        s=s.replace('file.path(code,"environment")','file.path(root,"environment")')
        s=s.replace('envdir="$code/environment"','envdir="$root/environment"')
        s=s.replace("the repair's own private library","this new run's private library")
        write(DEST/name,s)
    for name in ('environment_support.py','job.sh','README.txt','VALIDATION.txt','check_smoke.R'):
        write(DEST/name,(HERE/name).read_bytes())

    runtime=(BASE/'runtime.py').read_text()
    runtime=replace(runtime,'import baseline_runtime as b','import baseline_runtime as b\nfrom environment_support import ensure_environment, verify_environment')
    runtime=replace(runtime,"DEFAULT_ROOT=SOURCE.parent/'experiments/slider_l1_initialization/run_2026-11-19'",
      "DEFAULT_ROOT=SOURCE.parent/'experiments/slider_l1_initialization/run_susie_2026-11-19'\nMODEL="+repr(MODEL))
    runtime=replace(runtime,"    cfg=b.read(root/'config.json')","    cfg=b.read(root/'config.json')\n    if cfg.get('model')!=MODEL:raise RuntimeError('This run requires actual SuSiE slider L=1')")
    runtime=replace(runtime,"{'prepare':'8G','controller':'4G','report':'16G'}","{'prepare':'16G','controller':'4G','report':'16G'}")
    runtime=replace(runtime,"'--nodes=1','--ntasks=1','--cpus-per-task=1','--mem='+memory,",
      "'--nodes=1','--ntasks=1','--cpus-per-task='+('2' if kind=='prepare' else '1'),'--mem='+memory,")
    runtime=replace(runtime,"def prepare(root,cfg):\n    if (root/'READY.json').exists():ready(root);return",
      "def prepare(root,cfg):\n    ensure_environment(root,b)\n    if (root/'READY.json').exists():ready(root);return")
    runtime=replace(runtime,'def worker(root,cfg,payload):','def worker(root,cfg,payload):\n    verify_environment(root,b)')
    runtime=replace(runtime,'def controller(root,cfg,scope):','def controller(root,cfg,scope):\n    verify_environment(root,b)')
    runtime=replace(runtime,"value=b.read(root/'genes'/('gene_%06d'%index)/'completed.json')",
      "value=b.read(root/'genes'/('gene_%06d'%index)/'completed.json')\n    if value.get('model')!=MODEL:raise RuntimeError('Completed fit is not from this native SuSiE run')")
    runtime=replace(runtime,"raise RuntimeError('Invalid R gene receipt')","raise RuntimeError('Invalid R gene receipt')\n            if rows[0].get('fit_method')!='susie_slider_L1_EM':raise RuntimeError('Non-SuSiE gene receipt')")
    runtime=replace(runtime,"atomic(directory/'completed.json',dict(index=index,config_sha256=","atomic(directory/'completed.json',dict(model=MODEL,index=index,config_sha256=")
    runtime=replace(runtime,"model='L1_uniform_ML_frozen_variances'","model=MODEL")
    runtime=replace(runtime,"('start','status','resume','full','job')","('start','status','resume','full','job','check')")
    runtime=replace(runtime,"        elif a.action=='status':status(root)","        elif a.action=='status':status(root)\n        elif a.action=='check':\n            config(root);smoke_gate(root);verify_environment(root,b)\n            print('PASS: smoke receipts, report checksums, code and environment identity')")
    runtime=replace(runtime,"    print('Full restart: '","    print('Actual susieRSlidePrior::susie(L=1), estimated residual/effect variances; old fits excluded.')\n    print('Environment: '+('validated' if (root/'environment/ENV_READY.json').exists() else 'pending; inspect prepare logs'))\n    print('Full restart: '")
    write(DEST/'runtime.py',runtime)

    engine=(RESUME/'engine.R').read_text()
    engine=replace(engine,'repair_code <- file.path(root,"repairs","l1_susie_resume_2026-11-19")','repair_code <- file.path(root,"code")')
    engine=replace(engine,'      output[[i]] <- saved$summary;audits[[i]] <- saved$audit;next',
      '''      if(saved$summary$status=="ok" &&
         (!identical(saved$summary$fit_method,"susie_slider_L1_EM")||!isTRUE(saved$summary$fit_converged)))
        stop("Non-SuSiE or unconverged checkpoint cannot be reused")
      output[[i]] <- saved$summary;audits[[i]] <- saved$audit;next''')
    engine=replace(engine,'ia_csv(data.frame(index=index,gene=gene,config_sha256=fingerprint,n_rows=nrow(summary),',
      'ia_csv(data.frame(index=index,gene=gene,fit_method="susie_slider_L1_EM",config_sha256=fingerprint,n_rows=nrow(summary),')
    write(DEST/'engine.R',engine)

    report=(BASE/'report.R').read_text()
    report=replace(report,'  if(!any(ok))stop("FAILED_NO_ESTIMATES: no usable L1 likelihoods")',
      '''  if(!any(ok))stop("FAILED_NO_ESTIMATES: no usable L1 likelihoods")
  required <- c("fit_method","fit_converged","fit_niter","fit_elbo")
  if(!all(required%in%names(d))||anyNA(d[ok,required])||
     any(d$fit_method[ok]!="susie_slider_L1_EM")||any(!d$fit_converged[ok])||
     any(!is.finite(d$fit_niter[ok]))||any(d$fit_niter[ok]<1)||any(!is.finite(d$fit_elbo[ok])))
    stop("Non-SuSiE or unconverged results cannot enter the native likelihood matrices")''')
    report=replace(report,'variance_fit="multi-start marginal ML under uniform delta; frozen for all 17 columns"',
      'variance_fit="susieRSlidePrior::susie L=1, estimate_prior_method=EM, residual/effect variances estimated to convergence then frozen for all 17 columns"')
    report=replace(report,'failed_genes=sum(outcomes$outcome=="failed")),file.path(report_root,"validation.tsv"),',
      'failed_genes=sum(outcomes$outcome=="failed"),susie_converged_rows=sum(ok)),file.path(report_root,"validation.tsv"),')
    write(DEST/'report.R',report)
    for action,mode in (('start','start'),('resume','resume'),('status','status'),('launch_full','full')):
        write(DEST/(action+'.sh'),'#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 runtime.py '+mode+' "$@"\n')
    write(DEST/'check_smoke.sh','#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\npython3 runtime.py check\nmodule load R/4.2.0\nexec Rscript --vanilla check_smoke.R /project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19\n')

    tests=(BASE/'tests/test_runtime.py').read_text()
    tests=tests.replace("'repair_memory_2026-11-18'","'run_susie_2026-11-19'")
    tests=replace(tests,"patch.object(r,'source_config',return_value={'datadir':str(self.data)}),",
      "patch.object(r,'source_config',return_value={'datadir':str(self.data)}),\n          patch.object(r,'ensure_environment'),patch.object(r,'verify_environment'),")
    tests=replace(tests,"row=dict(index=index,config_sha256=","row=dict(index=index,fit_method='susie_slider_L1_EM',config_sha256=")
    tests=replace(tests,"r.atomic(d/'completed.json',dict(index=index,config_sha256=","r.atomic(d/'completed.json',dict(model=r.MODEL,index=index,config_sha256=")
    write(DEST/'tests/test_runtime.py',tests)
    numerical=(RESUME/'tests/test_susie.R').read_text().replace('slider_l1_susie_resume_midway3_2026-11-19',NAME)
    numerical=replace(numerical,'# Rare genotype classes retain all deltas (same initialization-scan model).',
      (HERE/'tests/columns_extra.R').read_text()+'\n# Rare genotype classes retain all deltas (same initialization-scan model).')
    write(DEST/'tests/test_susie.R',numerical)
    workflow=(BASE/'tests/test_l1_workflow.R').read_text().replace('slider_l1_initialization_midway3_2026-11-19',NAME)
    workflow=replace(workflow,'e <- new.env(parent=globalenv());e$commandArgs',
      '''dir.create(file.path(root,"environment"))
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
loadNamespace("susieRSlidePrior")
writeLines(dirname(getNamespaceInfo("susieRSlidePrior","path")),file.path(root,"environment/library.path"))
e <- new.env(parent=globalenv());e$commandArgs''')
    workflow=replace(workflow,'# Exercise the optional downstream mixsqp analysis on the exported matrices.',
      (HERE/'tests/workflow_extra.R').read_text()+'\n# Exercise the optional downstream mixsqp analysis on the exported matrices.')
    write(DEST/'tests/test_workflow.R',workflow)
    for p in (HERE/'tests').glob('*'):
        if p.is_file() and p.name not in ('workflow_extra.R','columns_extra.R'):write(DEST/'tests'/p.name,p.read_bytes())
    files=sorted(p for p in DEST.rglob('*') if p.is_file() and p!=DEST/'SHA256SUMS' and '__pycache__' not in p.parts)
    for p in files:
        if p.suffix=='.py':ast.parse(p.read_text(),feature_version=(3,6))
    write(DEST/'SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    with zipfile.ZipFile(ZIP,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in files+[DEST/'SHA256SUMS']:
            info=zipfile.ZipInfo(NAME+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16;info.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(info,p.read_bytes())
    print(ZIP);print('SHA256 '+hashlib.sha256(ZIP.read_bytes()).hexdigest())
if __name__=='__main__':build()
