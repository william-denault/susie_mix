"""Prepare and release an immutable iteration-budget adapter; no old release is edited."""
from pathlib import Path
import ast
import difflib
import hashlib
import json
import sys
import zipfile

REPO=Path(__file__).resolve().parents[2]
SRC=Path(__file__).resolve().parent/'inner100_2026-11-23'
BASE=REPO/'output/slider_smooth_prior_em_continuous_midway3_2026-11-20'
NAME='slider_smooth_prior_em_inner100_midway3_2026-11-23'
DEST=REPO/'output'/NAME
ARCHIVE=REPO/'output/slider_smooth_prior_em_inner100_midway3_rcc_2026-11-23.zip'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def replace(s,a,b):
    if s.count(a)!=1:raise RuntimeError('Unexpected baseline source: '+a[:100])
    return s.replace(a,b)


def prepare():
    SRC.mkdir(parents=True,exist_ok=True)
    provenance={}
    for name in ('continuous.py','baseline_runtime.py','environment_support.py','online_core.py',
                 'legacy_runtime.py','baseline_SHA256SUMS'):
        data=(BASE/name).read_bytes()
        (SRC/name).write_bytes(data)
        provenance[name]=dict(source=str((BASE/name).relative_to(REPO)),sha256=sha(BASE/name))
    (SRC/'continuous_baseline_SHA256SUMS').write_bytes((BASE/'SHA256SUMS').read_bytes())
    original=(BASE/'engine.R').read_text()
    s=original
    helper='''# Only numerical controls differ; the cached inputs, model and posterior-count helper stay fixed.
em_structural_settings <- function(settings) settings[setdiff(names(settings),c("max_iter","tol"))]
em_cap_status <- function(fit,prior) {
  if(length(fit$niter)!=1L || !is.finite(fit$niter) || fit$niter<1 || fit$niter>100 ||
     fit$niter!=floor(fit$niter) || length(fit$converged)!=1L || is.na(fit$converged) ||
     !is.logical(fit$converged) || !length(fit$elbo) || any(!is.finite(fit$elbo)) ||
     !length(fit$sigma2) || any(!is.finite(fit$sigma2)) || any(fit$sigma2<=0))
    stop("Invalid capped fit: iteration count, convergence flag, objective or variance")
  spe_fit_counts(fit,prior,require_converged=FALSE)
  if(isTRUE(fit$converged))return("ok")
  if(fit$niter==100L)return("iteration_cap")
  stop("Fit stopped before its iteration cap without convergence")
}

'''
    s=helper+s
    s=replace(s,'  model <- readRDS(file.path(root,"model.rds"));settings <- model$settings',
'''  model <- readRDS(file.path(root,"model.rds"));settings <- model$settings
  if(iteration<1L)stop("The 100-iteration policy cannot run pass 000")
  settings$max_iter <- 100L;settings$tol <- .001
  numerical_sha <- Sys.getenv("SMOOTH_NUMERICAL_POLICY_SHA256")
  if(!grepl("^[0-9a-f]{64}$",numerical_sha))stop("Missing immutable numerical-policy binding")''')
    s=replace(s,'prior_md5=ia_md5(priorfile),settings=settings,tissues=list(),complete=FALSE)',
'''prior_md5=ia_md5(priorfile),settings=settings,numerical_policy_sha256=numerical_sha,
    fit_policy="capped100",tissues=list(),complete=FALSE)''')
    s=replace(s,'!identical(cp$settings,settings))stop("Gene checkpoint belongs to different inputs or model")',
'''!identical(cp$settings,settings) || !identical(cp$numerical_policy_sha256,numerical_sha) ||
     !identical(cp$fit_policy,"capped100"))stop("Gene checkpoint belongs to different inputs, controls or model")''')
    s=replace(s,'!identical(previous$settings,settings)||!identical(names(previous$tissues),model$tissues)',
'''!identical(em_structural_settings(previous$settings),em_structural_settings(settings))||
     !identical(names(previous$tissues),model$tissues)''')
    s=replace(s,'      if(saved$status=="ok")spe_fit_counts(saved$fit_slide_prior,prior)',
'''      if(saved$status %in% c("ok","iteration_cap")) {
        if(!identical(saved$status,em_cap_status(saved$fit_slide_prior,prior)))
          stop("Checkpoint status does not match fit convergence")
      }''')
    s=replace(s,'if(!is.null(old) && old$status!="ok")','if(!is.null(old) && !old$status %in% c("ok","iteration_cap"))')
    s=replace(s,'list(status=if(isTRUE(fit$converged))"ok"else"not_converged",',
                'list(status=em_cap_status(fit,prior),')
    s=replace(s,'            if(!isTRUE(fit$converged))stop(meta$gene," / ",tissue,": not converged; saved for warm retry")',
'''            if(!isTRUE(fit$converged))cat(meta$gene," / ",tissue,
              ": reached cap 100; saved approximate fit (converged=FALSE)\\n",sep="")''')
    s=replace(s,'if(!is.null(old)&&old$status=="ok")','if(!is.null(old)&&old$status %in% c("ok","iteration_cap"))')
    s=replace(s,'counts <- if(saved$status=="ok")colSums(spe_fit_counts(fit,spe_prior(priors,tissue)))else rep(0,17)',
'''counts <- if(saved$status %in% c("ok","iteration_cap")) {
      if(!identical(saved$status,em_cap_status(fit,spe_prior(priors,tissue))))stop("Invalid saved fit status")
      colSums(spe_fit_counts(fit,spe_prior(priors,tissue),require_converged=FALSE))
    } else rep(0,17)''')
    s=replace(s,'data.frame(index=index,gene=meta$gene,tissue=tissue,stage=stage,status=saved$status,',
'''data.frame(index=index,gene=meta$gene,tissue=tissue,stage=stage,status=saved$status,
      fit_policy="capped100",inner_max_iter=100L,inner_tol=.001,''')
    s=replace(s,'stage,meta$gene,tissue,status));flush.console()',
                'stage,meta$gene,tissue,cp$tissues[[tissue]]$status));flush.console()')
    (SRC/'engine_capped.R').write_bytes(s.encode())
    (SRC/'ENGINE_CHANGE.diff').write_bytes(''.join(difflib.unified_diff(original.splitlines(True),s.splitlines(True),
        fromfile='continuous_2026-11-20/engine.R',tofile='inner100_2026-11-23/engine_capped.R')).encode())
    provenance['engine_capped.R']=dict(source=str((BASE/'engine.R').relative_to(REPO)),sha256=sha(BASE/'engine.R'),
        change='100 iterations, tol .001, explicit iteration_cap status, cross-budget warm starts, numerical-policy provenance')
    provenance['scientific_update']='continuous.py and online_core.py are copied without edits; rho=.8 and groups of 300 unchanged'
    (SRC/'PROVENANCE.json').write_bytes((json.dumps(provenance,indent=2,sort_keys=True)+'\n').encode())
    for name,action in [('start','start'),('resume','resume'),('status','status'),('pause','pause')]:
        text='#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum --quiet -c SHA256SUMS\nexec python3 patch_runtime.py '+action+'\n'
        (SRC/(name+'.sh')).write_bytes(text.encode())
    write_manifest(SRC)


def write_manifest(folder):
    files=sorted(p for p in folder.rglob('*') if p.is_file() and p.name!='SHA256SUMS'
                 and '__pycache__' not in p.parts and p.suffix!='.pyc')
    (folder/'SHA256SUMS').write_bytes(''.join(sha(p)+'  '+p.relative_to(folder).as_posix()+'\n' for p in files).encode())


def release():
    if DEST.exists() or ARCHIVE.exists():raise RuntimeError('Never overwrite a delivered release')
    prepare()
    for p in SRC.rglob('*.py'):ast.parse(p.read_text(),filename=str(p),feature_version=(3,6))
    DEST.mkdir(parents=True)
    for p in sorted(SRC.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or p.suffix=='.pyc':continue
        out=DEST/p.relative_to(SRC);out.parent.mkdir(parents=True,exist_ok=True)
        out.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    write_manifest(DEST)
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in sorted(DEST.rglob('*')):
            if not p.is_file():continue
            i=zipfile.ZipInfo(NAME+'/'+p.relative_to(DEST).as_posix(),date_time=(2026,11,23,0,0,0))
            i.create_system=3;i.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,p.read_bytes())
    with zipfile.ZipFile(ARCHIVE) as z:
        if z.testzip():raise RuntimeError('Corrupted archive')
        for line in (DEST/'SHA256SUMS').read_text().splitlines():
            expected,name=line.split('  ',1);data=z.read(NAME+'/'+name)
            if hashlib.sha256(data).hexdigest()!=expected or b'\r\n' in data:raise RuntimeError('Archive verification failed')
    print(ARCHIVE);print('SHA256 '+sha(ARCHIVE))


if __name__=='__main__':
    if '--prepare' in sys.argv:prepare()
    else:release()
