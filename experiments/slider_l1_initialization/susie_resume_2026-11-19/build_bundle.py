import ast
import hashlib
from pathlib import Path
import zipfile

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'dist/slider_l1_initialization_midway3_2026-11-19'
REPO=HERE.parents[2]
PACKAGES=REPO/'output/slider_prior_informed_midway3_packages_2026-11-17'
NAME='slider_l1_susie_resume_midway3_2026-11-19'
DEST=HERE.parent/'dist'/NAME
ARCHIVE=DEST.parent/'slider_l1_susie_resume_midway3_rcc_2026-11-19.zip'
ID='l1_susie_resume_2026-11-19'

def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(value if isinstance(value,bytes) else value.replace('\r\n','\n').encode())
def replace(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)
def build():
    for folder in (BASE,PACKAGES):
        for line in (folder/'SHA256SUMS').read_text().splitlines():
            sha,name=line.split('  ',1)
            assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==sha,name
    write(DEST/'baseline_SHA256SUMS',(BASE/'SHA256SUMS').read_bytes())
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        _,name=line.split('  ',1);write(DEST/'baseline'/name,(BASE/name).read_bytes())
    write(DEST/'baseline/SHA256SUMS',(BASE/'SHA256SUMS').read_bytes())
    for name in ('baseline_runtime.py','scan_baseline_SHA256SUMS'):
        write(DEST/name,(BASE/name).read_bytes())
    for name in ('l1_core.R','scan_core.R','prepare.R','resource.R','likelihood_helpers.R','fit_mixsqp.R'):
        write(DEST/name,(BASE/name).read_bytes())
    write(DEST/'original_runtime.py',(BASE/'runtime.py').read_bytes())
    for name in ('install.py','repair_support.py','susie_fit.R','load_slider.R','environment.R',
                 'prepare_environment.sh','job.sh','README.txt','VALIDATION.txt'):
        write(DEST/name,(HERE/name).read_bytes())
    for name in ('install_packages.R','install_sources.csv','Makevars.empty','SOURCE_PROVENANCE.json'):
        write(DEST/name,(PACKAGES/name).read_bytes())
    for path in (PACKAGES/'source').glob('*.tar.gz'):
        write(DEST/'source'/path.name,path.read_bytes())
    write(DEST/'runtime/source/susieR_0.16.6.tar.gz',(PACKAGES/'runtime/source/susieR_0.16.6.tar.gz').read_bytes())
    r=(BASE/'runtime.py').read_text()
    r=replace(r,'import baseline_runtime as b','import baseline_runtime as b\nfrom repair_support import validate_install, current_records, verify_environment, REPAIR_ID')
    r=replace(r,'def config(root):\n    cfg=', 'def config(root):\n    validate_install(root,HERE,b)\n    cfg=')
    r=replace(r,"args+=[str(root/'code/job.sh'),str(root),key]","args+=[str(HERE/'job.sh'),str(root),key]")
    r=replace(r,"{'prepare':'8G','controller':'4G','report':'16G'}","{'prepare':'8G','controller':'4G','report':'16G','environment':'16G'}")
    r=replace(r,"'--nodes=1','--ntasks=1','--cpus-per-task=1','--mem='+memory,","'--nodes=1','--ntasks=1','--cpus-per-task='+('2' if kind=='environment' else '1'),'--mem='+memory,")
    r=replace(r,"str(root/'code/engine.R')","str(HERE/'engine.R')")
    r=replace(r,"dict(key=key,kind=kind,scope=scope,indices=indices,attempt=attempt,name=name,command=args,time=time.time())", "dict(key=key,kind=kind,scope=scope,indices=indices,attempt=attempt,name=name,command=args,time=time.time(),repair_id=REPAIR_ID)")
    r=replace(r,"'gene_%06d_attempt_%d.json'","'gene_%06d_susie_resume_attempt_%d.json'")
    r=replace(r,'def worker(root,cfg,payload):','def worker(root,cfg,payload):\n    verify_environment(root,HERE,b)')
    r=replace(r,'def controller(root,cfg,scope):','def controller(root,cfg,scope):\n    verify_environment(root,HERE,b)')
    r=replace(r,"records=[j for j in all_records if j['scope']==scope]","records=[j for j in current_records(root,all_records,HERE,b) if j['scope']==scope]")
    r=r.replace("scope+'_failures.json'","scope+'_susie_resume_failures.json'")
    r=replace(r,"validation=validation[0],time=time.time()))","validation=validation[0],time=time.time(),repair_id=REPAIR_ID,repair_code_sha256=b.digest(HERE/'SHA256SUMS')))")
    r=replace(r,"str(root/'code/report.R')","str(HERE/'report.R')")
    r=r.replace("('prepare','controller','report')","('prepare','controller','report','environment')")
    r=replace(r,"if kind=='prepare':\n        prepare(root,cfg)","if kind=='environment':\n        subprocess.check_call(['bash',str(HERE/'prepare_environment.sh'),str(root),str(HERE)])\n        from install import certify_environment\n        certify_environment(root,HERE)\n        if len(b.queue())>=1000:raise RuntimeError('Environment ready; no controller slot. Use resume.sh when a slot opens.')\n        submit(root,cfg,'full_controller_after_env_'+job,'controller','full',dependency='afterok:'+job)\n    elif kind=='prepare':\n        prepare(root,cfg)")
    r=replace(r,"print('Full restart: '+('explicitly enabled'", "print('SuSiE L=1 resume: completed fits and checkpoints reused; separate optimizer removed.')\n    print('Environment: '+('ready' if (HERE/'environment/ENV_READY.json').exists() else 'pending; inspect environment job log'))\n    print('Full restart: '+('explicitly enabled'")
    r=replace(r,"pending=sum(r['state']=='PENDING' for r in active)))","pending=sum(r['state']=='PENDING' for r in active),repair_id=REPAIR_ID))")
    r=replace(r,"def status(root):\n    cfg=config(root)","def status(root):\n    cfg=config(root)\n    saved=validate_install(root,HERE,b)\n    print('Validated completed genes reused at installation: '+str(len(saved['completed_indices'])))")
    r=replace(r,"        if (root/name).exists():print(name+': '+(root/name).read_text().strip())", "        if name=='full_heartbeat.json' and (root/name).exists() and b.read(root/name).get('repair_id')!=REPAIR_ID:\n            print('Previous heartbeat is stale; resumed controller has not published its first update yet.');continue\n        if (root/name).exists():print(name+': '+(root/name).read_text().strip())")
    r=replace(r,"(root/'errors').glob('gene_*.json')","(root/'errors').glob('gene_*_susie_resume_attempt_*.json')")
    write(DEST/'runtime.py',r)
    e=(BASE/'engine.R').read_text()
    anchor='source(file.path(root,"code/l1_core.R"),local=TRUE)'
    e=replace(e,anchor,anchor+'\nrepair_code <- file.path(root,"repairs","'+ID+'")\nsource(file.path(repair_code,"load_slider.R"),local=TRUE)\nload_slider(root,repair_code)\nsource(file.path(repair_code,"susie_fit.R"),local=TRUE)')
    e=replace(e,'else result <- l1_scan(X,pheno$y)', '''else {
            retry_path <- file.path(directory,sprintf("susie_retry_tissue_%03d.rds",i))
            warm <- NULL
            if(file.exists(retry_path)) {
              saved_retry <- readRDS(retry_path)
              if(!identical(saved_retry$config_sha256,fingerprint)||!identical(saved_retry$sample_ids,ids)||
                 !identical(saved_retry$snps,colnames(X)))stop("Warm retry samples/SNPs changed")
              warm <- saved_retry$fit
            }
            result <- tryCatch(l1_scan(X,pheno$y,model_init=warm),l1_susie_failure=function(e) {
              ia_save(list(config_sha256=fingerprint,sample_ids=ids,snps=colnames(X),fit=e$fit),retry_path)
              stop(e)
            })
          }''')
    e=replace(e,'nuisance_runs=if(is.null(result))NULL else result$nuisance_runs)',
      'nuisance_runs=if(is.null(result))NULL else result$nuisance_runs,\n                  fit_diagnostics=if(is.null(result))NULL else result$fit_diagnostics)')
    write(DEST/'engine.R',e)
    report=(BASE/'report.R').read_text()
    report=replace(report,'  ok <- d$status=="ok"','''  if(!"fit_method"%in%names(d))d$fit_method <- NA_character_
  d$fit_method[is.na(d$fit_method)&d$status=="ok"] <- "legacy_L1_direct_ML"
  ok <- d$status=="ok"''')
    report=replace(report,'variance_fit="multi-start marginal ML under uniform delta; frozen for all 17 columns"',
      'variance_fit="SuSiE slider L=1 EM for resumed fits; retained legacy direct-ML fits identified by row_metadata$fit_method; fitted variances frozen for all 17 columns"')
    write(DEST/'report.R',report)
    for action in ('start','resume','status'):
        write(DEST/(action+'.sh'),'#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 install.py '+action+' "$@"\n')
    for p in (HERE/'tests').glob('*'):
        if p.is_file():write(DEST/'tests'/p.name,p.read_bytes())
    fixture=(BASE/'tests/test_runtime.py').read_text().replace('import runtime as r','import original_runtime as r')
    write(DEST/'tests/baseline_fixtures.py',fixture)
    workflow=(BASE/'tests/test_l1_workflow.R').read_text()
    workflow=workflow.replace('slider_l1_initialization_midway3_2026-11-19','slider_l1_susie_resume_midway3_2026-11-19')
    workflow=replace(workflow,'e <- new.env(parent=globalenv());e$commandArgs', '''repair_code <- file.path(root,"repairs","l1_susie_resume_2026-11-19")
dir.create(file.path(repair_code,"environment"),recursive=TRUE)
file.copy(file.path(bundle,c("load_slider.R","susie_fit.R")),repair_code)
loadNamespace("susieRSlidePrior")
writeLines(dirname(getNamespaceInfo("susieRSlidePrior","path")),file.path(repair_code,"environment/library.path"))
e <- new.env(parent=globalenv());e$commandArgs''')
    write(DEST/'tests/test_workflow.R',workflow)
    for p in DEST.glob('*.py'):ast.parse(p.read_text(),feature_version=(3,6))
    executable=sorted(p for p in DEST.iterdir() if p.is_file() and p.suffix in ('.py','.R','.sh'))
    write(DEST/'EXECUTION_SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n' for p in executable))
    files=sorted(p for p in DEST.rglob('*') if p.is_file() and p!=DEST/'SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in files+[DEST/'SHA256SUMS']:
            info=zipfile.ZipInfo(NAME+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16;info.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(info,p.read_bytes())
    print(ARCHIVE);print(hashlib.sha256(ARCHIVE.read_bytes()).hexdigest())
if __name__=='__main__':build()
