"""Install an isolated resume runtime without rewriting original fit identities."""
import argparse
import hashlib
import importlib.util
import os
from pathlib import Path
import shutil
import socket
import sys
import time
import uuid
sys.dont_write_bytecode=True
import original_runtime as old
from repair_support import REPAIR_ID, validate_install, verify_environment

HERE=Path(__file__).resolve().parent
DEFAULT_ROOT=old.DEFAULT_ROOT

def write_bytes(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with temp.open('wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    os.replace(str(temp),str(path))

def runtime_at(code):
    spec=importlib.util.spec_from_file_location('susie_resume_runtime',str(code/'runtime.py'))
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module

def quiescent(root,cfg,records):
    rows=old.b.queue();names={j['name'] for j in records}
    if any(r['name'] in names or r['name'].startswith('l1_'+cfg['id']+'_') for r in rows):
        raise RuntimeError('This scan still has active jobs; wait for them to finish. No jobs stopped.')
    states=old.b.accounting(sorted({j['job'] for j in records}))
    for j in records:
        ids=[j['job']+'_'+str(k) for k in range(len(j['indices']))] if j['kind']=='worker' else [j['job']]
        if any(states.get(i) not in old.b.TERMINAL for i in ids):
            raise RuntimeError('Waiting for terminal Slurm accounting for '+j['key']+'; rerun start.sh later')

def install(root):
    old.b.verify_code(HERE)
    target=root/'repairs'/REPAIR_ID
    if (target/'INSTALL_DONE.json').exists():
        if old.b.digest(target/'SHA256SUMS')!=old.b.digest(HERE/'SHA256SUMS'):
            raise RuntimeError('A different resume bundle is already installed')
        validate_install(root,target,old.b)
        return target
    cfg=old.config(root)
    if old.b.digest(root/'code/SHA256SUMS')!=old.b.digest(HERE/'baseline_SHA256SUMS'):
        raise RuntimeError('Unexpected original L=1 bundle; no files changed')
    if not (root/'FULL_ENABLED.json').exists():raise RuntimeError('Original full scan was not enabled')
    if (root/'full_DONE.json').exists() or (root/'reports/full').exists():
        raise RuntimeError('A full report already exists; refusing to restart')
    old.smoke_gate(root);cache=old.ready(root)
    records=old.reconcile(root,cfg);quiescent(root,cfg,records)
    if any(j['kind']=='report' and j['scope']=='full' for j in records):
        raise RuntimeError('Full report already submitted; inspect before repair')
    done=[];preserved={}
    for row in old.manifest(root,'full'):
        i=int(row['index'])
        if old.complete(root,i,cfg,cache):
            done.append(i)
            p=root/'genes'/('gene_%06d'%i)/'completed.json'
            preserved[str(p.relative_to(root))]=old.b.digest(p)
    for p in (root/'genes').glob('gene_*/checkpoint.rds'):
        preserved[str(p.relative_to(root))]=old.b.digest(p)
    state=dict(config_sha256=old.b.digest(root/'config.json'),baseline_manifest_sha256=old.b.digest(root/'code/SHA256SUMS'),
      legacy_job_keys=[j['key'] for j in records],completed_indices=done,preserved=preserved,
      retry_indices=sorted({i for j in records if j['kind']=='worker' for i in j['indices']}-set(done)),
      time=time.time(),repair_id=REPAIR_ID)
    target.mkdir(parents=True,exist_ok=True)
    # Interrupted installs are resumed only when copied code still agrees.
    for line in (HERE/'SHA256SUMS').read_text().splitlines():
        _,name=line.split('  ',1);dest=target/name;contents=(HERE/name).read_bytes()
        if dest.exists() and dest.read_bytes()!=contents:raise RuntimeError('Conflicting partial install: '+name)
        if not dest.exists():write_bytes(dest,contents)
    write_bytes(target/'SHA256SUMS',(HERE/'SHA256SUMS').read_bytes())
    old.b.verify_code(target)
    for name in ('full_ERROR.json','full_failures.json','full_heartbeat.json'):
        p=root/name
        if p.exists():
            archived=target/'archive'/name
            if not archived.exists():write_bytes(archived,p.read_bytes())
    # Only remove the blocking error, after preserving it; failure history stays.
    if (root/'full_ERROR.json').exists():(root/'full_ERROR.json').unlink()
    for name,sha in preserved.items():
        if old.b.digest(root/name)!=sha:raise RuntimeError('Result changed during install: '+name)
    old.atomic(target/'install_state.json',state)
    old.atomic(target/'INSTALL_DONE.json',dict(state_sha256=old.b.digest(target/'install_state.json'),code_sha256=old.b.digest(target/'SHA256SUMS'),execution_sha256=old.b.digest(target/'EXECUTION_SHA256SUMS')))
    print('Preserved '+str(len(done))+' completed genes and '+str(len(preserved)-len(done))+' tissue checkpoint files.')
    print('Fresh SuSiE attempts for '+str(len(state['retry_indices']))+' previously submitted unfinished genes; remaining genes follow.')
    return target

def certify_environment(root,code):
    env=code/'environment';lib=Path((env/'library.path').read_text().strip())
    files=[env/'library.path',env/'synthetic_fit.csv']
    for package in ('susieRSlidePrior','susieR','matrixStats','RcppGSL','RcppZiggurat'):
        for path in (lib/package).rglob('*'):
            if path.is_file() and (path.name=='DESCRIPTION' or path.suffix in ('.rdb','.rdx','.so','.dll')):files.append(path)
    if not (lib/'susieRSlidePrior/DESCRIPTION').exists():raise RuntimeError('Slider library missing')
    stats={str(p):dict(size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in files}
    old.atomic(env/'ENV_READY.json',dict(config_sha256=old.b.digest(root/'config.json'),library=str(lib),
      sha256={str(p):old.b.digest(p) for p in files},file_stats=stats,time=time.time()))

def resume(root,code):
    r=runtime_at(code);cfg=r.config(root)
    if (code/'environment/ENV_READY.json').exists():
        verify_environment(root,code,r.b)
        r.launch(root,cfg,'full',resume=True)
        return
    records=r.reconcile(root,cfg);rows=r.b.queue()
    envjobs=[j for j in records if j['kind']=='environment']
    if any(row['name'] in {j['name'] for j in envjobs} for row in rows):
        print('Existing environment check is active; no duplicate submitted.');return
    states=r.b.accounting([j['job'] for j in envjobs]) if envjobs else {}
    if any(states.get(j['job']) not in r.b.TERMINAL for j in envjobs):
        print('Waiting for environment-job accounting; rerun resume.sh later.');return
    if len(rows)>=1000:print('User slots occupied; rerun resume.sh when a slot opens.');return
    if (root/'full_ERROR.json').exists():
        destination=code/'archive'/('environment_ERROR_'+uuid.uuid4().hex+'.json')
        write_bytes(destination,(root/'full_ERROR.json').read_bytes());(root/'full_ERROR.json').unlink()
    r.submit(root,cfg,'full_environment_resume_%03d'%(len(envjobs)+1),'environment','full',dry_run=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=('start','resume','status'));a=p.parse_args()
    if not socket.gethostname().split('.')[0].startswith('midway3-'):raise RuntimeError('Run on Midway3')
    root=DEFAULT_ROOT.resolve();old.b.verify_code(HERE)
    if a.action=='status':
        code=root/'repairs'/REPAIR_ID
        if not (code/'INSTALL_DONE.json').exists():print('Resume repair not installed');return
        runtime_at(code).status(root);return
    with old.b.lock(root/'.launch.lock'):
        if (root/'repairs'/REPAIR_ID/'INSTALL_DONE.json').exists():code=install(root)
        else:
            with old.b.lock(root/'.full_controller.lock'):code=install(root)
        resume(root,code)
    print('Same run directory: '+str(root))
    print('Environment check first, then full scan resumes automatically. Use this bundle status.sh/resume.sh.')
if __name__=='__main__':main()
