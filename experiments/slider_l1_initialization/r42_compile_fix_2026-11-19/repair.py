"""Repair only the native run's private slider compilation; retain its smoke gate."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import sys
import time

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
ROOT=Path('/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19')
FIX='r42_compile_fix_2026-11-19'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def verify(folder):
    for line in (folder/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1);p=folder/name
        if p.is_symlink() or folder.resolve() not in p.resolve().parents or sha(p)!=digest:
            raise RuntimeError('Changed/missing repair file: '+name)

def native(root):
    sys.path.insert(0,str(root/'code'))
    spec=importlib.util.spec_from_file_location('native_l1_runtime',str(root/'code/runtime.py'))
    r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)
    return r

def validate_base(root,r):
    verify(HERE);cfg=r.config(root)
    if sha(root/'code/SHA256SUMS')!=sha(HERE/'baseline_SHA256SUMS'):
        raise RuntimeError('Unexpected native scan version')
    return cfg

def isolated(root,r,cfg):
    if (root/'FULL_ENABLED.json').exists():raise RuntimeError('Full scan already enabled; this repair is for pre-smoke setup only')
    if any((root/'genes').glob('gene_*/checkpoint.rds')) or any((root/'genes').glob('gene_*/completed.json')):
        raise RuntimeError('Native fits already exist; refusing to replace their package environment')
    for row in r.b.queue():
        if row['name'].startswith('l1_'+cfg['id']+'_'):
            raise RuntimeError('Native scan still has active jobs; wait for completion. No jobs stopped.')

def target(root):return root/'environment'/FIX

def install(root,r):
    dest=target(root)
    if (dest/'SHA256SUMS').exists():
        verify(dest)
        if sha(dest/'SHA256SUMS')!=sha(HERE/'SHA256SUMS'):raise RuntimeError('Different compiler repair already installed')
        return dest
    for line in (HERE/'SHA256SUMS').read_text().splitlines():
        _,name=line.split('  ',1);p=dest/name;p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists() and p.read_bytes()!=(HERE/name).read_bytes():raise RuntimeError('Changed partial repair: '+name)
        if not p.exists():shutil.copyfile(str(HERE/name),str(p))
    shutil.copyfile(str(HERE/'SHA256SUMS'),str(dest/'SHA256SUMS'))
    for name in ('jobs','logs'):(dest/name).mkdir(exist_ok=True)
    verify(dest);return dest

def start(root):
    r=native(root);cfg=validate_base(root,r);dest=target(root)
    with r.b.lock(root/'.launch.lock'):
        if (dest/'DONE.json').exists():
            r.verify_environment(root,r.b)
            print('Compiler repair already validated; resuming the three-gene smoke workflow.')
            r.launch(root,cfg,'smoke',resume=True);return
        with r.b.lock(root/'.smoke_controller.lock'):
            isolated(root,r,cfg)
            if (root/'environment/ENV_READY.json').exists():raise RuntimeError('An environment is already certified; no package replaced')
            dest=install(root,r)
            for p in sorted((dest/'jobs').glob('*.intent.json')):r.b.resolve(dest,p.name[:-12],cfg)
            jobs=r.b.jobs(dest);rows=r.b.queue();names={j['name'] for j in jobs}
            if any(row['name'] in names for row in rows):
                print('Compiler repair already active; no duplicate submitted.');return
            states=r.b.accounting([j['job'] for j in jobs]) if jobs else {}
            if any(states.get(j['job']) not in r.b.TERMINAL for j in jobs):
                print('Waiting for compiler-job accounting; rerun resume.sh later.');return
            if len(rows)>=1000:print('User job slots occupied; rerun resume.sh when a slot opens.');return
            key='compile_%03d'%(len(jobs)+1);name='l1build_'+cfg['id']+'_'+key
            args=['sbatch','--parsable','--export=ALL','--account=pi-dfreedman','--partition=caslake',
              '--nodes=1','--ntasks=1','--cpus-per-task=2','--mem=16G','--time=01:00:00',
              '--job-name='+name,'--chdir='+str(root),'--output='+str(dest/'logs'/(key+'_%j.out')),
              '--error='+str(dest/'logs'/(key+'_%j.err')),str(dest/'build_job.sh'),str(root),str(dest),key]
            dry=r.b.command(args[:1]+['--test-only']+args[1:])
            if dry.returncode:raise RuntimeError('Compiler-job dry run rejected: '+dry.stderr.strip())
            payload=dict(key=key,kind='compiler',scope='smoke',indices=[],name=name,time=time.time(),command=args)
            intent=dest/'jobs'/(key+'.intent.json');r.atomic(intent,payload)
            result=r.b.command(args)
            if result.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*',result.stdout):
                raise RuntimeError('Uncertain compiler submission; intent retained, rerun status/resume')
            payload['job']=result.stdout.strip().split(';')[0];r.atomic(dest/'jobs'/(key+'.json'),payload);intent.unlink()
            print('Submitted compiler repair '+payload['job']+' (16G, two CPUs).')
            print('After successful build and validation, the three-gene smoke workflow resumes automatically.')

def run_job(root,key):
    r=native(root);cfg=validate_base(root,r);dest=target(root)
    if HERE!=dest.resolve():raise RuntimeError('Run the installed compiler repair')
    if os.environ.get('SLURM_JOB_ACCOUNT')!='pi-dfreedman' or os.environ.get('SLURM_JOB_PARTITION')!='caslake':
        raise RuntimeError('Wrong compiler-job account/partition')
    job=os.environ['SLURM_JOB_ID'];p=dest/'jobs'/(key+'.json')
    payload=r.b.read(p if p.exists() else dest/'jobs'/(key+'.intent.json'))
    seen=dest/'jobs'/(key+'.seen.json')
    if payload.get('job',job)!=job or (seen.exists() and r.b.read(seen)['job']!=job):raise RuntimeError('Duplicate compiler job')
    r.atomic(seen,dict(job=job))
    with r.b.lock(root/'.launch.lock'),r.b.lock(root/'.smoke_controller.lock'):
        isolated(root,r,cfg)
        if not (dest/'DONE.json').exists():
            if (root/'environment/ENV_READY.json').exists():raise RuntimeError('Environment unexpectedly already certified')
            subprocess.check_call(['bash',str(dest/'build_slider.sh'),str(root),str(dest)])
            from environment_support import certify_environment
            certify_environment(root,r.b)
            record=r.b.read(root/'environment/ENV_READY.json')
            for p in (dest/'PROVENANCE.json',dest/'SOURCE_PATCH.diff'):
                record['sha256'][str(p)]=sha(p)
                record['file_stats'][str(p)]=dict(size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns)
            r.atomic(root/'environment/ENV_READY.json',record)
            r.atomic(dest/'DONE.json',dict(time=time.time(),job=job,config_sha256=sha(root/'config.json'),
              provenance_sha256=sha(dest/'PROVENANCE.json'),environment_sha256=sha(root/'environment/ENV_READY.json')))
        r.verify_environment(root,r.b)
        print('PASS: compiled slider package and actual L=1 fit validated; cached expression/QC and model code unchanged.',flush=True)
        r.launch(root,cfg,'smoke',resume=True)

def status(root):
    r=native(root);validate_base(root,r);dest=target(root)
    print('Compiler repair: '+str(dest))
    if dest.exists():
        for name in ('DONE.json','ERROR.json'):
            if (dest/name).exists():print(name+': '+(dest/name).read_text())
        names={j['name'] for j in r.b.jobs(dest)}
        for row in r.b.queue():
            if row['name'] in names:print(row['job']+' '+row['state']+' '+row['reason'])
    if (root/'smoke_ERROR.json').exists():
        print('Native status below includes the earlier preparation error until successful repair resumes the smoke workflow.')
    r.status(root)

def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=('start','resume','status','job'));p.add_argument('--key');a=p.parse_args()
    if not socket.gethostname().split('.')[0].startswith('midway3-'):raise RuntimeError('Run on Midway3')
    root=ROOT.resolve()
    try:
        if a.action in ('start','resume'):start(root)
        elif a.action=='status':status(root)
        else:run_job(root,a.key)
    except Exception as e:
        if a.action=='job':
            r=native(root);r.atomic(target(root)/'ERROR.json',dict(job=os.environ.get('SLURM_JOB_ID'),error=str(e),time=time.time()))
        raise
if __name__=='__main__':main()
