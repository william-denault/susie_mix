"""Fix only the Slurm launcher path, preserve state, then resume installed code."""
import argparse
import contextlib
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import time
import uuid

HERE=Path(__file__).resolve().parent
ROOT=Path('/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_2026-11-19')
CODE='repairs/l1_susie_resume_2026-11-19'
FIX='launch_path_fix_2026-11-19'
FILES=('job.sh','EXECUTION_SHA256SUMS','SHA256SUMS')

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def encode(x):return (json.dumps(x,sort_keys=True,indent=2)+'\n').encode()
def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with temporary.open('wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    os.replace(str(temporary),str(path))
@contextlib.contextmanager
def lock(path):
    import fcntl
    with path.open('a') as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB);yield
def verify(folder,manifest):
    for line in Path(manifest).read_text().splitlines():
        digest,name=line.split('  ',1);p=folder/name
        if p.is_symlink() or folder.resolve() not in p.resolve().parents or sha(p)!=digest:
            raise RuntimeError('Changed/missing file: '+str(p))
def idle(root,cfg):
    result=subprocess.run(['squeue','--noheader','--array','--states=all','--user',os.environ['USER'],
      '--format=%100j|%T'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=120)
    if result.returncode:raise RuntimeError('Cannot verify queue: '+result.stderr.strip())
    terminal={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}
    for line in result.stdout.splitlines():
        if not line.strip():continue
        fields=[x.strip() for x in line.split('|')]
        if len(fields)!=2:raise RuntimeError('Invalid queue response')
        if fields[0].startswith('l1_'+cfg['id']+'_') and fields[1] not in terminal:
            raise RuntimeError('This run still has active jobs; wait. No job was stopped.')
def check_identity(root,code,receipt):
    state=read(code/'install_state.json');cfg=read(root/'config.json')
    if cfg['root']!=str(root.resolve()) or sha(root/'config.json')!=(root/'CONFIG_SHA256').read_text().strip():
        raise RuntimeError('Run configuration changed')
    if state['config_sha256']!=sha(root/'config.json') or state['baseline_manifest_sha256']!=sha(root/'code/SHA256SUMS'):
        raise RuntimeError('Original run identity changed')
    if receipt['state_sha256']!=sha(code/'install_state.json'):raise RuntimeError('Install audit changed')
    return cfg
def apply(root,interrupt_after=None):
    code=root/CODE;backup=code/FIX
    verify(HERE,HERE/'SHA256SUMS')
    if (backup/'DONE.json').exists():
        verify(code,HERE/'after/SHA256SUMS')
        receipt=read(code/'INSTALL_DONE.json');check_identity(root,code,receipt)
        if receipt['code_sha256']!=sha(code/'SHA256SUMS') or receipt['execution_sha256']!=sha(code/'EXECUTION_SHA256SUMS'):
            raise RuntimeError('Launch-fix receipt changed')
        print('Launch-path fix already installed.');return
    with lock(root/'.launch.lock'),lock(root/'.full_controller.lock'):
        if not (backup/'PLAN.json').exists():
            verify(code,HERE/'before/SHA256SUMS')
            for name in FILES:
                if (code/name).read_bytes()!=(HERE/'before'/name).read_bytes():raise RuntimeError('Unexpected original '+name)
            receipt=read(code/'INSTALL_DONE.json');cfg=check_identity(root,code,receipt)
            if receipt['code_sha256']!=sha(code/'SHA256SUMS') or receipt['execution_sha256']!=sha(code/'EXECUTION_SHA256SUMS'):
                raise RuntimeError('Original code receipt differs')
            idle(root,cfg)
            for name in FILES+('INSTALL_DONE.json',):write(backup/'before'/name,(code/name).read_bytes())
            write(backup/'PLAN.json',encode(dict(time=time.time(),before={name:sha(backup/'before'/name) for name in FILES+('INSTALL_DONE.json',)})))
        plan=read(backup/'PLAN.json')
        for name,value in plan['before'].items():
            if sha(backup/'before'/name)!=value:raise RuntimeError('Hotfix backup changed')
        before_receipt=read(backup/'before/INSTALL_DONE.json')
        cfg=check_identity(root,code,before_receipt);idle(root,cfg)
        # Resume an interrupted four-file update, without accepting unrelated changes.
        for line in (HERE/'before/SHA256SUMS').read_text().splitlines():
            digest,name=line.split('  ',1);p=code/name
            if name in FILES:
                if p.read_bytes() not in ((HERE/'before'/name).read_bytes(),(HERE/'after'/name).read_bytes()):raise RuntimeError('Unexpected partial patch: '+name)
            elif p.is_symlink() or sha(p)!=digest:raise RuntimeError('Unrelated code changed: '+name)
        if (code/'SHA256SUMS').read_bytes() not in ((HERE/'before/SHA256SUMS').read_bytes(),(HERE/'after/SHA256SUMS').read_bytes()):
            raise RuntimeError('Unexpected partial manifest')
        after_receipt=dict(before_receipt,code_sha256=sha(HERE/'after/SHA256SUMS'),
          execution_sha256=sha(HERE/'after/EXECUTION_SHA256SUMS'),launch_path_fix=FIX)
        if read(code/'INSTALL_DONE.json') not in (before_receipt,after_receipt):raise RuntimeError('Unexpected partial receipt')
        for name in FILES:
            write(code/name,(HERE/'after'/name).read_bytes())
            if interrupt_after==name:raise RuntimeError('Injected interruption')
        write(code/'INSTALL_DONE.json',encode(after_receipt))
        verify(code,HERE/'after/SHA256SUMS')
        write(backup/'DONE.json',encode(dict(time=time.time(),manifest_sha256=sha(code/'SHA256SUMS'))))
    print('Fixed Slurm launcher path; fits, checkpoints, job history and retry counters unchanged.')
def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=('start','resume','status'));a=p.parse_args()
    if not socket.gethostname().split('.')[0].startswith('midway3-'):raise RuntimeError('Run on Midway3')
    root=ROOT.resolve();code=root/CODE;verify(HERE,HERE/'SHA256SUMS')
    if a.action!='status':apply(root)
    # Execute the installed installer, whose verified manifest now includes the fix.
    subprocess.check_call(['python3',str(code/'install.py'),'status' if a.action=='status' else 'resume'])
if __name__=='__main__':main()
