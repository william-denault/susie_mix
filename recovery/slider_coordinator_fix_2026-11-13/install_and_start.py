"""Update only the stopped full-repair coordinator; follow repair 50156272."""
import hashlib, importlib.util, os, subprocess, sys
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
TARGET=Path('/home/wdenault/slider_full_repair_2026-11-13')
REPAIR_JOB='50156272'

def digest(data):return hashlib.sha256(data).hexdigest()
def mapping(data):return dict((name,h) for h,name in (x.split('  ',1) for x in data.decode().splitlines()))

def verify():
    old=(HERE/'baseline_SHA256SUMS').read_bytes();new=(HERE/'replacement_SHA256SUMS').read_bytes()
    if TARGET.is_symlink():raise RuntimeError('Coordinator directory is a symlink')
    current=(TARGET/'SHA256SUMS').read_bytes()
    if current not in (old,new):raise RuntimeError('Coordinator manifest differs from both reviewed versions')
    oldmap=mapping(old);newmap=mapping(new)
    if set(oldmap)!=set(newmap) or any(oldmap[k]!=newmap[k] for k in oldmap if k!='full_repair.py'):
        raise RuntimeError('Invalid coordinator-only replacement manifest')
    replacement=(HERE/'replacement/full_repair.py').read_bytes()
    if digest(replacement)!=newmap['full_repair.py']:raise RuntimeError('Replacement coordinator checksum differs')
    for name,h in oldmap.items():
        p=TARGET/name
        if p.is_symlink() or not p.is_file() or digest(p.read_bytes()) not in (h,newmap[name]):
            raise RuntimeError('Unreviewed coordinator file: '+name)
    return old,new,replacement

def load():
    spec=importlib.util.spec_from_file_location('full_repair',str(TARGET/'full_repair.py'))
    f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f);return f

def main():
    if os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Run from the RCC login terminal')
    verify();f=load();r=f.r
    with r.lock(TARGET/'start.lock'),r.lock(TARGET/'coordinator.lock'):
        old,new,replacement=verify()
        receipt=r.read(f.MONITOR/'repair_submission.json')
        if str(receipt.get('job'))!=REPAIR_JOB:
            raise RuntimeError('Expected the existing repair '+REPAIR_JOB+'; no new job will be submitted')
        backup=TARGET/'coordinator_fix_2026-11-13'
        for name in ('full_repair.py','SHA256SUMS'):
            source=TARGET/name;saved=backup/('original_'+name)
            if not saved.exists():r.write(saved,source.read_bytes())
        r.write(TARGET/'full_repair.py',replacement)
        r.write(TARGET/'SHA256SUMS',new)
        verify()
        print('Coordinator updated. Following existing repair '+REPAIR_JOB+'; no repair resubmitted.',flush=True)
    subprocess.check_call(['bash',str(TARGET/'start_full_repair.sh')])

if __name__=='__main__':
    try:main()
    except Exception as exc:
        print('STOP: '+str(exc),file=sys.stderr,flush=True);sys.exit(1)
