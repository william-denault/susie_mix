#!/usr/bin/env bash
#SBATCH --job-name=empty_em_008_014
#SBATCH --partition=caslake
#SBATCH --qos=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
# Midway3 only. No SSH. No jobs submitted by this script.
# Preview: bash ~/clean_empty_em_midway3.sh
# Apply only if the old EM is idle on both clusters. Do not relaunch during cleanup.
# sbatch --chdir="$HOME" --output="$HOME/empty_em_%j.log" ~/clean_empty_em_midway3.sh --apply
# --apply checks the Midway3 queue, NOT the Midway2 queue. It enforces retirement,
# workflow locks, the Dec 18 audit bounds, and a verified backup in Midway3 HOME.
set -eo pipefail
umask 077
if type module >/dev/null 2>&1; then module load R/4.2.0; fi
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec python3 -B -u - "$@" <<'PY'
import calendar
import argparse
import contextlib
import gzip
import socket
import tarfile
import tempfile
import csv
import functools
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import time
from collections import Counter

root = Path('/project2/mstephens/wdenault/susie_mix')
base = root / 'results_slide_prior_em'
branch = root / 'workflows/slider_online_015_025'
device = None
# Exclude files created or touched after the RCC audit, even with a backdated mtime.
audit_time = calendar.timegm((2026, 12, 18, 9, 13, 0))
cutoff = min(time.time(), audit_time) - 14 * 86400
uid = os.getuid() if hasattr(os, 'getuid') else None
rscript = shutil.which('Rscript')
suffixes = {'original':'COMPLETE.rds',
            'rolling':'COMPLETE.before_rolling_retirement.rds',
            'storage':'COMPLETE.before_storage_retirement.rds'}
worker = re.compile(r'worker_([0-9]+)_[0-9]+\.(out|err)')
gene = re.compile(r'[A-Za-z0-9_.-]+_[0-9]+_restart_[0-9]+\.(out|err)')

def info(p, kind=stat.S_ISREG):
    try:
        s = p.lstat()
    except FileNotFoundError:
        return None
    if s.st_dev == device and kind(s.st_mode):
        return s

def directory(p):
    return info(p, stat.S_ISDIR)

def nonempty(p):
    s = info(p)
    return s if s and s.st_size else None

def record(p):
    if not nonempty(p):
        return {}
    try:
        data = json.loads(p.read_text(encoding='utf-8'))
        return data if isinstance(data, dict) else {}
    except ValueError:
        return {}

@functools.lru_cache(None)
def check_roll(n):
    parent = base/'rolling_cleanup_inplace'
    run = parent/('before_%03d' % n)
    if not directory(parent) or not directory(run):
        return 'no rolling cleanup folder before %03d' % n
    done = record(run/'COMPLETE.json')
    if (done.get('iteration') != n or done.get('keep') != [n-1,n]
            or done.get('prior_history_preserved') is not True):
        return 'missing/mismatched rolling COMPLETE.json before %03d' % n
    plan = record(run/'plan.json')
    expected = [base/('iteration_%03d' % i) for i in range(n-1)]
    directories = run/'directories.csv'
    if (plan.get('current') != n or plan.get('project') != str(root)
            or plan.get('directories') != list(map(str,expected))
            or not nonempty(directories) or not isinstance(plan.get('inputs'),dict)
            or plan['inputs'].get('directories.csv') != hashlib.sha256(directories.read_bytes()).hexdigest()):
        return 'missing/mismatched rolling plan before %03d' % n
    with directories.open(encoding='utf-8-sig', newline='') as f:
        if [row.get('directory') for row in csv.DictReader(f)] != list(map(str,expected)):
            return 'rolling directory list mismatch before %03d' % n
    return ''

# A retired certificate describes historical files. Validate the preserved
# metadata and the pooled checksum, without requiring the retired fits.
R_CHECK = r"""
a <- commandArgs(TRUE)
d <- a[1]
cert <- readRDS(a[2])
files <- c("priors.csv","settings.rds","manifest.csv","grid.csv")
s <- cert$key$frozen
if(!is.character(s) || !setequal(names(s),files) ||
   !identical(unname(s[files]),unname(tools::md5sum(file.path(d,files)))))
    stop("frozen input checksum mismatch")
if(!identical(unname(cert$pooled_md5), unname(tools::md5sum(file.path(d,"recovery/parallel/pooled.rds")))))
    stop("pooled.rds checksum mismatch")
g <- read.csv(file.path(d,"manifest.csv"),stringsAsFactors=FALSE)$gene
if(!length(g) || anyNA(g) || anyDuplicated(g) || !identical(g,cert$genes))
    stop("manifest gene mismatch")
"""

def check_r(d, cert):
    if not rscript:
        return 'NO_R'
    paths = [d/name for name in ('priors.csv','settings.rds','manifest.csv','grid.csv',
                                 'recovery/parallel/pooled.rds')]
    for path in paths:
        if not nonempty(path):
            return 'missing ' + path.name
    result = subprocess.run([rscript,'--vanilla','-',str(d),str(cert)], input=R_CHECK,
                            stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True)
    if result.returncode:
        lines = (result.stderr.strip() or 'R verification failed').splitlines()
        return next((line for line in lines if line.startswith('Error')),lines[-1])[:140]
    return 'ok'

def assess(d, par, i):
    issues = []
    p = d/'online_retirement.json'
    online = record(p)
    if not online:
        issues.append('missing or invalid online_retirement.json')
    elif online.get('workflow') != str(branch):
        issues.append('online workflow mismatch')
    elif (online.get('history_preserved') is not True or
          type(online.get('before_iteration')) is not int or online['before_iteration'] < i+2):
        issues.append('online history/iteration mismatch')
    end = min(cutoff, info(p).st_mtime) if nonempty(p) else cutoff
    present = [k for k,v in suffixes.items() if os.path.lexists(str(par/v))]
    if len(present)!=1 or not nonempty(par/suffixes[present[0]]):
        return '+'.join(present) or 'none', end, issues+['missing, empty or conflicting certificates']
    kind = present[0]
    retired = d/'storage_retired.json'
    if kind != 'original':
        data = record(retired)
        n = data.get('before_iteration')
        if (data.get('policy') != 'two full checkpoints' or type(n) is not int
                or not max(6,i+2) <= n <= 40 or data.get('history_preserved') is not True
                or data.get('full_results_retired') is not True):
            issues.append('missing/mismatched rolling storage_retired.json')
        else:
            end = min(end, info(retired).st_mtime)
            reason = check_roll(n)
            if reason:
                issues.append(reason)
    elif os.path.lexists(str(retired)):
        issues.append('original certificate alongside storage retirement')
    status = check_r(d,par/suffixes[kind])
    if status!='ok':
        issues.append(status)
    return kind, end, issues


# Audit of 18 December. Permit fewer empties for a restart, never more.
# The nonempty stdout and stderr counts must match separately for every iteration.
expected = {i: ('rolling' if i <= 12 else 'original',
                16015 if i == 8 else 18313, 36501, 18238) for i in range(8, 15)}
removed = 0

def require(condition, why):
    if not condition:
        raise RuntimeError(why)

def identity(s):
    return (s.st_dev, s.st_ino)

def stamp(s):
    return (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns,
            s.st_uid, s.st_gid, s.st_mode, s.st_nlink)

def named_file(p):
    s = nonempty(p)
    require(s, 'Missing, linked or empty record: '+str(p))
    return stamp(s)

def flags():
    for p in (base/'parallel_pending_submission.txt', branch/'pending_submission.json',
              branch/'ERROR.json'):
        require(not os.path.lexists(str(p)), 'Resolve pending workflow state first: '+str(p))

def queue(array_ids):
    # Request the local cluster. An error or an unparseable record is fatal.
    env = os.environ.copy()
    env.pop('SLURM_CLUSTERS', None)
    out = subprocess.check_output(
        ['squeue','--noheader','--array','--states=all','--user=wdenault','--format=%i|%F|%200j|%T|%Z'],
        universal_newlines=True,timeout=60,env=env)
    for line in out.splitlines():
        if not line.strip():
            continue
        row = [x.strip() for x in line.split('|')]
        require(len(row)==5 and all(row[:4]), 'Unrecognized queue output: '+line)
        jid, array_id, name, state, work = row
        if jid == os.environ.get('SLURM_JOB_ID') and name == 'empty_em_008_014':
            continue
        if state in ('COMPLETED','CANCELLED','FAILED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY',
                     'PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'):
            continue
        if (array_id in array_ids or jid.split('_')[0] in array_ids or
                work.startswith((str(base),str(branch))) or
                name.startswith(('slide_inplace_', 'slide_parallel_', 'slide_online_', 'slide_mb_',
                                 'slide_recover_', 'slide_expanded_', 'slide_roll_', 'slide_partial_',
                                 'slide_storage_', 'slide_next_', 'em_slide_prior', 'em_susie_slide',
                                 'resume_slide', 'recover_slide', 'slide_prior_em'))):
            raise RuntimeError('Check this old EM job before cleanup: '+line)

def acquire_locks(stack):
    import fcntl
    held = {}
    for p in (branch/'.launch.lock',branch/'.controller.lock',base/'.prepare.lock'):
        if p.name=='.launch.lock' and not os.path.lexists(str(p)):
            continue
        s = info(p)
        require(s and s.st_uid==uid and s.st_nlink==1, 'Missing or unsafe lock: '+str(p))
        fd = os.open(str(p),os.O_RDONLY|os.O_NOFOLLOW|os.O_NONBLOCK)
        stack.callback(os.close,fd)
        require(identity(os.fstat(fd))==identity(s),'Lock changed: '+str(p))
        fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
        held[p] = identity(s)
    return held

def certificate(i, guards):
    d = base/('iteration_%03d'%i)
    par = d/'recovery/parallel'
    batches = par/'batches'
    for p in (d,d/'recovery',par,batches):
        require(directory(p),'Unsafe or missing folder: '+str(p))
    kind, end, issues = assess(d,par,i)
    require(not issues,'Iteration %03d held: %s'%(i,', '.join(issues)))
    require(kind==expected[i][0],'Certificate changed in '+str(d))
    for p in (par/suffixes[kind],par/'pooled.rds',d/'online_retirement.json',
              d/'settings.rds',d/'manifest.csv',d/'priors.csv',d/'grid.csv'):
        guards[p] = named_file(p)
    if kind!='original':
        p = d/'storage_retired.json'
        guards[p]=named_file(p)
        history=base/'rolling_cleanup_inplace'/('before_%03d'%record(p)['before_iteration'])
        for name in ('COMPLETE.json','plan.json','directories.csv'):
            guards[history/name] = named_file(history/name)
    require(info(d/'online_retirement.json').st_mtime <= cutoff,
            'Retirement less than 14 days old at the audit: '+str(d))
    return batches,end

def inspect(folder, pattern, job, end, c, closed):
    selection = []
    with os.scandir(str(folder)) as files:
        for f in files:
            match = pattern.fullmatch(f.name)
            if not match:
                continue
            s=os.lstat(f.path)
            require(stat.S_ISREG(s.st_mode) and s.st_dev==device and s.st_uid==uid and
                    s.st_nlink==1 and s.st_mtime<=end and
                    (pattern is not worker or match.group(1)==job),
                    'Changed or ineligible log: '+f.path)
            if s.st_size:
                c[match.groups()[-1]]+=1
            else:
                require(s.st_ctime <= audit_time and s.st_mtime <= closed,
                        'Empty log changed after closure or audit: '+f.path)
                c['empty']+=1
                selection.append((f.name,stamp(s)))
    return sorted(selection)

def inventory():
    groups, guards, ids = [], {}, set()
    print('  ITER      EMPTY   OUT+ KEPT   ERR+ KEPT')
    # The legacy planner refuses to run on any iteration except the latest.
    history = base/'prior_history.csv'
    guards[history] = named_file(history)
    with history.open(encoding='utf-8-sig', newline='') as source:
        latest = max(int(r['iteration']) for r in csv.DictReader(source))
    require(latest > 14, 'Prior history has not advanced beyond iteration 014.')
    for i in sorted(expected):
        _,cap,out,err = expected[i]
        batches,end=certificate(i,guards)
        counts=Counter()
        for b in sorted(batches.iterdir()):
            if not b.name.startswith('batch_'):
                continue
            require(directory(b) and re.fullmatch(r'batch_[A-Za-z0-9_-]+',b.name),
                    'Unexpected batch: '+str(b))
            reg=b/'array_job_id.txt'
            state={p:named_file(p) for p in (reg,b/'closed.rds')}
            job=reg.read_text().strip()
            require(re.fullmatch('[0-9]+',job),'Invalid array registration: '+str(reg))
            require(job not in ids, 'Duplicate batch job ID: '+job)
            ids.add(job)
            closed=info(b/'closed.rds').st_mtime
            require(closed <= cutoff, 'Recent batch closure: '+str(b))
            for folder,pattern in ((b,worker),(b/'gene_logs',gene)):
                if pattern is gene and not os.path.lexists(str(folder)):
                    continue
                require(directory(folder),'Invalid log folder: '+str(folder))
                folder_id=identity(folder.lstat())
                selection=inspect(folder,pattern,job,end,counts,closed)
                if selection:
                    groups.append((folder,folder_id,state,selection))
        print('%6.3d  %9s  %10s  %10s'%(i,format(counts['empty'],','),
                                      format(counts['out'],','),format(counts['err'],',')))
        require(counts['empty']<=cap and counts['out']==out and counts['err']==err,
                'Counts differ from the approved preview in iteration %03d. Rerun preview v2.'%i)
    return groups,guards,ids

def members(groups):
    for folder,_,_,files in groups:
        prefix=folder.relative_to(root).as_posix()+'/'
        for name,s in files:
            yield prefix+name,s

def archive(groups):
    home=Path.home().resolve()
    require(home!=root and root not in home.parents,'Choose a home outside the project.')
    fd,name=tempfile.mkstemp(prefix='empty_em_008_014_'+time.strftime('%Y%m%d_%H%M%S_'),
                             suffix='.tar.gz',dir=str(home))
    path=Path(name)
    print('Saving empty file names and metadata to',path)
    with os.fdopen(fd,'wb') as raw:
        with tarfile.open(fileobj=raw,mode='w:gz',format=tarfile.PAX_FORMAT,compresslevel=3) as tar:
            for rel,s in members(groups):
                item=tarfile.TarInfo(rel)
                item.mode=stat.S_IMODE(s[7]) & 0o777
                item.uid,item.gid=s[5],s[6]
                item.mtime=s[3]//1000000000
                tar.addfile(item)  # Regular zero-byte members only.
                tar.members.clear()
        raw.flush()
        os.fsync(raw.fileno())
    # Persist the directory entry as well as the contents before any unlink.
    homefd = os.open(str(home), os.O_DIRECTORY | os.O_RDONLY)
    try:
        os.fsync(homefd)
    finally:
        os.close(homefd)
    saved=stamp(path.lstat())
    with gzip.open(str(path),'rb') as raw:
        with tarfile.open(fileobj=raw,mode='r|') as tar:
            for rel,s in members(groups):
                entry=tar.next()
                require(entry and entry.isreg() and entry.size==0 and entry.name==rel
                        and entry.mtime==s[3]//1000000000 and entry.uid==s[5] and entry.gid==s[6]
                        and entry.mode==(stat.S_IMODE(s[7]) & 0o777),
                        'Archive member mismatch: '+rel)
                tar.members.clear()
            require(tar.next() is None,'Unexpected archive member')
        while raw.read(65536):
            pass  # Read through the gzip checksum.
    require(stamp(path.lstat())==saved,'Archive changed during verification')
    print('Verified backup:',path)
    return path,saved

@contextlib.contextmanager
def anchored(folder, folder_id):
    # Never follow a replacement symlink, including in intermediate folders.
    mode=os.O_DIRECTORY|os.O_NOFOLLOW|os.O_RDONLY
    with contextlib.ExitStack() as stack:
        fd=os.open(str(root),mode)
        stack.callback(os.close,fd)
        for part in folder.relative_to(root).parts:
            fd=os.open(part,mode,dir_fd=fd)
            stack.callback(os.close,fd)
            require(os.fstat(fd).st_dev==device,'Mount changed: '+str(folder))
        require(identity(os.fstat(fd))==folder_id,'Folder changed: '+str(folder))
        yield fd

def unlink_empty(fd,name,before):
    import fcntl
    target=os.open(name,os.O_RDONLY|os.O_NOFOLLOW|os.O_NONBLOCK,dir_fd=fd)
    try:
        fcntl.flock(target,fcntl.LOCK_EX|fcntl.LOCK_NB)
        s=os.fstat(target)
        require(stat.S_ISREG(s.st_mode) and s.st_size==0 and s.st_uid==uid and
                s.st_nlink==1 and s.st_dev==device and stamp(s)==before and
                stamp(os.stat(name,dir_fd=fd,follow_symlinks=False))==before,
                'Log changed, keeping '+name)
        os.unlink(name,dir_fd=fd)
    finally:
        os.close(target)

def run(apply):
    global device,removed
    import pwd
    require(sys.platform=='linux' and pwd.getpwuid(uid).pw_name=='wdenault',
            'Use the wdenault account on Midway.')
    require(socket.gethostname().split('.')[0].startswith('midway3-') or
            os.environ.get('SLURM_CLUSTER_NAME','').lower() == 'midway3',
            'Run on a Midway3 login or compute node.')
    device=root.lstat().st_dev
    require(root.resolve()==root and all(directory(p) for p in (root,base,root/'workflows',branch)),
            'Project path is missing or redirected.')
    require(rscript,'Load R first, for example module load R/4.2.0')
    print('APPLY' if apply else 'PREVIEW',base)
    print('Only iterations 008-014. Local queue check only. Keep legacy EM idle on both clusters.')
    flags()
    queue(set())
    with contextlib.ExitStack() as stack:
        held=acquire_locks(stack) if apply else {}
        groups,guards,ids=inventory()
        queue(ids)
        total=sum(len(g[3]) for g in groups)
        print('Selected {:,} empty logs. All nonempty files and directories stay in place.'.format(total))
        if not total or not apply:
            print('No files changed.')
            return
        require(total<=125893,'Exceeds the December 18 audited maximum')
        last=0.0
        backup=None
        def guard(force=False):
            nonlocal last
            if not force and time.monotonic()-last<60:
                return
            flags()
            for p,key in held.items():
                require(identity(p.lstat())==key,'Lock path changed: '+str(p))
            for p,key in guards.items():
                require(named_file(p)==key,'Workflow record changed: '+str(p))
            if backup:
                require(stamp(backup[0].lstat())==backup[1],'Backup changed')
            queue(ids)
            last=time.monotonic()
        guard(True)
        backup=archive(groups)
        guard(True)
        for folder,key,state,files in groups:
            guard()
            for p,value in state.items():
                require(named_file(p)==value,'Batch registration changed: '+str(p))
            require(stamp(backup[0].lstat()) == backup[1], 'Backup changed.')
            with anchored(folder,key) as fd:
                for name,before in files:
                    guard()
                    unlink_empty(fd,name,before)
                    removed+=1
                    if removed%25000==0:
                        print('Removed {:,} of {:,} empty logs'.format(removed,total))
                leftovers=set(os.listdir(fd)).intersection(name for name,_ in files)
                require(not leftovers,'Log names reappeared in '+str(folder))
        guard(True)
        require(removed==total,'Count mismatch')
        print('Checking all seven iterations again...')
        remaining,_,_=inventory()
        require(not remaining, 'Empty logs remain or reappeared. Check before resuming.')
        guard(True)
        print('DONE: removed {:,} empty log files. Backup: {}'.format(removed,backup[0]))
        print('Recheck the group file quota. Other project activity can change it.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Preview only unless --apply is given.',allow_abbrev=False)
    parser.add_argument('--apply',action='store_true',help='On Midway3, archive, verify and unlink only the audited empty logs. Use only with legacy EM idle on both clusters.')
    args=parser.parse_args()
    try:
        run(args.apply)
    except (Exception,KeyboardInterrupt) as exc:
        print('STOPPED after {:,} removals: {}'.format(removed,exc),file=sys.stderr)
        print('Keep any backup. Check the reported issue before rerunning.',file=sys.stderr)
        sys.exit(1)
PY
