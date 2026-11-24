#!/usr/bin/env bash
# Preview by default. Run on Midway2; the separate Midway3 L=1 scan may continue.
set -euo pipefail
python3 - "$@" <<'PY'
"""Remove only obsolete recovery attempts, lock files and iteration PLINK scratch.

Python >=3.6, base R, and Slurm. No job submission/cancellation, recursive directory
removal, code changes, or fitted-result removal. --apply explicitly enables unlink.
"""
import argparse
import contextlib
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import sqlite3
import stat
import subprocess
import sys
import tarfile
import tempfile
import time

PROJECT = Path('/project2/mstephens/wdenault/susie_mix')
WORKFLOW = 'workflows/slider_online_015_025'
FIRST, LAST = 1, 23
ITERATIONS = frozenset('iteration_%03d'%i for i in range(FIRST,LAST+1))

R_CHECK = r'''
a <- commandArgs(TRUE)
project <- normalizePath(a[1], winslash="/", mustWork=TRUE)
b <- file.path(project,"workflows/slider_online_015_025")
sf <- file.path(b,"state.rds")
before <- unname(tools::md5sum(sf))
s <- readRDS(sf)
p <- read.csv(file.path(b,"stages.csv"),stringsAsFactors=FALSE)
progress <- read.csv(file.path(b,"progress.csv"))$stage
stopifnot(length(s$stage)==1L, is.finite(s$stage),
          identical(as.integer(progress),as.integer(s$stage)),
          !anyDuplicated(p$stage), all(c("stage","iteration","directory") %in% names(p)),
          is.data.frame(s$latest), nrow(s$latest)==18263L,
          all(c("gene","path","priors") %in% names(s$latest)),
          !anyNA(s$latest[c("gene","path","priors")]), !anyDuplicated(s$latest$gene),
          any(p$iteration==23L), all(p$stage[p$iteration<=23L] <= s$stage))
paths <- unique(c(s$latest$path,s$latest$priors))
guards <- file.path(b,c("state.rds","model.rds","progress.csv","stages.csv",
                        "config.json","frozen_inputs.json","seed/READY.json"))
nr <- p[p$stage==s$stage+1L,,drop=FALSE]
stopifnot(nrow(nr)<=1L)
if(nrow(nr)) {
  stopifnot(nr$iteration>=25L)
  f <- file.path(b,nr$directory,"input.rds")
  if(file.exists(f)) {
    x <- readRDS(f)
    stopifnot(x$stage==s$stage+1L, is.data.frame(x$warm), nrow(x$warm)>0L,
              all(c("path","priors") %in% names(x$warm)),
              !anyNA(x$warm[c("path","priors")]),
              identical(x$previous_state_md5,before))
    paths <- unique(c(paths,x$warm$path,x$warm$priors))
    guards <- c(guards,f)
  }
} else stopifnot(s$stage==max(p$stage), max(p$iteration)>=25L)
stopifnot(all(file.exists(paths)),all(file.exists(guards)))
paths <- normalizePath(paths,winslash="/",mustWork=TRUE)
old <- file.path(project,"results_slide_prior_em",sprintf("iteration_%03d",1:23))
for(d in old) if(any(startsWith(paths,paste0(d,"/"))))
  stop("Current warm starts still depend on ",d)
# The publisher still reads old batch histories. Check their presence, retain all.
for(j in which(p$stage<=s$stage)) {
  h <- file.path(b,p$directory[j],"history.csv")
  if(!file.exists(h)) stop("Missing committed batch history: ",h)
}
stopifnot(identical(before,unname(tools::md5sum(sf))))
cat("STAGE\t",s$stage,"\n",sep="")
for(f in paths) cat("PATH\t",f,"\n",sep="")
for(f in normalizePath(guards,winslash="/",mustWork=TRUE)) cat("GUARD\t",f,"\n",sep="")
'''


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def safe_path(root, relative):
    """Reject links at every component, traversal, and mounted target subtrees."""
    relative = Path(relative)
    if relative.anchor or '..' in relative.parts:
        raise RuntimeError('Invalid relative path: '+str(relative))
    p = root
    device = root.stat().st_dev
    for part in relative.parts:
        p = p / part
        s = p.lstat()
        if stat.S_ISLNK(s.st_mode) or getattr(p,'is_junction',lambda:False)():
            raise RuntimeError('Link in cleanup path: '+str(p))
        if s.st_dev != device:
            raise RuntimeError('Different filesystem in cleanup path: '+str(p))
    if root.resolve() not in p.resolve().parents:
        raise RuntimeError('Cleanup path escaped the project: '+str(p))
    return p


def selected(relative):
    parts = Path(relative).parts
    if Path(relative).anchor or '..' in parts: return False
    if len(parts)<4 or parts[0]!='results_slide_prior_em': return False
    if parts[1] not in ITERATIONS: return False
    if parts[2]=='temp_plink': return True
    if len(parts)!=5 or parts[2]!='recovery': return False
    return ((parts[3]=='attempts' and parts[4].endswith('.rds')) or
            (parts[3]=='gene_locks' and parts[4].endswith('.lock')))


def informed_job_names(project):
    """Allow only the separately configured informed workflow, with isolated paths."""
    branch = project/'workflows/slider_prior_informed_em'
    cfg = json.loads((branch/'config.json').read_text())
    if Path(cfg['source']).resolve()!=project or not re.fullmatch(r'[a-f0-9]{6}',cfg['id']):
        raise RuntimeError('Cannot verify the separate informed-prior workflow identity')
    root = project/'results_slide_prior_informed_em'
    if root.resolve()!=root:
        raise RuntimeError('The informed-prior results directory is redirected')
    with (branch/'stages.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    if not rows: raise RuntimeError('Empty informed-prior stage plan')
    for row in rows:
        for key in ('directory','results_dir'):
            target = (branch/row[key]).resolve()
            if root not in target.parents:
                raise RuntimeError('Informed-prior job paths overlap another workflow: '+str(target))
    return {'slide_informed_c_'+cfg['id'],'slide_informed_f_'+cfg['id']}


def queue_guard(output,allowed=()):
    for line in output.splitlines():
        if not line.strip(): continue
        fields = [x.strip() for x in line.split('|')]
        if len(fields)!=4: raise RuntimeError('Unrecognized squeue response')
        jid,name,state,reason = fields
        if name in allowed: continue
        relevant = name.startswith(('slide_','em_susie_slide','em_slide_prior',
                                    'recover_slide','resume_slide'))
        if relevant and not (state=='PENDING' and reason.strip('()')=='JobHeldUser'):
            raise RuntimeError('Old slider jobs must be finished or user-held: '+line)


def check_queue():
    out = subprocess.check_output(['squeue','-r','-u',os.environ['USER'],'-h',
                                   '-o','%i|%100j|%T|%r'],
                                  universal_newlines=True,timeout=60)
    # Do not block a separate active analysis just because it also starts 'slide_'.
    # Legacy slide_inplace jobs and unknown/mismatched informed IDs still block.
    names = [line.split('|')[1].strip() for line in out.splitlines() if len(line.split('|'))==4]
    allowed = informed_job_names(PROJECT.resolve()) if any(name.startswith('slide_informed_') for name in names) else set()
    queue_guard(out,allowed)


@contextlib.contextmanager
def locks(project):
    import fcntl
    handles = []
    try:
        for rel in (WORKFLOW+'/.controller.lock','results_slide_prior_em/.prepare.lock'):
            p = project / rel
            if not p.exists():
                if rel.endswith('.controller.lock'): raise RuntimeError('Missing controller lock')
                continue
            p = safe_path(project,rel)
            h = p.open('r'); handles.append(h)
            fcntl.flock(h.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield
    finally:
        for h in reversed(handles): h.close()


def restart_check(project):
    out = subprocess.check_output([os.environ.get('RSCRIPT','Rscript'),'--vanilla','-',str(project)],
                                  input=R_CHECK,universal_newlines=True,timeout=300)
    guards, paths, stage = {}, [], None
    for line in out.splitlines():
        k,v = line.split('\t',1)
        if k=='STAGE': stage=int(v)
        elif k=='PATH': paths.append(v)
        elif k=='GUARD': guards[v]=sha(v)
        else: raise RuntimeError('Unexpected restart-check output')
    if stage is None or not paths or not guards: raise RuntimeError('Incomplete restart check')
    branch = project / WORKFLOW
    cfg = json.loads((branch/'config.json').read_text())
    if Path(cfg['source']).resolve()!=project or int(cfg['source_iteration'])!=14:
        raise RuntimeError('Unexpected online EM workflow identity')
    frozen = json.loads((branch/'frozen_inputs.json').read_text())
    for rel,wanted in frozen.items():
        p = (branch/rel).resolve()
        if project not in p.parents or sha(p)!=wanted:
            raise RuntimeError('Frozen workflow input differs: '+str(p))
        guards[str(p)] = wanted
    print('Verified committed stage %d; current warm starts exist and exclude 001-023.'%stage,flush=True)
    return guards


def verify_guards(guards):
    for path,wanted in guards.items():
        if sha(path)!=wanted: raise RuntimeError('Restart metadata changed: '+path)


def stamp(s):
    return (s.st_size,s.st_mtime_ns,str(s.st_dev),str(s.st_ino))


def inventory(project,db):
    db.execute('CREATE TABLE files(path TEXT PRIMARY KEY,iteration INTEGER,size INTEGER,mtime INTEGER,dev TEXT,ino TEXT,removed INTEGER DEFAULT 0)')
    for i in range(FIRST,LAST+1):
        idir = project/'results_slide_prior_em'/('iteration_%03d'%i)
        if not idir.exists():
            print('iteration_%03d: absent; skipped'%i,flush=True); continue
        safe_path(project,idir.relative_to(project))
        marker = safe_path(project,(idir/'online_retirement.json').relative_to(project))
        rec = json.loads(marker.read_text())
        if (rec.get('history_preserved') is not True or int(rec.get('before_iteration',-1))<i+2 or
                Path(rec.get('workflow','')).resolve()!=(project/WORKFLOW).resolve()):
            raise RuntimeError('Iteration is not certified retired: '+str(idir))
        count, size, retained = 0, 0, 0
        for tail in ('recovery/attempts','recovery/gene_locks','temp_plink'):
            base = idir/tail
            if not os.path.lexists(str(base)): continue
            safe_path(project,base.relative_to(project))
            def walk_error(err): raise err
            for directory,dirs,files in os.walk(str(base),followlinks=False,onerror=walk_error):
                for name in dirs: safe_path(project,(Path(directory)/name).relative_to(project))
                for name in files:
                    p = safe_path(project,(Path(directory)/name).relative_to(project))
                    s = p.lstat(); rel = p.relative_to(project).as_posix()
                    if not stat.S_ISREG(s.st_mode): raise RuntimeError('Non-regular target: '+str(p))
                    if not selected(rel):
                        retained += 1
                        continue
                    db.execute('INSERT INTO files(path,iteration,size,mtime,dev,ino) VALUES(?,?,?,?,?,?)',
                               (rel,i)+stamp(s))
                    count+=1; size+=s.st_size
        db.commit()
        print('iteration_%03d: %9d files, %10.2f MiB'%(i,count,size/2**20),flush=True)
        if retained: print('  Retained %d files outside the .rds/.lock filename rules.'%retained,flush=True)


def remove_files(project,db,check):
    removed = 0
    for i in range(FIRST,LAST+1):
        check()
        for rel,size,mtime,dev,ino in db.execute('SELECT path,size,mtime,dev,ino FROM files WHERE iteration=? AND removed=0 ORDER BY path',(i,)):
            if not selected(rel): raise RuntimeError('Manifest path outside authorized cleanup scope: '+rel)
            p = safe_path(project,rel); s = p.lstat()
            if not stat.S_ISREG(s.st_mode) or stamp(s)!=(size,mtime,dev,ino):
                raise RuntimeError('Target changed after inventory: '+rel)
            p.unlink()  # Only this inventoried regular file. Never remove a directory.
            db.execute('UPDATE files SET removed=1 WHERE path=?',(rel,))
            removed+=1
            if removed%5000==0:
                db.commit(); check(); print('Removed {:,} files...'.format(removed),flush=True)
        db.commit()
    return removed


def snapshot_priors(project,dest):
    root = project/'results_slide_prior_em'
    wanted = ['grid.csv','prior_history.csv','prior_history_long.csv',
              'online_latest_priors.csv','iteration_summary.csv']
    payload = {}
    for name in wanted:
        p = safe_path(project,(root/name).relative_to(project))
        payload[p.relative_to(project).as_posix()] = p.read_bytes()
    import io
    archive = dest/'prior_snapshot.tar.gz'
    with tarfile.open(str(archive),'w:gz') as out:
        for rel,data in payload.items():
            info = tarfile.TarInfo(rel); info.size=len(data)
            out.addfile(info,io.BytesIO(data))
    with tarfile.open(str(archive),'r:gz') as saved:
        if set(saved.getnames())!=set(payload): raise RuntimeError('Prior archive members differ')
        for rel,data in payload.items():
            if saved.extractfile(rel).read()!=data: raise RuntimeError('Prior archive verification failed')
    (dest/'prior_snapshot.sha256').write_text(sha(archive)+'  prior_snapshot.tar.gz\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--apply',action='store_true',help='Permanently remove the selected obsolete scratch files')
    args = parser.parse_args()
    if sys.platform!='linux' or not socket.gethostname().split('.')[0].startswith('midway2-'):
        raise RuntimeError('Run this script on Midway2 so squeue can see the old EM jobs. The L=1 scan may continue on Midway3.')
    project = PROJECT.resolve(strict=True)
    check_queue()
    with locks(project):
        guards = restart_check(project)
        checked = [0.0]
        def check(force=False):
            if force or time.monotonic()-checked[0]>=60:
                check_queue(); verify_guards(guards); checked[0]=time.monotonic()
        check(True)
        # One manifest, not one new receipt per deleted file.
        with tempfile.TemporaryDirectory(prefix='slider_scratch_inventory_') as temp:
            db = sqlite3.connect(str(Path(temp)/'manifest.sqlite'))
            try:
                inventory(project,db)
                n,size = db.execute('SELECT COUNT(*),COALESCE(SUM(size),0) FROM files').fetchone()
                print('\nSelected {:,} files ({:.2f} GiB logical size); all directories are retained.'.format(n,size/2**30),flush=True)
                check(True)
                if not args.apply:
                    print('PREVIEW ONLY: no analysis files changed. Use --apply to remove these file families.')
                    return
                if not n:
                    print('Nothing remains to remove.'); return
                dest = project.parent/'susie_mix_archives'
                dest.mkdir(exist_ok=True)
                if dest.is_symlink(): raise RuntimeError('Archive destination is a symlink')
                dest = Path(tempfile.mkdtemp(prefix='slider_scratch_001_023_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=str(dest)))
                snapshot_priors(project,dest)
                db.close()
                import shutil
                shutil.copyfile(str(Path(temp)/'manifest.sqlite'),str(dest/'manifest.sqlite'))
                db = sqlite3.connect(str(dest/'manifest.sqlite'))
                print('Verified prior snapshot and removal manifest: '+str(dest),flush=True)
                check(True)
                count = remove_files(project,db,check)
                check(True); restart_check(project)
                (dest/'DONE.json').write_text(json.dumps(dict(removed=count,first=FIRST,last=LAST,
                    current_restart_rechecked=True,all_directories_retained=True,time=time.time()),indent=2)+'\n')
                print('DONE: removed {:,} obsolete files; current restart rechecked. Audit: {}'.format(count,dest),flush=True)
            finally:
                db.close()


if __name__=='__main__':
    try: main()
    except (Exception,KeyboardInterrupt) as exc:
        print('STOP: '+str(exc),file=sys.stderr)
        print('No jobs were changed. After an interruption, rerunning inventories only remaining files.',file=sys.stderr)
        sys.exit(1)
PY
