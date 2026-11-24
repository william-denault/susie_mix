"""Preserve an edited plot helper, restore its reviewed copy, retry one failed repair."""
import hashlib, importlib.util, json, os, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
FULL=Path('/home/wdenault/slider_full_repair_2026-11-13')
# Reuse v1's lock and receipts; switching launchers must not lose submission state.
STATE_HOME=Path('/home/wdenault/slider_plot_restore_2026-11-13')
FAILED_JOB='50153294'
PLOT='plot_convergence.R'

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def load_full():
    expected=(HERE/'full_bundle_SHA256SUMS').read_bytes()
    if (FULL/'SHA256SUMS').read_bytes()!=expected:raise RuntimeError('Full recovery bundle manifest changed')
    for line in expected.decode().splitlines():
        wanted,name=line.split('  ',1);p=FULL/name
        if p.is_symlink() or not p.is_file() or sha(p)!=wanted:raise RuntimeError('Full recovery bundle changed: '+name)
    spec=importlib.util.spec_from_file_location('full_repair',str(FULL/'full_repair.py'))
    f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
    return f

def keep(r,path,data):
    if path.is_symlink() or (path.exists() and path.read_bytes()!=data):
        raise RuntimeError('Existing backup differs; refusing to replace it: '+str(path))
    if not path.exists():r.write(path,data)
    if path.read_bytes()!=data:raise RuntimeError('Backup verification failed: '+str(path))

def preserve_repair_log(f,state):
    r=f.r;log=f.MONITOR/('logs/repair_'+FAILED_JOB+'.err')
    if log.is_symlink() or (log.exists() and not log.is_file()):
        raise RuntimeError('Previous repair log is not a regular file: '+str(log))
    data=log.read_bytes() if log.exists() else None
    digest=hashlib.sha256(data).hexdigest() if data is not None else None
    message='Installed file differs from reviewed versions: '+str(f.ROOT/'code'/PLOT)
    literal_match=data is not None and message in data.decode(errors='replace')
    if data is not None:
        keep(r,state/('repair_'+FAILED_JOB+'_'+digest[:16]+'.err'),data)
    r.atomic(state/'repair_log_review.json',dict(path=str(log),present=data is not None,
        sha256=digest,bytes=len(data) if data is not None else None,
        historical_literal_match=literal_match,time=time.time()))
    # A historical log is diagnostic evidence, not proof of current code state.
    # restore_plot independently verifies every protected file before mutation.
    print('Previous repair log '+('preserved' if data is not None else 'unavailable')+
          '; checking installed runtime files directly.',flush=True)

def restore_plot(f,state):
    r=f.r;code=f.ROOT/'code'
    base=r.manifest((HERE/'runtime_baseline_SHA256SUMS').read_bytes())
    wanted=base[PLOT];replacement=(HERE/PLOT).read_bytes()
    if hashlib.sha256(replacement).hexdigest()!=wanted:raise RuntimeError('Supplied plotting helper differs from reviewed baseline')
    # Check everything except this one plotting helper before making changes.
    r.verify_tree(code,{k:v for k,v in base.items() if k!=PLOT})
    current_manifest=(code/'SHA256SUMS').read_bytes();mapping=r.manifest(current_manifest)
    if set(mapping)!=set(base) or any(mapping[k]!=base[k] for k in base if k!=PLOT):
        raise RuntimeError('Installed runtime manifest has other changes; no restoration performed')
    plot=code/PLOT
    if plot.is_symlink() or (plot.exists() and not plot.is_file()):raise RuntimeError('Plot helper is not a regular file')
    print('Verified '+str(len(base)-1)+' other protected runtime files. Plot checksum: '+
          (r.sha(plot) if plot.exists() else 'missing')+'; reviewed: '+wanted,flush=True)
    if code.is_symlink():raise RuntimeError('Code directory is a symlink')
    analysis=f.ROOT/'analysis'
    if analysis.is_symlink() or (analysis.exists() and not analysis.is_dir()):
        raise RuntimeError('Analysis path is not a normal directory')
    if (f.REPAIR_STATE/'PLAN.json').exists() or (f.REPAIR_STATE/'INSTALLED.json').exists():
        raise RuntimeError('Recovery already progressed beyond this plotting check; inspect its checkpoint')
    guards={str(f.ROOT/n):r.sha(f.ROOT/n) for n in ('state.json','config.json','minibatch_config.json',
                'prior_history.csv','evaluation_history.csv','ERROR.json')}
    error=r.read(f.ROOT/'ERROR.json')
    if not error.get('error','').startswith('Three attempts exhausted; no gene skipped:'):
        raise RuntimeError('The analysis error differs from the reviewed quota failure')
    record=state/'RESTORED.json';original=plot.read_bytes() if plot.exists() else None
    if record.exists():
        review=r.read(record)
        if original!=replacement:raise RuntimeError('Plot helper changed again after restoration')
        for path,digest in review['guards'].items():
            if r.sha(path)!=digest:raise RuntimeError('Checkpoint changed since restoration: '+path)
        r.verify_tree(code,base)
        print('Plot helper already restored; using the preserved backup.',flush=True)
        return
    # Persist review metadata before replacement, so interrupted restoration is
    # replayed using the original backup instead of losing the user's version.
    reviewfile=state/'plot_review.json'
    if reviewfile.exists():
        review=r.read(reviewfile)
        if (None if original is None else hashlib.sha256(original).hexdigest()) not in (review['original_sha256'],wanted):
            raise RuntimeError('Plot helper changed during interrupted restoration')
        backup=state/'original_plot_convergence.R'
        if review['original_sha256'] is not None:
            if not backup.exists() or sha(backup)!=review['original_sha256']:raise RuntimeError('Original plot backup is missing or changed')
            original=backup.read_bytes()
        else:original=None
    else:
        review=dict(original_sha256=hashlib.sha256(original).hexdigest() if original is not None else None,
                    restored_sha256=wanted,guards=guards,time=time.time())
        if original is not None:keep(r,state/'original_plot_convergence.R',original)
        keep(r,state/'original_code_SHA256SUMS',current_manifest)
        r.atomic(reviewfile,review)
    for path,digest in review['guards'].items():
        if r.sha(path)!=digest:raise RuntimeError('Checkpoint changed during restoration: '+path)
    if original is not None:
        user_copy=analysis/('plot_convergence_user_'+review['original_sha256'][:16]+'.R')
        keep(r,user_copy,original)
        print('Preserved your plotting script: '+str(user_copy),flush=True)
    r.write(plot,replacement)
    # No validation is disabled: restore the expected manifest, preserving the
    # original copy above if its plotting-file row had also been edited.
    r.write(code/'SHA256SUMS',(HERE/'runtime_baseline_SHA256SUMS').read_bytes())
    r.verify_tree(code,base)
    for path,digest in review['guards'].items():
        if r.sha(path)!=digest:raise RuntimeError('Checkpoint changed during restoration: '+path)
    r.atomic(record,review)
    print('Restored the protected plotting helper. Fitting code and checkpoint unchanged.',flush=True)

def publish_receipt(f,state):
    r=f.r;ack=r.read(state/'SUBMITTED.json');job=str(ack.get('job',''))
    expected=[str(f.MONITOR/'repair_job'),str(f.MONITOR)]
    if not job.isdigit() or ack.get('command',[])[-2:]!=expected:
        raise RuntimeError('Invalid replacement repair acknowledgement')
    shared=f.MONITOR/'repair_submission.json'
    saved=r.read(shared)
    if str(saved.get('job'))==FAILED_JOB:
        keep(r,state/'failed_repair_submission.json',shared.read_bytes())
        r.atomic(shared,dict(job=job,time=ack['time'],replaces=FAILED_JOB))
    elif str(saved.get('job'))!=job:
        raise RuntimeError('Another repair submission appeared; refusing to overwrite it')
    pending=state/'submission_pending.json'
    if pending.exists():
        if r.read(pending)['command']!=ack['command']:raise RuntimeError('Submission marker differs from acknowledgement')
        pending.unlink()
    marker=f.HERE/'ERROR.json'
    if marker.exists():
        old=r.read(marker)
        if ('Job '+FAILED_JOB+' did not succeed:') in old.get('error',''):
            keep(r,state/'previous_full_repair_ERROR.json',marker.read_bytes());marker.unlink()
    print('Replacement repair '+job+' recorded; failed job '+FAILED_JOB+' remains archived.',flush=True)

def apply(f):
    r=f.r;state=STATE_HOME/'state'
    if not STATE_HOME.is_dir() or STATE_HOME.is_symlink():
        raise RuntimeError('Original plot-restore directory is missing or unsafe: '+str(STATE_HOME))
    state.mkdir(exist_ok=True)
    if os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Run this helper from the RCC login terminal')
    # The full coordinator must be stopped while its repair receipt is updated.
    with r.lock(STATE_HOME/'restore.lock'),r.lock(f.HERE/'coordinator.lock'),r.lock(f.MONITOR/'launcher.lock'):
        if (state/'SUBMITTED.json').exists():
            publish_receipt(f,state)
        else:
            if (state/'submission_pending.json').exists() or (f.MONITOR/'submission_pending.json').exists():
                raise RuntimeError('Unacknowledged submission exists; do not submit again')
            f.install_payload()
            receipt=f.MONITOR/'repair_submission.json'
            if str(r.read(receipt).get('job'))!=FAILED_JOB:raise RuntimeError('Expected failed repair '+FAILED_JOB)
            acct=f.accounting(FAILED_JOB)
            if not acct or acct[1:4]!=['slide_quota_repair','FAILED','1:0']:
                raise RuntimeError('Previous repair is not confirmed failed: '+str(acct))
            preserve_repair_log(f,state)
            r.require_idle(r.queue())
            subprocess.check_call([sys.executable,'-u',str(f.MONITOR/'quota_report.py'),'start'])
            r.check_quota(state)
            keep(r,state/'failed_repair_submission.json',receipt.read_bytes())
            # Same order as the production repair. Release these locks before
            # sbatch so a fast-starting repair cannot fail on a held lock.
            with r.lock(f.REPAIR_STATE/'repair.lock'),r.lock(f.ARCHIVE/'.cleanup.lock'),\
                 r.lock(f.ROOT/'.controller.lock'),r.lock(f.ROOT/'.launch.lock'):
                restore_plot(f,state)
            command=['sbatch','--parsable','--export=ALL','--exclude=midway2-0003,midway2-0011',
                     '--chdir='+str(f.MONITOR),'--output='+str(f.MONITOR/'logs/repair_%j.out'),
                     '--error='+str(f.MONITOR/'logs/repair_%j.err'),str(f.MONITOR/'repair_job'),str(f.MONITOR)]
            r.atomic(state/'submission_pending.json',dict(command=command,time=time.time()))
            answer=r.output(command).strip().split(';')[0]
            if not answer.isdigit():raise RuntimeError('Ambiguous repair submission; retain the pending marker')
            r.atomic(state/'SUBMITTED.json',dict(job=answer,command=command,time=time.time()))
            publish_receipt(f,state)
    # No scientific/checkpoint locks are held while the new job starts.
    subprocess.check_call(['bash',str(f.HERE/'start_full_repair.sh')])
    print('Full-repair coordinator relaunched; it will apply the existing cleanup only after repair succeeds.',flush=True)

if __name__=='__main__':
    try:apply(load_full())
    except Exception as exc:
        print('STOP: '+str(exc),file=sys.stderr,flush=True)
        detail=getattr(exc,'stderr',None)
        if detail:print(detail,file=sys.stderr,flush=True)
        sys.exit(1)
