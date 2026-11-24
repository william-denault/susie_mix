"""Resume SQUAREM, then apply only the existing reviewed slider cleanup plan."""
import json, os, socket, subprocess, sys, time, uuid
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
PAYLOAD=HERE/'payload/slider_2tissue_quota_monitor_2026-11-13'
sys.path.insert(0,str(PAYLOAD))
import recover as r

MONITOR=Path('/home/wdenault/slider_2tissue_quota_monitor_2026-11-13')
ROOT=r.ROOT
CLEAN=r.CLEAN
ARCHIVE=r.ARCHIVE
EXPECTED_FILES=2663744
REPAIR_STATE=ROOT/'repairs/quota_resume_2026-11-13'

def install_payload():
    mapping=r.manifest((PAYLOAD/'SHA256SUMS').read_bytes())
    r.verify_tree(PAYLOAD,mapping)
    if MONITOR.is_symlink():raise RuntimeError('Monitor bundle directory is a symlink')
    files=dict(mapping);files['SHA256SUMS']=r.sha(PAYLOAD/'SHA256SUMS')
    # Check every existing path before installing any missing files. Never
    # overwrite a different installed bundle, logs or submission receipts.
    for name,digest in files.items():
        p=MONITOR/name
        for parent in p.parents:
            if parent==MONITOR.parent:break
            if parent.is_symlink():raise RuntimeError('Symlink in installed bundle path: '+str(parent))
        if p.is_symlink() or (p.exists() and (not p.is_file() or r.sha(p)!=digest)):
            raise RuntimeError('Existing monitor bundle differs: '+str(p))
    for name in files:
        p=MONITOR/name
        if not p.exists():r.write(p,(PAYLOAD/name).read_bytes())
    r.verify_tree(MONITOR,files)

def check_plan():
    plan=r.read(ARCHIVE/'PLAN.json')
    if (plan.get('project')!=str(r.PROJECT) or plan.get('progress')!=196 or
        plan.get('keep_all_directories') is not True or
        plan.get('protected_iterations')!='023 and later' or
        plan.get('summary',{}).get('files')!=EXPECTED_FILES or
        not 0<plan.get('summary',{}).get('logical_bytes',0)<6*1024**3):
        raise RuntimeError('Cleanup plan differs from the reviewed 2,663,744-file plan')
    fingerprint=r.sha(ARCHIVE/'PLAN.json');p=HERE/'plan_fingerprint.json'
    if p.exists() and r.read(p)['sha256']!=fingerprint:
        raise RuntimeError('Cleanup PLAN.json changed since this launcher started')
    if not p.exists():r.atomic(p,dict(sha256=fingerprint,files=EXPECTED_FILES))
    return fingerprint

def accounting(job):
    text=r.scheduler_read(['sacct','-n','-X','-j',job,'--format=JobIDRaw,JobName%64,State,ExitCode','-P'])
    found=[x.strip().split('|') for x in text.splitlines() if x.strip() and x.strip().split('|')[0]==job]
    if len(found)>1:raise RuntimeError('Ambiguous accounting for job '+job)
    return found[0] if found else None

def wait_job(job,name):
    if not str(job).isdigit():raise RuntimeError('Invalid job ID in receipt')
    deadline=time.monotonic()+48*3600;last=None;last_note=0
    while True:
        info=accounting(job)
        if info:
            if len(info)<4 or info[1]!=name:raise RuntimeError('Unexpected job identity: '+str(info))
            state=info[2].split()[0].rstrip('+')
            if state=='COMPLETED' and info[3]=='0:0':return
            if state in ('COMPLETED','FAILED','TIMEOUT','CANCELLED','OUT_OF_MEMORY','NODE_FAIL',
                         'BOOT_FAIL','DEADLINE','PREEMPTED','REVOKED'):
                raise RuntimeError('Job '+job+' did not succeed: '+str(info))
        else:state='ACCOUNTING_PENDING'
        if time.monotonic()>=deadline:raise RuntimeError('Still waiting for job '+job+' after 48 hours; no successor submitted')
        if state!=last or time.monotonic()-last_note>=300:
            print('Waiting for '+name+' '+job+': '+state,flush=True);last=state;last_note=time.monotonic()
        time.sleep(60)

def cleanup_complete():
    p=ARCHIVE/'COMPLETE.json'
    if not p.exists():return False
    x=r.read(p)
    if (x.get('current_restart_verified') is not True or x.get('directories_removed')!=0 or
        x.get('protected_iterations')!='023 and later' or
        x.get('summary',{}).get('files')!=EXPECTED_FILES or
        x.get('summary',{}).get('removed')!=EXPECTED_FILES):
        raise RuntimeError('Cleanup completion certificate does not match the reviewed scope')
    return True

def cleanup_matches(row):
    return (row['name']=='slider_archive_cleanup' and row['workdir']==str(CLEAN) and
            row['command'].split()==[str(CLEAN/'cleanup_job'),str(CLEAN),'apply'])

def submit_cleanup():
    check_plan()
    if cleanup_complete():return None
    expected=r.manifest((PAYLOAD/'cleanup_update/SHA256SUMS').read_bytes())
    r.verify_tree(CLEAN,expected)
    receipt=HERE/'cleanup_submission.json';pending=HERE/'cleanup_pending.json'
    if receipt.exists():
        saved=r.read(receipt)
        if not str(saved.get('job','')).isdigit():raise RuntimeError('Invalid cleanup submission receipt')
        if pending.exists():
            if saved.get('command')!=r.read(pending).get('command'):
                raise RuntimeError('Cleanup acknowledgement disagrees with pending submission')
            pending.unlink()
        return str(saved['job'])
    deadline=time.monotonic()+24*3600
    while True:
        rows=r.queue()
        active=[x for x in rows if x['name']=='slider_archive_cleanup']
        if active:
            if len(active)!=1 or not cleanup_matches(active[0]):
                raise RuntimeError('Another cleanup job exists; refusing a duplicate')
            job=active[0]['job']
            record=dict(job=job,adopted=True,time=time.time(),queue_identity=active[0])
            if pending.exists():record['command']=r.read(pending)['command']
            r.atomic(receipt,record)
            if pending.exists():pending.unlink()
            print('Following already submitted cleanup '+job,flush=True);return job
        if pending.exists():
            raise RuntimeError('Cleanup submission was not acknowledged; retain cleanup_pending.json and inspect accounting')
        if len(rows)<300:break
        if time.monotonic()>=deadline:raise RuntimeError('No free user job slot for cleanup within 24 hours')
        print('Waiting for a free user job slot before cleanup submission.',flush=True);time.sleep(60)
    (CLEAN/'logs').mkdir(exist_ok=True)
    command=['sbatch','--parsable','--exclude=midway2-0003,midway2-0011','--chdir='+str(CLEAN),
             '--output='+str(CLEAN/'logs/apply_%j.out'),'--error='+str(CLEAN/'logs/apply_%j.err'),
             str(CLEAN/'cleanup_job'),str(CLEAN),'apply']
    r.atomic(pending,dict(command=command,time=time.time(),plan_sha256=r.sha(ARCHIVE/'PLAN.json')))
    response=r.output(command).strip().split(';')[0]
    if not response.isdigit():raise RuntimeError('Ambiguous cleanup submission acknowledgement; retain pending marker')
    r.atomic(receipt,dict(job=response,command=command,time=time.time()))
    pending.unlink();print('Submitted reviewed cleanup '+response,flush=True)
    return response

def coordinate(token):
    with r.lock(HERE/'coordinator.lock'):
        r.atomic(HERE/'coordinator.json',dict(pid=os.getpid(),host=socket.gethostname(),token=token,started=time.time()))
        try:
            check_plan()
            subprocess.check_call([sys.executable,'-u',str(MONITOR/'quota_report.py'),'start'])
            receipt=MONITOR/'repair_submission.json'
            if not receipt.exists():
                subprocess.check_call([sys.executable,'-u',str(MONITOR/'recover.py'),'retry'])
            job=str(r.read(receipt)['job'])
            wait_job(job,'slide_quota_repair')
            if not (REPAIR_STATE/'INSTALLED.json').exists() or not (REPAIR_STATE/'CONTINUED.json').exists():
                raise RuntimeError('Repair completed without installation and continuation certificates')
            continuation=r.read(REPAIR_STATE/'CONTINUED.json')
            if not str(continuation.get('job','')).isdigit():raise RuntimeError('Invalid SQUAREM continuation certificate')
            print('Repair succeeded; SQUAREM controller '+str(continuation['job'])+' was submitted.',flush=True)
            cleanup=submit_cleanup()
            if cleanup:wait_job(cleanup,'slider_archive_cleanup')
            if not cleanup_complete():raise RuntimeError('Cleanup job ended without a valid completion certificate')
            r.atomic(HERE/'DONE.json',dict(finished=time.time(),repair_job=job,cleanup_job=cleanup,
                     squarem_continuation=continuation['job'],archived_files=EXPECTED_FILES,
                     directories_removed=0,protected_iterations='023 and later'))
            print('Full repair and reviewed cleanup completed. SQUAREM continues independently.',flush=True)
        except Exception as exc:
            r.atomic(HERE/'ERROR.json',dict(time=time.time(),error=str(exc)))
            raise

def active():
    try:
        with r.lock(HERE/'coordinator.lock'):return False
    except BlockingIOError:return True

def start():
    if os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Start from the RCC login terminal')
    with r.lock(HERE/'start.lock'):
        if (HERE/'DONE.json').exists():print('Full repair already completed; inspect DONE.json.');return
        if active():print('The full repair coordinator is already running; see full_repair.log.');return
        install_payload();check_plan()
        token=uuid.uuid4().hex
        with (HERE/'full_repair.log').open('ab') as log:
            child=subprocess.Popen([sys.executable,'-u',str(HERE/'full_repair.py'),'coordinate',token],
                stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,cwd=str(HERE),
                start_new_session=True,close_fds=True)
        deadline=time.monotonic()+10
        while time.monotonic()<deadline:
            p=HERE/'coordinator.json'
            if p.exists() and r.read(p).get('token')==token and active():
                print('Started detached full repair coordinator PID '+str(child.pid)+'. This is not a Slurm job ID.')
                print('Log: '+str(HERE/'full_repair.log'));return
            if child.poll() is not None:break
            time.sleep(.2)
        raise RuntimeError('Coordinator did not acknowledge startup; inspect full_repair.log')

def status():
    for label,path in [('Coordinator',HERE/'coordinator.json'),('Repair',MONITOR/'repair_submission.json'),
                       ('Cleanup',HERE/'cleanup_submission.json'),('Completed',HERE/'DONE.json')]:
        if path.exists():print(label+': '+json.dumps(r.read(path),sort_keys=True))
    if (HERE/'ERROR.json').exists() and not (HERE/'DONE.json').exists():
        print('Last coordinator error: '+(HERE/'ERROR.json').read_text())
    report=MONITOR/'live_quota.json'
    if report.exists():
        x=r.read(report);print('Quota report: age %.0f seconds; valid query: %s'%(time.time()-x.get('checked',0),x.get('ok')))
    for path in [HERE/'full_repair.log']:
        if path.exists():
            with path.open('rb') as f:f.seek(max(0,path.stat().st_size-12000));lines=f.read().decode(errors='replace').splitlines()
            print('\nLatest coordinator log:\n'+'\n'.join(lines[-20:]))

if __name__=='__main__':
    try:
        if sys.argv[1:]==['start']:start()
        elif sys.argv[1:]==['status']:status()
        elif len(sys.argv)==3 and sys.argv[1]=='coordinate':coordinate(sys.argv[2])
        else:raise RuntimeError('Usage: full_repair.py start|status|coordinate TOKEN')
    except Exception as exc:
        print('STOP: '+str(exc),file=sys.stderr,flush=True)
        detail=getattr(exc,'stderr',None)
        if detail:print(detail,file=sys.stderr,flush=True)
        sys.exit(1)
