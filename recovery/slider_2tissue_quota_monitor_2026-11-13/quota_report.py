"""Poll RCC quota on a login node; compute jobs only read a fresh shared report."""
import contextlib, hashlib, json, os, re, socket, subprocess, sys, time, uuid
from pathlib import Path
sys.dont_write_bytecode=True

REPORT_DIR=Path('/home/wdenault/slider_2tissue_quota_monitor_2026-11-13')
ROOT=Path('/project2/mstephens/wdenault/susie_mix_2tissue')
QUOTA_COMMAND='/project2/rcc/rupat/bin/quota.py'
INTERVAL=300
MAX_AGE=900

def atomic(path,record):
    path=Path(path)
    tmp=path.with_name(path.name+'.tmp.'+str(os.getpid()))
    with tmp.open('w') as f:
        json.dump(record,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(path))

def numbers(report):
    # Distinguish project2 from another filesystem with the same group name.
    active=False;found=[];lines=report.splitlines()
    for i,line in enumerate(lines):
        if '>>> Capacity Filesystem:' in line:
            active=bool(re.search(r'>>> Capacity Filesystem:\s+project2\s+\(GPFS\)',line))
        if active and re.match(r'^\s*mstephens\s+blocks\s+\(group\)',line):
            value=lines[i+1] if i+1<len(lines) else ''
            m=re.match(r'^\s*files\s+\(group\)\s+(\d+)\s+(\d+)\s+(\d+)(?:\s|$)',value)
            if not m:raise RuntimeError('project2/mstephens file quota is incomplete')
            found.append(tuple(map(int,m.groups())))
    if len(found)!=1:raise RuntimeError('Expected one project2/mstephens group file quota; found '+str(len(found)))
    used,soft,hard=found[0]
    if not 0<soft<=hard or used<0:raise RuntimeError('Invalid group file-quota limits')
    return used,soft,hard

def as_text(value):
    return value.decode(errors='replace') if isinstance(value,bytes) else (value or '')

def refresh_once():
    if os.environ.get('SLURM_JOB_ID'):
        raise RuntimeError('Quota polling must run on the login node, outside Slurm')
    report='';stderr='';rc=None;error=''
    try:
        result=subprocess.run([QUOTA_COMMAND,'--verbose=yes'],stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE,universal_newlines=True,timeout=60)
        report=result.stdout;stderr=result.stderr;rc=result.returncode
        if rc!=0:raise RuntimeError('RCC quota command exited '+str(rc))
        used,soft,hard=numbers(report)
    except (OSError,subprocess.SubprocessError,RuntimeError) as exc:
        report=as_text(getattr(exc,'stdout',None)) or report
        stderr=as_text(getattr(exc,'stderr',None)) or stderr
        error=str(exc)
        if stderr.strip():error+='; '+stderr.strip()[-2000:]
        elif report.strip():error+='; '+report.strip()[-2000:]
        elif rc==0:error+='; RCC returned an empty report'
    record=dict(schema=1,ok=not bool(error),checked=time.time(),host=socket.gethostname(),
                command=QUOTA_COMMAND,filesystem='project2',group='mstephens',
                report=report,stderr=stderr,returncode=rc)
    if error:record['error']=error
    else:record.update(used=used,soft=soft,hard=hard,
                       report_sha256=hashlib.sha256(report.encode()).hexdigest())
    # A failed query replaces any prior success, so consumers do not use old
    # good news after we have observed a service failure.
    atomic(REPORT_DIR/'live_quota.json',record)
    return record

def read_current(now=None):
    path=REPORT_DIR/'live_quota.json'
    try:record=json.loads(path.read_text())
    except (OSError,ValueError) as exc:
        raise RuntimeError('Login-node quota report unavailable: '+str(exc))
    if not isinstance(record,dict):raise RuntimeError('Quota report must be a JSON object')
    if (record.get('schema')!=1 or record.get('command')!=QUOTA_COMMAND or
        record.get('filesystem')!='project2' or record.get('group')!='mstephens'):
        raise RuntimeError('Unexpected quota report identity')
    checked=record.get('checked')
    if not isinstance(checked,(int,float)) or isinstance(checked,bool):
        raise RuntimeError('Invalid quota report timestamp')
    age=(time.time() if now is None else now)-checked
    if not 0<=age<MAX_AGE:raise RuntimeError('Login-node quota report is stale or dated in the future; restart its monitor')
    if record.get('ok') is not True:
        raise RuntimeError('Login-node quota query failed: '+str(record.get('error','unknown error')))
    report=record.get('report','')
    if not isinstance(report,str):raise RuntimeError('Quota report text is missing')
    if hashlib.sha256(report.encode()).hexdigest()!=record.get('report_sha256'):
        raise RuntimeError('Quota report checksum mismatch')
    counts=numbers(report)
    if counts!=tuple(record.get(k) for k in ('used','soft','hard')):
        raise RuntimeError('Quota report counts disagree with the saved report')
    return record

@contextlib.contextmanager
def lock(path):
    import fcntl
    with Path(path).open('a') as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield

def monitor_active():
    try:
        with lock(REPORT_DIR/'monitor.lock'):return False
    except BlockingIOError:return True

def monitor(token):
    with lock(REPORT_DIR/'monitor.lock'):
        atomic(REPORT_DIR/'monitor.json',dict(pid=os.getpid(),host=socket.gethostname(),token=token,started=time.time()))
        while not (ROOT/'COMPLETE.json').exists():
            x=refresh_once()
            message=('used %d; soft headroom %d; hard headroom %d'%(x['used'],x['soft']-x['used'],x['hard']-x['used'])
                     if x['ok'] else x['error'])
            print(time.strftime('%Y-%m-%d %H:%M:%S UTC',time.gmtime())+' '+message,flush=True)
            time.sleep(INTERVAL)
        print('Two-tissue workflow complete; quota monitor exiting.',flush=True)

def start():
    if os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Start the quota monitor from your RCC login terminal')
    if (ROOT/'COMPLETE.json').exists():raise RuntimeError('The workflow already has COMPLETE.json')
    with lock(REPORT_DIR/'monitor_start.lock'):
        if monitor_active():
            read_current()
            print('Login-node quota monitor is already active; its report is fresh.',flush=True)
            return
        x=refresh_once()
        if not x['ok']:raise RuntimeError(x['error'])
        token=uuid.uuid4().hex
        with (REPORT_DIR/'quota_monitor.log').open('ab') as log:
            child=subprocess.Popen([sys.executable,'-u',str(REPORT_DIR/'quota_report.py'),'monitor',token],
                                   stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,
                                   cwd=str(REPORT_DIR),start_new_session=True,close_fds=True)
        # Require acknowledgement from this detached process, not an old PID file.
        deadline=time.monotonic()+10
        while time.monotonic()<deadline:
            p=REPORT_DIR/'monitor.json'
            if p.exists() and json.loads(p.read_text()).get('token')==token and monitor_active():
                print('Detached quota monitor started on '+socket.gethostname()+'; PID '+str(child.pid)+'.',flush=True)
                print('Log: '+str(REPORT_DIR/'quota_monitor.log'),flush=True)
                return
            if child.poll() is not None:break
            time.sleep(.2)
        raise RuntimeError('Quota monitor did not acknowledge startup; inspect quota_monitor.log before resubmitting')

if __name__=='__main__':
    try:
        if sys.argv[1:]==['start']:start()
        elif len(sys.argv)==3 and sys.argv[1]=='monitor':monitor(sys.argv[2])
        elif sys.argv[1:]==['check']:
            x=read_current();print('Quota report from '+x['host']+': '+str({k:x[k] for k in ('checked','used','soft','hard')}))
        else:raise RuntimeError('Usage: quota_report.py start|check|monitor TOKEN')
    except Exception as exc:
        print('STOP: '+str(exc),file=sys.stderr,flush=True);sys.exit(1)
