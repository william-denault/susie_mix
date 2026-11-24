"""Resource-only adapter for the unchanged online-zero EM runtime."""
import contextlib, hashlib, importlib.util, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
DEFAULT_BRANCH=Path('/project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em')
TAG='memory24_2026-11-17'
PREVIOUS_TAG='memory32_2026-11-17'

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def read(p):return json.loads(Path(p).read_text())

def verify(folder,manifest):
    folder=Path(folder).resolve()
    for line in manifest.decode().splitlines():
        digest,name=line.split('  ',1);p=folder/name
        if p.is_symlink() or folder not in p.resolve().parents or sha(p)!=digest:
            raise RuntimeError('Changed file: '+str(p))

def verify_self():verify(HERE,(HERE/'SHA256SUMS').read_bytes())

def verify_previous_adapter(branch):
    previous=branch/'resource_controls'/PREVIOUS_TAG
    baseline=(HERE/'previous_adapter_SHA256SUMS').read_bytes()
    if previous.is_symlink() or branch not in previous.resolve().parents:
        raise RuntimeError('Unexpected previous resource adapter path')
    if not (previous/'SHA256SUMS').is_file():
        raise RuntimeError('This update requires the installed memory32 adapter')
    if (previous/'SHA256SUMS').read_bytes()!=baseline:
        raise RuntimeError('Installed memory32 adapter manifest differs from the reviewed version')
    verify(previous,baseline)

def load_runtime(branch,adapter=HERE):
    branch=Path(branch).resolve();cfg=read(branch/'config.json')
    if branch!=Path(cfg['source']).resolve()/'workflows/slider_prior_informed_em' or Path(cfg['branch']).resolve()!=branch:
        raise RuntimeError('Unexpected branch identity')
    if cfg.get('mode')!='online_from_zero' or cfg.get('rho')!=.8 or cfg.get('batch_size')!=300:
        raise RuntimeError('This resource adapter requires the online-from-zero run')
    baseline=(adapter/'baseline_SHA256SUMS').read_bytes()
    if (branch/'code/SHA256SUMS').read_bytes()!=baseline or cfg['bundle_sha256']!=hashlib.sha256(baseline).hexdigest():
        raise RuntimeError('Installed online runtime differs from the reviewed baseline')
    verify(branch/'code',baseline)
    sys.path.insert(0,str(branch/'code'))
    spec=importlib.util.spec_from_file_location('informed_memory_runtime',branch/'code/minibatch.py')
    mb=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mb;spec.loader.exec_module(mb)
    mb.verify_inputs(branch)
    if not (branch/'INITIALIZED.json').exists():raise RuntimeError('Wait for online initialization before installing')
    return mb

def registry(mb,branch):
    jobs={};counts={}
    for p in sorted((branch/'tasks').glob('task_*/submission.json')):
        sub=mb.read(p);task=sub['task'];job=sub['job']
        if not re.fullmatch(r'\d+',job) or job in jobs:raise RuntimeError('Invalid/duplicate registered array')
        if Path(task['directory']).resolve()!=p.parent.resolve():raise RuntimeError('Task directory mismatch')
        jobs[job]=task
        for gene in task['genes']:
            key=(int(task['stage']),gene);counts[key]=counts.get(key,0)+1
    return jobs,counts

def task_memory(branch,task,existing=False,mb=None):
    if task is None:return 16384
    if mb is None:raise RuntimeError('Runtime required for task memory selection')
    jobs,counts=registry(mb,branch)
    # Existing submissions include their own attempt; new submissions do not.
    threshold=2 if existing else 1
    return 49152 if any(counts.get((int(task['stage']),g),0)>=threshold for g in task['genes']) else 24576

def adapt(mb,adapter):
    adapter=Path(adapter).resolve()
    mb.RESOURCE_DIR=adapter
    mb.resource_memory=lambda branch,task:task_memory(branch,task,mb=mb)
    # Generated from the frozen submit function, changing only memory requests
    # and the controller entry point. Receipt and ambiguity handling are retained.
    exec(compile((adapter/'resource_submit.py').read_text(),str(adapter/'resource_submit.py'),'exec'),mb.__dict__)

def queue(mb):
    env=os.environ.copy();env['TZ']='UTC'
    raw=mb.queue_output(['squeue','--noheader','--array','--states=all','--user',os.environ['USER'],
                         '--format=%i|%F|%100j|%T|%r|%S|%m'],env)
    rows=[]
    for line in raw.splitlines():
        if not line.strip():continue
        fields=[x.strip() for x in line.split('|')]
        if len(fields)!=7:raise RuntimeError('Invalid resource queue response')
        jid,array,name,state,reason,start,memory=fields
        if state not in mb.TERMINAL:
            rows.append(dict(job=jid,array=array,name=name,state=state,reason=reason.strip('()'),start=start,memory=memory))
    if len({r['job'] for r in rows})!=len(rows):raise RuntimeError('Duplicate queue rows')
    return rows

def memory_mib(value):
    match=re.fullmatch(r'([0-9]+(?:\.[0-9]+)?)([KMGT]?)',value.upper())
    if not match:raise RuntimeError('Unexpected memory value: '+value)
    return int(round(float(match[1])*{'':1,'K':1/1024,'M':1,'G':1024,'T':1024**2}[match[2]]))

def check_workers(mb,branch,rows):
    worker=mb.names(mb.read(branch/'config.json'))[1];jobs,_=registry(mb,branch)
    for row in rows:
        if row['name']!=worker:continue
        match=re.fullmatch(r'(\d+)_(\d+)',row['job'])
        if not match or match[1] not in jobs or row['array']!=match[1]:raise RuntimeError('Unregistered worker '+row['job'])
        if not 1<=int(match[2])<=len(jobs[match[1]]['genes']):raise RuntimeError('Invalid array task index')
    return jobs

def command(args):
    return subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=120)

def release_journal(mb,record,get_queue,run=command):
    for p in sorted(record.glob('holds_*.json')):
        data=mb.read(p)
        if data.get('released'):continue
        current={r['job']:r for r in get_queue()}
        ids=[jid for jid in data['jobs'] if jid in current and current[jid]['name']==data['worker_name']
             and current[jid]['reason']=='JobHeldUser']
        # A job that started during the hold request is not resized, but its
        # temporary user-hold flag must still be cleared for future requeues.
        if ids:
            result=run(['scontrol','release',' '.join(ids)])
            if result.returncode:raise RuntimeError('Could not release temporary holds: '+result.stderr)
        current={r['job']:r for r in get_queue()}
        if any(jid in current and current[jid]['reason']=='JobHeldUser' for jid in ids):
            raise RuntimeError('Temporary worker holds still present; rerun start.sh')
        mb.atomic(p,dict(data,released=True))

def tune_pending(mb,branch,record,get_queue,run=command):
    cfg=mb.read(branch/'config.json');rows=get_queue();jobs=check_workers(mb,branch,rows)
    _,counts=registry(mb,branch)
    first_attempt={job:not any(counts.get((int(task['stage']),g),0)>=2 for g in task['genes']) for job,task in jobs.items()}
    candidates=[r['job'] for r in rows if r['name']==mb.names(cfg)[1] and r['state']=='PENDING'
                and r['reason'] not in ('JobHeldUser','JobHeldAdmin')
                and first_attempt[r['array']] and memory_mib(r['memory'])>24576]
    updated=0
    for offset in range(0,len(candidates),40):
        # Re-query before each bounded group. Existing user/admin holds are excluded.
        current={r['job']:r for r in get_queue()}
        ids=[jid for jid in candidates[offset:offset+40] if jid in current
             and current[jid]['state']=='PENDING' and current[jid]['reason'] not in ('JobHeldUser','JobHeldAdmin')]
        if not ids:continue
        p=record/('holds_%06d.json'%(len(list(record.glob('holds_*.json')))+1))
        mb.atomic(p,dict(jobs=ids,worker_name=mb.names(cfg)[1],released=False,time=time.time()))
        try:
            held=run(['scontrol','hold',' '.join(ids)])
            current={r['job']:r for r in get_queue()}
            pending=[jid for jid in ids if jid in current and current[jid]['state']=='PENDING'
                     and current[jid]['reason']=='JobHeldUser']
            if held.returncode and not pending:raise RuntimeError('Could not hold pending workers: '+held.stderr)
            if pending:
                result=run(['scontrol','update','JobId='+','.join(pending),'MinMemoryNode=24576'])
                if result.returncode:raise RuntimeError('Could not change pending worker memory: '+result.stderr)
                verified={r['job']:r for r in get_queue()}
                if any(jid not in verified or memory_mib(verified[jid]['memory'])!=24576 for jid in pending):
                    raise RuntimeError('Pending memory change was not confirmed')
                mb.atomic(p,dict(mb.read(p),updated=pending))
                updated+=len(pending)
        finally:
            release_journal(mb,record,get_queue,run)
    return updated

@contextlib.contextmanager
def wait_lock(mb,path):
    deadline=time.monotonic()+1800
    while True:
        guard=mb.lock(path)
        try:guard.__enter__();break
        except BlockingIOError:
            if time.monotonic()>deadline:raise RuntimeError('Controller lock remains busy; workers unchanged; rerun start.sh after inspection')
            print('Waiting for the current controller operation to finish.',flush=True);time.sleep(10)
    try:yield
    finally:guard.__exit__(None,None,None)

def stop_controllers(mb,branch,record,get_queue,run=command,sleep=time.sleep):
    name=mb.names(mb.read(branch/'config.json'))[0]
    known=set()
    for file in ('last_controller.json','heartbeat.json'):
        if (branch/file).exists():
            data=mb.read(branch/file)
            if data.get('job'):known.add(data['job'])
            for arg in data.get('command',[]):
                if arg.startswith('--dependency=afterany:'):known.add(arg.split(':',1)[1])
    # Cancel the reserved successor before the resident controller. Workers
    # keep running; the engine's atomic commit journal handles controller exits.
    rows=[r for r in get_queue() if r['name']==name]
    if any(r['job'] not in known for r in rows):raise RuntimeError('Unregistered controller; no cancellation')
    if any(r.get('reason') in ('JobHeldUser','JobHeldAdmin') for r in rows):raise RuntimeError('An informed controller is held; keep its hold and inspect before restarting')
    for states in (('PENDING',),('RUNNING','CONFIGURING','COMPLETING','SUSPENDED','STOPPED')):
        ids=[r['job'] for r in rows if r['state'] in states]
        if ids:
            mb.atomic(record/'last_controller_cancel.json',dict(jobs=ids,time=time.time()))
            result=run(['scancel']+ids)
            if result.returncode:print('Controller cancellation response: '+result.stderr,flush=True)
    deadline=time.monotonic()+300
    while any(r['name']==name for r in get_queue()):
        if time.monotonic()>deadline:raise RuntimeError('Controller has not stopped; workers left unchanged')
        sleep(5)

def copy_adapter(destination):
    destination.mkdir(parents=True,exist_ok=True)
    if destination.is_symlink():raise RuntimeError('Symlink adapter directory')
    for line in (HERE/'SHA256SUMS').read_text().splitlines():
        _,name=line.split('  ',1);src=HERE/name;dst=destination/name
        dst.parent.mkdir(parents=True,exist_ok=True)
        if dst.is_symlink():raise RuntimeError('Symlink adapter file')
        if dst.exists():
            if sha(src)!=sha(dst):raise RuntimeError('Existing resource adapter differs: '+str(dst))
        else:
            temp=dst.with_name(dst.name+'.install.tmp');shutil.copy2(str(src),str(temp));os.replace(str(temp),str(dst))
    target=destination/'SHA256SUMS'
    if target.exists():
        if target.read_bytes()!=(HERE/'SHA256SUMS').read_bytes():raise RuntimeError('Adapter manifest differs')
    else:
        temp=target.with_name('SHA256SUMS.install.tmp');temp.write_bytes((HERE/'SHA256SUMS').read_bytes())
        os.replace(str(temp),str(target))
    verify(destination,target.read_bytes())

def controller_is_adapted(mb,branch,adapter,rows):
    controllers=[r for r in rows if r['name']==mb.names(mb.read(branch/'config.json'))[0]]
    if not controllers or not (branch/'last_controller.json').exists():return False
    sub=mb.read(branch/'last_controller.json')
    return str(adapter/'controller_job') in sub.get('command',[])
