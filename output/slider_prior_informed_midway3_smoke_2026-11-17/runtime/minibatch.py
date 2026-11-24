"""Checkpointed slider EM with a frozen, explicitly recorded iteration schedule."""
import argparse, contextlib, csv, datetime, errno, hashlib, json, os, random, re
import shutil, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode = True
SOURCE = '/project2/mstephens/wdenault/susie_mix'
BRANCH = SOURCE+'/workflows/slider_prior_informed_em'
TERMINAL = {'COMPLETED','CANCELLED','FAILED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY',
            'PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}
HASH_CACHE = {}
SUBMIT_TIMEOUT_SECONDS = 120
SUBMIT_WINDOW_SECONDS = 2 * SUBMIT_TIMEOUT_SECONDS + 60
QUEUE_TIMEOUT_SECONDS = 60
QUEUE_INTERACTIVE_RETRY_SECONDS = 300
QUEUE_WAIT_FOREVER = False


@contextlib.contextmanager
def wait_for_scheduler():
    """A running controller waits for queue reads without replaying mutations."""
    global QUEUE_WAIT_FOREVER
    previous = QUEUE_WAIT_FOREVER
    QUEUE_WAIT_FOREVER = True
    try:
        yield
    finally:
        QUEUE_WAIT_FOREVER = previous


def transient_queue_error(exc):
    if isinstance(exc, subprocess.TimeoutExpired):
        return True
    if isinstance(exc, OSError):
        return exc.errno in (errno.EAGAIN, errno.EINTR, errno.ETIMEDOUT,
            errno.ECONNRESET, errno.ECONNREFUSED, errno.EHOSTUNREACH, errno.ENETUNREACH)
    if isinstance(exc, subprocess.CalledProcessError):
        parts = [exc.output or '', exc.stderr or '']
        text = ' '.join(p.decode(errors='replace') if isinstance(p, bytes) else p for p in parts).lower()
        return any(message in text for message in (
            'socket timed out', 'unable to contact slurm controller',
            'communication connection failure', 'connection refused',
            'connection reset by peer', 'resource temporarily unavailable',
            'slurm controller not responding', 'slurm_receive_msg: timed out',
            'slurm_receive_msg: socket timed out', 'network is unreachable',
            'no route to host', 'unexpected message received'))
    return False


def queue_output(command, env):
    # Retry only the read, never the surrounding controller or an sbatch call.
    # A timeout must never be interpreted as an empty queue/free capacity.
    started = time.monotonic()
    attempts = 0
    while True:
        attempts += 1
        try:
            output = subprocess.check_output(command, env=env, universal_newlines=True,
                stderr=subprocess.PIPE, timeout=QUEUE_TIMEOUT_SECONDS)
            if attempts > 1:
                print('Scheduler queue query recovered after %d attempts; continuing from the same operation.' % attempts,
                      file=sys.stderr, flush=True)
            return output
        except (subprocess.TimeoutExpired, subprocess.CalledProcessError, OSError) as exc:
            if not transient_queue_error(exc):
                raise
            elapsed = time.monotonic() - started
            if not QUEUE_WAIT_FOREVER and elapsed >= QUEUE_INTERACTIVE_RETRY_SECONDS:
                raise RuntimeError('Scheduler queue unavailable after %.0f seconds; no queue snapshot returned. Retry later.' % elapsed) from exc
            delay = min(60, 10 * 2 ** min(attempts - 1, 3))
            detail = str(exc)
            if isinstance(exc, subprocess.CalledProcessError):
                detail += ': ' + str(exc.stderr or exc.output or '')[:500]
            print('RETRY: scheduler queue query failed (attempt %d): %s; retrying in %ds. No submission or prior update is repeated.' %
                  (attempts, detail, delay), file=sys.stderr, flush=True)
            time.sleep(delay)

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def atomic(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp.'+str(os.getpid()))
    with tmp.open('w') as f:
        json.dump(obj,f,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(path))

def read(path): return json.loads(Path(path).read_text())
def cached_sha(path):
    path=Path(path);s=path.stat();key=(str(path),s.st_size,s.st_mtime_ns)
    if key not in HASH_CACHE: HASH_CACHE[key]=sha(path)
    return HASH_CACHE[key]
def csvrows(path):
    with Path(path).open(newline='') as f: return list(csv.DictReader(f))
def writecsv(path,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    os.replace(str(tmp),str(path))

@contextlib.contextmanager
def lock(path):
    import fcntl
    with Path(path).open('a') as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield

def verify_code(code):
    code=Path(code)
    for line in (code/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1)
        if sha(code/name)!=digest: raise RuntimeError('Bundle file changed: '+name)

def verify_source(source):
    rt=source/'slider_inplace_runtime_2026-10-29'
    frozen=read(rt/'frozen.json')
    if Path(frozen['project']).resolve()!=source: raise RuntimeError('Source runtime belongs to another project')
    for rel,digest in frozen['hashes'].items():
        p=(source/rel).resolve()
        if source not in p.parents or sha(p)!=digest: raise RuntimeError('Source runtime changed: '+rel)

def rrun(branch,mode,*args):
    code=branch/'code'
    cmd=[os.environ.get('RSCRIPT','Rscript'),'--vanilla',str(code/'engine.R'),mode,str(code)]
    env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    subprocess.check_call(cmd+[str(a) for a in args],env=env)

def queue():
    env=os.environ.copy();env['TZ']='UTC'
    out=queue_output(['squeue','--noheader','--array','--states=all',
        '--user',os.environ['USER'],'--format=%i|%F|%100j|%T|%r|%S'],env)
    rows=[]
    for line in out.splitlines():
        if not line.strip(): continue
        fields=[s.strip() for s in line.split('|')]
        if len(fields)!=6: raise RuntimeError('Invalid queue response')
        job,array,name,state,reason,start=fields
        # %r is the raw reason. Also accept %R-style parentheses from older
        # fixtures/wrappers: comparing '(BeginTime)' to 'BeginTime' blocked
        # the original handoff indefinitely.
        if reason.startswith('(') and reason.endswith(')'):reason=reason[1:-1]
        if state not in TERMINAL: rows.append(dict(job=job,array=array,name=name,state=state,reason=reason,start=start))
    if len(set(r['job'] for r in rows))!=len(rows): raise RuntimeError('Duplicate queue entries')
    return rows

def names(cfg):
    return 'slide_informed_c_'+cfg['id'], 'slide_informed_f_'+cfg['id']
def legacy_jobs(rows):
    return [r for r in rows if
            not (r['state']=='PENDING' and r.get('reason')=='JobHeldUser') and
            (r['name'].startswith(('slide_inplace_','slide_parallel_')) or
             r['name'] in ('slide_next_gate','slide_next_setup','em_susie_slide_prior','em_slide_prior_prepare'))]

def result_root(branch):
    return Path(read(branch/'config.json')['source'])/'results_slide_prior_informed_em'

def assert_owned_iteration(branch,iteration):
    root=result_root(branch);d=root/('iteration_%03d'%iteration)
    cfg=read(branch/'config.json');owner=d/'ONLINE_OWNER.json'
    if d.is_symlink() or d.resolve().parent!=root.resolve():raise RuntimeError('Invalid iteration path')
    if d.exists() and (not owner.exists() or read(owner).get('workflow_id')!=cfg['id']):
        raise RuntimeError('Iteration already exists outside this workflow: '+str(d))
    if not d.exists():
        staging=root/('.online_prepare_%03d_%s'%(iteration,cfg['id']))
        staging.mkdir(exist_ok=True)
        atomic(staging/'ONLINE_OWNER.json',dict(workflow_id=cfg['id'],iteration=iteration,source_iteration=-1))
        os.rename(str(staging),str(d))
def external_submitters(rows,cfg):
    own=names(cfg)
    return [r for r in rows if r['name'] not in own and
            (r['name'].startswith('slide_') or r['name'].endswith('control') or
             'launch' in r['name'] or r['name'].startswith('em_'))]

def submission_budget(rows,cfg):
    # The original controller exits if it cannot queue its successor. Keep one
    # additional slot per external controller; its queued job already counts
    # in rows, but its not-yet-submitted successor does not.
    return 300-len(external_submitters(rows,cfg))

def safe_window(rows,cfg,now=None):
    """User-held pending jobs cannot submit work while their hold remains."""
    now=time.time() if now is None else now
    for r in external_submitters(rows,cfg):
        if r['state']=='PENDING' and r.get('reason')=='JobHeldUser':
            continue
        if r['state']!='PENDING' or r.get('reason')!='BeginTime':return False
        try:
            earliest=datetime.datetime.strptime(r['start'],'%Y-%m-%dT%H:%M:%S').replace(tzinfo=datetime.timezone.utc).timestamp()
        except (KeyError,ValueError):return False
        if earliest-now<SUBMIT_WINDOW_SECONDS:return False
    return True

def submission_queue(branch,needed=1,wait_seconds=600):
    cfg=read(branch/'config.json');deadline=time.monotonic()+wait_seconds
    while True:
        rows=queue()
        if safe_window(rows,cfg) and len(rows)+needed<=submission_budget(rows,cfg): return rows
        if time.monotonic()>=deadline: raise RuntimeError('No safe submission window/free slots; retry --resume later')
        print('Waiting for free slots and an idle original controller; existing jobs remain unchanged.',flush=True)
        time.sleep(20)

def submit(branch,kind,rows,task=None,dependency=None):
    cfg=read(branch/'config.json');ctl,worker=names(cfg)
    pending=branch/'pending_submission.json'
    if pending.exists(): raise RuntimeError('Ambiguous previous submission; inspect '+str(pending))
    if not safe_window(rows,cfg): raise RuntimeError('Unsafe submission window')
    count=len(task['genes']) if task else 1
    if len(rows)+count>submission_budget(rows,cfg):
        raise RuntimeError('Submission would consume the 300-job budget or an external controller successor slot')
    logs=Path(task['directory']) if task else branch/'logs';logs.mkdir(parents=True,exist_ok=True)
    cmd=['sbatch','--parsable','--export=ALL','--time=23:00:00',
         '--exclude=midway2-0003,midway2-0011','--chdir='+str(branch),
         '--job-name='+(worker if task else ctl),
         '--output='+str(logs/('worker_%A_%a.out' if task else 'control_%j.out')),
         '--error='+str(logs/('worker_%A_%a.err' if task else 'control_%j.err'))]
    if task: cmd+=['--array=1-'+str(count)]
    else:
        cmd+=['--begin=now+1minutes']
        if dependency: cmd+=['--dependency=afterany:'+dependency]
    cmd += [str(branch/'code'/('worker_job' if task else 'controller_job')),str(branch)]
    if task: cmd.append(str(Path(task['directory'])/'task.json'))
    payload=dict(kind=kind,command=cmd,time=time.time(),task=task)
    atomic(pending,payload)
    # Never replay an ambiguous sbatch call. A worker's unique log directory
    # plus accounting can instead recover a lost positive acknowledgement.
    try:
        response=subprocess.check_output(cmd,universal_newlines=True,stderr=subprocess.PIPE,timeout=SUBMIT_TIMEOUT_SECONDS).strip().split(';')[0]
    except (subprocess.TimeoutExpired,subprocess.CalledProcessError,OSError) as exc:
        detail=str(getattr(exc,'stderr','') or '')
        print('Submission response failed: '+str(exc)+' '+detail,file=sys.stderr,flush=True)
        if not task or not transient_queue_error(exc):raise
        payload['ack_error']=dict(message=str(exc),stderr=detail,time=time.time())
        atomic(pending,payload)
        import submission_receipts
        payload=submission_receipts.wait_for_receipt(branch,sys.modules[__name__],payload)
        response=payload['job']
    if not response.isdigit():
        if not task:raise RuntimeError('Ambiguous sbatch response; inspect pending_submission.json')
        import submission_receipts
        payload=submission_receipts.wait_for_receipt(branch,sys.modules[__name__],payload)
        response=payload['job']
    job=response;payload['job']=job
    if task: atomic(Path(task['directory'])/'submission.json',payload)
    else: atomic(branch/'last_controller.json',payload)
    pending.unlink()
    print('Submitted '+kind+' '+job,flush=True)
    return job

def balanced(genes,groups,seed):
    if len(genes)<groups or len(set(genes))!=len(genes): raise ValueError('Invalid balanced cohort')
    shuffled=list(genes);random.Random(seed).shuffle(shuffled)
    q,r=divmod(len(genes),groups);out=[];pos=0
    for b in range(groups):
        n=q+(b<r);out.append(shuffled[pos:pos+n]);pos+=n
    return out

def online_parameters(cfg,iteration):
    schedule=cfg.get('online_schedule')
    if schedule is None:
        groups=cfg.get('batches',9);rho=cfg.get('rho',0.3)
    else:
        rows=[r for r in schedule if r['iteration']==iteration]
        if len(rows)!=1:raise RuntimeError('Missing/duplicate online iteration configuration')
        groups=rows[0]['batches'];rho=rows[0]['rho']
    if not isinstance(groups,int) or groups<1 or not 0<float(rho)<=1:
        raise RuntimeError('Invalid online batch count/rho')
    return groups,float(rho)

def make_plan(branch,genes):
    cfg=read(branch/'config.json');rows=[]
    groups=(len(genes)+cfg['batch_size']-1)//cfg['batch_size']
    for iteration in range(cfg['passes']):
        batches=balanced(genes,groups,cfg['seed']+iteration)
        group='../../results_slide_prior_informed_em/iteration_%03d'%iteration
        for batch,selected in enumerate(batches,1):
            gf='plan/iteration_%03d_batch_%03d.txt'%(iteration,batch)
            p=branch/gf;p.parent.mkdir(parents=True,exist_ok=True)
            p.write_text('\n'.join(selected)+'\n')
            rows.append(dict(stage=len(rows)+1,phase='minibatch',iteration=iteration,
                batch=batch,rho=cfg['rho'],directory=group+'/batches/batch_%03d'%batch,
                genes_file=gf,group=group,results_dir=group+'/results',**{'pass':iteration+1}))
    writecsv(branch/'stages.csv',rows)
    return rows

def pin(expected,results):
    """Hard links, not symlinks: original cleanup cannot invalidate the seed."""
    results.mkdir(parents=True,exist_ok=True)
    for r in expected:
        if not re.fullmatch(r'[A-Za-z0-9_.-]+',r['gene']) or r['gene'] in ('.','..'): raise RuntimeError('Invalid gene name')
        src=Path(r['source']);dst=results/(r['gene']+'.rds')
        if not dst.exists(): os.link(str(src),str(dst),follow_symlinks=False)
        st=dst.stat()
        if dst.is_symlink() or st.st_size!=int(float(r['size'])) or abs(st.st_mtime-float(r['mtime']))>0.001:
            raise RuntimeError('Source changed while pinning: '+r['gene'])

def release_results(branch,directory):
    directory=Path(directory)
    root=branch.resolve();d=directory.resolve()
    if root not in d.parents or directory.is_symlink() or directory.name!='results':
        raise RuntimeError('Invalid branch-only cleanup target: '+str(directory))
    if not directory.exists(): return
    files=list(directory.iterdir())
    # em_atomic_write() saves to .em_write_<R tempfile suffix> before renaming.
    # A killed worker can leave this file even after a retry saves the valid RDS.
    # These obsolete results directories are no longer needed for warm starts.
    # Recognize only that writer's reserved temporary format; retain the guard
    # against arbitrary files, subdirectories and symlinks.
    temporary=lambda p: re.fullmatch(r'\.em_write_[A-Za-z0-9]+',p.name) is not None
    if any(p.is_symlink() or not p.is_file() or (p.suffix!='.rds' and not temporary(p)) for p in files):
        raise RuntimeError('Unexpected object in branch results; nothing removed')
    ntemp=sum(temporary(p) for p in files)
    if ntemp:print('Retiring %d abandoned R temporary files in obsolete results: %s'%(ntemp,directory),flush=True)
    for p in files: p.unlink()

def seed_run(branch):
    marker=branch/'INITIALIZED.json'
    if marker.exists():verify_inputs(branch);return True
    cfg=read(branch/'config.json')
    if sha(branch/'cold_seed.csv')!=cfg['cold_seed_sha256']:raise RuntimeError('Cold-fit seed manifest changed')
    rrun(branch,'fresh_model',branch)
    genes=[r['gene'] for r in csvrows(branch/'genes.csv')]
    if not (branch/'stages.csv').exists():make_plan(branch,genes)
    rrun(branch,'fresh_initialize',branch)
    frozen=['source_model.rds','source_priors.csv','model.rds','genes.csv',
            'cold_seed.csv','stages.csv','config.json']
    frozen += [p.relative_to(branch).as_posix() for p in sorted((branch/'plan').glob('*.txt'))]
    atomic(branch/'frozen_inputs.json',{f:sha(branch/f) for f in frozen})
    rrun(branch,'history',branch)
    atomic(marker,dict(genes=len(genes),initial_probability_at_zero=.52,
        initialization='first random minibatch initializes scale and updates with rho=0.8',time=time.time()))
    return True

def finish_source(branch):
    # This workflow only reads the previous cohort definition; no handoff.
    return True

def verify_inputs(branch):
    for rel,digest in read(branch/'frozen_inputs.json').items():
        if cached_sha(branch/rel)!=digest: raise RuntimeError('Frozen branch input changed: '+rel)

def stamp(path):
    s=Path(path).stat();return dict(size=s.st_size,mtime_ns=s.st_mtime_ns)

def is_done(branch,d,gene):
    f=d/'receipts'/(gene+'.json')
    if not f.exists(): return False
    r=read(f)
    if r['gene']!=gene or r['input_sha256']!=cached_sha(d/'input.rds'): raise RuntimeError('Foreign completion receipt')
    for name,record in r['files'].items():
        p=d/name
        if not p.exists() or stamp(p)!=record['stamp']: raise RuntimeError('Completed output changed: '+str(p))
    return True

def active_assignments(branch,rows,stage):
    cfg=read(branch/'config.json');worker_name=names(cfg)[1]
    own=[r for r in rows if r['name']==worker_name]
    jobs={};active=set();attempts={}
    for p in sorted((branch/'tasks').glob('task_*/submission.json')):
        sub=read(p);task=sub['task'];jobs[sub['job']]=task
        if task['stage']==stage:
            for g in task['genes']: attempts[g]=attempts.get(g,0)+1
    for r in own:
        if r['array'] not in jobs: raise RuntimeError('Unregistered branch worker '+r['job'])
        task=jobs[r['array']]
        if task['stage']!=stage: raise RuntimeError('Worker still active for another prior/batch')
        k=int(r['job'].rsplit('_',1)[1])-1
        if k<0 or k>=len(task['genes']): raise RuntimeError('Invalid array task')
        g=task['genes'][k]
        if g in active: raise RuntimeError('Duplicate gene assignment')
        active.add(g)
    return active,attempts,len(own)

def retire(branch,current,stages):
    # Preserve every iteration's results, including all full gene fits.
    return None

def control(branch):
    cfg=read(branch/'config.json')
    interval=cfg.get('poll_seconds',60)
    if interval not in (60,120):raise RuntimeError('Polling must be every 60 or 120 seconds')
    # Exit before the 23-hour allocation ends; the afterany successor continues.
    deadline=time.monotonic()+22*3600
    with wait_for_scheduler():
        while time.monotonic()<deadline:
            before=(branch/'progress.csv').read_text() if (branch/'progress.csv').exists() else ''
            control_once(branch)
            atomic(branch/'heartbeat.json',dict(time=time.time(),job=os.environ.get('SLURM_JOB_ID'),poll_seconds=interval))
            if (branch/'DONE.json').exists() or (branch/'ERROR.json').exists():return
            after=(branch/'progress.csv').read_text() if (branch/'progress.csv').exists() else ''
            if before!=after:continue  # Prepare the next prior/batch immediately after commit.
            time.sleep(interval)
    print('Controller allocation rotation; reserved successor will continue.',flush=True)


def completion(stages):
    return dict(stages=len(stages),
                minibatch_passes=len({r['iteration'] for r in stages if r['phase']=='minibatch'}),
                full_steps=len({r['iteration'] for r in stages if r['phase']=='full'}),
                final_iteration=max(int(r['iteration']) for r in stages),time=time.time())


def control_once(branch):
    verify_code(branch/'code')
    if (branch/'DONE.json').exists(): print('Experiment complete; no more jobs.');return
    if (branch/'ERROR.json').exists(): raise RuntimeError('Stopped experiment: inspect ERROR.json before --resume')
    current=os.environ.get('SLURM_JOB_ID','')
    if not current.isdigit(): raise RuntimeError('Controller must run under Slurm')
    with lock(branch/'.controller.lock'):
        if (branch/'pending_submission.json').exists():
            import submission_receipts
            payload=submission_receipts.wait_for_receipt(branch,sys.modules[__name__],read(branch/'pending_submission.json'))
            receipt=Path(payload['task']['directory'])/'submission.json'
            if receipt.exists() and read(receipt).get('job')!=payload['job']:
                raise RuntimeError('Different accepted array already registered')
            atomic(receipt,payload);(branch/'pending_submission.json').unlink()
        # A successor exists before potentially long snapshot/aggregation work.
        # TIMEOUT/OOM can therefore resume from durable transaction boundaries.
        ensure_controller_successor(branch,current)
        if not finish_source(branch):return
        if seed_run(branch) is False: return
        if legacy_jobs(queue()):raise RuntimeError('Legacy slider jobs reappeared after the handoff; no overlapping work is allowed')
        stages=csvrows(branch/'stages.csv')
        progress=int(csvrows(branch/'progress.csv')[0]['stage'])
        if not 0<=progress<=len(stages):raise RuntimeError('Progress outside frozen stage plan')
        if progress==len(stages):
            atomic(branch/'DONE.json',completion(stages))
            print('Completed the frozen schedule through iteration %03d.'%max(int(r['iteration']) for r in stages),flush=True);return
        row=stages[progress];d=branch/row['directory']
        # Finalize a commit interrupted before its state pointer/history was saved.
        if (d/'commit.rds').exists():
            rrun(branch,'commit',branch,d);rrun(branch,'history',branch);return
        assert_owned_iteration(branch,int(row['iteration']))
        prepare_stage_once(branch,row)
        retire(branch,row,stages)
        genes=(branch/row['genes_file']).read_text().splitlines()
        rows=queue();active,attempts,nworkers=active_assignments(branch,rows,int(row['stage']))
        done={g for g in genes if is_done(branch,d,g)}
        print('Stage %s %s pass %s batch %s: %d/%d validated; %d active workers.'%
              (row['stage'],row['phase'],row['pass'],row['batch'],len(done),len(genes),nworkers),flush=True)
        if len(done)==len(genes) and not active:
            rrun(branch,'commit',branch,d);rrun(branch,'history',branch)
            if int(row['stage'])==len(stages):
                atomic(branch/'DONE.json',completion(stages))
            return
        pending=[g for g in genes if g not in done and g not in active]
        exhausted=[g for g in pending if attempts.get(g,0)>=3]
        if exhausted: raise RuntimeError('Three worker attempts exhausted; no genes skipped: '+','.join(exhausted[:20]))
        if not pending: return
        rows=submission_queue(branch,1,20*3600)
        active,attempts,nworkers=active_assignments(branch,rows,int(row['stage']))
        pending=[g for g in genes if g not in active and not is_done(branch,d,g)]
        exhausted=[g for g in pending if attempts.get(g,0)>=3]
        if exhausted: raise RuntimeError('Three worker attempts exhausted; no genes skipped: '+','.join(exhausted[:20]))
        cfg=read(branch/'config.json')
        capacity=min(cfg['workers']-nworkers,submission_budget(rows,cfg)-len(rows))
        if capacity<=0: return
        import runtime_order
        selected=runtime_order.pending_order(branch,sys.modules[__name__],pending)[:capacity]
        if not selected:return
        tasks=branch/'tasks';tasks.mkdir(exist_ok=True)
        td=tasks/('task_%06d'%(len(list(tasks.glob('task_*')))+1));td.mkdir()
        task=dict(directory=str(td),stage=int(row['stage']),stage_dir=str(d),genes=selected,
                  input_sha256=sha(d/'input.rds'))
        atomic(td/'task.json',task)
        submit(branch,'workers',rows,task=task)

def worker(branch,taskfile,index):
    verify_code(branch/'code');verify_inputs(branch);task=read(taskfile);k=int(index)-1
    if k<0 or k>=len(task['genes']): raise RuntimeError('Unknown task index')
    gene=task['genes'][k];d=Path(task['stage_dir'])
    if result_root(branch).resolve() not in d.resolve().parents or sha(d/'input.rds')!=task['input_sha256']:
        raise RuntimeError('Foreign/changed stage input')
    locks=branch/'gene_locks';locks.mkdir(exist_ok=True)
    with lock(locks/('%03d_%s.lock'%(task['stage'],gene))):
        if is_done(branch,d,gene): return
        atomic(d/'attempts'/(gene+'_'+os.environ.get('SLURM_JOB_ID','local')+'.json'),
               dict(gene=gene,stage=task['stage'],started=time.time()))
        rrun(branch,'worker',branch,d,gene)
        success=csvrows(d/'success'/(gene+'.csv'))[0]
        if success['gene']!=gene or int(success['stage'])!=task['stage']: raise RuntimeError('Wrong R receipt')
        paths=[success['result_path'],'summaries/'+gene+'.rds','success/'+gene+'.csv']
        atomic(d/'receipts'/(gene+'.json'),dict(gene=gene,input_sha256=task['input_sha256'],
            files={p:dict(stamp=stamp(d/p)) for p in paths},completed=time.time()))

def launch(a):
    branch=Path(a.branch).resolve();source=Path(a.source).resolve()
    if branch!=source/'workflows/slider_prior_informed_em':raise RuntimeError('Unexpected workflow path')
    if not (branch/'MIGRATED_ONLINE_ZERO.json').exists():raise RuntimeError('Run the migration start.sh first')
    cfg=read(branch/'config.json')
    if cfg.get('mode')!='online_from_zero' or cfg.get('rho')!=.8:raise RuntimeError('Unexpected installed configuration')
    verify_code(branch/'code')
    if sha(branch/'code/SHA256SUMS')!=cfg['bundle_sha256']:raise RuntimeError('Installed code identity differs')
    with lock(branch/'.launch.lock'):
        if (branch/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json before resuming')
        if (branch/'DONE.json').exists():print('Online experiment complete.');return
        if (branch/'pending_submission.json').exists():raise RuntimeError('Unresolved submission: no duplicate job submitted')
        rows=queue()
        if any(r['name'] in names(cfg) for r in rows):
            print('Online workflow already has queued/running jobs; no duplicate submitted.');return
        if (branch/'last_controller.json').exists() and not a.resume:
            raise RuntimeError('A controller was already submitted. Inspect its logs, then use resume.sh if needed.')
        rows=submission_queue(branch,1,600)
        submit(branch,'controller',rows)
    print('Online EM starts with iteration 000, batch 001; rho=0.8; resident polling every 60 seconds.')

def status(branch):
    cfg=read(branch/'config.json')
    if cfg.get('mode')!='online_from_zero':raise RuntimeError('The online-from-zero switch is not installed yet')
    print('Results: '+str(result_root(branch)))
    print('Online EM: iterations 000..009, 299/300-gene batches for 18,263 genes; rho=0.8 from batch 001.')
    print('Starting prior: 52% at zero, 3% at each other point. No full-cohort initialization scan.')
    print('Resident controller polls every %s seconds; worker queue cap %s (Slurm limits still apply).'%
          (cfg['poll_seconds'],cfg['workers']))
    if (branch/'progress.csv').exists():
        stages=csvrows(branch/'stages.csv');progress=int(csvrows(branch/'progress.csv')[0]['stage'])
        print('Committed stages: %d/%d'%(progress,len(stages)))
        if progress<len(stages):
            row=stages[progress];d=branch/row['directory']
            total=len((branch/row['genes_file']).read_text().splitlines())
            print('Iteration %s batch %s: %d/%d receipt files'%
                  (row['iteration'],row['batch'],len(list((d/'receipts').glob('*.json'))),total))
    rows=queue();own=[r for r in rows if r['name'] in names(cfg)]
    workers=[r for r in own if r['name']==names(cfg)[1]]
    print('Workers: %d running; %d pending; %d other active states; all-user slots %d/300'%
          (sum(r['state']=='RUNNING' for r in workers),sum(r['state']=='PENDING' for r in workers),
           sum(r['state'] not in ('RUNNING','PENDING') for r in workers),len(rows)))
    for name in ('heartbeat.json','ERROR.json','pending_submission.json','DONE.json'):
        if (branch/name).exists():print(name+': '+(branch/name).read_text())

def ensure_controller_successor(branch,current):
    # One successor per controller allocation, not one successor per poll.
    global SUCCESSOR_FOR
    if globals().get('SUCCESSOR_FOR')==current:return
    rows=submission_queue(branch,1,20*3600)
    submit(branch,'controller',rows,dependency=current)
    SUCCESSOR_FOR=current

def prepare_stage_once(branch,row):
    # A resident poll does not need to reload the full cohort into R or rewrite
    # every historical CSV when the batch and its frozen prior have not changed.
    global PREPARED_STAGE
    key=(str(branch),int(row['stage']))
    if globals().get('PREPARED_STAGE')==key:return
    rrun(branch,'prepare',branch)
    rrun(branch,'history',branch)
    PREPARED_STAGE=key

def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='mode')
    l=sub.add_parser('launch');l.add_argument('--source',default=SOURCE);l.add_argument('--branch',default=BRANCH)
    l.add_argument('--workers',type=int,default=298);l.add_argument('--resume',action='store_true');l.add_argument('--handoff',action='store_true',help=argparse.SUPPRESS)
    c=sub.add_parser('control');c.add_argument('branch',type=Path)
    s=sub.add_parser('status');s.add_argument('branch',type=Path,nargs='?',default=Path(BRANCH))
    w=sub.add_parser('worker');w.add_argument('branch',type=Path);w.add_argument('taskfile');w.add_argument('index')
    a=p.parse_args()
    if a.mode=='launch':
        if not 1<=a.workers<=298: p.error('--workers must be 1..298')
        launch(a)
    elif a.mode=='worker': worker(a.branch.resolve(),a.taskfile,a.index)
    elif a.mode=='status': status(a.branch.resolve())
    elif a.mode=='control':
        branch=a.branch.resolve()
        try:control(branch)
        except Exception as e:
            if not (branch/'ERROR.json').exists():
                atomic(branch/'ERROR.json',dict(error=str(e),time=time.time(),job=os.environ.get('SLURM_JOB_ID')))
            raise
    else:p.error('Choose launch/control/worker')

if __name__=='__main__':
    try:main()
    except Exception as e: print('STOP: '+str(e),file=sys.stderr);sys.exit(1)
