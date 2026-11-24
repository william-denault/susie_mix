"""Independent four-pass Midway3 online EM, with transactional minibatch commits."""
import argparse
import csv
import datetime
import json
import math
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import uuid
sys.dont_write_bytecode=True
import baseline_runtime as b
from environment_support import verify_environment
from online_core import COLS,GRID,object_hash,read_priors,valid_matrix,make_plan,update,sum_counts,stage_dir,gene_file,receipt_file,validate_counts_csv

HERE=Path(__file__).resolve().parent
PROJECT=Path('/project2/mstephens/wdenault/susie_mix')
SOURCE=PROJECT/'experiments/slider_l1_initialization/run_susie_2026-11-19'
PRIOR_SOURCE=SOURCE/'density_comparison/p_lt_1e-02_20261119_142307/density_comparison.rds'
ROOT=PROJECT/'results_slide_prior_smooth_em_2026-11-19'
MODEL='slider_L10_smooth_online_four_passes_v1'
HASH_CACHE={}

def atomic(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with tmp.open('w') as f:
        json.dump(value,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(path))
b.atomic=atomic
b.job_name=lambda cfg,key:'smem_'+cfg['id']+'_'+key

def cached_hash(path,kind='sha256'):
    path=Path(path);s=path.stat();key=(str(path),s.st_size,s.st_mtime_ns,kind)
    if key not in HASH_CACHE:HASH_CACHE[key]=b.digest(path,kind)
    return HASH_CACHE[key]

def csvrows(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))

def writecsv(path,rows,columns=None):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=columns or list(rows[0]));w.writeheader();w.writerows(rows)
        f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(path))

def prior_csv(path,tissues,weights):
    valid_matrix(weights,len(tissues),True)
    writecsv(path,[dict(tissue=t,**dict(zip(COLS,w))) for t,w in zip(tissues,weights)])

def source_environment(cfg):
    source=Path(cfg['native_source'])
    if b.digest(source/'config.json')!=cfg['native_config_sha256'] or b.digest(source/'environment/ENV_READY.json')!=cfg['environment_sha256']:
        raise RuntimeError('Referenced native library/config identity changed')
    return verify_environment(source,b)

def config(root):
    cfg=b.read(root/'config.json')
    if cfg['model']!=MODEL or cfg['root']!=str(root.resolve()) or b.digest(root/'config.json')!=(root/'CONFIG_SHA256').read_text().strip():
        raise RuntimeError('Run identity changed')
    b.verify_code(root/'code')
    if b.digest(root/'code/SHA256SUMS')!=cfg['bundle_manifest_sha256']:raise RuntimeError('Installed code changed')
    if b.digest(root/'inputs/source_comparison.rds')!=cfg['prior_source_sha256']:raise RuntimeError('Frozen starting-density snapshot changed')
    return cfg

def ready(root):
    marker=b.read(root/'READY.json')
    if marker['config_sha256']!=b.digest(root/'config.json'):raise RuntimeError('Prepared identity changed')
    for name,digest in marker['files'].items():
        if cached_hash(root/name)!=digest:raise RuntimeError('Prepared input changed: '+name)
    payload=b.read(root/'CACHE_MANIFEST.json')
    for path,digest in payload['shared'].items():
        if cached_hash(path)!=digest:raise RuntimeError('Shared cached input changed: '+path)
    for path,stamp in payload['genotype_files'].items():
        s=Path(path).stat()
        if dict(size=s.st_size,mtime_ns=s.st_mtime_ns)!=stamp:raise RuntimeError('Genotype source changed: '+path)
    return payload

def gene_cache(cache,index):
    x=cache['genes'][str(index)]
    if cached_hash(x['path'])!=x['sha256']:raise RuntimeError('Cached expression changed: '+str(index))
    return x['sha256']

def state(root,plan):
    s=b.read(root/'STATE.json');stage=s['stage']
    if stage<0 or stage>len(plan):raise RuntimeError('State outside four-pass plan')
    expected=b.read(root/'inputs/initial_state.json') if stage==0 else b.read(stage_dir(root,plan[stage-1])/'COMMIT.json')['state']
    if s!=expected:raise RuntimeError('State does not match its committed checkpoint')
    return s

def stage_input(root,row,s,tissues):
    d=stage_dir(root,row);f=d/'input.json'
    if f.exists():
        x=b.read(f)
        if x['row']!=row or x['previous_state_sha256']!=object_hash(s) or x['config_sha256']!=s['config_sha256'] or b.digest(d/'priors.csv')!=x['prior_sha256']:
            raise RuntimeError('Minibatch input changed')
        return x
    d.mkdir(parents=True,exist_ok=True)
    for name in ('results','completed'):(d.parent.parent/name).mkdir(exist_ok=True)
    prior_csv(d/'priors.csv',tissues,s['priors'])
    if row['batch']==1:prior_csv(d.parent.parent/'priors.csv',tissues,s['priors'])
    x=dict(row=row,previous_state_sha256=object_hash(s),config_sha256=s['config_sha256'],prior_sha256=b.digest(d/'priors.csv'))
    atomic(f,x);return x

def complete(root,row,index,cfg,cache):
    p=receipt_file(root,row,index)
    if not p.exists():return None
    r=b.read(p);d=stage_dir(root,row)
    if r['stage']!=row['stage'] or r['index']!=index or r['config_sha256']!=b.digest(root/'config.json') or r['input_sha256']!=cached_hash(d/'input.json'):
        raise RuntimeError('Foreign gene receipt')
    if r['cached_input_sha256']!=gene_cache(cache,index) or r['result_sha256']!=cached_hash(gene_file(root,row,index)):
        raise RuntimeError('Completed fit/cache changed')
    valid_matrix(r['counts'],len(r['tissues']))
    return r

def commit(root,row,s,receipts,tissues,rho):
    d=stage_dir(root,row);path=d/'COMMIT.json'
    if path.exists():
        record=b.read(path)
        if record['previous_state_sha256']!=object_hash(s) or record['input_sha256']!=b.digest(d/'input.json') or record['state']['stage']!=row['stage']:
            raise RuntimeError('Commit belongs to another input state')
    else:
        if len(receipts)!=len(row['indices']) or {r['index'] for r in receipts}!=set(row['indices']):raise RuntimeError('Cannot commit an incomplete batch')
        if any(r['tissues']!=tissues for r in receipts):raise RuntimeError('Count tissue order changed')
        counts=sum_counts(receipts,len(tissues));new=update(s,counts,len(receipts),rho)
        if new['stage']!=row['stage']:raise RuntimeError('Nonsequential update')
        record=dict(state=new,previous_state_sha256=object_hash(s),input_sha256=b.digest(d/'input.json'),
          counts=counts,n_genes=len(receipts),n_fits=sum(r['n_fits'] for r in receipts),rho=rho,
          receipt_sha256={str(i):b.digest(receipt_file(root,row,i)) for i in row['indices']},time=time.time())
        atomic(path,record) # Commit journal precedes the mutable current-state pointer.
    atomic(root/'STATE.json',record['state'])
    return record['state']

def publish(root,plan,s,tissues):
    initial=b.read(root/'inputs/initial_state.json');hist=[]
    def add(st,iteration,batch,role):
        for t,w in zip(tissues,st['priors']):hist.append(dict(iteration=iteration,batch=batch,stage=st['stage'],
            prior_role=role,tissue=t,rho=.8,**dict(zip(COLS,w))))
    add(initial,0,0,'initial')
    for row in plan[:s['stage']]:add(b.read(stage_dir(root,row)/'COMMIT.json')['state'],row['iteration'],row['batch'],'updated')
    writecsv(root/'prior_history.csv',hist)
    long=[dict(**{k:r[k] for k in ('iteration','batch','stage','prior_role','tissue','rho')},
               slider_index=j+1,slider_value=GRID[j],probability=r[COLS[j]]) for r in hist for j in range(17)]
    writecsv(root/'prior_history_long.csv',long)
    prior_csv(root/'latest_priors.csv',tissues,s['priors'])
    summary=[]
    for iteration in sorted({r['iteration'] for r in plan}):
        rows=[r for r in plan if r['iteration']==iteration];done=[r for r in rows if r['stage']<=s['stage']]
        summary.append(dict(iteration=iteration,updates_completed=len(done),updates_planned=len(rows),
          genes_completed=sum(len(r['indices']) for r in done),genes_planned=sum(len(r['indices']) for r in rows),
          completed=len(done)==len(rows),rho=.8))
        folder=root/('iteration_%03d'%iteration)
        if folder.exists():
            writecsv(folder/'prior_history.csv',[r for r in hist if r['iteration']==iteration])
            if done:prior_csv(folder/'latest_priors.csv',tissues,b.read(stage_dir(root,done[-1])/'COMMIT.json')['state']['priors'])
    writecsv(root/'iteration_summary.csv',summary)

def reconcile(root,cfg):
    for path in sorted((root/'jobs').glob('*.intent.json')):b.resolve(root,path.name[:-12],cfg)
    return b.jobs(root)

def submit(root,cfg,key,kind,row=None,indices=None,attempt=1,dependency=None,dry_run=False):
    old=b.resolve(root,key,cfg)
    if old:return old['job']
    indices=list(indices or [])
    if kind=='worker' and (attempt not in (1,2) or not indices or len(indices)>100 or not set(indices)<=set(row['indices'])):
        raise RuntimeError('Invalid worker assignment')
    if len(b.queue())+(len(indices) if kind=='worker' else 1)>cfg['user_slot_budget']:return None
    memory={1:'24G',2:'48G'}[attempt] if kind=='worker' else {'prepare':'16G','controller':'4G'}[kind]
    args=['sbatch','--parsable','--export=ALL','--account=pi-dfreedman','--partition=caslake',
      '--nodes=1','--ntasks=1','--cpus-per-task=1','--mem='+memory,'--time=23:00:00','--open-mode=append',
      '--job-name='+b.job_name(cfg,key),'--chdir='+str(root),
      '--output='+str(root/'logs'/(key+'_%A.out')),'--error='+str(root/'logs'/(key+'_%A.err'))]
    if kind=='worker':args+=['--array=0-'+str(len(indices)-1)]
    if dependency:args+=['--dependency='+dependency]
    args+=[str(root/'code/job.sh'),str(root),key]
    if dry_run:
        check=b.command(args[:1]+['--test-only']+args[1:])
        if check.returncode:raise RuntimeError('Slurm dry run rejected: '+check.stderr)
    payload=dict(key=key,kind=kind,stage=row['stage'] if row else None,row=row,indices=indices,
      attempt=attempt,name=b.job_name(cfg,key),command=args,time=time.time())
    intent=root/'jobs'/(key+'.intent.json');atomic(intent,payload)
    result=b.command(args)
    if result.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*',result.stdout):
        raise RuntimeError('Submission acknowledgement uncertain; intent retained for '+key+': '+result.stderr)
    payload['job']=result.stdout.strip().split(';')[0];atomic(root/'jobs'/(key+'.json'),payload);intent.unlink()
    print('Submitted %s %s (%s)'%(kind,payload['job'],memory),flush=True);return payload['job']

def prepare(root,cfg):
    source_environment(cfg)
    if (root/'READY.json').exists():ready(root);return
    subprocess.check_call(['Rscript','--vanilla',str(root/'code/prepare.R'),str(root)])
    genes=csvrows(root/'inputs/genes.csv');indices=[int(r['index']) for r in genes]
    if len(indices)!=cfg['expected_genes']:raise RuntimeError('Unexpected gene cohort')
    tissues,priors=read_priors(root/'initial_priors.csv')
    if len(tissues)!=cfg['expected_tissues'] or min(min(r) for r in priors)<1/85-1e-12:raise RuntimeError('Wrong initial tissue priors')
    plan=make_plan(indices,cfg['passes'],cfg['batch_size'],cfg['seed']);atomic(root/'plan.json',plan)
    initial=dict(stage=0,S=None,priors=priors,config_sha256=b.digest(root/'config.json'))
    atomic(root/'inputs/initial_state.json',initial)
    files=['inputs/genes.csv','inputs/READY.rds','inputs/source_comparison.rds','model.rds','initial_priors.csv',
           'plan.json','inputs/initial_state.json','CACHE_MANIFEST.json','CACHE_ROOT','CACHE_CONFIG_SHA256','environment/library.path']
    atomic(root/'READY.json',dict(config_sha256=initial['config_sha256'],tissues=tissues,
      files={p:b.digest(root/p) for p in files}))
    ready(root);atomic(root/'STATE.json',initial);publish(root,plan,initial,tissues)

def worker(root,cfg,payload):
    source_environment(cfg);cache=ready(root)
    k=int(os.environ['SLURM_ARRAY_TASK_ID']);indices=payload['indices']
    if not 0<=k<len(indices):raise RuntimeError('Wrong array task index')
    index=indices[k];row=payload['row'];d=stage_dir(root,row)
    plan=b.read(root/'plan.json')
    if row!=plan[row['stage']-1] or b.read(root/'STATE.json')['stage']!=row['stage']-1:
        # Completed duplicate workers may exit, but cannot refit a committed batch.
        if complete(root,row,index,cfg,cache):return
        raise RuntimeError('Worker stage is not current')
    with b.lock(root/'locks'/('gene_%06d.lock'%index)):
        if complete(root,row,index,cfg,cache):return
        s=state(root,plan);x=stage_input(root,row,s,b.read(root/'READY.json')['tissues'])
        input_hash=b.digest(d/'input.json');cache_sha=gene_cache(cache,index)
        if row['iteration']>0:
            previous=next(r for r in plan if r['iteration']==row['iteration']-1 and index in r['indices'])
            if not complete(root,previous,index,cfg,cache):raise RuntimeError('Previous-pass fit missing; cannot warm start')
        allocation={1:24576,2:49152}[payload['attempt']]
        env=os.environ.copy();env.update(SCAN_JOB_MEMORY_MIB=str(allocation),SCAN_PLINK_MEMORY_MIB=str(allocation*3//4),SCAN_ATTEMPT=str(payload['attempt']))
        try:
            with tempfile.TemporaryDirectory(prefix='smooth_em_',dir=os.environ.get('SLURM_TMPDIR')) as scratch:
                subprocess.check_call(['Rscript','--vanilla',str(root/'code/engine.R'),str(root),str(row['stage']),
                    str(row['iteration']),str(row['batch']),str(index),scratch],env=env)
                rows=csvrows(Path(scratch)/'counts.csv');tissues=b.read(root/'READY.json')['tissues']
                counts,audit,md5=validate_counts_csv(rows,index,row['stage'],tissues,b.digest(root/'config.json'))
                result=gene_file(root,row,index)
                if b.digest(result,'md5')!=md5 or gene_cache(cache,index)!=cache_sha or b.digest(d/'input.json')!=input_hash:
                    raise RuntimeError('Worker result/input changed during fit')
                atomic(receipt_file(root,row,index),dict(index=index,gene=rows[0]['gene'],stage=row['stage'],
                  config_sha256=b.digest(root/'config.json'),input_sha256=input_hash,cached_input_sha256=cache_sha,
                  result_sha256=b.digest(result),tissues=tissues,counts=counts,audit=audit,
                  n_fits=sum(r['status']=='ok' for r in rows),job=os.environ.get('SLURM_JOB_ID'),time=time.time()))
        except Exception as exc:
            atomic(root/'errors'/('stage_%04d_gene_%06d_attempt_%d.json'%(row['stage'],index,payload['attempt'])),
              dict(stage=row['stage'],index=index,attempt=payload['attempt'],error=str(exc),job=os.environ.get('SLURM_JOB_ID'),time=time.time()))
            raise

def controller(root,cfg):
    source_environment(cfg);ready(root)
    plan=b.read(root/'plan.json');tissues=b.read(root/'READY.json')['tissues'];current=os.environ['SLURM_JOB_ID']
    deadline=time.monotonic()+22*3600;first_terminal={}
    with b.lock(root/'.controller.lock'):
        if not (root/'STATE.json').exists():atomic(root/'STATE.json',b.read(root/'inputs/initial_state.json'))
        publish(root,plan,state(root,plan),tissues)
        while True:
            if (root/'DONE.json').exists() or (root/'PAUSED.json').exists():return
            if (root/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json and use resume.sh')
            s=state(root,plan)
            if s['stage']==len(plan):
                atomic(root/'heartbeat.json',dict(state='COMPLETE',job=current,time=time.time(),
                  iteration=plan[-1]['iteration'],batch=plan[-1]['batch'],committed_updates=len(plan),
                  total_updates=len(plan),genes_completed_this_pass=cfg['expected_genes'],
                  genes_per_pass=cfg['expected_genes'],running=0,pending=0,failed=0))
                publish(root,plan,s,tissues);atomic(root/'DONE.json',dict(updates=len(plan),passes=cfg['passes'],
                  gene_fits=sum(len(r['indices']) for r in plan),time=time.time()));return
            try:records=reconcile(root,cfg);rows=b.queue()
            except (RuntimeError,subprocess.TimeoutExpired) as exc:
                # Never interpret failed queue/accounting reads as free slots.
                if list((root/'jobs').glob('*.intent.json')):raise
                print('Scheduler read unavailable; waiting: '+str(exc),flush=True);time.sleep(60);continue
            known={j['name'] for j in records}
            if any(r['name'].startswith('smem_'+cfg['id']+'_') and r['name'] not in known for r in rows):
                raise RuntimeError('Unregistered workflow job')
            successor='control_after_'+current
            if not (root/'jobs'/(successor+'.json')).exists():
                submit(root,cfg,successor,'controller',dependency='afterany:'+current)
                rows=b.queue();records=b.jobs(root)
            if time.monotonic()>=deadline:
                if (root/'jobs'/(successor+'.json')).exists():return
                raise RuntimeError('No successor slot before allocation expiry; use resume.sh')
            row=plan[s['stage']];d=stage_dir(root,row);stage_input(root,row,s,tissues)
            if (d/'COMMIT.json').exists():
                s=commit(root,row,s,[],tissues,cfg['rho']);publish(root,plan,s,tissues);continue
            cache=ready(root);done={}
            for index in row['indices']:
                receipt=complete(root,row,index,cfg,cache)
                if receipt:done[index]=receipt
            jobs=[j for j in records if j['kind']=='worker' and j['stage']==row['stage']]
            worker_names={j['name'] for j in jobs};active=[r for r in rows if r['name'] in worker_names]
            other_names={j['name'] for j in records if j['kind']=='worker' and j['stage']!=row['stage']}
            if any(r['name'] in other_names for r in rows):raise RuntimeError('Workers still active under another minibatch prior')
            failures=b.read(d/'failures.json') if (d/'failures.json').exists() else {}
            parents=sorted({j['job'] for j in jobs if any(i not in done and str(i) not in failures for i in j['indices'])})
            try:states=b.accounting(parents) if parents else {}
            except (RuntimeError,subprocess.TimeoutExpired) as exc:
                print('Accounting unavailable; waiting: '+str(exc),flush=True);time.sleep(60);continue
            adjusted=[dict(j,attempt=3 if j['attempt']==2 else 1) for j in jobs]
            pending,new=b.plan_work(row['indices'],adjusted,rows,set(done),failures,states,first_terminal,time.time())
            if new:failures.update(new);atomic(d/'failures.json',failures)
            prior_in_pass=sum(len(r['indices']) for r in plan[:s['stage']] if r['iteration']==row['iteration'])
            atomic(root/'heartbeat.json',dict(job=current,time=time.time(),iteration=row['iteration'],batch=row['batch'],
              committed_updates=s['stage'],total_updates=len(plan),batch_completed=len(done),batch_total=len(row['indices']),
              genes_completed_this_pass=prior_in_pass+len(done),genes_per_pass=cfg['expected_genes'],failed=len(failures),
              running=sum(r['state']=='RUNNING' for r in active),pending=sum(r['state']=='PENDING' for r in active),
              all_user_slots=len(rows),poll_seconds=60))
            if failures:raise RuntimeError('Minibatch stopped: genes exhausted 24G/48G attempts; see '+str(d/'failures.json'))
            if len(done)==len(row['indices']) and not active:
                s=commit(root,row,s,list(done.values()),tissues,cfg['rho']);publish(root,plan,s,tissues)
                if (root/'PAUSE_AFTER_BATCH.json').exists():atomic(root/'PAUSED.json',dict(stage=s['stage'],time=time.time()));return
                continue
            eligible=set(row['indices'])
            if row['stage']==1:
                pilot=row['indices'][:3]
                if not all(i in done for i in pilot):eligible=set(pilot)
                elif not (root/'PREFLIGHT_PASS.json').exists():
                    if sum(done[i]['n_fits'] for i in pilot)==0:raise RuntimeError('Preflight genes have no fitted tissues')
                    atomic(root/'PREFLIGHT_PASS.json',dict(indices=pilot,stage=1,time=time.time()))
            capacity=min(cfg['worker_cap']-len(active),cfg['user_slot_budget']-len(rows))
            for attempt in (2,1):
                available=[i for i,a in pending if a==attempt and i in eligible]
                while available and capacity>0:
                    chosen=available[:min(100,capacity)];serial=1+sum(j['kind']=='worker' for j in b.jobs(root))
                    job=submit(root,cfg,'genes_%06d'%serial,'worker',row,chosen,attempt)
                    if job is None:capacity=0;break
                    available=available[len(chosen):];capacity-=len(chosen)
            time.sleep(cfg['poll_seconds'])

def launch(root,cfg,resume=False):
    records=reconcile(root,cfg);rows=b.queue()
    if (root/'DONE.json').exists():print('Four passes already complete.');return
    orchestrators=[j for j in records if j['kind'] in ('prepare','controller')]
    active=[r for r in rows if r['name'] in {j['name'] for j in orchestrators}]
    if active:print('Existing orchestrator(s): '+', '.join(r['job'] for r in active));return
    if orchestrators:
        states=b.accounting([j['job'] for j in orchestrators])
        if any(states.get(j['job']) not in b.TERMINAL for j in orchestrators):
            print('Waiting for accounting; no duplicate controller submitted. Rerun resume.sh.');return
    if resume:
        for name in ('ERROR.json','PAUSED.json','PAUSE_AFTER_BATCH.json'):
            if (root/name).exists():os.replace(str(root/name),str(root/'errors'/(name+'.'+uuid.uuid4().hex)))
    elif (root/'ERROR.json').exists() or (root/'PAUSED.json').exists():raise RuntimeError('Inspect status and use resume.sh')
    kind='controller' if (root/'READY.json').exists() else 'prepare'
    job=submit(root,cfg,kind+'_launch_%03d'%(len(orchestrators)+1),kind,dry_run=True)
    if job is None:print('No free user job slot; run resume.sh when one opens.')

def install(root):
    if root!=ROOT.resolve():raise RuntimeError('This bundle is scoped to '+str(ROOT))
    b.verify_code(HERE)
    with b.lock(PROJECT/'.smooth_em_install.lock'):
        if not root.exists():
            source_cfg=b.read(SOURCE/'config.json')
            if b.digest(SOURCE/'config.json')!=(SOURCE/'CONFIG_SHA256').read_text().strip() or not (SOURCE/'full_DONE.json').exists():
                raise RuntimeError('Native L=1 source is not complete/validated')
            env=verify_environment(SOURCE,b)
            staging=root.with_name('.'+root.name+'.install.'+uuid.uuid4().hex);staging.mkdir()
            for d in ('code','inputs','environment','jobs','logs','locks','errors'):(staging/d).mkdir()
            for line in (HERE/'SHA256SUMS').read_text().splitlines():
                _,name=line.split('  ',1);dest=staging/'code'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(str(HERE/name),str(dest))
            shutil.copyfile(str(HERE/'SHA256SUMS'),str(staging/'code/SHA256SUMS'))
            prior_sha=b.digest(PRIOR_SOURCE);shutil.copyfile(str(PRIOR_SOURCE),str(staging/'inputs/source_comparison.rds'))
            if b.digest(staging/'inputs/source_comparison.rds')!=prior_sha:raise RuntimeError('Starting-density file changed while copying')
            shutil.copyfile(str(SOURCE/'CACHE_MANIFEST.json'),str(staging/'CACHE_MANIFEST.json'))
            cache=source_cfg['source']
            (staging/'CACHE_ROOT').write_text(cache+'\n')
            (staging/'CACHE_CONFIG_SHA256').write_text(source_cfg['source_config_sha256']+'\n')
            (staging/'environment/library.path').write_text(env['library']+'\n')
            cfg=dict(root=str(root),model=MODEL,native_source=str(SOURCE),native_config_sha256=b.digest(SOURCE/'config.json'),
              environment_sha256=b.digest(SOURCE/'environment/ENV_READY.json'),prior_source=str(PRIOR_SOURCE),prior_source_sha256=prior_sha,
              bundle_manifest_sha256=b.digest(HERE/'SHA256SUMS'),id=object_hash(str(root))[:8],
              created_utc=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S'),
              expected_genes=18263,expected_tissues=27,passes=4,batch_size=300,rho=.8,seed=20261119,
              account='pi-dfreedman',partition='caslake',worker_cap=300,user_slot_budget=1000,poll_seconds=60)
            atomic(staging/'config.json',cfg);(staging/'CONFIG_SHA256').write_text(b.digest(staging/'config.json')+'\n')
            os.rename(str(staging),str(root))
        cfg=config(root)
        if cfg['bundle_manifest_sha256']!=b.digest(HERE/'SHA256SUMS'):raise RuntimeError('Different bundle already installed')
        with b.lock(root/'.launch.lock'):launch(root,cfg)
    print('Independent results: '+str(root))
    print('Automatic three-gene preflight within batch 1, then four full online passes (000..003).')

def run_job(root,key):
    cfg=config(root)
    if os.environ.get('SLURM_JOB_ACCOUNT')!='pi-dfreedman' or os.environ.get('SLURM_JOB_PARTITION')!='caslake':raise RuntimeError('Wrong account/partition')
    p=root/'jobs'/(key+'.json');payload=b.read(p if p.exists() else root/'jobs'/(key+'.intent.json'))
    job=os.environ.get('SLURM_ARRAY_JOB_ID') or os.environ['SLURM_JOB_ID'];seen=root/'jobs'/(key+'.seen.json')
    if payload.get('job',job)!=job or (seen.exists() and b.read(seen)['job']!=job):raise RuntimeError('Duplicate job identity')
    atomic(seen,dict(job=job))
    try:
        if payload['kind']=='prepare':
            prepare(root,cfg)
            if not submit(root,cfg,'controller_initial','controller',dependency='afterok:'+job):
                raise RuntimeError('Prepared successfully; no controller slot. Use resume.sh.')
        elif payload['kind']=='controller':controller(root,cfg)
        elif payload['kind']=='worker':worker(root,cfg,payload)
        else:raise RuntimeError('Invalid job kind')
    except Exception as exc:
        if payload['kind']!='worker' and not (root/'ERROR.json').exists():
            atomic(root/'ERROR.json',dict(error=str(exc),job=job,time=time.time()))
        raise

def status(root):
    cfg=config(root)
    print('Results: '+str(root))
    print('pi-dfreedman / caslake; L=10; rho=0.8; 4 passes; balanced 299/300-gene batches.')
    print('Smooth p<1e-2 starting priors: 80% fitted mass + 20% uniform; initial minimum 1/85.')
    print('24G workers / 48G retries; poll 60 s; up to 300 workers within the current batch.')
    for name in ('heartbeat.json','PREFLIGHT_PASS.json','ERROR.json','PAUSED.json','DONE.json'):
        if (root/name).exists():print(name+': '+(root/name).read_text().strip())
    names={j['name'] for j in b.jobs(root)};rows=[r for r in b.queue() if r['name'] in names]
    from collections import Counter
    print('Current workflow jobs: '+str(dict(Counter(r['state'] for r in rows))))
    if not (root/'READY.json').exists():print('Preparation not yet complete; inspect logs/prepare_*.err/out.')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=('start','resume','status','job','pause'))
    p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--key');a=p.parse_args();root=a.root.resolve()
    if not socket.gethostname().split('.')[0].startswith('midway3-'):raise RuntimeError('Run this bundle on Midway3')
    if root!=ROOT.resolve():raise RuntimeError('Wrong run root')
    if a.action=='start':install(root)
    elif a.action=='job':run_job(root,a.key)
    elif a.action=='status':status(root)
    elif a.action=='pause':
        config(root);atomic(root/'PAUSE_AFTER_BATCH.json',dict(time=time.time()));print('Will pause after committing the current minibatch.')
    else:
        cfg=config(root)
        with b.lock(root/'.launch.lock'):launch(root,cfg,resume=True)
if __name__=='__main__':main()
