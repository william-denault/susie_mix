"""Slurm execution for cached two-study minibatch SQUAREM."""
import argparse, csv, hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode=True
import minibatch as mb
import batch_experiment as ex

SOURCE=Path('/project2/mstephens/wdenault/susie_mix/workflows/slider_online_015_025')
DEST=Path('/project2/mstephens/wdenault/susie_mix_2tissue')

def rrun(root,mode,*args):
    subprocess.check_call(['Rscript','--vanilla',str(root/'code/engine.R'),mode,str(root)]+[str(a) for a in args])

def md5(path):
    h=hashlib.md5()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def assert_paused(root,rows):
    cfg=mb.read(root/'config.json');old=mb.read(SOURCE/'config.json')
    own=[r for r in rows if r['name'] in mb.names(old)]
    if any(r['name']==mb.names(old)[1] or r['state']!='PENDING' or r['reason']!='JobHeldUser' for r in own):
        raise RuntimeError('Original EM is not drained and held; leave results unchanged and pause it first')
    if (SOURCE/'pending_submission.json').exists():raise RuntimeError('Original workflow has an unresolved submission')
    if (SOURCE/'ERROR.json').exists():raise RuntimeError('Original workflow has an error; inspect before snapshotting')
    if not own and not (SOURCE/'COMPLETE.json').exists():
        raise RuntimeError('No held source controller found; confirm source state before starting')

def check_receipt(root,d,gene):
    f=d/'receipts'/(gene+'.json')
    if not f.exists():return False
    r=mb.read(f)
    if r['gene']!=gene or r['input_sha256']!=mb.cached_sha(d/'input.rds'):
        raise RuntimeError('Wrong-prior completion receipt: '+gene)
    for rel,v in r['files'].items():
        p=d/rel
        if not p.exists() or mb.stamp(p)!=v['stamp']:raise RuntimeError('Saved output changed: '+str(p))
    return True

mb.is_done=check_receipt

def worker(root,taskfile,index):
    task=mb.read(taskfile);d=Path(task['stage_dir']);g=task['genes'][index-1]
    if d.resolve().parent not in ((root/'evaluations').resolve(),(root/'cache').resolve()):
        raise RuntimeError('Foreign task directory')
    if mb.sha(d/'input.rds')!=task['input_sha256']:raise RuntimeError('Frozen input changed')
    (d/'locks').mkdir(exist_ok=True)
    with mb.lock(d/'locks'/(g+'.lock')):
        if check_receipt(root,d,g):return
        x=mb.read(d/'input.json')
        if x['kind']!='prepare' and not check_receipt(root,root/'cache/prepared',g):
            raise RuntimeError('Missing/changed prepared inputs: '+g)
        started=time.time();rrun(root,'prepare' if x['kind']=='prepare' else 'fit',d,g)
        files={name+'/'+g+'.rds':dict(stamp=mb.stamp(d/name/(g+'.rds')),
          sha256=mb.sha(d/name/(g+'.rds'))) for name in ('results','summaries')}
        mb.atomic(d/'receipts'/(g+'.json'),dict(gene=g,input_sha256=task['input_sha256'],
          files=files,result_md5=md5(d/'results'/(g+'.rds')),
          summary_md5=md5(d/'summaries'/(g+'.rds')),seconds=time.time()-started))

def publish(root,state):
    rows=[]
    initial=[dict(arm=a['name'],study=a.get('study','test'),tissue=a['tissue'],cycle=0,
      stage=0,method='initialization',alpha=0,evaluations=0,
      weights=a['initial_weights'],grid=a['grid'],bound=None,genes=len(a['genes']))
      for a in state['arms']]
    for h in initial+state['history']:
        for delta,w in zip(h['grid'],h['weights']):
            rows.append(dict((k,v) for k,v in h.items() if k not in ('grid','weights')))
            rows[-1].update(slider=delta,weight=w)
    for row in rows:
        for k,v in dict(iteration=0,batch=0,update=0,rho=1.,damping_step=0).items():row.setdefault(k,v)
    if rows:mb.writecsv(root/'prior_history.csv',rows)
    ev=[]
    for h in state['evaluations']:
        ev.append({k:v for k,v in h.items() if k not in ('input','output')})
    for row in ev:
        for k,v in dict(iteration=0,batch=0,update=0,rho=1.,damping_step=0).items():row.setdefault(k,v)
        row.setdefault('max_undamped_mapping_change',row['max_mapping_change'])
    if ev:mb.writecsv(root/'evaluation_history.csv',ev)
    for a in state['arms']:
        d=root/'studies'/a['study']/a['name'];d.mkdir(parents=True,exist_ok=True)
        own=[r for r in rows if r['arm']==a['name']]
        if own:mb.writecsv(d/'prior_history.csv',own)
        mb.writecsv(d/'latest_prior.csv',[dict(slider=g,weight=w) for g,w in zip(a['grid'],a['weights'])])
        mb.atomic(d/'status.json',{k:v for k,v in a.items() if k not in ('genes','batch_plan','warm_by_gene')})
        if a['status']!='running':mb.atomic(d/'FINAL.json',dict(status=a['status'],results=a['warm']+'/results',
          evaluated_prior=a['warm']+'/input.json',cycle=a['cycle'],evaluations=a['evaluations']))

def cleanup(root,state):
    protected={str(Path(p).resolve()) for p in ex.protected_results(state)}
    base=root/'evaluations'
    if base.is_symlink():raise RuntimeError('Unsafe evaluation cleanup root')
    for d in base.glob('eval_*'):
        if d.is_symlink() or d.resolve().parent!=base.resolve():raise RuntimeError('Unsafe evaluation cleanup path')
        if str(d.resolve()) in protected or not (d/'aggregate.json').exists():continue
        if (d/'RETIRED.json').exists():continue
        directory=d/'results'
        if directory.is_symlink() or directory.resolve().parent!=d.resolve():raise RuntimeError('Unsafe cleanup path')
        files=list(directory.iterdir()) if directory.exists() else []
        if any(p.is_symlink() or not p.is_file() or not (p.suffix=='.rds' or re.fullmatch(r'\.two_write_[A-Za-z0-9]+',p.name)) for p in files):
            raise RuntimeError('Unexpected file in obsolete experiment results')
        for p in files:p.unlink()
        mb.atomic(d/'RETIRED.json',dict(files=len(files),history_and_summaries_preserved=True))

def prepare_input(root,ev):
    d=Path(ev['directory']);d.mkdir(parents=True,exist_ok=True)
    if not (d/'input.json').exists():mb.atomic(d/'input.json',ev)
    elif mb.read(d/'input.json')!=ev:raise RuntimeError('Evaluation input changed')
    if not (d/'input.rds').exists():rrun(root,'input',d)
    return d

def submit_work(root,ev,rows,limit=None,submitted=None):
    d=prepare_input(root,ev);genes=ev['genes'];cfg=mb.read(root/'config.json')
    active,attempts,nworkers=active_assignments(root,d,rows,ev['stage'])
    done={g for g in genes if check_receipt(root,d,g)}
    print('%s: %d/%d validated; %d active'%(d.name,len(done),len(genes),len(active)),flush=True)
    if len(done)==len(genes) and not active:
        if not (d/'aggregate.json').exists():rrun(root,'collect',d)
        return True
    todo=[g for g in genes if g not in active and g not in done]
    import quota_retry
    limits=quota_retry.limits(root,d,genes)
    failed=[g for g in todo if attempts.get(g,0)>=limits[g]]
    if failed:raise RuntimeError('Reviewed worker attempt limit exhausted; no gene skipped: '+','.join(failed[:15]))
    slots=max(0,min(cfg['workers']-nworkers,mb.submission_budget(rows,cfg)-len(rows)))
    if cfg.get('scheduler')=='parallel_independent_arms_v1':
        import parallel_arms
        slots=parallel_arms.capacity(rows,cfg)
    if limit is not None:slots=min(slots,limit)
    if slots and todo and mb.safe_window(rows,cfg):
        # Frozen preparation runtime is a useful first estimate; replace with
        # the last same-arm fit time when available. Unknowns use the median.
        timing=mb.read(root/'runtime_seconds.json') if (root/'runtime_seconds.json').exists() else {}
        arm_timing=mb.read(root/'runtime_by_arm.json') if (root/'runtime_by_arm.json').exists() else {}
        timing.update(arm_timing.get(ev['name'],{}))
        vals=sorted(timing.values());median=vals[len(vals)//2] if vals else 0
        todo.sort(key=lambda g:(-timing.get(g,median),g))
        seqfile=root/'next_task.json'
        number=mb.read(seqfile)['next'] if seqfile.exists() else 1
        mb.atomic(seqfile,dict(next=number+1))
        td=root/'tasks'/('task_%06d'%number);td.mkdir(parents=True)
        task=dict(directory=str(td),genes=todo[:slots],stage=ev['stage'],stage_dir=str(d),input_sha256=mb.sha(d/'input.rds'))
        mb.atomic(td/'task.json',task)
        ix=mb.read(d/'task_index.json') if (d/'task_index.json').exists() else []
        ix.append(str(td));mb.atomic(d/'task_index.json',ix)
        job=mb.submit(root,'workers',rows,task)
        if submitted is not None:submitted.append((job,task))
    return False

def active_assignments(root,d,rows,stage):
    state=mb.read(root/'state.json') if (root/'state.json').exists() else {}
    if state.get('parallel_version'):
        import parallel_arms
        return parallel_arms.assignments(root,d,rows,stage,state)
    cfg=mb.read(root/'config.json');own=[r for r in rows if r['name']==mb.names(cfg)[1]]
    index=mb.read(d/'task_index.json') if (d/'task_index.json').exists() else []
    jobs={};attempts={};active=set()
    for entry in index:
        p=Path(entry)/'submission.json'
        if not p.exists():continue
        sub=mb.read(p);task=sub['task']
        if task['stage']!=stage:raise RuntimeError('Foreign stage in task index')
        jobs[sub['job']]=task
        for g in task['genes']:attempts[g]=attempts.get(g,0)+1
    for row in own:
        if row['array'] not in jobs:raise RuntimeError('Unregistered worker array: '+row['array'])
        task=jobs[row['array']];k=int(row['job'].rsplit('_',1)[1])-1
        if not 0<=k<len(task['genes']):raise RuntimeError('Invalid task number')
        g=task['genes'][k]
        if g in active:raise RuntimeError('Duplicate active assignment: '+g)
        active.add(g)
    return active,attempts,len(own)

def control(root):
    mb.verify_code(root/'code')
    if (root/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json before --resume')
    with mb.wait_for_scheduler(),mb.lock(root/'.controller.lock'):
        frozen=root/'minibatch_config.json'
        if frozen.exists() and mb.read(frozen)['sha256']!=mb.sha(root/'config.json'):
            raise RuntimeError('Frozen minibatch configuration changed')
        pending=root/'pending_submission.json'
        if pending.exists():
            import submission_receipts
            payload=submission_receipts.wait_for_receipt(root,mb,mb.read(pending))
            mb.atomic(Path(payload['task']['directory'])/'submission.json',payload)
            pending.unlink()
        rows=mb.queue();cfg=mb.read(root/'config.json')
        ctl=mb.names(cfg)[0];selfjob=os.environ.get('SLURM_JOB_ID')
        # Reserve a durable after-any successor before doing expensive work.
        successors=[r for r in rows if r['name']==ctl and r['job']!=selfjob]
        if not successors:mb.submit(root,'controller',rows,dependency=selfjob)
        import quota_retry
        if not quota_retry.storage_ok(root):return
        rows=mb.queue()
        prep=mb.read(root/'preparation.json')
        if not (Path(prep['directory'])/'aggregate.json').exists():
            submit_work(root,prep,rows);return
        state=mb.read(root/'state.json');publish(root,state)
        if cfg.get('scheduler')=='parallel_independent_arms_v1':
            if state.get('parallel_version')!=1:raise RuntimeError('Parallel checkpoint is missing')
            import parallel_arms
            parallel_arms.step(root,state,cfg,sys.modules[__name__]);return
        ev=ex.request(state,cfg)
        if ev is None:
            mb.atomic(root/'COMPLETE.json',dict(stage=state['stage'],arms={a['name']:a['status'] for a in state['arms']}))
            print('Both studies reached the pass budget and completed final full refits. Check full-map residuals; this is not a convergence declaration.');return
        if not state['current']:
            ev['directory']=str(root/'evaluations'/('eval_%05d'%ev['stage']))
            ev['started']=time.time()
            state['current']=ev;mb.atomic(root/'state.json',state)
        ev=state['current']
        if submit_work(root,ev,rows):
            result=mb.read(Path(ev['directory'])/'aggregate.json')
            result['wall_seconds']=time.time()-ev.get('started',time.time())
            state=ex.advance(state,ev,result,ev['directory'],cfg)
            # State is the single transaction commit; publication/cleanup are replayable.
            mb.atomic(root/'state.json',state);publish(root,state)
            timing=mb.read(root/'runtime_seconds.json') if (root/'runtime_seconds.json').exists() else {}
            by_arm=mb.read(root/'runtime_by_arm.json') if (root/'runtime_by_arm.json').exists() else {}
            own=by_arm.setdefault(ev['name'],{})
            # Exact-prior adoption is not evidence that a gene is cheap to refit.
            audit={r['gene']:r for r in mb.csvrows(Path(ev['directory'])/'audit.csv')}
            for g in ev['genes']:
                if audit[g].get('fit_reused')!='TRUE':
                    own[g]=mb.read(Path(ev['directory'])/'receipts'/(g+'.json'))['seconds']
            mb.atomic(root/'runtime_by_arm.json',by_arm);cleanup(root,state)

def launch(root):
    with mb.wait_for_scheduler(),mb.lock(root/'.launch.lock'):
        rows=mb.queue();cfg=mb.read(root/'config.json')
        if (root/'COMPLETE.json').exists():print('Experiments are complete.');return
        if (root/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json; do not discard saved results')
        if any(r['name'] in mb.names(cfg) for r in rows):print('Experiment jobs already queued/running.');return
        mb.submit(root,'controller',rows)

def status(root):
    cfg=mb.read(root/'config.json');state=mb.read(root/'state.json')
    print('Study A: Kidney and Blood / Thyroid start. Study B: independent Kidney and Muscle / wide-grid starts.')
    print('Minibatch SQUAREM: %d passes x %d batches per experiment; alpha cap=%g.'%
          (cfg['passes'],cfg['batches'],cfg['alpha_max']))
    print('Scheduled rho = %.6g * (%g / (%g + t - 1))^%g; t counts damped batch updates separately per arm.'%
          (cfg['rho0'],cfg['rho_offset'],cfg['rho_offset'],cfg['rho_decay']))
    print('Same batch throughout each update; batch-only objective safeguard. Final full refit and diagnostic; no automatic convergence claim.')
    if state.get('parallel_version'):
        print('Four independent arms share up to %d workers; each arm retains sequential e0/e1/trial phases.'%cfg['workers'])
    for a in state['arms']:
        print('%s: %s; accepted batch updates %d/%d; pass %d, next batch %d; genes %d'%
              (a['name'],a['status'],a['update']-1,cfg['passes']*cfg['batches'],min(a['pass_number'],cfg['passes']),a['batch'],len(a['genes'])))
        if a['status']=='running' and a['pass_number']<=cfg['passes']:
            print('  Damping starts at update %d; this batch t=%d, rho=%.6g.'%
                  (cfg['damping_start_updates'][a['name']],ex.damping_step(cfg,a),ex.arm_rho(cfg,a)))
    current=list(state.get('currents',{}).values()) if state.get('parallel_version') else ([state['current']] if state['current'] else [])
    for e in current:
        d=Path(e['directory'])
        print('Current: %s / pass %d batch %d / %s; rho=%.6g; %d/%d receipts'%
              (e['name'],e['iteration'],e['batch'],e['phase'],e['rho'],len(list((d/'receipts').glob('*.json'))),len(e['genes'])))
    if (root/'ERROR.json').exists():print((root/'ERROR.json').read_text())
    import quota_retry
    quota_retry.status(root)
    rows=mb.queue();print('Experiment jobs:',sum(r['name'] in mb.names(cfg) for r in rows),'All-user slots:',len(rows),'/300')

def main():
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['control','worker','launch','status']);p.add_argument('root',type=Path)
    p.add_argument('extra',nargs='*');a=p.parse_args();root=a.root.resolve()
    if a.mode=='control' and (root/'COMPLETE.json').exists():return
    if a.mode=='worker':worker(root,Path(a.extra[0]),int(a.extra[1]))
    elif a.mode=='control':
        try:control(root)
        except Exception as e:
            if not (root/'ERROR.json').exists():
                mb.atomic(root/'ERROR.json',dict(error=str(e),job=os.environ.get('SLURM_JOB_ID'),time=time.time()))
            raise
    elif a.mode=='launch':launch(root)
    else:status(root)
if __name__=='__main__':main()
