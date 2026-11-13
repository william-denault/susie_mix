"""Interleave independent arms; preserve the existing per-arm scientific map.

One immutable evaluation per arm. IDs are allocated before any workers start;
completion order may differ from ID order. The state file is the commit point.
"""
import copy, time
from pathlib import Path
import minibatch as mb
import batch_experiment as ex


def current_evaluations(state):
    return sorted(state.get('currents', {}).values(), key=lambda e:e['stage'])


def upgrade_state(state, largest_id=0):
    if state.get('parallel_version'):
        raise RuntimeError('Parallel scheduling is already installed')
    s=copy.deepcopy(state)
    e=s.pop('current', None)
    s.update(parallel_version=1, current=None, currents={},
             next_stage=max(s['stage'],largest_id,e['stage'] if e else 0)+1)
    if e:s['currents'][str(e['arm'])]=e
    return s


def expected(state, cfg, arm, stage):
    # Reuse the serial request builder, choosing exactly this running arm.
    view=dict(state,current=None,turn=arm,stage=stage-1)
    e=ex.request(view,cfg)
    if e is None or e['arm']!=arm:raise RuntimeError('Arm is not eligible for evaluation')
    return e


def reserve(state,cfg,root):
    s=copy.deepcopy(state)
    for i,a in enumerate(s['arms']):
        if a['status']!='running' or str(i) in s['currents']:continue
        stage=s['next_stage'];s['next_stage']+=1
        e=expected(s,cfg,i,stage)
        e.update(directory=str(root/'evaluations'/('eval_%05d'%stage)),started=time.time())
        s['currents'][str(i)]=e
    return s


def advance(state,ev,result,cfg):
    if state['currents'].get(str(ev['arm']))!=ev:
        raise RuntimeError('Unregistered or already committed evaluation')
    want=expected(state,cfg,ev['arm'],ev['stage'])
    if any(ev.get(k)!=v for k,v in want.items()):
        raise RuntimeError('Frozen arm/prior/phase/batch changed')
    # The serial algorithm mutates only this arm, history, and turn/stage/current.
    # Use its unchanged implementation, then restore the global allocation state.
    view=dict(state,stage=ev['stage']-1,current=ev)
    s=ex.advance(view,ev,result,ev['directory'],cfg)
    s['stage']=max(state['stage'],ev['stage'])
    del s['currents'][str(ev['arm'])]
    return s


def assignments(root,d,rows,stage,state):
    """Validate all live arrays, then return this evaluation's assignments."""
    cfg=mb.read(root/'config.json');jobs={};attempts={};active=set()
    entries=current_evaluations(state)
    if not any(e['stage']==stage and Path(e['directory'])==d for e in entries):
        raise RuntimeError('Evaluation is not registered in parallel state')
    for e in entries:
        ed=Path(e['directory']);ix=ed/'task_index.json'
        for td in mb.read(ix) if ix.exists() else []:
            td=Path(td)
            if td.is_symlink() or td.resolve().parent!=(root/'tasks').resolve():
                raise RuntimeError('Foreign task directory in evaluation index')
            p=td/'submission.json'
            if not p.exists():continue
            sub=mb.read(p);t=sub['task']
            if t['stage']!=e['stage'] or Path(t['stage_dir'])!=ed or len(set(t['genes']))!=len(t['genes']) or not set(t['genes'])<=set(e['genes']):
                raise RuntimeError('Foreign stage/genes in task index')
            if sub['job'] in jobs:raise RuntimeError('Array registered twice')
            jobs[sub['job']]=t
            if e['stage']==stage:
                for g in t['genes']:attempts[g]=attempts.get(g,0)+1
    own=[r for r in rows if r['name']==mb.names(cfg)[1]]
    seen=set()
    for row in own:
        if row['array'] not in jobs:raise RuntimeError('Unregistered worker array: '+row['array'])
        t=jobs[row['array']];k=int(row['job'].rsplit('_',1)[1])-1
        if not 0<=k<len(t['genes']):raise RuntimeError('Invalid task number')
        g=t['genes'][k];key=(t['stage'],g)
        if key in seen:raise RuntimeError('Duplicate active assignment: '+g)
        seen.add(key)
        if t['stage']==stage:active.add(g)
    return active,attempts,len(own)


def allocation(entries,slots):
    """Water-fill active counts, using spare capacity from short/finished arms."""
    out={stage:0 for stage,active,todo in entries}
    for _ in range(max(0,slots)):
        eligible=[(active+out[stage],stage) for stage,active,todo in entries if out[stage]<todo]
        if not eligible:break
        _,stage=min(eligible);out[stage]+=1
    return out


def capacity(rows,cfg):
    ctl,worker=mb.names(cfg)
    nworkers=sum(r['name']==worker for r in rows)
    # Always reserve current and successor controller slots, including a freshly
    # acknowledged successor that squeue has not displayed yet.
    missing=max(0,2-sum(r['name']==ctl for r in rows))
    return max(0,min(cfg['workers']-nworkers,mb.submission_budget(rows,cfg)-len(rows)-missing))


def acknowledged_rows(rows,submitted,cfg):
    # Do not spend the same slots twice if a fresh sbatch is not yet in squeue.
    # Retain its reservation through this controller turn (even if already done).
    out=list(rows);known={r['job'] for r in rows}
    for job,task in submitted:
        for k in range(1,len(task['genes'])+1):
            jid=job+'_'+str(k)
            if jid not in known:
                out.append(dict(job=jid,array=job,name=mb.names(cfg)[1],state='PENDING',reason='AcknowledgedSubmission',start='N/A'))
                known.add(jid)
    return out


def record_timing(root,ev):
    path=root/'runtime_by_arm.json';by_arm=mb.read(path) if path.exists() else {}
    own=by_arm.setdefault(ev['name'],{})
    audit={r['gene']:r for r in mb.csvrows(Path(ev['directory'])/'audit.csv')}
    for g in ev['genes']:
        if audit[g].get('fit_reused')!='TRUE':
            own[g]=mb.read(Path(ev['directory'])/'receipts'/(g+'.json'))['seconds']
    mb.atomic(path,by_arm)


def step(root,state,cfg,runner):
    state=reserve(state,cfg,root);mb.atomic(root/'state.json',state)
    # Collect at most one evaluation per arm in a turn. Each arm's dependent
    # phase becomes eligible only after its complete, validated map commits.
    for ev in current_evaluations(state):
        rows=mb.queue()
        if runner.submit_work(root,ev,rows,limit=0):
            result=mb.read(Path(ev['directory'])/'aggregate.json')
            result['wall_seconds']=time.time()-ev.get('started',time.time())
            state=advance(state,ev,result,cfg)
            mb.atomic(root/'state.json',state);runner.publish(root,state)
            record_timing(root,ev);runner.cleanup(root,state)
    state=reserve(state,cfg,root);mb.atomic(root/'state.json',state)
    evaluations=current_evaluations(state)
    if not evaluations:
        mb.atomic(root/'COMPLETE.json',dict(stage=state['stage'],arms={a['name']:a['status'] for a in state['arms']}))
        print('All four experiments completed their pass budget and final full refits; inspect full-map residuals.',flush=True)
        return
    for ev in evaluations:runner.prepare_input(root,ev)
    rows=mb.queue();entries=[];nworkers=0
    for ev in evaluations:
        d=Path(ev['directory'])
        active,attempts,nworkers=assignments(root,d,rows,ev['stage'],state)
        todo=[g for g in ev['genes'] if g not in active and not runner.check_receipt(root,d,g)]
        entries.append((ev['stage'],len(active),len(todo)))
    slots=capacity(rows,cfg)
    shares=allocation(entries,slots);submitted=[]
    for ev in evaluations:
        if not shares[ev['stage']]:continue
        rows=acknowledged_rows(mb.queue(),submitted,cfg)
        runner.submit_work(root,ev,rows,limit=shares[ev['stage']],submitted=submitted)
