"""Resume pass 001 at rho=.3, then fit pass 002 with its final prior fixed."""
import argparse
import collections
import contextlib
import importlib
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

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = Path('/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19')
PATCH = 'final002_2026-11-26'
PREVIOUS_PATCH = 'finish_v2_2026-11-24'
SCHEDULE = dict(remaining_iteration_001_rho=0.3, iteration_002='fixed_final_prior',
                iteration_003='not_run', batch_size=300, completed_updates='preserved')
REPAIR_TASK = '001:000262'
p = r = b = None
BASE_BIND = None
BASE_ATOMIC = None
HASHES = {}


def area(root): return root / PATCH
def manifest(): return b.digest(HERE / 'SHA256SUMS')


def load_runtime(code):
    global p, r, b, BASE_BIND, BASE_ATOMIC
    sys.path.insert(0, str(code))
    p = importlib.import_module('patch_runtime')
    r, b = p.r, p.b
    BASE_BIND = r.bind
    BASE_ATOMIC = r.atomic
    r.old.cached_hash = stable_hash


def stable_hash(path,kind='sha256'):
    path=Path(path)
    def stamp():
        s=path.stat()
        return (s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns)
    for _ in range(3):
        before=stamp();key=(str(path),kind,before)
        if key in HASHES: return HASHES[key]
        value=b.digest(path,kind)
        if before==stamp():
            HASHES[key]=value;return value
    raise RuntimeError('File changed while hashing: '+str(path))


def configuration(root):
    cfg, adapter = p.configuration(root)
    if b.digest(p.HERE / 'SHA256SUMS') != b.digest(HERE / 'inner100_SHA256SUMS'):
        raise RuntimeError('Requires the unchanged installed inner100 bundle')
    verify_predecessor(root)
    b.verify_code(HERE)
    c = b.read(area(root) / 'config.json')
    expected = dict(root=str(root), schedule=SCHEDULE, code_sha256=manifest(),
                    original_config_sha256=b.digest(root/'config.json'),
                    inner100_sha256=b.digest(p.HERE/'SHA256SUMS'))
    if any(c.get(k) != v for k,v in expected.items()):
        raise RuntimeError('Final-schedule identity changed')
    return cfg, adapter


def verify_predecessor(root):
    code=root/PREVIOUS_PATCH/'code'
    if b.digest(code/'SHA256SUMS')!=b.digest(HERE/'finish_v2_SHA256SUMS'):
        raise RuntimeError('Requires the unchanged installed finish_v2 bundle')
    b.verify_code(code)


def orders_for(root):
    plan = b.read(root/'plan.json')
    orders = [[i for row in plan if row['iteration']==it for i in row['indices']] for it in range(4)]
    if not orders[0] or any(len(z)!=len(set(z)) or set(z)!=set(orders[0]) for z in orders):
        raise RuntimeError('Invalid four-pass cohort')
    return orders[:3]


def phase_keys(orders, phase):
    iterations = (0,1) if phase==1 else (phase,)
    return {r.task(it,i) for it in iterations for i in orders[it]}


def phase_for(state, orders):
    used = set(state['consumed'])
    if not phase_keys(orders,1) <= used: return 1
    return 2


def rho_for(state, orders):
    phase = phase_for(state,orders)
    if phase==2: raise RuntimeError('Final pass must never update the prior')
    return .3


def eligible_records(state, done, orders):
    phase = phase_for(state,orders)
    if phase==2: return []
    used = set(state['consumed']); wanted = phase_keys(orders,phase)
    return sorted((v for k,v in done.items() if k in wanted and k not in used),
                  key=lambda v:(v['time'],v['iteration'],v['index']))


def selected_update(state, done, orders):
    available = eligible_records(state,done,orders)
    if len(available)>=300: return available[:300]
    phase = phase_for(state,orders)
    if phase<2 and available and phase_keys(orders,phase)<=set(done): return available
    return []


def commit(root,state,selected,tissues,orders):
    # A short group requires ALL remaining phase completions, not all earlier
    # receipts in this argument; the durable consumed list supplies those.
    phase = phase_for(state,orders); used = set(state['consumed'])
    keys = [z['task'] for z in selected]
    remaining = phase_keys(orders,phase)-used
    if (not keys or len(keys)>300 or len(set(keys))!=len(keys) or not set(keys)<=remaining
            or (len(keys)<300 and set(keys)!=remaining) or phase==2):
        raise RuntimeError('Invalid phase minibatch or duplicate completion')
    rho = rho_for(state,orders); counts = r.sum_counts(selected,len(tissues))
    new = dict(scientific=r.update(state['scientific'],counts,len(keys),rho),
               consumed=state['consumed']+keys,sequence=state['sequence']+1)
    versions = [z['prior_version'] for z in selected]
    record = dict(previous_state_sha256=r.object_hash(state),state=new,tasks=keys,
                  counts=counts,n_genes=len(keys),rho=rho,phase=phase,
                  schedule_sha256=manifest(),final_remainder=len(keys)<300,
                  prior_version_min=min(versions),prior_version_max=max(versions),
                  maximum_prior_lag=state['scientific']['stage']-min(versions),
                  iteration_counts={str(it):sum(r.split_task(k)[0]==it for k in keys) for it in range(4)},
                  receipt_sha256={k:b.digest(r.receipt_path(root,k)) for k in keys},time=time.time())
    path = r.workspace(root)/'updates'/('update_%06d.json'%new['sequence'])
    if path.exists(): raise RuntimeError('Unrecovered durable update; restart controller')
    r.atomic(path,record)
    r.publish_pointer(root,new,tissues)
    return new


def recover(root,migration,tissues,orders):
    s = r.initial_state(root,migration)
    transition = b.read(area(root)/'TRANSITION.json')
    prefix = transition['old_update_hashes']
    files = sorted((r.workspace(root)/'updates').glob('update_*.json'))
    if len(files)<len(prefix): raise RuntimeError('Old update journal was shortened')
    allowed = phase_keys(orders,1)
    for seq,path in enumerate(files,1):
        c = b.read(path); keys = c['tasks']
        if path.name!='update_%06d.json'%seq or c['previous_state_sha256']!=r.object_hash(s):
            raise RuntimeError('Nonsequential or changed EM journal')
        if len(keys)!=len(set(keys)) or set(keys)&set(s['consumed']) or not set(keys)<=allowed:
            raise RuntimeError('Invalid or duplicate update tasks')
        if set(c['receipt_sha256'])!=set(keys): raise RuntimeError('Incomplete receipt hash list')
        for k,h in c['receipt_sha256'].items():
            verify_consumed_receipt(root,path,k,h)
        if seq<=len(prefix):
            if b.digest(path)!=prefix[seq-1] or c['rho']!=.8:
                raise RuntimeError('Original EM history changed')
        else:
            phase=phase_for(s,orders); remaining=phase_keys(orders,phase)-set(s['consumed'])
            if (phase==2 or c.get('schedule_sha256')!=manifest() or c.get('phase')!=phase
                    or c['rho']!=rho_for(s,orders) or not set(keys)<=remaining
                    or not 1<=len(keys)<=300 or (len(keys)<300 and set(keys)!=remaining)):
                raise RuntimeError('Update violates the new pass schedule')
        expected=dict(scientific=r.update(s['scientific'],c['counts'],len(keys),c['rho']),
                      consumed=s['consumed']+keys,sequence=seq)
        if expected!=c['state']: raise RuntimeError('Invalid durable EM state')
        s=expected
    r.publish_pointer(root,s,tissues)
    return s


def freeze(root,state,tissues,orders):
    if phase_for(state,orders)!=2: raise RuntimeError('Cannot freeze before pass 001 is fully consumed')
    source=r.prior_path(root,state['scientific']['stage'])
    expected=dict(stage=state['scientific']['stage'],state_sha256=r.object_hash(state),
                  source_prior=str(source),prior_sha256=b.digest(source),schedule_sha256=manifest(),
                  learned_through_iteration=1,final_iteration=2)
    path=area(root)/'FROZEN_PRIOR.json'
    if path.exists() and b.read(path)!=expected: raise RuntimeError('Frozen final prior changed')
    for dest in (root/'final_priors.csv',root/'iteration_002/priors.csv'):
        if dest.exists() and b.digest(dest)!=expected['prior_sha256']:
            raise RuntimeError('Existing final-prior file differs: '+str(dest))
        if not dest.exists():
            dest.parent.mkdir(parents=True,exist_ok=True)
            tmp=dest.with_name(dest.name+'.tmp.'+uuid.uuid4().hex)
            shutil.copyfile(str(source),str(tmp));os.replace(str(tmp),str(dest))
    if not path.exists(): r.atomic(path,expected)
    return expected


def bind(root,key,migration,tissues):
    it,_=r.split_task(key)
    if it>=2:
        with r.state_lock(root):
            state=b.read(r.workspace(root)/'STATE.json')
            phase=phase_for(state,orders_for(root))
            if it!=2 or phase!=2:
                raise RuntimeError('Worker attempted to cross a pass boundary')
            if it==2:
                frozen=b.read(area(root)/'FROZEN_PRIOR.json')
                if r.object_hash(state)!=frozen['state_sha256']:
                    raise RuntimeError('Final pass state differs from frozen prior')
    value=BASE_BIND(root,key,migration,tissues)
    if it==2:
        frozen=b.read(area(root)/'FROZEN_PRIOR.json')
        if value['prior_sha256']!=frozen['prior_sha256'] or value['prior_version']!=frozen['stage']:
            raise RuntimeError('Final fit bound to the wrong prior')
    return value


def publish_history(root,state,migration,tissues):
    history=[]
    def add(st,it,batch,role,rho):
        for t,w in zip(tissues,st['priors']):
            history.append(dict(iteration=it,batch=batch,stage=st['stage'],prior_role=role,
                                tissue=t,rho=rho,**dict(zip(r.old.COLS,w))))
    add(b.read(root/'inputs/initial_state.json'),0,0,'initial',.8)
    for row in b.read(root/'plan.json')[:migration['initial_state']['stage']]:
        c=b.read(r.old.stage_dir(root,row)/'COMMIT.json')
        add(c['state'],row['iteration'],row['batch'],'updated',c['rho'])
    for seq in range(1,state['sequence']+1):
        c=b.read(r.workspace(root)/'updates'/('update_%06d.json'%seq))
        add(c['state']['scientific'],max(r.split_task(k)[0] for k in c['tasks']),seq,'updated',c['rho'])
    r.old.writecsv(root/'prior_history.csv',history)
    long=[dict(**{k:z[k] for k in ('iteration','batch','stage','prior_role','tissue','rho')},
               slider_index=j+1,slider_value=r.old.GRID[j],probability=z[r.old.COLS[j]])
          for z in history for j in range(17)]
    r.old.writecsv(root/'prior_history_long.csv',long)
    r.old.prior_csv(root/'latest_priors.csv',tissues,state['scientific']['priors'])
    for it in range(3):
        rows=[z for z in history if z['iteration']==it]
        if it==2 and (area(root)/'FROZEN_PRIOR.json').exists():
            rows=[dict(iteration=2,batch=0,stage=state['scientific']['stage'],prior_role='fixed_final',
                       tissue=t,rho=0,**dict(zip(r.old.COLS,w))) for t,w in zip(tissues,state['scientific']['priors'])]
        if rows:
            folder=root/('iteration_%03d'%it)
            r.old.writecsv(folder/'prior_history.csv',rows)
            r.old.prior_csv(folder/'latest_priors.csv',tissues,[[z[c] for c in r.old.COLS] for z in rows[-len(tissues):]])


def assert_future_unstarted(root,records):
    for it in (2,3):
        for folder in (root/('iteration_%03d'%it)/'results',root/('iteration_%03d'%it)/'completed',
                       r.workspace(root)/'bindings'/('%03d'%it),p.area(root)/'bindings'/('%03d'%it)):
            if folder.exists() and any(folder.iterdir()):
                raise RuntimeError('Pass %03d already has saved/bound work; no files or workers changed'%it)
    if any(j['kind']=='worker' and j.get('iteration',j.get('row',{}).get('iteration',0)) in (2,3) for j in records):
        raise RuntimeError('Pass 002/003 already submitted; review required before schedule change')


def stop_old_controllers(root,cfg):
    current=os.environ['SLURM_JOB_ID']; deadline=time.monotonic()+180
    while True:
        records=r.reconcile(root,cfg);rows=b.queue()
        controllers={j['job']:j for j in records if j['kind']=='controller'}
        targets=[]
        for row in rows:
            j=controllers.get(row['job'])
            if j is None or row['job']==current or j.get('schedule_sha256')==manifest(): continue
            if j.get('runtime_patch_sha256') not in (None,p.manifest()):
                raise RuntimeError('Unknown controller runtime; no cancellation')
            if row['name']!=j['name'] or not row['job'].isdigit():
                raise RuntimeError('Ambiguous controller identity; no cancellation')
            targets.append(row)
        if not targets: return
        for row in targets:
            z=b.command(['scancel',row['job']])
            if z.returncode and any(x['job']==row['job'] for x in b.queue()):
                raise RuntimeError('Registered old controller could not stop')
        if time.monotonic()>deadline: raise RuntimeError('Controller handoff timed out')
        time.sleep(2)


def submit(root,cfg,key,kind,it=None,indices=None,attempt=1,dependency=None,dry_run=False):
    a=r.workspace(root); prior=b.resolve(a,key,cfg)
    if prior: return prior['job']
    indices=list(indices or [])
    if kind not in ('worker','controller') or (kind=='worker' and
            (not indices or len(indices)>100 or it not in range(3) or attempt not in (1,2))):
        raise RuntimeError('Invalid final-schedule assignment')
    if len(b.queue())+(len(indices) if kind=='worker' else 1)>cfg['user_slot_budget']: return None
    memory={1:'24G',2:'48G'}[attempt] if kind=='worker' else '8G'
    name='smec_'+cfg['id']+'_'+key
    args=['sbatch','--parsable','--export=ALL','--account=pi-dfreedman','--partition=caslake',
          '--nodes=1','--ntasks=1','--cpus-per-task=1','--mem='+memory,'--time=23:00:00',
          '--open-mode=append','--job-name='+name,'--chdir='+str(root),
          '--output='+str(a/'logs'/(key+'_%A.out')),'--error='+str(a/'logs'/(key+'_%A.err'))]
    if kind=='worker': args+=['--array=0-'+str(len(indices)-1)]
    if dependency: args+=['--dependency='+dependency]
    args += [str(area(root)/'code/job.sh'),str(root),key]
    if dry_run:
        z=b.command(args[:1]+['--test-only']+args[1:])
        if z.returncode: raise RuntimeError('Slurm rejected dry run: '+z.stderr)
    value=dict(key=key,kind=kind,iteration=it,indices=indices,attempt=attempt,name=name,command=args,
               time=time.time(),schedule_sha256=manifest(),runtime_patch_sha256=p.manifest(),
               explicit_resume=key.startswith('c_final002_resume_'))
    intent=a/'jobs'/(key+'.intent.json');r.atomic(intent,value)
    z=b.command(args)
    if z.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*',z.stdout):
        raise RuntimeError('Uncertain submission: intent retained; no blind resubmission')
    value['job']=z.stdout.strip().split(';')[0];r.atomic(a/'jobs'/(key+'.json'),value);intent.unlink()
    print('Submitted %s %s (%s); final schedule'%(kind,value['job'],memory),flush=True)
    return value['job']


def transition(root,cfg,migration,tissues,orders):
    path=area(root)/'TRANSITION.json'
    if not path.exists():
        assert_future_unstarted(root,r.reconcile(root,cfg))
        state=recover_legacy(root,migration,tissues)
        if any(r.split_task(k)[0]>=2 for k in state['consumed']): raise RuntimeError('Future pass already consumed')
        files=sorted((r.workspace(root)/'updates').glob('update_*.json'))
        r.atomic(path,dict(state_sha256=r.object_hash(state),old_update_hashes=[b.digest(x) for x in files],
                          schedule_sha256=manifest(),switch_after_stage=state['scientific']['stage'],
                          remaining_001_rho=.3,final_iteration=2,time=time.time()))
    if b.read(path)['schedule_sha256']!=manifest(): raise RuntimeError('Transition identity changed')


def repair_known_fit(root,migration,cache,tissues):
    # Retain the already completed v2 quarantine/refit decision and its original
    # attempt history. Do not try to repair a now-absent quarantined receipt again.
    previous=root/PREVIOUS_PATCH/'repair_gene_000262/REPAIR.json'
    marker=area(root)/'repair_gene_000262/REPAIR.json'
    if marker.exists():
        inherited=b.read(marker)
        if 'inherited_marker' in inherited:
            if (inherited['inherited_marker']!=str(previous) or
                    b.digest(previous)!=inherited['inherited_marker_sha256']):
                raise RuntimeError('Inherited gene-262 repair record changed')
            return
    elif previous.exists():
        outcome=b.read(previous)
        if outcome.get('action') not in ('already_valid','receipt_revalidated','quarantined_for_refit'):
            raise RuntimeError('Unknown predecessor gene-262 repair outcome')
        if outcome['action']=='quarantined_for_refit' and (
                outcome.get('task')!=REPAIR_TASK or not isinstance(outcome.get('previous_jobs'),list)):
            raise RuntimeError('Invalid predecessor quarantine record')
        r.atomic(marker,dict(outcome,inherited_marker=str(previous),inherited_marker_sha256=b.digest(previous)))
        return
    elif (previous.parent/'QUARANTINE_INTENT.json').exists():
        raise RuntimeError('Predecessor quarantine was interrupted; inspect it before continuing')
    from repair_fit import repair
    return repair(root,p,r,b,HERE,area(root),REPAIR_TASK,migration,cache,tissues)


def verify_consumed_receipt(root,commit_path,key,expected):
    actual=r.old.cached_hash(r.receipt_path(root,key))
    if actual==expected: return
    from receipt_audit import verify_alias
    verify_alias(root,area(root),commit_path,key,expected,actual,p,r,b,manifest())


def recover_legacy(root,migration,tissues):
    # Replays the unchanged old .8 journal, accepting only independently verified
    # aliases for byte-changed receipts. Never edits a historical commit.
    state=r.initial_state(root,migration)
    for seq,path in enumerate(sorted((r.workspace(root)/'updates').glob('update_*.json')),1):
        c=b.read(path);keys=c['tasks']
        if (path.name!='update_%06d.json'%seq or c['previous_state_sha256']!=r.object_hash(state)
                or len(keys)!=len(set(keys)) or set(keys)&set(state['consumed'])
                or c['rho']!=.8 or any(r.split_task(k)[0]>=2 for k in keys)
                or set(c['receipt_sha256'])!=set(keys)):
            raise RuntimeError('Invalid original completion-update journal')
        for key,expected in c['receipt_sha256'].items(): verify_consumed_receipt(root,path,key,expected)
        new=dict(scientific=r.update(state['scientific'],c['counts'],len(keys),.8),
                 consumed=state['consumed']+keys,sequence=seq)
        if new!=c['state']: raise RuntimeError('Invalid original durable state')
        state=new
    r.publish_pointer(root,state,tissues)
    return state


def archive_controls(root):
    a=r.workspace(root)
    for name in ('ERROR.json','PAUSED.json','PAUSE_REQUEST.json'):
        path=a/name
        if path.exists():
            dest=area(root)/'previous_errors'/(name+'.'+uuid.uuid4().hex)
            dest.parent.mkdir(parents=True,exist_ok=True);os.replace(str(path),str(dest))
    path=area(root)/'ERROR.json'
    if path.exists():
        dest=area(root)/'previous_errors'/('schedule_ERROR.json.'+uuid.uuid4().hex)
        dest.parent.mkdir(parents=True,exist_ok=True);os.replace(str(path),str(dest))
    # The root PAUSED.json is the permanent fence for the ORIGINAL scheduler.
    # Keep it: removing it would allow the original fixed-batch runtime to start.


def recovery_records(root,records):
    marker=area(root)/'repair_gene_000262/REPAIR.json'
    if not marker.exists(): return records
    repair=b.read(marker)
    if repair['action']!='quarantined_for_refit': return records
    result=[]
    for j in records:
        if (j['kind']=='worker' and j.get('iteration')==1 and j['job'] in repair['previous_jobs']):
            # Keep array positions intact: a sentinel is outside the cohort.
            j=dict(j,indices=[-i if i==262 else i for i in j['indices']])
        result.append(j)
    return result


def candidate_work(root,orders,records,rows,done,states,first_terminal,now):
    # A user-cancelled task does not use an OOM/failure retry. Keep the original
    # records and array positions, excluding only terminal CANCELLED tasks from
    # the planning view. A cancelled 48G retry thus remains a 48G retry if its
    # preceding 24G attempt really failed. Unknown accounting is never retried.
    active={z['job'] for z in rows};masked=[];cancelled=[]
    for original in recovery_records(root,records):
        job=original
        if job['kind']=='worker':
            indices=list(job['indices'])
            for pos,index in enumerate(indices):
                jid=job['job']+'_'+str(pos)
                if index>0 and jid not in active and states.get(jid)=='CANCELLED':
                    indices[pos]=-index
                    cancelled.append(dict(job=jid,iteration=job.get('iteration'),index=index,
                                          memory_attempt=job['attempt']))
            job=dict(job,indices=indices)
        masked.append(job)
    if cancelled:
        target=area(root)/'CANCELLED_TASKS.json'
        previous=b.read(target) if target.exists() else {}
        for record in cancelled: previous[record['job']]=record
        if not target.exists() or b.read(target)!=previous: r.atomic(target,previous)
    return r.candidate_work(orders,masked,rows,done,states,first_terminal,now)


def final_report(root,state,done,tissues,orders):
    frozen=freeze(root,state,tissues,orders);rows=[]; diagnostics=[]
    for i in orders[2]:
        key=r.task(2,i);z=done[key];binding=b.read(r.binding_path(root,key))
        if binding['prior_sha256']!=frozen['prior_sha256'] or binding['prior_version']!=frozen['stage']:
            raise RuntimeError('Final fit uses another prior: '+key)
        policy=z.get('fit_controls',{})
        if (policy.get('mode'),policy.get('max_iter'),policy.get('tol'))!=('capped100',100,.001):
            raise RuntimeError('Final fit has unexpected numerical controls')
        rows.append(dict(index=i,gene=z['gene'],result=str(r.fit_path(root,key)),
                         result_sha256=z['result_sha256'],receipt=str(r.receipt_path(root,key)),
                         prior_sha256=frozen['prior_sha256'],prior_version=frozen['stage'],
                         n_converged=z.get('n_converged',0),n_iteration_cap=z.get('n_iteration_cap',0)))
    for tissue in tissues:
        audits=[a for i in orders[2] for a in done[r.task(2,i)]['audit'] if a['tissue']==tissue]
        n=collections.Counter(a['status'] for a in audits)
        diagnostics.append(dict(tissue=tissue,genes=len(audits),converged=n['ok'],iteration_cap=n['iteration_cap'],
                                qc_skipped=sum(v for k,v in n.items() if k not in ('ok','iteration_cap'))))
    r.old.writecsv(root/'iteration_002/final_results_manifest.csv',rows)
    r.old.writecsv(root/'iteration_002/final_fit_diagnostics.csv',diagnostics)
    result=dict(final_iteration=2,genes=len(rows),prior_sha256=frozen['prior_sha256'],
                prior_updates=state['scientific']['stage'],schedule_sha256=manifest(),
                final_results=str(root/'iteration_002/results'),time=time.time())
    for dest in (area(root)/'DONE.json',r.workspace(root)/'DONE.json',root/'DONE.json'): r.atomic(dest,result)


def collect_startup(root,migration,cache,tissues,allowed):
    done={};started=time.time()
    for it in range(3):
        for path in (root/('iteration_%03d'%it)/'completed').glob('gene_*.json'):
            match=re.fullmatch(r'gene_(\d+)\.json',path.name)
            if not match: continue
            key=r.task(it,int(match.group(1)))
            if key not in allowed: raise RuntimeError('Unexpected completion: '+key)
            done[key]=p.completion(root,key,migration,cache,tissues)
            if len(done)%250==0:
                r.atomic(area(root)/'startup.json',dict(state='VALIDATING_SAVED_PROGRESS',
                    validated_genes=len(done),elapsed_seconds=round(time.time()-started),
                    job=os.environ['SLURM_JOB_ID'],time=time.time()))
    r.atomic(area(root)/'startup.json',dict(state='SAVED_PROGRESS_VALIDATED',validated_genes=len(done),
              job=os.environ['SLURM_JOB_ID'],time=time.time()))
    return done


def controller(root,cfg,explicit_resume=False):
    a=r.workspace(root);current=os.environ['SLURM_JOB_ID'];deadline=time.monotonic()+22*3600
    r.old.source_environment(cfg);cache=r.old.ready(root)
    subprocess.check_call(['Rscript','--vanilla',str(p.HERE/'check_defaults.R'),str(root)])
    with b.lock(area(root)/'.handoff.lock'):
        if not (area(root)/'TRANSITION.json').exists(): assert_future_unstarted(root,r.reconcile(root,cfg))
        stop_old_controllers(root,cfg)
    with b.lock(a/'.controller.lock'), b.lock(root/'.controller.lock'):
        migration=r.takeover(root,cfg);tissues=b.read(root/'READY.json')['tissues'];orders=orders_for(root)
        allowed={r.task(it,i) for it,x in enumerate(orders) for i in x}
        if len(allowed)!=3*cfg['expected_genes']: raise RuntimeError('Wrong cohort size')
        if not explicit_resume and (a/'ERROR.json').exists(): raise RuntimeError('Inspect ERROR.json; use resume.sh')
        r.atomic(area(root)/'startup.json',dict(state='VALIDATING_SAVED_PROGRESS',job=current,time=time.time()))
        from receipt_audit import audit_committed_receipts
        audit_committed_receipts(root,area(root),HERE,migration,cache,tissues,p,r,b,manifest())
        with r.state_lock(root):
            transition(root,cfg,migration,tissues,orders)
            state=recover(root,migration,tissues,orders)
        repair_known_fit(root,migration,cache,tissues)
        if explicit_resume: archive_controls(root)
        r.atomic(area(root)/'HANDOFF.json',dict(job=current,time=time.time(),schedule=SCHEDULE))
        publish_history(root,state,migration,tissues)
        legacy=b.read(a/'legacy_jobs.json');first_terminal={};done={};first_collect=True
        while True:
            try:
                jobs=r.reconcile(root,cfg);rows=b.queue();records=legacy+jobs
                names={j['name'] for j in records}
                if any(z['name'].startswith(('smem_'+cfg['id']+'_','smec_'+cfg['id']+'_')) and z['name'] not in names for z in rows):
                    raise RuntimeError('Unknown workflow job; no further submissions')
                active=r.registered_workers(records,rows)
                parents=[j['job'] for j in records if j['kind']=='worker' and any(
                    r.task(j.get('iteration') if j.get('iteration') is not None else j['row']['iteration'],i) not in done for i in j['indices'])]
                states=b.accounting(parents)
            except subprocess.TimeoutExpired as exc:
                print('Scheduler read timed out; no submission: '+str(exc),flush=True);time.sleep(60);continue
            except RuntimeError as exc:
                if not str(exc).startswith('Scheduler read failed') or list((a/'jobs').glob('*.intent.json')): raise
                print(str(exc),flush=True);time.sleep(60);continue
            done=collect_startup(root,migration,cache,tissues,allowed) if first_collect else r.collect(root,migration,cache,tissues,allowed)
            first_collect=False
            if not set(state['consumed'])<=set(done): raise RuntimeError('Previously consumed fit missing')
            changed=False
            while True:
                selected=selected_update(state,done,orders)
                if not selected: break
                with r.state_lock(root): state=commit(root,state,selected,tissues,orders)
                changed=True
            phase=phase_for(state,orders)
            if phase==2 and not (area(root)/'FROZEN_PRIOR.json').exists():
                freeze(root,state,tissues,orders);changed=True
            if changed: publish_history(root,state,migration,tissues)
            candidates,failures=candidate_work(root,orders,records,rows,done,states,first_terminal,time.time())
            candidates=[z for z in candidates if (z[0]<=1 if phase==1 else z[0]==phase)]
            per_pass=[dict(iteration=it,completed=sum(r.task(it,i) in done for i in x),total=len(x)) for it,x in enumerate(orders)]
            h=dict(time=time.time(),job=current,mode='scheduled_finish',phase=phase,iteration=phase,
                   rho=.3 if phase==1 else 0,prior_fixed=phase==2,
                   running=sum(z['state']=='RUNNING' for z in active),pending=sum(z['state']=='PENDING' for z in active),
                   other_active=sum(z['state'] not in ('RUNNING','PENDING') for z in active),all_user_slots=len(rows),
                   completed=len(done),total=len(allowed),failed=len(failures),passes=per_pass,
                   committed_updates=state['scientific']['stage'],continuous_updates=state['sequence'],
                   total_updates=state['scientific']['stage']+sum(
                       math.ceil(len(phase_keys(orders,x)-set(state['consumed']))/300) for x in (1,)),
                   unconsumed_completions=len(eligible_records(state,done,orders)),worker_target=300,poll_seconds=60)
            for dest in (area(root)/'heartbeat.json',a/'heartbeat.json',root/'heartbeat.json'): r.atomic(dest,h)
            r.old.writecsv(root/'iteration_summary.csv',per_pass)
            if failures:
                r.atomic(a/'failures.json',failures)
                raise RuntimeError('A gene exhausted its attempts; see failures.json; saved progress preserved')
            if len(done)==len(allowed) and not active:
                final_report(root,state,done,tissues,orders);return
            if (a/'PAUSE_REQUEST.json').exists():
                if not active: r.atomic(a/'PAUSED.json',dict(time=time.time()));return
                time.sleep(60);continue
            successor='c_final002_after_'+current
            if not any(j['key']==successor for j in jobs): submit(root,cfg,successor,'controller',dependency='afterany:'+current)
            if time.monotonic()>=deadline: return
            capacity=min(300-len(active),cfg['user_slot_budget']-len(rows))
            for it in range(3):
                for attempt in (2,1):
                    todo=[i for ii,i,aa in candidates if ii==it and aa==attempt]
                    while todo and capacity>0:
                        selected=todo[:min(100,capacity)];todo=todo[len(selected):]
                        serial=1+sum(j['kind']=='worker' for j in b.jobs(a))
                        job=submit(root,cfg,'w_final002_%06d'%serial,'worker',it,selected,attempt)
                        if job is None: capacity=0;break
                        capacity-=len(selected)
            time.sleep(60)


def launch(root,cfg):
    a=r.workspace(root)
    with b.lock(a/'.launch.lock'):
        records=r.reconcile(root,cfg);rows=b.queue()
        own=[j for j in records if j['kind']=='controller' and j.get('schedule_sha256')==manifest()]
        live=[z for z in rows if z['job'] in {j['job'] for j in own}]
        if live: print('Final-schedule controller already active: '+', '.join(z['job'] for z in live));return
        if (area(root)/'DONE.json').exists(): print('Final fixed-prior pass is complete.');return
        if own:
            states=b.accounting([j['job'] for j in own])
            if any(states.get(j['job']) not in b.TERMINAL for j in own):
                print('Waiting for controller accounting; rerun resume.sh.');return
        submit(root,cfg,'c_final002_resume_%04d'%(len(own)+1),'controller',dry_run=True)


def install(root):
    b.verify_code(HERE);cfg,_=p.configuration(root)
    if b.digest(p.HERE/'SHA256SUMS')!=b.digest(HERE/'inner100_SHA256SUMS'): raise RuntimeError('Wrong inner100 installation')
    verify_predecessor(root)
    with b.lock(root/'.finish_install.lock'):
        target=area(root)
        if not target.exists():
            assert_future_unstarted(root,r.reconcile(root,cfg))
            staging=root/('.'+PATCH+'.'+uuid.uuid4().hex);staging.mkdir()
            (staging/'code').mkdir()
            for line in (HERE/'SHA256SUMS').read_text().splitlines():
                _,name=line.split('  ',1);dest=staging/'code'/name;dest.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(str(HERE/name),str(dest))
            shutil.copyfile(str(HERE/'SHA256SUMS'),str(staging/'code/SHA256SUMS'))
            r.atomic(staging/'config.json',dict(root=str(root),schedule=SCHEDULE,code_sha256=manifest(),
                original_config_sha256=b.digest(root/'config.json'),inner100_sha256=b.digest(p.HERE/'SHA256SUMS'),created=time.time()))
            os.rename(str(staging),str(target))
        configuration(root);launch(root,cfg)
    print('Reuse saved progress; remaining 001 updates at rho=.3; 002 fixed final prior; no 003.')


def status(root):
    configuration(root)
    print('Results: '+str(root))
    print('Remaining 001: rho=.3. Pass 002: fixed final prior, no updates. Pass 003: not run.')
    print('L=10; max_iter=100; tol=.001; inherited fit controls preserved.')
    print('pi-dfreedman / caslake; workers 24G, retries 48G; controller 8G; target 300 active; poll 60 s.')
    transition_file=area(root)/'TRANSITION.json'
    if transition_file.exists():
        transition_record=b.read(transition_file)
        print('Rho=.3 starts AFTER preserved prior update '+str(transition_record['switch_after_stage']))
    if not (area(root)/'heartbeat.json').exists():
        print('No heartbeat from this adapter yet; any heartbeat below is from the preceding runtime.')
    for directory,names in ((area(root),('startup.json','HANDOFF.json','FROZEN_PRIOR.json','DONE.json')),
                            (r.workspace(root),('heartbeat.json','ERROR.json','PAUSED.json')),
                            (area(root),('ERROR.json',)),
                            (area(root)/'receipt_audit',('SUMMARY.json',)),
                            (area(root)/'repair_gene_000262',('REPAIR.json',))):
        for name in names:
            if (directory/name).exists(): print(name+': '+(directory/name).read_text().strip())
    records=r.reconcile(root,p.configuration(root)[0])+b.read(r.workspace(root)/'legacy_jobs.json')
    rows=b.queue();print('Live workers: '+str(dict(collections.Counter(z['state'] for z in r.registered_workers(records,rows)))))


def run_job(root,cfg,key):
    a=r.workspace(root);path=a/'jobs'/(key+'.json')
    payload=b.read(path if path.exists() else a/'jobs'/(key+'.intent.json'))
    job=os.environ.get('SLURM_ARRAY_JOB_ID') or os.environ['SLURM_JOB_ID']
    if payload.get('job',job)!=job or payload.get('schedule_sha256')!=manifest(): raise RuntimeError('Wrong job identity')
    if os.environ.get('SLURM_JOB_ACCOUNT')!='pi-dfreedman' or os.environ.get('SLURM_JOB_PARTITION')!='caslake':
        raise RuntimeError('Wrong account/partition')
    seen=a/'jobs'/(key+'.seen.json')
    if seen.exists() and b.read(seen)['job']!=job: raise RuntimeError('Duplicate job identity')
    r.atomic(seen,dict(job=job))
    if (area(root)/'DONE.json').exists(): return
    try:
        if payload['kind']=='worker':
            from receipt_audit import write_once_receipt
            def atomic_worker(path,value):
                path=Path(path)
                if (path.parent.name=='completed' and re.fullmatch(r'iteration_\d{3}',path.parent.parent.name)
                        and path.parent.parent.parent==root and re.fullmatch(r'gene_\d{6}\.json',path.name)):
                    return write_once_receipt(path,value,b)
                return BASE_ATOMIC(path,value)
            r.atomic=atomic_worker
            try: p.worker(root,cfg,payload)
            finally: r.atomic=BASE_ATOMIC
        elif not (a/'PAUSED.json').exists() or payload.get('explicit_resume'):
            controller(root,cfg,explicit_resume=payload.get('explicit_resume',False))
    except Exception as exc:
        error=dict(error=str(exc),job=os.environ['SLURM_JOB_ID'],time=time.time())
        if payload['kind']=='worker': r.atomic(a/'errors'/('worker_'+os.environ['SLURM_JOB_ID']+'_'+os.environ.get('SLURM_ARRAY_TASK_ID','')+'.json'),error)
        else:
            r.atomic(area(root)/'ERROR.json',error)
            if not (a/'ERROR.json').exists(): r.atomic(a/'ERROR.json',error)
        raise


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('start','resume','status','job','pause'))
    parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--key')
    args=parser.parse_args();root=args.root.resolve()
    if root!=ROOT.resolve() or not socket.gethostname().split('.')[0].startswith('midway3-'):
        raise RuntimeError('Run on Midway3 for this smooth-prior EM only')
    load_runtime(root/'inner100_2026-11-23/code')
    r.bind=bind
    if args.action=='start': install(root)
    elif args.action=='status': status(root)
    else:
        cfg,_=configuration(root)
        if args.action=='resume': launch(root,cfg)
        elif args.action=='job': run_job(root,cfg,args.key)
        else:
            r.atomic(r.workspace(root)/'PAUSE_REQUEST.json',dict(time=time.time()))
            print('Stop refilling and finish active gene jobs; resume with this bundle.')


if __name__=='__main__': main()
