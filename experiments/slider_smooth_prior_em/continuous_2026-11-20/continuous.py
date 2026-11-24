"""Rolling L=10 EM: preserve legacy fits, update after 300 completions."""
import argparse
import contextlib
import datetime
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
import legacy_runtime as old
from online_core import object_hash, update, sum_counts, valid_matrix, validate_counts_csv

b = old.b
atomic = old.atomic
ROOT = old.ROOT
HERE = Path(__file__).resolve().parent
ADAPTER = 'continuous_2026-11-20'
RECEIPTS = {}
HISTORY_CACHE = {}


def task(it, index):
    return '%03d:%06d' % (it, index)


def split_task(key):
    return tuple(int(x) for x in key.split(':'))


def workspace(root):
    return root / ADAPTER


def receipt_path(root, key):
    it, index = split_task(key)
    return root / ('iteration_%03d' % it) / 'completed' / ('gene_%06d.json' % index)


def fit_path(root, key):
    it, index = split_task(key)
    return root / ('iteration_%03d' % it) / 'results' / ('gene_%06d.rds' % index)


def binding_path(root, key):
    it, index = split_task(key)
    return workspace(root) / 'bindings' / ('%03d' % it) / ('gene_%06d.json' % index)


@contextlib.contextmanager
def state_lock(root):
    import fcntl
    with (workspace(root) / '.state.lock').open('a') as f:
        fcntl.flock(f.fileno(), fcntl.LOCK_EX)
        yield


def configuration(root):
    cfg = old.config(root)
    if b.digest(root / 'code/SHA256SUMS') != b.digest(HERE / 'baseline_SHA256SUMS'):
        raise RuntimeError('This update requires the original smooth-prior EM bundle')
    if (cfg['passes'], cfg['rho'], cfg['batch_size'], cfg['worker_cap']) != (4, .8, 300, 300):
        raise RuntimeError('Unexpected baseline model/scheduling settings')
    a = workspace(root)
    c = b.read(a / 'config.json')
    if c['baseline_config_sha256'] != b.digest(root / 'config.json') or c['root'] != str(root):
        raise RuntimeError('Continuous scheduler belongs to another run')
    b.verify_code(a / 'code')
    if c['code_sha256'] != b.digest(a / 'code/SHA256SUMS'):
        raise RuntimeError('Continuous scheduler code identity changed')
    return cfg, c


def reconcile(root, cfg):
    a = workspace(root)
    for p in sorted((a / 'jobs').glob('*.intent.json')):
        b.resolve(a, p.name[:-12], cfg)
    return b.jobs(a)


def registered_workers(records, rows):
    names = {j['name']: j for j in records if j['kind'] == 'worker'}
    result = []
    for r in rows:
        if r['name'] not in names:
            continue
        j = names[r['name']]
        if not re.fullmatch(re.escape(j['job']) + r'_\d+', r['job']):
            raise RuntimeError('Worker queue ID does not match registered array: ' + str(r))
        result.append(r)
    return result


def cancel_legacy_controllers(root, cfg):
    """Never cancel array tasks, workers, held unrelated jobs, or other workflows."""
    deadline = time.monotonic() + 180
    while True:
        records = old.reconcile(root, cfg)
        rows = b.queue()
        controllers = {j['job']: j for j in records if j['kind'] == 'controller'}
        targets = [r for r in rows if r['job'] in controllers]
        for r in targets:
            j = controllers[r['job']]
            if r['name'] != j['name'] or '_' in r['job'] or not r['job'].isdigit():
                raise RuntimeError('Refusing an ambiguous controller cancellation')
            result = b.command(['scancel', r['job']])
            if result.returncode:
                # A controller can exit between squeue and scancel. Recheck safely.
                if any(x['job'] == r['job'] for x in b.queue()):
                    raise RuntimeError('Controller cancellation failed: ' + result.stderr)
        if not targets:
            return records
        if time.monotonic() >= deadline:
            raise RuntimeError('Old controller still stopping; workers untouched. Use resume.sh.')
        time.sleep(2)


def takeover(root, cfg):
    a = workspace(root)
    if (a / 'MIGRATION.json').exists():
        m=b.read(a / 'MIGRATION.json')
        if (m['baseline_config_sha256']!=b.digest(root/'config.json') or
            m['initial_state']!=old.state(root,b.read(root/'plan.json')) or
            m['legacy_jobs_sha256']!=object_hash(b.read(a/'legacy_jobs.json'))):
            raise RuntimeError('Frozen handoff identity changed')
        return m
    old.source_environment(cfg)
    old.ready(root)
    if not (root / 'PREFLIGHT_PASS.json').exists():
        raise RuntimeError('The original three-gene preflight must have passed')
    if (root / 'DONE.json').exists():
        raise RuntimeError('The original four passes already finished')
    with b.lock(root / '.launch.lock'):
        # An old dependent controller that starts during handoff sees this fence.
        for name in ('PAUSED.json', 'PAUSE_AFTER_BATCH.json', 'ERROR.json'):
            p = root / name
            if p.exists() and not (a / ('previous_' + name)).exists():
                shutil.copyfile(str(p), str(a / ('previous_' + name)))
        atomic(root / 'PAUSED.json', dict(reason='Replaced by continuous completion-driven scheduler',
                                        scheduler=str(a), time=time.time()))
        cancel_legacy_controllers(root, cfg)
        with b.lock(root / '.controller.lock'):
            plan = b.read(root / 'plan.json')
            s = old.state(root, plan)
            # Recover a durable legacy commit if its STATE pointer was interrupted.
            if s['stage'] < len(plan):
                row = plan[s['stage']]
                if (old.stage_dir(root, row) / 'COMMIT.json').exists():
                    s = old.commit(root, row, s, [], b.read(root / 'READY.json')['tissues'], cfg['rho'])
            if s['stage'] == len(plan):
                raise RuntimeError('All original updates finished during handoff')
            records = old.reconcile(root, cfg)
            legacy = {}; legacy_rows = {}
            consumed = []
            for row in plan:
                # Preserve any existing prior/checkpoint binding, including a retry.
                if (old.stage_dir(root, row) / 'input.json').exists():
                    legacy_rows[str(row['stage'])] = row
                    for index in row['indices']:
                        legacy[task(row['iteration'], index)] = row['stage']
                if row['stage'] <= s['stage']:
                    consumed.extend(task(row['iteration'], i) for i in row['indices'])
            for j in records:
                if j['kind'] == 'worker':
                    for i in j['indices']:
                        if task(j['row']['iteration'], i) not in legacy:
                            raise RuntimeError('Legacy worker has no immutable input binding')
            m = dict(initial_state=s, consumed=consumed, legacy=legacy, legacy_rows=legacy_rows,
                     baseline_config_sha256=b.digest(root / 'config.json'),
                     legacy_jobs_sha256=object_hash(records), time=time.time())
            # The legacy STATE and code stay frozen for all pending/running workers.
            atomic(a / 'legacy_jobs.json', records)
            atomic(a / 'MIGRATION.json', m)
            print('Controller handoff complete. No gene task cancelled or requeued.', flush=True)
            return m


def initial_state(root, migration):
    return dict(scientific=migration['initial_state'], consumed=list(migration['consumed']),
                sequence=0)


def prior_path(root, stage):
    return workspace(root) / 'priors' / ('prior_%06d.csv' % stage)


def publish_pointer(root, state, tissues):
    p = prior_path(root, state['scientific']['stage'])
    if p.exists():
        tt, pp = old.read_priors(p)
        if tt != tissues or any(abs(a-bb) > 1e-14 for x,y in zip(pp,state['scientific']['priors']) for a,bb in zip(x,y)):
            raise RuntimeError('Published immutable prior changed')
    else:
        old.prior_csv(p, tissues, state['scientific']['priors'])
    atomic(workspace(root) / 'STATE.json', state)


def recover(root, migration, tissues):
    s = initial_state(root, migration)
    files = sorted((workspace(root) / 'updates').glob('update_*.json'))
    for seq, p in enumerate(files, 1):
        c = b.read(p)
        if p.name != 'update_%06d.json' % seq or c['previous_state_sha256'] != object_hash(s):
            raise RuntimeError('Nonsequential or changed completion-update journal')
        if set(c['tasks']) & set(s['consumed']) or len(c['tasks']) != len(set(c['tasks'])):
            raise RuntimeError('A completion was counted twice')
        for key, sha in c['receipt_sha256'].items():
            if old.cached_hash(receipt_path(root, key)) != sha:
                raise RuntimeError('Consumed receipt changed: ' + key)
        expected = dict(scientific=update(s['scientific'], c['counts'], len(c['tasks']), .8),
                        consumed=s['consumed'] + c['tasks'], sequence=seq)
        if expected != c['state']:
            raise RuntimeError('Invalid durable EM state')
        s = expected
    publish_pointer(root, s, tissues)
    return s


def completion(root, key, migration, cache, tissues):
    p = receipt_path(root, key)
    if not p.exists():
        return None
    stamp = (old.cached_hash(p), old.cached_hash(fit_path(root, key)))
    if key in RECEIPTS and RECEIPTS[key][0] == stamp:
        return RECEIPTS[key][1]
    r = b.read(p)
    it, index = split_task(key)
    if r['index'] != index or r['config_sha256'] != b.digest(root / 'config.json'):
        raise RuntimeError('Foreign completion: ' + key)
    if r['cached_input_sha256'] != old.gene_cache(cache, index) or r['result_sha256'] != stamp[1]:
        raise RuntimeError('Completed fit or cached expression changed: ' + key)
    if r['tissues'] != tissues:
        raise RuntimeError('Tissue order changed: ' + key)
    valid_matrix(r['counts'], len(tissues))
    if key in migration['legacy']:
        row = migration['legacy_rows'][str(migration['legacy'][key])]
        if r['stage'] != row['stage'] or r['input_sha256'] != old.cached_hash(old.stage_dir(root, row) / 'input.json'):
            raise RuntimeError('Legacy receipt input changed')
        if b.read(old.stage_dir(root,row)/'input.json')['prior_sha256'] != old.cached_hash(old.stage_dir(root,row)/'priors.csv'):
            raise RuntimeError('Legacy frozen prior changed')
        version = row['stage'] - 1
    else:
        binding = b.read(binding_path(root, key))
        if r.get('continuous_binding_sha256') != old.cached_hash(binding_path(root, key)) or r['stage'] != binding['stage']:
            raise RuntimeError('Continuous receipt input changed')
        if old.cached_hash(binding['prior_file']) != binding['prior_sha256']:
            raise RuntimeError('Frozen fit prior changed')
        version = binding['prior_version']
    r = dict(r, task=key, iteration=it, prior_version=version)
    RECEIPTS[key] = (stamp, r)
    return r


def collect(root, migration, cache, tissues, allowed):
    result = {}
    for it in range(4):
        folder = root / ('iteration_%03d' % it) / 'completed'
        for p in folder.glob('gene_*.json'):
            match = re.fullmatch(r'gene_(\d+)\.json', p.name)
            if not match:
                continue
            key = task(it, int(match.group(1)))
            if key not in allowed:
                raise RuntimeError('Unexpected gene completion: ' + key)
            result[key] = completion(root, key, migration, cache, tissues)
    return result


def commit_completions(root, s, selected, tissues, final=False):
    if not selected or (len(selected) != 300 and not final) or len(selected) > 300:
        raise RuntimeError('Expected 300 completions, or the final remainder')
    keys = [r['task'] for r in selected]
    if len(keys) != len(set(keys)) or set(keys) & set(s['consumed']):
        raise RuntimeError('Duplicate completion update')
    counts = sum_counts(selected, len(tissues))
    new = dict(scientific=update(s['scientific'], counts, len(selected), .8),
               consumed=s['consumed'] + keys, sequence=s['sequence'] + 1)
    versions = [r['prior_version'] for r in selected]
    c = dict(previous_state_sha256=object_hash(s), state=new, tasks=keys, counts=counts,
             n_genes=len(keys), rho=.8, final_remainder=final,
             prior_version_min=min(versions), prior_version_max=max(versions),
             maximum_prior_lag=s['scientific']['stage']-min(versions),
             iteration_counts={str(it):sum(r['iteration']==it for r in selected) for it in range(4)},
             receipt_sha256={k:b.digest(receipt_path(root,k)) for k in keys}, time=time.time())
    path = workspace(root) / 'updates' / ('update_%06d.json' % new['sequence'])
    if path.exists():
        raise RuntimeError('Unrecovered durable update; restart controller')
    atomic(path, c)
    publish_pointer(root, new, tissues)
    return new


def publish_history(root, s, migration, tissues):
    initial = b.read(root / 'inputs/initial_state.json')
    history = []
    def add(st, it, batch, role):
        for tissue, weights in zip(tissues, st['priors']):
            history.append(dict(iteration=it,batch=batch,stage=st['stage'],prior_role=role,
                                tissue=tissue,rho=.8,**dict(zip(old.COLS,weights))))
    add(initial,0,0,'initial')
    plan = b.read(root / 'plan.json')
    for row in plan[:migration['initial_state']['stage']]:
        add(b.read(old.stage_dir(root,row)/'COMMIT.json')['state'],row['iteration'],row['batch'],'updated')
    for seq in range(1,s['sequence']+1):
        path=workspace(root)/'updates'/('update_%06d.json'%seq)
        if str(path) not in HISTORY_CACHE:
            c=b.read(path)
            HISTORY_CACHE[str(path)]=(max(split_task(k)[0] for k in c['tasks']),c['state']['scientific'])
        it,scientific=HISTORY_CACHE[str(path)]
        add(scientific,it,seq,'updated')
    old.writecsv(root/'prior_history.csv',history)
    long=[dict(**{k:row[k] for k in ('iteration','batch','stage','prior_role','tissue','rho')},
               slider_index=j+1,slider_value=old.GRID[j],probability=row[old.COLS[j]])
          for row in history for j in range(17)]
    old.writecsv(root/'prior_history_long.csv',long)
    old.prior_csv(root/'latest_priors.csv',tissues,s['scientific']['priors'])
    for it in range(4):
        folder=root/('iteration_%03d'%it);folder.mkdir(exist_ok=True)
        rows=[r for r in history if r['iteration']==it]
        if rows:
            old.writecsv(folder/'prior_history.csv',rows)
            old.prior_csv(folder/'latest_priors.csv',tissues,
                          [[r[c] for c in old.COLS] for r in rows[-len(tissues):]])


def submit(root, cfg, key, kind, it=None, indices=None, attempt=1, dependency=None, dry_run=False):
    a=workspace(root); prior=b.resolve(a,key,cfg)
    if prior:
        return prior['job']
    indices=list(indices or [])
    if kind=='worker' and (not indices or len(indices)>100 or attempt not in (1,2) or it not in range(4)):
        raise RuntimeError('Invalid continuous worker assignment')
    if len(b.queue())+(len(indices) if kind=='worker' else 1)>cfg['user_slot_budget']:
        return None
    memory=({1:'24G',2:'48G'}[attempt] if kind=='worker' else '4G')
    name='smec_'+cfg['id']+'_'+key
    args=['sbatch','--parsable','--export=ALL','--account=pi-dfreedman','--partition=caslake',
          '--nodes=1','--ntasks=1','--cpus-per-task=1','--mem='+memory,'--time=23:00:00',
          '--open-mode=append','--job-name='+name,'--chdir='+str(root),
          '--output='+str(a/'logs'/(key+'_%A.out')),'--error='+str(a/'logs'/(key+'_%A.err'))]
    if kind=='worker':args+=['--array=0-'+str(len(indices)-1)]
    if dependency:args+=['--dependency='+dependency]
    args += [str(a/'code/job.sh'),str(root),key]
    if dry_run:
        result=b.command(args[:1]+['--test-only']+args[1:])
        if result.returncode:raise RuntimeError('Slurm rejected dry run: '+result.stderr)
    payload=dict(key=key,kind=kind,iteration=it,indices=indices,attempt=attempt,name=name,command=args,time=time.time())
    intent=a/'jobs'/(key+'.intent.json');atomic(intent,payload)
    result=b.command(args)
    if result.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*',result.stdout):
        raise RuntimeError('Uncertain submission; intent retained, no blind resubmission: '+key)
    payload['job']=result.stdout.strip().split(';')[0];atomic(a/'jobs'/(key+'.json'),payload);intent.unlink()
    print('Submitted %s %s (%s)'%(kind,payload['job'],memory),flush=True)
    return payload['job']


def bind(root, key, migration, tissues):
    it,index=split_task(key)
    if key in migration['legacy']:
        row=migration['legacy_rows'][str(migration['legacy'][key])];d=old.stage_dir(root,row)
        if b.read(d/'input.json')['prior_sha256'] != b.digest(d/'priors.csv'):
            raise RuntimeError('Legacy frozen prior changed')
        return dict(stage=row['stage'],batch=row['batch'],prior_version=row['stage']-1,
                    prior_file=str(d/'priors.csv'),prior_sha256=b.digest(d/'priors.csv'),
                    input_sha256=b.digest(d/'input.json'),legacy=True)
    p=binding_path(root,key)
    with state_lock(root):
        if p.exists():
            value=b.read(p)
        else:
            if fit_path(root,key).exists():raise RuntimeError('Checkpoint exists without its frozen prior binding')
            s=b.read(workspace(root)/'STATE.json')['scientific']
            prior=prior_path(root,s['stage'])
            value=dict(task=key,stage=s['stage']+1,batch=s['stage']+1,prior_version=s['stage'],
                       prior_file=str(prior),prior_sha256=b.digest(prior),legacy=False,
                       baseline_config_sha256=b.digest(root/'config.json'))
            atomic(p,value)
    if value['task']!=key or value['baseline_config_sha256']!=b.digest(root/'config.json') or b.digest(value['prior_file'])!=value['prior_sha256']:
        raise RuntimeError('Frozen per-gene input changed')
    return value


def worker(root,cfg,payload):
    old.source_environment(cfg);cache=old.ready(root);a=workspace(root)
    migration=b.read(a/'MIGRATION.json');tissues=b.read(root/'READY.json')['tissues']
    k=int(os.environ['SLURM_ARRAY_TASK_ID']);index=payload['indices'][k];it=payload['iteration'];key=task(it,index)
    with b.lock(root/'locks'/('gene_%06d.lock'%index)):
        if completion(root,key,migration,cache,tissues):return
        if it and not completion(root,task(it-1,index),migration,cache,tissues):
            raise RuntimeError('Previous pass fit missing')
        x=bind(root,key,migration,tissues);cache_sha=old.gene_cache(cache,index)
        memory={1:24576,2:49152}[payload['attempt']]
        env=os.environ.copy();env.update(SCAN_JOB_MEMORY_MIB=str(memory),SCAN_PLINK_MEMORY_MIB=str(memory*3//4),
          SCAN_ATTEMPT=str(payload['attempt']),SMOOTH_PRIOR_FILE=x['prior_file'])
        with tempfile.TemporaryDirectory(prefix='smooth_cont_',dir=os.environ.get('SLURM_TMPDIR')) as scratch:
            subprocess.check_call(['Rscript','--vanilla',str(a/'code/engine.R'),str(root),str(x['stage']),str(it),
                                   str(x['batch']),str(index),scratch],env=env)
            rows=old.csvrows(Path(scratch)/'counts.csv')
            counts,audit,md5=validate_counts_csv(rows,index,x['stage'],tissues,b.digest(root/'config.json'))
            if b.digest(fit_path(root,key),'md5')!=md5 or old.gene_cache(cache,index)!=cache_sha or b.digest(x['prior_file'])!=x['prior_sha256']:
                raise RuntimeError('Worker fit/input changed')
            r=dict(index=index,gene=rows[0]['gene'],stage=x['stage'],config_sha256=b.digest(root/'config.json'),
                   input_sha256=x.get('input_sha256',b.digest(binding_path(root,key)) if not x['legacy'] else None),
                   cached_input_sha256=cache_sha,result_sha256=b.digest(fit_path(root,key)),tissues=tissues,
                   counts=counts,audit=audit,n_fits=sum(z['status']=='ok' for z in rows),
                   job=os.environ.get('SLURM_JOB_ID'),time=time.time())
            if not x['legacy']:r['continuous_binding_sha256']=b.digest(binding_path(root,key))
            atomic(receipt_path(root,key),r)


def candidate_work(orders,records,rows,done,states,first_terminal,now):
    """Earlier passes have priority; a later pass needs its own prior fit and no active prior task."""
    active_keys=set()
    active_ids={r['job'] for r in rows}
    for j in records:
        if j['kind']=='worker':
            it=j.get('iteration') if j.get('iteration') is not None else j['row']['iteration']
            for k,index in enumerate(j['indices']):
                if j['job']+'_'+str(k) in active_ids:active_keys.add(task(it,index))
    candidates=[];failures={}
    for it,indices in enumerate(orders):
        jobs=[]
        for j in records:
            if j['kind']!='worker':continue
            ji=j.get('iteration') if j.get('iteration') is not None else j['row']['iteration']
            if ji==it:jobs.append(dict(j,attempt=3 if j['attempt']==2 else 1))
        finished={i for i in indices if task(it,i) in done}
        ready,failed=b.plan_work(indices,jobs,rows,finished,{},states,first_terminal,now)
        failures.update({task(it,int(i)):v for i,v in failed.items()})
        for index,attempt in ready:
            if not it or (task(it-1,index) in done and task(it-1,index) not in active_keys):
                candidates.append((it,index,attempt))
    return candidates,failures


def controller(root,cfg):
    a=workspace(root);current=os.environ['SLURM_JOB_ID'];deadline=time.monotonic()+22*3600
    with b.lock(a/'.controller.lock'):
        migration=takeover(root,cfg)
        # Also exclude any accidental old controller; the old pause fence is permanent.
        with b.lock(root/'.controller.lock'):
            cache=old.ready(root);old.source_environment(cfg);tissues=b.read(root/'READY.json')['tissues']
            plan=b.read(root/'plan.json')
            orders=[[i for row in plan if row['iteration']==it for i in row['indices']] for it in range(4)]
            allowed={task(it,i) for it,indices in enumerate(orders) for i in indices}
            if len(allowed)!=4*cfg['expected_genes']:raise RuntimeError('Invalid four-pass cohort')
            legacy_jobs=b.read(a/'legacy_jobs.json');first_terminal={}
            with state_lock(root):s=recover(root,migration,tissues)
            publish_history(root,s,migration,tissues)
            done={}
            while True:
                try:
                    new_jobs=reconcile(root,cfg);rows=b.queue();records=legacy_jobs+new_jobs
                    # Never mistake a queue read failure or unknown workflow task for capacity.
                    names={j['name'] for j in records}
                    if any(r['name'].startswith(('smem_'+cfg['id']+'_','smec_'+cfg['id']+'_')) and r['name'] not in names for r in rows):
                        raise RuntimeError('Unknown workflow job; no extra workers submitted')
                    active=registered_workers(records,rows)
                    parents=[]
                    for j in records:
                        if j['kind']=='worker':
                            it=j.get('iteration') if j.get('iteration') is not None else j['row']['iteration']
                            if any(task(it,i) not in done for i in j['indices']):parents.append(j['job'])
                    states=b.accounting(parents)
                except subprocess.TimeoutExpired as exc:
                    print('Scheduler read timed out; waiting: '+str(exc),flush=True);time.sleep(60);continue
                except RuntimeError as exc:
                    if not str(exc).startswith('Scheduler read failed') or list((a/'jobs').glob('*.intent.json')):raise
                    print('Scheduler read failed; waiting without submitting: '+str(exc),flush=True);time.sleep(60);continue
                done=collect(root,migration,cache,tissues,allowed)
                consumed=set(s['consumed'])
                if not consumed<=set(done):raise RuntimeError('Previously consumed gene fit missing')
                available=sorted((r for k,r in done.items() if k not in consumed),
                                 key=lambda r:(r['time'],r['iteration'],r['index']))
                changed=False
                while len(available)>=300 or (available and len(done)==len(allowed) and not active):
                    selected=available[:300];available=available[len(selected):]
                    with state_lock(root):s=commit_completions(root,s,selected,tissues,final=len(selected)<300)
                    changed=True
                if changed:publish_history(root,s,migration,tissues)
                candidates,failures=candidate_work(orders,records,rows,done,states,first_terminal,time.time())
                per_pass=[dict(iteration=it,completed=sum(task(it,i) in done for i in indices),total=len(indices))
                          for it,indices in enumerate(orders)]
                h=dict(time=time.time(),job=current,mode='continuous',worker_target=300,poll_seconds=60,
                       running=sum(r['state']=='RUNNING' for r in active),pending=sum(r['state']=='PENDING' for r in active),
                       other_active=sum(r['state'] not in ('RUNNING','PENDING') for r in active),all_user_slots=len(rows),
                       completed=len(done),total=len(allowed),unconsumed_completions=len(available),
                       committed_updates=s['scientific']['stage'],continuous_updates=s['sequence'],failed=len(failures),
                       passes=per_pass,iteration=max((r['iteration'] for r in done.values()),default=0),
                       total_updates=migration['initial_state']['stage']+math.ceil((len(allowed)-len(migration['consumed']))/300))
                atomic(a/'heartbeat.json',h);atomic(root/'heartbeat.json',h)
                old.writecsv(root/'iteration_summary.csv',per_pass)
                if failures:
                    atomic(a/'failures.json',failures)
                    raise RuntimeError('A gene exhausted 24G and 48G attempts; existing workers remain untouched')
                if len(done)==len(allowed) and not active:
                    atomic(a/'DONE.json',dict(updates=s['scientific']['stage'],gene_fits=len(done),passes=4,time=time.time()))
                    atomic(root/'DONE.json',b.read(a/'DONE.json'));return
                if (a/'PAUSE_REQUEST.json').exists():
                    if not active:
                        atomic(a/'PAUSED.json',dict(time=time.time(),unconsumed=len(available)));return
                    time.sleep(60);continue
                successor='c_after_'+current
                # Arrange a successor well before walltime; it starts only after this controller exits.
                if not any(j['key']==successor for j in new_jobs):
                    submit(root,cfg,successor,'controller',dependency='afterany:'+current)
                if time.monotonic()>=deadline:return
                capacity=min(300-len(active),cfg['user_slot_budget']-len(rows))
                for it in range(4):
                    for attempt in (2,1):
                        todo=[index for ii,index,aa in candidates if ii==it and aa==attempt]
                        while todo and capacity>0:
                            selected=todo[:min(100,capacity)];todo=todo[len(selected):]
                            serial=1+sum(j['kind']=='worker' for j in b.jobs(a))
                            job=submit(root,cfg,'w_%06d'%serial,'worker',it,selected,attempt)
                            if job is None:capacity=0;break
                            capacity-=len(selected)
                time.sleep(60)


def launch(root,cfg,resume=False):
    a=workspace(root)
    with b.lock(a/'.launch.lock'):
        records=reconcile(root,cfg);rows=b.queue()
        controllers=[j for j in records if j['kind']=='controller']
        active=[r for r in rows if r['name'] in {j['name'] for j in controllers}]
        if active:
            print('Continuous controller already queued/running: '+', '.join(r['job'] for r in active));return
        if (a/'DONE.json').exists():print('Four passes complete.');return
        if controllers:
            states=b.accounting([j['job'] for j in controllers])
            if any(states.get(j['job']) not in b.TERMINAL for j in controllers):
                print('Waiting for controller accounting; run resume.sh again.');return
        if resume:
            for name in ('ERROR.json','PAUSED.json','PAUSE_REQUEST.json'):
                p=a/name
                if p.exists():os.replace(str(p),str(a/'errors'/(name+'.'+uuid.uuid4().hex)))
        elif (a/'ERROR.json').exists() or (a/'PAUSED.json').exists():
            raise RuntimeError('Inspect status, then use resume.sh')
        submit(root,cfg,'c_launch_%04d'%(len(controllers)+1),'controller',dry_run=True)


def install(root):
    b.verify_code(HERE);cfg=old.config(root)
    if b.digest(root/'code/SHA256SUMS')!=b.digest(HERE/'baseline_SHA256SUMS'):
        raise RuntimeError('Baseline bundle differs; no existing code or jobs changed')
    if not (root/'READY.json').exists() or not (root/'PREFLIGHT_PASS.json').exists():
        raise RuntimeError('Wait for preparation and the original three-gene preflight')
    a=workspace(root)
    with b.lock(root/'.continuous_install.lock'):
        if not a.exists():
            staging=root/('.'+ADAPTER+'.'+uuid.uuid4().hex);staging.mkdir()
            for d in ('code','jobs','logs','errors','bindings','priors','updates'):(staging/d).mkdir()
            for line in (HERE/'SHA256SUMS').read_text().splitlines():
                _,name=line.split('  ',1);target=staging/'code'/name;target.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(str(HERE/name),str(target))
            shutil.copyfile(str(HERE/'SHA256SUMS'),str(staging/'code/SHA256SUMS'))
            atomic(staging/'config.json',dict(root=str(root),baseline_config_sha256=b.digest(root/'config.json'),
                    code_sha256=b.digest(HERE/'SHA256SUMS'),created=time.time()))
            os.rename(str(staging),str(a))
        configuration(root)
        launch(root,cfg)
    print('Handoff will occur when the new controller starts on caslake.')
    print('Only registered old controllers are replaced. Gene jobs and results stay in place.')
    print('Use this bundle\'s status.sh / resume.sh from now on.')


def run_job(root,cfg,key):
    a=workspace(root);p=a/'jobs'/(key+'.json')
    payload=b.read(p if p.exists() else a/'jobs'/(key+'.intent.json'))
    job=os.environ.get('SLURM_ARRAY_JOB_ID') or os.environ['SLURM_JOB_ID']
    if payload.get('job',job)!=job:raise RuntimeError('Job identity differs')
    if os.environ.get('SLURM_JOB_ACCOUNT')!='pi-dfreedman' or os.environ.get('SLURM_JOB_PARTITION')!='caslake':
        raise RuntimeError('Wrong account/partition')
    seen=a/'jobs'/(key+'.seen.json')
    if seen.exists() and b.read(seen)['job']!=job:raise RuntimeError('Duplicate submission identity')
    atomic(seen,dict(job=job))
    if (a/'DONE.json').exists() or (payload['kind']=='controller' and (a/'PAUSED.json').exists()):return
    try:
        if payload['kind']=='worker':worker(root,cfg,payload)
        else:
            if (a/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json; use resume.sh')
            controller(root,cfg)
    except Exception as exc:
        error=dict(error=str(exc),job=os.environ['SLURM_JOB_ID'],time=time.time())
        if payload['kind']=='worker':
            atomic(a/'errors'/('worker_'+os.environ['SLURM_JOB_ID']+'_'+os.environ.get('SLURM_ARRAY_TASK_ID','')+'.json'),error)
        elif not (a/'ERROR.json').exists():atomic(a/'ERROR.json',error)
        raise


def status(root):
    a=workspace(root)
    print('Results: '+str(root))
    print('Continuous L=10 EM; rho=0.8; update every 300 completions; four passes in total.')
    print('pi-dfreedman / caslake; 24G workers / 48G retries; 60 s refill; target 300 active workers.')
    if not (a/'config.json').exists():print('Update not installed.');return
    cfg,_=configuration(root)
    print('Handoff: '+('complete' if (a/'MIGRATION.json').exists() else 'waiting for new controller'))
    for name in ('heartbeat.json','ERROR.json','PAUSED.json','DONE.json'):
        if (a/name).exists():print(name+': '+(a/name).read_text().strip())
    records=b.jobs(a)+(b.read(a/'legacy_jobs.json') if (a/'legacy_jobs.json').exists() else b.jobs(root))
    rows=b.queue();workers=registered_workers(records,rows)
    from collections import Counter
    print('Live workers (including inherited jobs): '+str(dict(Counter(r['state'] for r in workers))))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('start','resume','status','job','pause'))
    parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--key')
    args=parser.parse_args();root=args.root.resolve()
    if root!=ROOT.resolve() or not socket.gethostname().split('.')[0].startswith('midway3-'):
        raise RuntimeError('Run on Midway3 for the specified smooth-prior EM only')
    if args.action=='start':install(root)
    elif args.action=='status':status(root)
    else:
        cfg,_=configuration(root)
        if args.action=='job':run_job(root,cfg,args.key)
        elif args.action=='resume':launch(root,cfg,resume=True)
        else:
            atomic(workspace(root)/'PAUSE_REQUEST.json',dict(time=time.time()))
            print('Will stop refilling and let all current gene jobs finish. Remainder counts are retained.')


if __name__=='__main__':main()
