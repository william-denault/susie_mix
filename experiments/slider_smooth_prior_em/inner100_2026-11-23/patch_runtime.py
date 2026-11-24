"""Numerical-budget handoff; preserve the rolling EM journal and all gene jobs."""
import argparse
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
import continuous as r

b = r.b
HERE = Path(__file__).resolve().parent
PATCH = 'inner100_2026-11-23'
POLICY = dict(name='slider_default_inner100_v1', first_iteration=1,
              max_iter=100, tol=0.001, accept_iteration_cap=True)
BASE_CONFIGURATION = r.configuration
BASE_COMPLETION = r.completion
BASE_CONTROLLER = r.controller


def area(root):
    return root / PATCH


def manifest():
    return b.digest(HERE / 'SHA256SUMS')


def verify_baseline(root):
    cfg, adapter = BASE_CONFIGURATION(root)
    if b.digest(r.workspace(root)/'code/SHA256SUMS') != b.digest(HERE/'continuous_baseline_SHA256SUMS'):
        raise RuntimeError('Requires the unchanged 2026-11-20 continuous adapter')
    if not (r.workspace(root)/'MIGRATION.json').exists():
        raise RuntimeError('The continuous scheduler handoff must already be complete')
    return cfg, adapter


def configuration(root):
    cfg, adapter = verify_baseline(root)
    b.verify_code(HERE)
    p = b.read(area(root)/'config.json')
    expected = dict(root=str(root), policy=POLICY, code_sha256=manifest(),
                    baseline_config_sha256=b.digest(root/'config.json'),
                    continuous_manifest_sha256=b.digest(r.workspace(root)/'code/SHA256SUMS'))
    if any(p.get(k) != v for k,v in expected.items()):
        raise RuntimeError('Inner-iteration update identity changed')
    return cfg, adapter


def policy_path(root, key):
    it, index = r.split_task(key)
    return area(root)/'bindings'/('%03d'%it)/('gene_%06d.json'%index)


def bind_policy(root, key, migration):
    """Called under the same per-gene lock as the original worker."""
    p = policy_path(root,key)
    if p.exists():
        value = b.read(p)
    else:
        it, _ = r.split_task(key)
        inherited = (key in migration['legacy'] or r.binding_path(root,key).exists()
                     or r.fit_path(root,key).exists())
        mode = 'capped100' if it >= POLICY['first_iteration'] and not inherited else 'strict'
        value = dict(task=key, mode=mode, max_iter=100 if mode=='capped100' else 5000,
                     tol=0.001 if mode=='capped100' else 1e-5,
                     inherited=inherited, patch_sha256=manifest(),
                     baseline_config_sha256=b.digest(root/'config.json'))
        r.atomic(p,value)
    if (value['task']!=key or value['patch_sha256']!=manifest() or
        value['baseline_config_sha256']!=b.digest(root/'config.json') or
        (value['mode'],value['max_iter'],value['tol']) not in
            [('strict',5000,1e-5),('capped100',100,0.001)] or
        (r.split_task(key)[0]==0 and value['mode']!='strict')):
        raise RuntimeError('Frozen numerical policy changed: '+key)
    return value


def validate_rows(rows,index,stage,tissues,config_hash,policy):
    if policy['mode']=='strict':
        return r.validate_counts_csv(rows,index,stage,tissues,config_hash)
    if [z['tissue'] for z in rows]!=tissues or any(
        int(z['index'])!=index or int(z['stage'])!=stage or z['config_sha256']!=config_hash for z in rows):
        raise RuntimeError('Foreign count receipt')
    counts=[[float(z[c]) for c in r.old.COLS] for z in rows]
    r.valid_matrix(counts,len(tissues))
    skips=('too_few_samples','zero_phenotype_variance','no_snps_after_global_qc',
           'no_snps_after_tissue_qc','expression_missing','annotation_missing','ambiguous_recovery_annotation')
    for z,c in zip(rows,counts):
        if (z.get('fit_policy')!='capped100' or int(z.get('inner_max_iter',0))!=100
                or float(z.get('inner_tol',0))!=0.001):
            raise RuntimeError('Counts lack the capped numerical policy')
        if abs(math.fsum(c)-float(z['free_mass']))>1e-7:
            raise RuntimeError('Posterior count mass differs')
        if z['status'] in ('ok','iteration_cap'):
            n=int(z['niter']); converged=z['converged'] in ('TRUE','True')
            if not 1<=n<=100 or not math.isfinite(float(z['elbo'])):
                raise RuntimeError('Invalid capped fit iteration count/objective')
            if z['status']=='ok' and not converged:
                raise RuntimeError('An unconverged fit must be labelled iteration_cap')
            if z['status']=='iteration_cap' and (z['converged'] not in ('FALSE','False') or n!=100):
                raise RuntimeError('An iteration_cap must stop at 100 without convergence')
        elif z['status'] not in skips or math.fsum(c)!=0:
            raise RuntimeError('Invalid QC status or nonzero skipped counts')
    hashes={z['result_md5'] for z in rows}
    if len(hashes)!=1:raise RuntimeError('Inconsistent fit hashes')
    audit=[{k:v for k,v in z.items() if k not in r.old.COLS+['result_md5','config_sha256']} for z in rows]
    return counts,audit,next(iter(hashes))


def completion(root,key,migration,cache,tissues):
    value=BASE_COMPLETION(root,key,migration,cache,tissues)
    if value is None:return None
    path=policy_path(root,key)
    if path.exists():
        policy=b.read(path)
        if value.get('numerical_policy_sha256')!=r.old.cached_hash(path):
            raise RuntimeError('Completed fit numerical-policy receipt changed: '+key)
        if value.get('fit_controls')!=policy:
            raise RuntimeError('Completed fit controls differ from binding: '+key)
    elif 'numerical_policy_sha256' in value:
        raise RuntimeError('Missing numerical-policy binding: '+key)
    return value


def worker(root,cfg,payload):
    r.old.source_environment(cfg);cache=r.old.ready(root);a=r.workspace(root)
    migration=b.read(a/'MIGRATION.json');tissues=b.read(root/'READY.json')['tissues']
    k=int(os.environ['SLURM_ARRAY_TASK_ID']);index=payload['indices'][k];it=payload['iteration'];key=r.task(it,index)
    with b.lock(root/'locks'/('gene_%06d.lock'%index)):
        if completion(root,key,migration,cache,tissues):return
        if it and not completion(root,r.task(it-1,index),migration,cache,tissues):
            raise RuntimeError('Previous-pass fit missing')
        policy=bind_policy(root,key,migration)
        x=r.bind(root,key,migration,tissues);cache_sha=r.old.gene_cache(cache,index)
        memory={1:24576,2:49152}[payload['attempt']]
        env=os.environ.copy()
        env.update(SCAN_JOB_MEMORY_MIB=str(memory),SCAN_PLINK_MEMORY_MIB=str(memory*3//4),
                   SCAN_ATTEMPT=str(payload['attempt']),SMOOTH_PRIOR_FILE=x['prior_file'],
                   SMOOTH_NUMERICAL_POLICY_SHA256=b.digest(policy_path(root,key)))
        engine=HERE/'engine_capped.R' if policy['mode']=='capped100' else a/'code/engine.R'
        with tempfile.TemporaryDirectory(prefix='smooth_inner100_',dir=os.environ.get('SLURM_TMPDIR')) as scratch:
            subprocess.check_call(['Rscript','--vanilla',str(engine),str(root),str(x['stage']),str(it),
                                   str(x['batch']),str(index),scratch],env=env)
            rows=r.old.csvrows(Path(scratch)/'counts.csv')
            counts,audit,md5=validate_rows(rows,index,x['stage'],tissues,b.digest(root/'config.json'),policy)
            if (b.digest(r.fit_path(root,key),'md5')!=md5 or r.old.gene_cache(cache,index)!=cache_sha
                    or b.digest(x['prior_file'])!=x['prior_sha256']):
                raise RuntimeError('Worker fit/input changed')
            receipt=dict(index=index,gene=rows[0]['gene'],stage=x['stage'],config_sha256=b.digest(root/'config.json'),
                input_sha256=x.get('input_sha256',b.digest(r.binding_path(root,key)) if not x['legacy'] else None),
                cached_input_sha256=cache_sha,result_sha256=b.digest(r.fit_path(root,key)),tissues=tissues,
                counts=counts,audit=audit,n_fits=sum(z['status'] in ('ok','iteration_cap') for z in rows),
                n_converged=sum(z['status']=='ok' for z in rows),
                n_iteration_cap=sum(z['status']=='iteration_cap' for z in rows),
                numerical_policy_sha256=b.digest(policy_path(root,key)),fit_controls=policy,
                job=os.environ.get('SLURM_JOB_ID'),time=time.time())
            if not x['legacy']:receipt['continuous_binding_sha256']=b.digest(r.binding_path(root,key))
            r.atomic(r.receipt_path(root,key),receipt)


def submit(root,cfg,key,kind,it=None,indices=None,attempt=1,dependency=None,dry_run=False):
    a=r.workspace(root);prior=b.resolve(a,key,cfg)
    if prior:return prior['job']
    indices=list(indices or [])
    if kind not in ('worker','controller') or (kind=='worker' and
        (not indices or len(indices)>100 or attempt not in (1,2) or it not in range(4))):
        raise RuntimeError('Invalid job assignment')
    if len(b.queue())+(len(indices) if kind=='worker' else 1)>cfg['user_slot_budget']:return None
    memory=({1:'24G',2:'48G'}[attempt] if kind=='worker' else '4G')
    name='smec_'+cfg['id']+'_'+key
    args=['sbatch','--parsable','--export=ALL','--account=pi-dfreedman','--partition=caslake',
          '--nodes=1','--ntasks=1','--cpus-per-task=1','--mem='+memory,'--time=23:00:00',
          '--open-mode=append','--job-name='+name,'--chdir='+str(root),
          '--output='+str(a/'logs'/(key+'_%A.out')),'--error='+str(a/'logs'/(key+'_%A.err'))]
    if kind=='worker':args+=['--array=0-'+str(len(indices)-1)]
    if dependency:args+=['--dependency='+dependency]
    args += [str(area(root)/'code/job.sh'),str(root),key]
    if dry_run:
        result=b.command(args[:1]+['--test-only']+args[1:])
        if result.returncode:raise RuntimeError('Slurm rejected dry run: '+result.stderr)
    payload=dict(key=key,kind=kind,iteration=it,indices=indices,attempt=attempt,name=name,command=args,
                 time=time.time(),runtime_patch_sha256=manifest())
    intent=a/'jobs'/(key+'.intent.json');r.atomic(intent,payload)
    result=b.command(args)
    if result.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*',result.stdout):
        raise RuntimeError('Uncertain submission; intent retained; no blind resubmission')
    payload['job']=result.stdout.strip().split(';')[0];r.atomic(a/'jobs'/(key+'.json'),payload);intent.unlink()
    print('Submitted %s %s (%s); inner100 runtime'%(kind,payload['job'],memory),flush=True)
    return payload['job']


def stop_old_controllers(root,cfg):
    current=os.environ['SLURM_JOB_ID'];deadline=time.monotonic()+180
    while True:
        records=r.reconcile(root,cfg);rows=b.queue()
        controllers={j['job']:j for j in records if j['kind']=='controller'}
        targets=[]
        for row in rows:
            j=controllers.get(row['job'])
            if j is None or row['job']==current:continue
            if j.get('runtime_patch_sha256')==manifest():continue
            if j.get('runtime_patch_sha256') is not None:
                raise RuntimeError('Another numerical runtime is active; no cancellation')
            if row['name']!=j['name'] or not row['job'].isdigit():
                raise RuntimeError('Ambiguous controller identity; no cancellation')
            targets.append(row)
        if not targets:return
        for row in targets:
            result=b.command(['scancel',row['job']])
            if result.returncode and any(z['job']==row['job'] for z in b.queue()):
                raise RuntimeError('Could not stop registered old controller')
        if time.monotonic()>deadline:raise RuntimeError('Controller handoff timed out; use resume.sh')
        time.sleep(2)


def controller(root,cfg):
    r.old.source_environment(cfg);r.old.ready(root)
    # On-cluster check before touching any controller. No packages are changed.
    subprocess.check_call(['Rscript','--vanilla',str(HERE/'check_defaults.R'),str(root)])
    with b.lock(area(root)/'.handoff.lock'):
        stop_old_controllers(root,cfg)
        r.atomic(area(root)/'HANDOFF.json',dict(time=time.time(),job=os.environ['SLURM_JOB_ID'],policy=POLICY))
    BASE_CONTROLLER(root,cfg)


def launch(root,cfg,resume=False):
    a=r.workspace(root)
    with b.lock(a/'.launch.lock'):
        records=r.reconcile(root,cfg);rows=b.queue()
        mine=[j for j in records if j['kind']=='controller' and j.get('runtime_patch_sha256')==manifest()]
        active=[z for z in rows if z['job'] in {j['job'] for j in mine}]
        if active:
            print('Inner100 controller already queued/running: '+', '.join(z['job'] for z in active));return
        if (a/'DONE.json').exists():print('Four passes are already complete.');return
        if mine:
            states=b.accounting([j['job'] for j in mine])
            if any(states.get(j['job']) not in b.TERMINAL for j in mine):
                print('Waiting for controller accounting; run resume.sh again.');return
        if resume:
            for name in ('ERROR.json','PAUSED.json','PAUSE_REQUEST.json'):
                p=a/name
                if p.exists():os.replace(str(p),str(a/'errors'/(name+'.'+uuid.uuid4().hex)))
        elif any((a/name).exists() for name in ('ERROR.json','PAUSED.json','PAUSE_REQUEST.json')):
            raise RuntimeError('The run is paused or has an error; inspect status then use resume.sh')
        submit(root,cfg,'c_inner100_%04d'%(len(mine)+1),'controller',dry_run=True)


def install(root):
    b.verify_code(HERE);cfg,_=verify_baseline(root)
    with b.lock(root/'.inner100_install.lock'):
        target=area(root)
        if not target.exists():
            staging=root/('.'+PATCH+'.'+uuid.uuid4().hex);staging.mkdir()
            for name in ('code','bindings'):(staging/name).mkdir()
            for line in (HERE/'SHA256SUMS').read_text().splitlines():
                _,name=line.split('  ',1);p=staging/'code'/name;p.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(str(HERE/name),str(p))
            shutil.copyfile(str(HERE/'SHA256SUMS'),str(staging/'code/SHA256SUMS'))
            r.atomic(staging/'config.json',dict(root=str(root),policy=POLICY,code_sha256=manifest(),
                baseline_config_sha256=b.digest(root/'config.json'),
                continuous_manifest_sha256=b.digest(r.workspace(root)/'code/SHA256SUMS'),created=time.time()))
            os.rename(str(staging),str(target))
        configuration(root);launch(root,cfg)
    print('When the new controller starts, only old controllers are replaced.')
    print('Pass 000 and existing bound fits keep their original controls; no gene jobs are stopped.')
    print('New fits in passes 001..003: L=10, max_iter=100, slider default tol=0.001.')


def status(root):
    print('Numerical update: '+str(area(root)))
    print('New fits in passes 001..003: L=10; max_iter=100; tol=0.001 (slider default).')
    print('Finite fits reaching 100 are labelled iteration_cap, not converged; they contribute counts.')
    print('Pass 000 and previously bound/submitted old-runtime fits retain strict controls.')
    if not (area(root)/'config.json').exists():print('Update not installed.');return
    configuration(root)
    p=area(root)/'HANDOFF.json'
    print('Controller handoff: '+('complete' if p.exists() else 'waiting for new controller'))
    r.status(root)


# Reuse the original update equations, journal/replay, queue planning and locks.
r.configuration=configuration
r.completion=completion
r.submit=submit
r.worker=worker
r.controller=controller


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('start','resume','status','job','pause'))
    p.add_argument('--root',type=Path,default=r.ROOT);p.add_argument('--key')
    args=p.parse_args();root=args.root.resolve()
    if root!=r.ROOT.resolve() or not socket.gethostname().split('.')[0].startswith('midway3-'):
        raise RuntimeError('Run on Midway3 for the specified smooth-prior scan only')
    if args.action=='start':install(root)
    elif args.action=='status':status(root)
    else:
        cfg,_=configuration(root)
        if args.action=='job':r.run_job(root,cfg,args.key)
        elif args.action=='resume':launch(root,cfg,resume=True)
        else:
            r.atomic(r.workspace(root)/'PAUSE_REQUEST.json',dict(time=time.time()))
            print('Stop refilling and drain current gene jobs; completed counts are retained.')


if __name__=='__main__':main()
