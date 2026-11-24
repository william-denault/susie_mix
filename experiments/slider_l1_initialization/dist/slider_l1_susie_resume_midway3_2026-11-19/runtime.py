"""L=1 cached-expression experiment with a required three-gene smoke gate."""
import argparse
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time
import uuid

sys.dont_write_bytecode=True
import baseline_runtime as b
from repair_support import validate_install, current_records, verify_environment, REPAIR_ID

HERE=Path(__file__).resolve().parent
SOURCE=Path('/project2/mstephens/wdenault/susie_mix/initialization_attempt')
DEFAULT_ROOT=SOURCE.parent/'experiments/slider_l1_initialization/run_2026-11-19'


def atomic(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with tmp.open('w') as f:json.dump(value,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(path))


b.atomic=atomic  # unique across nodes as well as processes
b.job_name=lambda cfg,key: 'l1_'+cfg['id']+'_'+key


def source_config():
    if b.digest(SOURCE/'code/SHA256SUMS')!=b.digest(HERE/'scan_baseline_SHA256SUMS'):
        raise RuntimeError('Unexpected source scan code; original run is untouched')
    return b.config(SOURCE)


def config(root):
    validate_install(root,HERE,b)
    cfg=b.read(root/'config.json')
    if cfg['root']!=str(root.resolve()) or b.digest(root/'config.json')!=(root/'CONFIG_SHA256').read_text().strip():
        raise RuntimeError('Repair configuration changed')
    b.verify_code(root/'code')
    if b.digest(root/'code/SHA256SUMS')!=cfg['bundle_manifest_sha256']:raise RuntimeError('Repair code changed')
    if (root/'CACHE_ROOT').read_text().strip()!=cfg['source'] or b.digest(Path(cfg['source'])/'config.json')!=cfg['source_config_sha256']:
        raise RuntimeError('Cached source identity changed')
    if (root/'CACHE_CONFIG_SHA256').read_text().strip()!=cfg['source_config_sha256']:
        raise RuntimeError('Cached source fingerprint changed')
    return cfg


def rows_csv(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))


def manifest(root,scope):
    if scope not in ('smoke','full'):raise RuntimeError('Invalid scope')
    return rows_csv(root/'inputs'/('smoke_genes.csv' if scope=='smoke' else 'genes.csv'))


def ready(root,verify_shared=True):
    marker=b.read(root/'READY.json')
    if marker['config_sha256']!=b.digest(root/'config.json') or marker['manifest_sha256']!=b.digest(root/'CACHE_MANIFEST.json'):
        raise RuntimeError('Prepared cache identity changed')
    payload=b.read(root/'CACHE_MANIFEST.json')
    if verify_shared:
        for path,sha in payload['shared'].items():
            if b.digest(Path(path))!=sha:raise RuntimeError('Shared cached input changed: '+path)
        for path,old in payload['genotype_files'].items():
            s=Path(path).stat()
            if dict(size=s.st_size,mtime_ns=s.st_mtime_ns)!=old:raise RuntimeError('Genotype input changed: '+path)
    for path,sha in marker['local_sha256'].items():
        if b.digest(root/path)!=sha:raise RuntimeError('Prepared manifest changed: '+path)
    return payload


def gene_cache(root,index,payload=None):
    payload=payload or ready(root)
    row=payload['genes'][str(index)];path=Path(row['path'])
    if b.digest(path)!=row['sha256']:raise RuntimeError('Cached expression changed for gene '+str(index))
    return row['sha256']


def complete(root,index,cfg,cache_payload=None):
    if not b.complete(root,index,cfg):return False
    value=b.read(root/'genes'/('gene_%06d'%index)/'completed.json')
    if value.get('cached_input_sha256')!=gene_cache(root,index,cache_payload):raise RuntimeError('Gene result/cache identity differs')
    return True


def verify_report(root,scope):
    folder=root/'reports'/scope
    b.verify_code(folder)
    receipt=b.read(folder/'provenance.json')
    if receipt['config_sha256']!=b.digest(root/'config.json') or receipt['scope']!=scope:
        raise RuntimeError('Report identity changed')
    if int(receipt['validation']['likelihood_rows'])<=0:raise RuntimeError('Empty analysis is not a success')
    return receipt


def smoke_gate(root):
    marker=b.read(root/'SMOKE_PASS.json')
    if marker['config_sha256']!=b.digest(root/'config.json') or marker['report_sha256']!=b.digest(root/'reports/smoke/SHA256SUMS'):
        raise RuntimeError('Smoke PASS identity changed')
    report=verify_report(root,'smoke')
    expected=[int(x['index']) for x in manifest(root,'smoke')]
    if len(expected)!=3 or report['indices']!=expected or int(report['validation']['failed_genes'])!=0:
        raise RuntimeError('All three smoke genes must pass')
    cfg=config(root);cache=ready(root)
    if any(not complete(root,i,cfg,cache) for i in expected):raise RuntimeError('Smoke gene receipt missing')
    return marker


def reconcile(root,cfg):
    for p in sorted((root/'jobs').glob('*.intent.json')):b.resolve(root,p.name[:-12],cfg)
    return b.jobs(root)


def submit(root,cfg,key,kind,scope='smoke',indices=None,attempt=1,dependency=None,dry_run=False):
    if scope=='full':
        smoke_gate(root)
        if not (root/'FULL_ENABLED.json').exists():raise RuntimeError('Use launch_full.sh after reviewing the smoke test')
    indices=list(indices or [])
    if kind=='worker' and (not indices or len(indices)>100 or attempt not in (1,2)):
        raise RuntimeError('Invalid worker task plan')
    if kind=='worker' and scope=='smoke' and not set(indices)<=set(int(x['index']) for x in manifest(root,'smoke')):
        raise RuntimeError('Smoke submission exceeds the three selected genes')
    old=b.resolve(root,key,cfg)
    if old:return old['job']
    memory=({1:'24G',2:'48G'}[attempt] if kind=='worker' else {'prepare':'8G','controller':'4G','report':'16G','environment':'16G'}[kind])
    name=b.job_name(cfg,key)
    args=['sbatch','--parsable','--export=ALL','--account=pi-dfreedman','--partition=caslake',
          '--nodes=1','--ntasks=1','--cpus-per-task='+('2' if kind=='environment' else '1'),'--mem='+memory,
          '--time='+('23:00:00' if kind=='controller' else '06:00:00'),'--job-name='+name,'--chdir='+str(root),
          '--output='+str(root/'logs'/(key+'_%A_%a.out')),'--error='+str(root/'logs'/(key+'_%A_%a.err'))]
    if kind=='worker':args+=['--array=0-'+str(len(indices)-1)]
    if dependency:args+=['--dependency='+dependency]
    args+=[str(HERE/'job.sh'),str(root),key]
    if dry_run:
        result=b.command(args[:1]+['--test-only']+args[1:])
        if result.returncode:raise RuntimeError('Slurm dry run rejected: '+result.stderr.strip())
    payload=dict(key=key,kind=kind,scope=scope,indices=indices,attempt=attempt,name=name,command=args,time=time.time(),repair_id=REPAIR_ID)
    intent=root/'jobs'/(key+'.intent.json');atomic(intent,payload)
    result=b.command(args)
    import re
    if result.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*',result.stdout):
        raise RuntimeError('Uncertain submission acknowledgement; intent retained: '+result.stderr.strip())
    payload['job']=result.stdout.strip().split(';')[0];atomic(root/'jobs'/(key+'.json'),payload);intent.unlink()
    print('Submitted '+scope+' '+kind+' '+payload['job']+' ('+memory+')',flush=True)
    return payload['job']


def prepare(root,cfg):
    if (root/'READY.json').exists():ready(root);return
    subprocess.check_call(['Rscript','--vanilla',str(root/'code/prepare.R'),str(root)])
    cache=Path(cfg['source'])
    shared={str(cache/'inputs'/n):b.digest(cache/'inputs'/n) for n in ('READY.rds','genes.csv','covariates.rds','data_manifest.csv')}
    genes={}
    for row in manifest(root,'full'):
        p=cache/'inputs/genes'/('gene_%06d.rds'%int(row['index']))
        genes[row['index']]=dict(path=str(p),sha256=b.digest(p))
    genotype={}
    for name in ('plink2',)+tuple('GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv'+s for s in ('.bed','.bim','.fam')):
        path=Path(cfg['datadir'])/name;s=path.stat();genotype[str(path)]=dict(size=s.st_size,mtime_ns=s.st_mtime_ns)
    atomic(root/'CACHE_MANIFEST.json',dict(shared=shared,genes=genes,genotype_files=genotype))
    local={n:b.digest(root/n) for n in ('inputs/genes.csv','inputs/smoke_genes.csv','inputs/READY.rds')}
    atomic(root/'READY.json',dict(config_sha256=b.digest(root/'config.json'),manifest_sha256=b.digest(root/'CACHE_MANIFEST.json'),local_sha256=local))


def worker(root,cfg,payload):
    verify_environment(root,HERE,b)
    k=int(os.environ['SLURM_ARRAY_TASK_ID']);indices=payload['indices']
    if not 0<=k<len(indices):raise RuntimeError('Wrong array index')
    index=indices[k];directory=root/'genes'/('gene_%06d'%index);directory.mkdir(parents=True,exist_ok=True)
    with b.lock(directory/'.worker.lock'):
        cache=ready(root)
        if complete(root,index,cfg,cache):return
        input_sha=gene_cache(root,index,cache)
        allocation={1:24576,2:49152}[payload['attempt']];workspace=allocation*3//4
        env=os.environ.copy();env.update(SCAN_PLINK_MEMORY_MIB=str(workspace),SCAN_JOB_MEMORY_MIB=str(allocation),SCAN_ATTEMPT=str(payload['attempt']))
        try:
            if not (directory/'DONE.tsv').exists():
                subprocess.check_call(['Rscript','--vanilla',str(HERE/'engine.R'),'worker',str(root),str(index)],env=env)
            rows=rows_csv_tsv(directory/'DONE.tsv')
            if len(rows)!=1 or int(rows[0]['index'])!=index or rows[0]['config_sha256']!=b.digest(root/'config.json'):
                raise RuntimeError('Invalid R gene receipt')
            for field,name in (('likelihood_md5','gene_likelihoods.rds'),('audit_md5','tissue_audit.csv')):
                if b.digest(directory/name,'md5')!=rows[0][field]:raise RuntimeError('Gene output changed')
            if gene_cache(root,index)!=input_sha:raise RuntimeError('Cached expression changed during fitting')
            atomic(directory/'completed.json',dict(index=index,config_sha256=b.digest(root/'config.json'),cached_input_sha256=input_sha,
                sha256={n:b.digest(directory/n) for n in ('gene_likelihoods.rds','tissue_audit.csv','DONE.tsv')},job=os.environ.get('SLURM_JOB_ID'),time=time.time()))
        except Exception as e:
            err=directory/'plink.err'
            atomic(root/'errors'/('gene_%06d_susie_resume_attempt_%d.json'%(index,payload['attempt'])),
              dict(index=index,job=os.environ.get('SLURM_JOB_ID'),error=str(e),plink_error=err.read_text(errors='replace')[-4000:] if err.exists() else '',
                   allocation_mib=allocation,plink_workspace_mib=workspace))
            raise


def rows_csv_tsv(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))


def plan(indices,records,rows,done,failures,states,first_terminal,now):
    # Frozen planner's grace/active-task protection, with two attempts instead of three.
    adjusted=[dict(x,attempt=3 if x.get('attempt')==2 else x.get('attempt',1)) for x in records]
    pending,new=b.plan_work(indices,adjusted,rows,done,failures,states,first_terminal,now)
    for value in new.values():value['attempts']=2
    return pending,new


def write_outcomes(root,scope,genes,failures):
    path=root/(scope+'_gene_outcomes.csv');tmp=path.with_suffix('.tmp')
    with tmp.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=('index','gene','outcome','reason'));writer.writeheader()
        for row in genes:
            failure=failures.get(row['index'])
            writer.writerow(dict(index=row['index'],gene=row['gene'],outcome='failed' if failure else 'completed',reason=failure['state'] if failure else ''))
    os.replace(str(tmp),str(path))


def controller(root,cfg,scope):
    verify_environment(root,HERE,b)
    ready(root)
    if scope=='full':smoke_gate(root)
    current=os.environ['SLURM_JOB_ID'];done=set();first_terminal={};deadline=time.monotonic()+22*3600
    genes=manifest(root,scope);indices=[int(x['index']) for x in genes]
    with b.lock(root/('.'+scope+'_controller.lock')):
        while True:
            if (root/(scope+'_DONE.json')).exists():return
            if (root/(scope+'_ERROR.json')).exists():raise RuntimeError('Inspect '+scope+'_ERROR.json before resume')
            all_records=reconcile(root,cfg);records=[j for j in current_records(root,all_records,HERE,b) if j['scope']==scope]
            if any(j['kind']=='report' for j in records):return
            rows=b.queue()
            names={j['name'] for j in all_records}
            if any(r['name'].startswith('l1_'+cfg['id']+'_') and r['name'] not in names for r in rows):raise RuntimeError('Unregistered repair job')
            if time.monotonic()>=deadline:
                if len(rows)>=1000:
                    if time.monotonic()>=deadline+1800:raise RuntimeError('No successor slot; use resume.sh after current jobs finish')
                    time.sleep(60);continue
                submit(root,cfg,scope+'_control_after_'+current,'controller',scope,dependency='afterany:'+current);return
            cache=ready(root)
            for index in indices:
                if index not in done and complete(root,index,cfg,cache):done.add(index)
            failure_path=root/(scope+'_susie_resume_failures.json');failures=b.read(failure_path) if failure_path.exists() else {}
            parents=sorted({j['job'] for j in records if j['kind']=='worker' and any(i not in done and str(i) not in failures for i in j['indices'])})
            states=b.accounting(parents) if parents else {}
            pending,new=plan(indices,records,rows,done,failures,states,first_terminal,time.time())
            if new:failures.update(new);atomic(failure_path,failures)
            worker_names={j['name'] for j in records if j['kind']=='worker'}
            active=[r for r in rows if r['name'] in worker_names]
            atomic(root/(scope+'_heartbeat.json'),dict(time=time.time(),job=current,completed=len(done),failed=len(failures),total=len(indices),
              running=sum(r['state']=='RUNNING' for r in active),pending=sum(r['state']=='PENDING' for r in active),repair_id=REPAIR_ID))
            print('%s: %d/%d completed, %d failed; %d active tasks'%(scope,len(done),len(indices),len(failures),len(active)),flush=True)
            if scope=='full' and len(failures)>=5:
                raise RuntimeError('Safety stop: five genes exhausted both attempts; inspect errors before any further submission')
            if len(done)+len(failures)==len(indices) and not active:
                write_outcomes(root,scope,genes,failures)
                if len(rows)>=1000:time.sleep(60);continue
                submit(root,cfg,scope+'_report','report',scope);return
            capacity=min((3 if scope=='smoke' else 998)-len(active),1000-len(rows))
            for attempt in (2,1):
                available=[i for i,a in pending if a==attempt]
                while available and capacity>0:
                    selected=available[:min(capacity,100)];available=available[len(selected):]
                    serial=1+sum(j['kind']=='worker' for j in b.jobs(root))
                    submit(root,cfg,scope+'_genes_%05d'%serial,'worker',scope,selected,attempt)
                    capacity-=len(selected)
            time.sleep(60)


def report(root,cfg,scope):
    target=root/'reports'/scope
    if not target.exists():
        stage=root/'staging'/(scope+'_'+uuid.uuid4().hex);(stage/'inputs').mkdir(parents=True)
        for source,dest in ((root/(scope+'_gene_outcomes.csv'),stage/'gene_outcomes.csv'),
                            (root/'inputs'/('smoke_genes.csv' if scope=='smoke' else 'genes.csv'),stage/'inputs/genes.csv'),
                            (root/'inputs/READY.rds',stage/'inputs/READY.rds')):shutil.copyfile(str(source),str(dest))
        subprocess.check_call(['Rscript','--vanilla',str(HERE/'report.R'),str(root),str(stage),scope])
        validation=rows_csv_tsv(stage/'validation.tsv')
        if len(validation)!=1 or int(validation[0]['likelihood_rows'])<=0:raise RuntimeError('Empty report is not a success')
        if scope=='smoke' and (int(validation[0]['genes'])!=3 or int(validation[0]['failed_genes'])!=0):raise RuntimeError('Smoke failed')
        atomic(stage/'provenance.json',dict(config_sha256=b.digest(root/'config.json'),scope=scope,
          indices=[int(x['index']) for x in manifest(root,scope)],validation=validation[0],time=time.time(),repair_id=REPAIR_ID,repair_code_sha256=b.digest(HERE/'SHA256SUMS')))
        files=sorted(p for p in stage.rglob('*') if p.is_file())
        (stage/'SHA256SUMS').write_text(''.join(b.digest(p)+'  '+p.relative_to(stage).as_posix()+'\n' for p in files))
        os.replace(str(stage),str(target))
    value=verify_report(root,scope)
    marker=dict(config_sha256=b.digest(root/'config.json'),report_sha256=b.digest(target/'SHA256SUMS'),report=str(target),validation=value['validation'],time=time.time())
    if scope=='smoke':atomic(root/'SMOKE_PASS.json',marker)
    atomic(root/(scope+'_DONE.json'),marker)


def launch(root,cfg,scope,resume=False):
    records=reconcile(root,cfg);rows=b.queue();scoped=[j for j in records if j['scope']==scope]
    if (root/(scope+'_DONE.json')).exists():verify_report(root,scope);print(scope+' already complete');return
    active=[r for r in rows if r['name'] in {j['name'] for j in scoped if j['kind'] in ('prepare','controller','report','environment')}]
    error=root/(scope+'_ERROR.json')
    if error.exists():
        if not resume:raise RuntimeError('Inspect '+str(error)+' and use resume.sh')
        if active:raise RuntimeError('An orchestrator is still active; wait before resuming')
        os.replace(str(error),str(root/'errors'/('archived_'+uuid.uuid4().hex+'.json')))
    if active:print('Existing '+scope+' orchestrator: '+', '.join(x['job'] for x in active));return
    old=[j for j in scoped if j['kind'] in ('prepare','controller','report','environment')]
    if old:
        states=b.accounting([j['job'] for j in old])
        if any(states.get(j['job']) not in b.TERMINAL for j in old):
            print('Waiting for accounting confirmation; no duplicate submitted. Rerun start/resume later.');return
    if len(rows)>=1000:print('User slots occupied; rerun when a slot opens.');return
    kind='prepare' if not (root/'READY.json').exists() else ('report' if any(j['kind']=='report' for j in scoped) else 'controller')
    key=scope+'_'+kind+'_launch_%03d'%(len(old)+1)
    submit(root,cfg,key,kind,scope,dry_run=True)


def start(root):
    b.verify_code(HERE)
    if root!=DEFAULT_ROOT.resolve():raise RuntimeError('Repair is scoped to '+str(DEFAULT_ROOT))
    source_cfg=source_config()
    if root.exists() and not (root/'config.json').exists() and any(root.iterdir()):raise RuntimeError('Nonempty unknown repair directory')
    root.mkdir(parents=True,exist_ok=True)
    with b.lock(root/'.launch.lock'):
        if not (root/'config.json').exists():
            for d in ('code','inputs','jobs','logs','genes','errors','reports','staging'):(root/d).mkdir()
            for line in (HERE/'SHA256SUMS').read_text().splitlines():
                _,name=line.split('  ',1);dest=root/'code'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(str(HERE/name),str(dest))
            shutil.copyfile(str(HERE/'SHA256SUMS'),str(root/'code/SHA256SUMS'))
            cfg=dict(root=str(root),source=str(SOURCE),source_config_sha256=b.digest(SOURCE/'config.json'),datadir=source_cfg['datadir'],
              id=hashlib.sha256(str(root).encode()).hexdigest()[:8],created_utc=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S'),
              bundle_manifest_sha256=b.digest(HERE/'SHA256SUMS'),account='pi-dfreedman',partition='caslake',model='L1_uniform_ML_frozen_variances')
            atomic(root/'config.json',cfg);(root/'CONFIG_SHA256').write_text(b.digest(root/'config.json')+'\n')
            (root/'CACHE_ROOT').write_text(str(SOURCE)+'\n');(root/'CACHE_CONFIG_SHA256').write_text(cfg['source_config_sha256']+'\n')
        cfg=config(root)
        if cfg['bundle_manifest_sha256']!=b.digest(HERE/'SHA256SUMS'):raise RuntimeError('Different repair already installed')
        launch(root,cfg,'smoke')
    print('Only three smoke genes run at start; use launch_full.sh after smoke validation.')
    print('L=1 experiment results: '+str(root))


def full(root):
    cfg=config(root)
    with b.lock(root/'.launch.lock'):
        smoke_gate(root);ready(root)
        if not (root/'FULL_ENABLED.json').exists():atomic(root/'FULL_ENABLED.json',dict(time=time.time(),smoke_pass_sha256=b.digest(root/'SMOKE_PASS.json')))
        launch(root,cfg,'full')


def run_job(root,key):
    cfg=config(root)
    if os.environ.get('SLURM_JOB_ACCOUNT')!='pi-dfreedman' or os.environ.get('SLURM_JOB_PARTITION')!='caslake':raise RuntimeError('Wrong account/partition')
    path=root/'jobs'/(key+'.json');payload=b.read(path if path.exists() else root/'jobs'/(key+'.intent.json'))
    job=os.environ.get('SLURM_ARRAY_JOB_ID') or os.environ['SLURM_JOB_ID'];seen=root/'jobs'/(key+'.seen.json')
    if payload.get('job',job)!=job or (seen.exists() and b.read(seen)['job']!=job):raise RuntimeError('Duplicate job identity')
    atomic(seen,dict(job=job));scope=payload['scope'];kind=payload['kind']
    if scope=='full':smoke_gate(root)
    if kind=='environment':
        subprocess.check_call(['bash',str(HERE/'prepare_environment.sh'),str(root),str(HERE)])
        from install import certify_environment
        certify_environment(root,HERE)
        if len(b.queue())>=1000:raise RuntimeError('Environment ready; no controller slot. Use resume.sh when a slot opens.')
        submit(root,cfg,'full_controller_after_env_'+job,'controller','full',dependency='afterok:'+job)
    elif kind=='prepare':
        prepare(root,cfg)
        if len(b.queue())>=1000:raise RuntimeError('Preparation complete; no controller slot. Use resume.sh later.')
        submit(root,cfg,'smoke_controller_initial','controller','smoke',dependency='afterok:'+job)
    elif kind=='worker':worker(root,cfg,payload)
    elif kind=='controller':controller(root,cfg,scope)
    elif kind=='report':report(root,cfg,scope)
    else:raise RuntimeError('Invalid job kind')


def status(root):
    cfg=config(root)
    saved=validate_install(root,HERE,b)
    print('Validated completed genes reused at installation: '+str(len(saved['completed_indices'])))
    print('L=1 cached-expression experiment: '+str(root))
    print('pi-dfreedman / caslake. Workers: 24G / PLINK 18432 MiB; retry: 48G / PLINK 36864 MiB.')
    print('SuSiE L=1 resume: completed fits and checkpoints reused; separate optimizer removed.')
    print('Environment: '+('ready' if (HERE/'environment/ENV_READY.json').exists() else 'pending; inspect environment job log'))
    print('Full restart: '+('explicitly enabled' if (root/'FULL_ENABLED.json').exists() else 'NOT enabled'))
    for name in ('smoke_heartbeat.json','smoke_ERROR.json','SMOKE_PASS.json','full_heartbeat.json','full_ERROR.json','full_DONE.json'):
        if name=='full_heartbeat.json' and (root/name).exists() and b.read(root/name).get('repair_id')!=REPAIR_ID:
            print('Previous heartbeat is stale; resumed controller has not published its first update yet.');continue
        if (root/name).exists():print(name+': '+(root/name).read_text().strip())
    if (root/'inputs/smoke_genes.csv').exists():
        print('Smoke genes: '+', '.join(x['gene']+' (index '+x['index']+')' for x in manifest(root,'smoke')))
    records=b.jobs(root);names={x['name'] for x in records}
    for row in b.queue():
        if row['name'] in names:print(row['job']+' '+row['state']+' '+row['reason'])
    errors=sorted((root/'errors').glob('gene_*_susie_resume_attempt_*.json'),key=lambda p:p.stat().st_mtime,reverse=True)
    for path in errors[:2]:print(path.name+': '+path.read_text())
    if (root/'SMOKE_PASS.json').exists() and not (root/'FULL_ENABLED.json').exists():print('Smoke passed. Review reports/smoke; launch_full.sh is the separate full-restart command.')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=('start','status','resume','full','job'))
    p.add_argument('--root',type=Path,default=DEFAULT_ROOT);p.add_argument('--key');a=p.parse_args();root=a.root.resolve()
    if not socket.gethostname().split('.')[0].startswith('midway3-'):raise RuntimeError('Run on Midway3')
    try:
        if a.action=='start':start(root)
        elif a.action=='status':status(root)
        elif a.action=='full':full(root)
        elif a.action=='resume':
            cfg=config(root);scope='full' if (root/'FULL_ENABLED.json').exists() else 'smoke'
            with b.lock(root/'.launch.lock'):launch(root,cfg,scope,resume=True)
        else:run_job(root,a.key)
    except Exception as exc:
        if a.action=='job' and root==DEFAULT_ROOT.resolve():
            path=root/'jobs'/(a.key+'.json');payload=b.read(path if path.exists() else root/'jobs'/(a.key+'.intent.json'))
            if payload['kind']!='worker':atomic(root/(payload['scope']+'_ERROR.json'),dict(job=os.environ.get('SLURM_JOB_ID'),error=str(exc),time=time.time()))
        raise


if __name__=='__main__':main()
