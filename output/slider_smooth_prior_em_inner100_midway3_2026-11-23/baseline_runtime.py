"""Independent Midway3 marginal-eQTL/slider scan with resumable gene jobs."""
import argparse
import contextlib
import csv
import datetime
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PROJECT = Path('/project2/mstephens/wdenault/susie_mix')
DEFAULT_ROOT = PROJECT / 'initialization_attempt'
SOURCE = PROJECT / 'workflows/slider_prior_informed_em'
TERMINAL = {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}


def read(path):
    return json.loads(Path(path).read_text())


def atomic(path, value):
    path = Path(path);path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp.' + str(os.getpid()))
    with tmp.open('w') as f:
        json.dump(value, f, sort_keys=True, indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(str(tmp), str(path))


def digest(path, kind='sha256'):
    h = hashlib.new(kind)
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024), b''):h.update(chunk)
    return h.hexdigest()


def verify_code(folder):
    folder = Path(folder).resolve()
    for line in (folder / 'SHA256SUMS').read_text().splitlines():
        value, name = line.split('  ', 1);path = folder / name
        if path.is_symlink() or folder not in path.resolve().parents or digest(path) != value:
            raise RuntimeError('Changed/missing bundle file: ' + str(path))


@contextlib.contextmanager
def lock(path):
    import fcntl
    with Path(path).open('a') as f:
        fcntl.flock(f.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def command(args):
    env=os.environ.copy();env['TZ']='UTC'
    return subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, timeout=120,env=env)


def query(args):
    result = command(args)
    if result.returncode:raise RuntimeError('Scheduler read failed; no empty queue assumed: ' + result.stderr.strip())
    return result.stdout


def queue():
    raw = query(['squeue','--noheader','--array','--states=all','--user',os.environ['USER'], '--format=%i|%F|%100j|%T|%r'])
    rows = []
    for line in raw.splitlines():
        fields = [f.strip() for f in line.split('|')]
        if not line.strip():continue
        if len(fields)!=5:raise RuntimeError('Invalid expanded queue response')
        jid, array, name, state, reason = fields
        if state not in TERMINAL:rows.append(dict(job=jid,array=array,name=name,state=state,reason=reason))
    if len({r['job'] for r in rows})!=len(rows):raise RuntimeError('Duplicate queue rows')
    return rows


def config(root):
    cfg = read(root / 'config.json')
    if str(root.resolve())!=cfg['root'] or digest(root/'config.json')!=(root/'CONFIG_SHA256').read_text().strip():
        raise RuntimeError('Run configuration identity changed')
    verify_code(root/'code')
    if digest(root/'code/SHA256SUMS')!=cfg['bundle_manifest_sha256']:raise RuntimeError('Wrong installed code')
    if (root/'settings.tsv').read_text()!='key\tvalue\ndatadir\t'+cfg['datadir']+'\n':raise RuntimeError('Input path settings changed')
    return cfg


def job_name(cfg, key):
    return 'init_' + cfg['id'] + '_' + key


def jobs(root):
    return [read(p) for p in sorted((root/'jobs').glob('*.json')) if not p.name.endswith('.intent.json') and not p.name.endswith('.seen.json')]


def resolve(root, key, cfg):
    path = root/'jobs'/(key+'.json')
    if path.exists():return read(path)
    intent = root/'jobs'/(key+'.intent.json')
    if not intent.exists():return None
    payload = read(intent);name = payload['name']
    found = {r['job'].split('_')[0] for r in queue() if r['name']==name}
    seen = root/'jobs'/(key+'.seen.json')
    if seen.exists():found.add(read(seen)['job'])
    if not found:
        raw = query(['sacct','-X','-n','-P','-S',cfg['created_utc'],'-u',os.environ['USER'], '--name',name,'--format=JobID%40,JobName%100'])
        for line in raw.splitlines():
            f = [x.strip() for x in line.split('|')]
            if len(f)>=2 and f[1]==name and re.fullmatch(r'\d+(?:_\d+)?',f[0]):found.add(f[0].split('_')[0])
    if len(found)!=1:raise RuntimeError('Unresolved submission '+key+'; retained intent, no job resubmitted. Inspect Slurm, then rerun resume.sh.')
    job = next(iter(found))
    if not job.isdigit():raise RuntimeError('Invalid recovered job ID')
    payload['job']=job;atomic(path,payload);intent.unlink()
    return payload


def submit(root, cfg, key, kind, indices=None, attempt=1, dependency=None, dry_run=False):
    prior = resolve(root,key,cfg)
    if prior:return prior['job']
    indices = list(indices or [])
    memory = {'setup':'48G','controller':'8G','aggregate':'16G'}.get(kind, {1:'8G',2:'24G',3:'48G'}.get(attempt,'48G'))
    name = job_name(cfg,key)
    args = ['sbatch','--parsable','--export=ALL','--account=pi-dfreedman','--partition=caslake',
            '--nodes=1','--ntasks=1','--cpus-per-task='+('2' if kind=='setup' else '1'),
            '--mem='+memory,'--time='+('23:00:00' if kind=='controller' else '06:00:00'),
            '--job-name='+name,'--chdir='+str(root),
            '--output='+str(root/'logs'/(key+'_%A_%a.out')),'--error='+str(root/'logs'/(key+'_%A_%a.err'))]
    if kind=='worker':
        if not indices or len(indices)>100:raise RuntimeError('Expected 1..100 genes per array')
        args += ['--array=0-'+str(len(indices)-1)]
    if dependency:args += ['--dependency='+dependency]
    args += [str(root/'code/job.sh'),str(root),key,kind]
    if dry_run:
        result = command(args[:1]+['--test-only']+args[1:])
        if result.returncode:raise RuntimeError('Slurm rejected request before submission: '+result.stderr.strip())
    payload = dict(key=key,kind=kind,indices=indices,attempt=attempt,name=name,command=args,time=time.time())
    intent = root/'jobs'/(key+'.intent.json');atomic(intent,payload)
    result = command(args)
    if result.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*',result.stdout):
        raise RuntimeError('Submission acknowledgement uncertain for '+key+'; intent preserved. '+result.stderr.strip())
    payload['job']=result.stdout.strip().split(';')[0]
    atomic(root/'jobs'/(key+'.json'),payload);intent.unlink()
    print('Submitted %s %s (%s)'%(kind,payload['job'],memory),flush=True)
    return payload['job']


def start(root):
    verify_code(HERE)
    if root!=DEFAULT_ROOT.resolve():raise RuntimeError('This bundle is scoped to '+str(DEFAULT_ROOT))
    source = SOURCE/'model.rds'
    if not source.is_file():raise RuntimeError('Cannot find the source model/gene list')
    if root.exists() and not (root/'config.json').exists() and any(root.iterdir()):
        raise RuntimeError('Destination is nonempty and is not this scan; no files overwritten')
    root.mkdir(parents=True,exist_ok=True)
    with lock(root/'.launch.lock'):
        if (root/'config.json').exists():
            cfg=config(root)
            if cfg['bundle_manifest_sha256']!=digest(HERE/'SHA256SUMS'):raise RuntimeError('Existing initialization scan uses different code')
        else:
            for name in ('code','inputs','jobs','logs','genes','summary','errors'):(root/name).mkdir(exist_ok=True)
            for line in (HERE/'SHA256SUMS').read_text().splitlines():
                _,name=line.split('  ',1);dest=root/'code'/name;dest.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(str(HERE/name),str(dest))
            shutil.copyfile(str(HERE/'SHA256SUMS'),str(root/'code/SHA256SUMS'))
            shutil.copyfile(str(source),str(root/'inputs/source_model.rds'))
            cfg=dict(root=str(root),id=hashlib.sha256(str(root).encode()).hexdigest()[:8],
                     bundle_manifest_sha256=digest(HERE/'SHA256SUMS'),source_model_sha256=digest(source),
                     created_utc=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S'),
                     account='pi-dfreedman',partition='caslake',poll_seconds=60,worker_cap=998,user_slot_budget=1000,
                     datadir='/project2/mstephens/gtex')
            atomic(root/'config.json',cfg)
            (root/'CONFIG_SHA256').write_text(digest(root/'config.json')+'\n')
            (root/'settings.tsv').write_text('key\tvalue\ndatadir\t'+cfg['datadir']+'\n')
        if digest(root/'inputs/source_model.rds')!=cfg['source_model_sha256']:raise RuntimeError('Source-model snapshot changed')
        if len(queue())>=cfg['user_slot_budget']:raise RuntimeError('User job-slot budget occupied; rerun start.sh when a slot is available')
        if (root/'inputs/READY.rds').exists():
            print('Inputs already prepared; use status.sh or resume.sh. No duplicate setup submitted.');return
        submit(root,cfg,'setup','setup',dry_run=True)
    print('Independent scan directory: '+str(root))
    print('Setup caches expression once, then launches the rolling gene scheduler and final table automatically.')


def manifest(root):
    with (root/'inputs/genes.csv').open(newline='') as f:return list(csv.DictReader(f))


def complete(root,index,cfg):
    path=root/'genes'/('gene_%06d'%index)/'completed.json'
    if not path.exists():return False
    value=read(path)
    if value['index']!=index or value['config_sha256']!=(root/'CONFIG_SHA256').read_text().strip():raise RuntimeError('Wrong gene completion receipt')
    directory=path.parent
    for name,expected in value['sha256'].items():
        if digest(directory/name)!=expected:raise RuntimeError('Completed gene table changed: '+str(directory/name))
    return True


def accounting(parents):
    states={}
    for first in range(0,len(parents),100):
        raw=query(['sacct','-X','-n','-P','-j',','.join(parents[first:first+100]),'--format=JobID%40,State%40,ExitCode'])
        for line in raw.splitlines():
            f=[s.strip() for s in line.split('|')]
            if len(f)>=2:states[f[0]]=f[1].split()[0].rstrip('+') if f[1] else ''
    return states


def plan_work(indices,records,rows,done,failures,states,first_terminal,now):
    active={r['job'] for r in rows};history={}
    for job in records:
        if job['kind']!='worker':continue
        for k,index in enumerate(job['indices']):history.setdefault(index,[]).append((job['time'],job['job']+'_'+str(k),job['attempt']))
    ready=[];new_failures={}
    for index in indices:
        if index in done or str(index) in failures:continue
        attempts=sorted(history.get(index,[]))
        if any(a[1] in active for a in attempts):continue
        if not attempts:ready.append((index,1));continue
        _,jid,attempt=attempts[-1];state=states.get(jid,'')
        if state not in TERMINAL:continue  # absent/lagging accounting is not a failed job
        stamp=first_terminal.setdefault(jid,now)
        if now-stamp<120:continue  # allow a completed receipt to become visible
        if attempt>=3:new_failures[str(index)]=dict(index=index,last_job=jid,state=state,attempts=attempt)
        else:ready.append((index,attempt+1))
    return ready,new_failures


def launch(root,cfg,key='control_initial',dependency=None):
    with lock(root/'.launch.lock'):
        submit(root,cfg,key,'controller',dependency=dependency)


def controller(root,key):
    cfg=config(root)
    if (root/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json, then explicitly resume')
    current=os.environ['SLURM_JOB_ID'];done=set();first_terminal={};deadline=time.monotonic()+22*3600
    genes=manifest(root);indices=[int(x['index']) for x in genes]
    with lock(root/'.controller.lock'):
        while time.monotonic()<deadline:
            if (root/'SUMMARY_DONE.json').exists():return
            for path in sorted((root/'jobs').glob('*.intent.json')):resolve(root,path.name[:-12],cfg)
            records=jobs(root)
            if any(j['kind']=='aggregate' for j in records):return
            rows=queue()
            names={j['name'] for j in records}
            if any(r['name'].startswith('init_'+cfg['id']+'_') and r['name'] not in names for r in rows):raise RuntimeError('Unregistered scan job in queue')
            successor='control_after_'+current
            if not (root/'jobs'/(successor+'.json')).exists():
                if len(rows)>=cfg['user_slot_budget']:
                    print('Waiting for a controller-successor slot.',flush=True);time.sleep(60);continue
                submit(root,cfg,successor,'controller',dependency='afterany:'+current)
                rows=queue()
            for index in indices:
                if index not in done and complete(root,index,cfg):done.add(index)
            failures=read(root/'failures.json') if (root/'failures.json').exists() else {}
            records=jobs(root)
            parents=sorted({j['job'] for j in records if j['kind']=='worker' and any(i not in done and str(i) not in failures for i in j['indices'])})
            states=accounting(parents) if parents else {}
            pending,new_failures=plan_work(indices,records,rows,done,failures,states,first_terminal,time.time())
            if new_failures:failures.update(new_failures);atomic(root/'failures.json',failures)
            worker_names={j['name'] for j in records if j['kind']=='worker'}
            active_workers=[r for r in rows if r['name'] in worker_names]
            atomic(root/'heartbeat.json',dict(job=current,time=time.time(),completed=len(done),failed=len(failures),total=len(indices),
                  running=sum(r['state']=='RUNNING' for r in active_workers),pending=sum(r['state']=='PENDING' for r in active_workers)))
            print('Genes: %d/%d complete, %d failed; %d active worker tasks.'%(len(done),len(indices),len(failures),len(active_workers)),flush=True)
            if len(done)+len(failures)==len(indices) and not active_workers:
                output=root/'gene_outcomes.csv';tmp=output.with_suffix('.csv.tmp')
                with tmp.open('w',newline='') as f:
                    writer=csv.DictWriter(f,fieldnames=['index','gene','outcome','reason']);writer.writeheader()
                    for row in genes:
                        failure=failures.get(row['index'])
                        writer.writerow(dict(index=row['index'],gene=row['gene'],outcome='failed' if failure else 'completed',reason=failure['state'] if failure else ''))
                os.replace(str(tmp),str(output))
                submit(root,cfg,'aggregate','aggregate');return
            capacity=min(cfg['worker_cap']-len(active_workers),cfg['user_slot_budget']-len(rows))
            for attempt in (1,2,3):
                available=[i for i,a in pending if a==attempt]
                while available and capacity>0:
                    selected=available[:min(capacity,100)];available=available[len(selected):]
                    serial=1+len([j for j in jobs(root) if j['kind']=='worker'])
                    submit(root,cfg,'genes_%05d'%serial,'worker',selected,attempt)
                    capacity-=len(selected)
            time.sleep(cfg['poll_seconds'])


def worker(root,payload):
    cfg=config(root);k=int(os.environ['SLURM_ARRAY_TASK_ID']);indices=payload['indices']
    if not 0<=k<len(indices):raise RuntimeError('Invalid gene-array task index')
    index=indices[k];directory=root/'genes'/('gene_%06d'%index);directory.mkdir(parents=True,exist_ok=True)
    with lock(directory/'.worker.lock'):
        if complete(root,index,cfg):return
        receipt=directory/'DONE.tsv'
        if not receipt.exists():subprocess.check_call(['Rscript','--vanilla',str(root/'code/engine.R'),'worker',str(root),str(index)])
        with receipt.open(newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
        if len(rows)!=1 or int(rows[0]['index'])!=index or rows[0]['config_sha256']!=(root/'CONFIG_SHA256').read_text().strip():raise RuntimeError('Invalid R gene receipt')
        for field,name in (('leads_md5','leads.rds'),('audit_md5','tissue_audit.csv')):
            if digest(directory/name,'md5')!=rows[0][field]:raise RuntimeError('Gene table checksum differs')
        atomic(directory/'completed.json',dict(index=index,config_sha256=rows[0]['config_sha256'],
               sha256={n:digest(directory/n) for n in ('leads.rds','tissue_audit.csv','DONE.tsv')},
               job=os.environ.get('SLURM_JOB_ID'),time=time.time()))


def run_job(root,key,kind):
    cfg=config(root)
    if os.environ.get('SLURM_JOB_ACCOUNT')!='pi-dfreedman' or os.environ.get('SLURM_JOB_PARTITION')!='caslake':raise RuntimeError('Wrong job account/partition')
    job=os.environ.get('SLURM_ARRAY_JOB_ID') or os.environ['SLURM_JOB_ID']
    seen=root/'jobs'/(key+'.seen.json')
    if seen.exists() and read(seen)['job']!=job:raise RuntimeError('Duplicate job identity')
    atomic(seen,dict(job=job))
    path=root/'jobs'/(key+'.json')
    payload=read(path if path.exists() else root/'jobs'/(key+'.intent.json'))
    if payload['kind']!=kind:raise RuntimeError('Wrong job kind')
    if kind=='setup':
        subprocess.check_call(['Rscript','--vanilla',str(root/'code/engine.R'),'setup',str(root)])
        launch(root,cfg,dependency='afterok:'+job)
    elif kind=='worker':worker(root,payload)
    elif kind=='controller':controller(root,key)
    elif kind=='aggregate':
        subprocess.check_call(['Rscript','--vanilla',str(root/'code/aggregate.R'),str(root)])
        failure=read(root/'failures.json') if (root/'failures.json').exists() else {}
        atomic(root/'SUMMARY_DONE.json',dict(time=time.time(),failed_genes=len(failure),status='COMPLETE_WITH_FAILURES' if failure else 'COMPLETE',
               summary=str(root/'summary/lead_snps_all.csv.gz')))


def status(root):
    cfg=config(root)
    print('Independent scan: '+str(root))
    print('Account pi-dfreedman; caslake; workers 8G, retries 24G then 48G; poll 60 s.')
    for name in ('heartbeat.json','ERROR.json','SUMMARY_DONE.json'):
        if (root/name).exists():print(name+': '+(root/name).read_text().strip())
    rows=[r for r in queue() if r['name'].startswith('init_'+cfg['id']+'_')]
    for state in sorted({r['state'] for r in rows}):print(state+': '+str(sum(r['state']==state for r in rows)))
    if not (root/'inputs/READY.rds').exists():print('Setup is not yet complete; inspect logs/setup_*.out and .err.')
    if any((root/'jobs').glob('*.intent.json')):print('Unresolved submission intent present; resume.sh will attempt read-only Slurm reconciliation before any new submission.')


def resume(root):
    cfg=config(root)
    with lock(root/'.launch.lock'):
        for path in sorted((root/'jobs').glob('*.intent.json')):resolve(root,path.name[:-12],cfg)
        rows=queue();records=jobs(root);names={j['name'] for j in records if j['kind'] in ('setup','controller','aggregate')}
        if (root/'SUMMARY_DONE.json').exists():print('Summary is already complete.');return
        active=any(r['name'] in names for r in rows)
        if not active:
            ids=[j['job'] for j in records if j['kind'] in ('setup','controller','aggregate')]
            states=accounting(ids) if ids else {}
            if any(states.get(jid) not in TERMINAL for jid in ids):
                print('Waiting for accounting to confirm prior orchestrators finished; no duplicate submitted.');return
        if (root/'ERROR.json').exists():
            os.replace(str(root/'ERROR.json'),str(root/'errors'/('error_%d.json'%time.time())))
        if active:print('An orchestrator is queued/running; reusing it, no duplicate submitted.');return
        if not (root/'inputs/READY.rds').exists():
            key='setup_retry_%03d'%len([j for j in records if j['kind']=='setup'])
            submit(root,cfg,key,'setup',dry_run=True)
        elif any(j['kind']=='aggregate' for j in records):
            key='aggregate_retry_%03d'%len([j for j in records if j['kind']=='aggregate'])
            submit(root,cfg,key,'aggregate',dry_run=True)
        else:
            key='control_resume_%03d'%len([j for j in records if j['kind']=='controller'])
            submit(root,cfg,key,'controller',dry_run=True)


def main():
    if not socket.gethostname().split('.')[0].startswith('midway3-'):raise RuntimeError('Run on Midway3; no jobs changed')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['start','status','resume','job'])
    parser.add_argument('--root',type=Path,default=DEFAULT_ROOT)
    parser.add_argument('--key');parser.add_argument('--kind')
    a=parser.parse_args();root=a.root.resolve()
    if a.action=='job':
        try:run_job(root,a.key,a.kind)
        except Exception as exc:
            if a.kind!='worker':atomic(root/'ERROR.json',dict(job=os.environ.get('SLURM_JOB_ID'),kind=a.kind,error=str(exc),time=time.time()))
            raise
    else:{'start':start,'status':status,'resume':resume}[a.action](root)


if __name__=='__main__':
    try:main()
    except Exception as exc:print('STOP: '+str(exc),file=sys.stderr);sys.exit(1)
