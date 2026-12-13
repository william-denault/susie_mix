"""Bounded Slurm dispatch: one job = one gene/method, across all tissues.
The controller journals each submission before contacting Slurm. Workers write
atomic receipts; only the controller writes the SQLite task ledger.
"""
import argparse
import csv
import datetime
import fcntl
import getpass
import json
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import time
import uuid

TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','BOOT_FAIL','PREEMPTED','DEADLINE','REVOKED'}


def command(args):
    p=subprocess.run([str(a) for a in args],universal_newlines=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if p.returncode:raise RuntimeError('Command failed: '+str(args[0])+'\n'+p.stderr+'\n'+p.stdout)
    return p.stdout.strip()


def atomic_json(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    tmp.write_text(json.dumps(value,indent=2,sort_keys=True)+'\n');os.replace(str(tmp),str(path))


def read_row(path):
    try:
        with Path(path).open(newline='') as f:rows=list(csv.DictReader(f))
        return rows[0] if len(rows)==1 else None
    except (OSError,ValueError,csv.Error):return None


def options():
    cfg=dict(max_jobs=int(os.environ.get('NS_MAX_JOBS',os.environ.get('NS_WORKERS','300'))),
      user_job_limit=int(os.environ.get('NS_USER_JOB_LIMIT','1000')),
      memory=int(os.environ.get('NS_MEMORY_MIB','24576')),poll_seconds=60,
      max_attempts=int(os.environ.get('NS_MAX_ATTEMPTS','3')),
      account=os.environ.get('SLURM_ACCOUNT','pi-dfreedman'),analysis_parallel=2,
      controller_seconds=21*3600,visibility_grace=600)
    if not 1<=cfg['max_jobs']<=300 or cfg['memory'] not in (24576,49152):raise ValueError('NS_MAX_JOBS: 1..300; NS_MEMORY_MIB: 24576 or 49152')
    if not 3<=cfg['user_job_limit']<=1000 or not 1<=cfg['max_attempts']<=10:raise ValueError('Invalid user-job limit or retry limit')
    raw=os.environ.get('NS_ANALYSIS_TASKS','1-8%2').split('%')[0];tasks=set()
    for part in raw.split(','):
        if not re.fullmatch(r'[1-8](?:-[1-8])?',part):raise ValueError('Invalid NS_ANALYSIS_TASKS')
        lo=int(part[0]);hi=int(part[-1])
        if hi<lo:raise ValueError('Reversed analysis task range')
        tasks.update(range(lo,hi+1))
    cfg['analysis_tasks']=sorted(tasks)
    return cfg


class Scheduler:
    def __init__(self,project,runner=command,clock=time.time):
        self.project=Path(project).resolve();self.out=self.project/'slider_fit_npmle_unimod/current'
        self.area=self.out/'scheduler';self.area.mkdir(parents=True,exist_ok=True)
        self.runner=runner;self.clock=clock
        self.db=sqlite3.connect(str(self.area/'state.sqlite'),timeout=30);self.db.row_factory=sqlite3.Row
        self.db.execute('PRAGMA journal_mode=DELETE');self.db.execute('PRAGMA synchronous=FULL')
        self.db.executescript('''
          CREATE TABLE IF NOT EXISTS meta(name TEXT PRIMARY KEY,value TEXT NOT NULL);
          CREATE TABLE IF NOT EXISTS tasks(
            key TEXT PRIMARY KEY,kind TEXT NOT NULL,index_num INTEGER,method TEXT,
            status TEXT NOT NULL DEFAULT 'pending',attempts INTEGER NOT NULL DEFAULT 0,
            job_token TEXT,error TEXT);
          CREATE TABLE IF NOT EXISTS jobs(
            token TEXT PRIMARY KEY,task_key TEXT,kind TEXT NOT NULL,name TEXT UNIQUE,
            job_id TEXT,state TEXT NOT NULL,submitted REAL NOT NULL,missing_since REAL,error TEXT);
        ''');self.db.commit()
        self.cfg=self.get('options') or options();self.run_id=self.get('run_id')

    def get(self,name,default=None):
        r=self.db.execute('SELECT value FROM meta WHERE name=?',(name,)).fetchone()
        return default if r is None else json.loads(r['value'])

    def put(self,name,value):
        with self.db:self.db.execute('INSERT OR REPLACE INTO meta VALUES (?,?)',(name,json.dumps(value)))

    def rows(self,sql,args=()):return [dict(r) for r in self.db.execute(sql,args)]

    def queue(self):
        text=self.runner(['squeue','--array','-h','--user='+getpass.getuser(),'-o','%i|%j|%T|%r']);rows=[]
        for line in text.splitlines():
            if not line.strip():continue
            v=line.strip().split('|',3)
            if len(v)!=4 or not re.match(r'^\d+',v[0]):raise RuntimeError('Unrecognized squeue response: '+line)
            rows.append(dict(id=v[0],base=re.match(r'^\d+',v[0]).group(),name=v[1],state=v[2],reason=v[3]))
        return rows

    def initialize(self,action):
        self.put('phase','prepare')
        print('Preparing fixed priors and validating completed-fit receipts for resume.',flush=True)
        code=self.project/'slider_fit_npmle_unimod/runtime/scan/run.R'
        self.runner(['Rscript','--vanilla',str(code),str(self.project),'prepare'])
        self.runner(['Rscript','--vanilla',str(code),str(self.project),'inventory'])
        cfg=read_row(self.area/'config.csv')
        if not cfg or not cfg.get('run_id'):raise RuntimeError('Missing validated scheduler inventory')
        if self.run_id and self.run_id!=cfg['run_id']:raise RuntimeError('Scheduler belongs to another fitted run')
        self.run_id=cfg['run_id'];self.put('run_id',self.run_id)
        with (self.area/'tasks.csv').open(newline='') as f:rows=list(csv.DictReader(f))
        n=int(cfg['n_genes']);expected={(i,m) for i in range(1,n+1) for m in ('npmle','unimodal')}
        found={(int(r['index']),r['method']) for r in rows}
        if len(rows)!=2*n or found!=expected or int(cfg['n_tasks'])!=2*n:raise RuntimeError('Inventory does not cover every gene/method exactly once')
        with self.db:
            for r in rows:
                key=r['key'];complete=r['complete']=='TRUE'
                if key!='%s:%06d'%(r['method'],int(r['index'])):raise RuntimeError('Invalid inventory identity')
                self.db.execute('INSERT OR IGNORE INTO tasks(key,kind,index_num,method) VALUES (?,?,?,?)',(key,'gene',int(r['index']),r['method']))
                old=self.db.execute('SELECT * FROM tasks WHERE key=?',(key,)).fetchone()
                if complete:self.db.execute("UPDATE tasks SET status='complete',error=NULL WHERE key=?",(key,))
                elif old['status']=='complete':self.db.execute("UPDATE tasks SET status='pending',attempts=0,job_token=NULL WHERE key=?",(key,))
            self.db.execute("INSERT OR IGNORE INTO tasks(key,kind,index_num) VALUES ('check','check',0)")
            for task in self.cfg['analysis_tasks']:
                self.db.execute('INSERT OR IGNORE INTO tasks(key,kind,index_num) VALUES (?,?,?)',('analysis:%d'%task,'analysis',task))
            if action in ('resume','analysis'):
                clause="kind='analysis'" if action=='analysis' else "1=1"
                self.db.execute("UPDATE tasks SET status='pending',attempts=0,job_token=NULL,error=NULL WHERE status='failed' AND "+clause)
            if any(r['complete']!='TRUE' for r in rows):
                self.db.execute("UPDATE tasks SET status='pending',attempts=0,job_token=NULL WHERE kind IN ('check','analysis') AND status='complete'")
        if action=='analysis' and any(r['complete']!='TRUE' for r in rows):raise RuntimeError('Fits are incomplete; use resume instead of analysis')
        self.put('n_genes',n)

    def marker(self,t,job_id=None):
        if t['kind']=='gene':
            root=self.out/t['method'];name='gene_%06d'%t['index_num'];r=read_row(root/'receipts'/(name+'.csv'))
            if not r or r.get('run_id')!=self.run_id or r.get('complete')!='TRUE' or r.get('method')!=t['method']:return False
            try:
                if int(r['index'])!=t['index_num']:return False
                for path,prefix in ((root/'iteration_001/results'/(name+'.rds'),'result'),(root/'receipts'/(name+'.rds'),'receipt')):
                    z=path.stat()
                    if z.st_size!=int(float(r[prefix+'_size'])) or abs(z.st_mtime-float(r[prefix+'_mtime']))>1e-4:return False
            except (OSError,ValueError,KeyError):return False
            return True
        name='check_complete.csv' if t['kind']=='check' else 'analysis_%d_complete.csv'%t['index_num']
        r=read_row(self.area/name)
        # A previous successful attempt must not hide a later failed check/summary.
        return bool(r and job_id and r.get('job_id')==str(job_id) and r.get('run_id')==self.run_id and r.get('complete')=='TRUE' and (t['kind']=='check' or r.get('task')==str(t['index_num'])))

    def accounting(self,ids):
        if not ids:return {}
        # Keep duplicate allocation records and include the submission date.
        # Historical REQUEUED records must not silently imply termination.
        placeholders=','.join('?' for _ in ids)
        rows=self.rows('SELECT submitted FROM jobs WHERE job_id IN ('+placeholders+')',tuple(ids))
        since=min([r['submitted'] for r in rows] or [self.clock()])-86400
        day=datetime.datetime.fromtimestamp(since).strftime('%Y-%m-%dT%H:%M:%S')
        args=['sacct','-n','-P','-X','--duplicates','--starttime='+day,
          '--user='+getpass.getuser(),'-j',','.join(ids),'--format=JobIDRaw,State%40,ExitCode']
        text=self.runner(args);found={}
        self.last_accounting_evidence=dict(observed=self.clock(),command=args,raw=text)
        for line in text.splitlines():
            v=line.split('|')
            if len(v)>=3 and v[0] in ids and v[1].strip():
                found.setdefault(v[0],[]).append(v[1].split()[0].rstrip('+'))
        return {job:next((state for state in states if state not in TERMINAL and state!='REQUEUED'),
                         'REQUEUED' if 'REQUEUED' in states else states[-1])
                for job,states in found.items()}

    def recover_id(self,j,q):
        ids={r['base'] for r in q if r['name']==j['name']}
        if not ids:
            day=datetime.datetime.fromtimestamp(j['submitted']-86400).strftime('%Y-%m-%d')
            text=self.runner(['sacct','-n','-P','-X','--duplicates','--user='+getpass.getuser(),
              '--starttime='+day,'--name='+j['name'],'--format=JobIDRaw,JobName%128,State%40'])
            for line in text.splitlines():
                v=line.split('|')
                if len(v)>=3 and v[0].isdigit() and v[1]==j['name']:ids.add(v[0])
        if len(ids)>1:raise RuntimeError('Multiple jobs have submission token '+j['name']+'; manual reconciliation required')
        if len(ids)==1:
            job=next(iter(ids))
            with self.db:self.db.execute("UPDATE jobs SET job_id=?,state='active',error=NULL WHERE token=?",(job,j['token']))
            return job
        return None

    def finish(self,j,t,ok,reason):
        with self.db:
            self.db.execute('UPDATE jobs SET state=?,error=? WHERE token=?',('complete' if ok else 'failed',None if ok else reason,j['token']))
            status='complete' if ok else ('pending' if t['attempts']<self.cfg['max_attempts'] else 'failed')
            self.db.execute('UPDATE tasks SET status=?,job_token=NULL,error=? WHERE key=?',(status,None if ok else reason,t['key']))

    def reconcile(self,q):
        live={r['base'] for r in q};now=self.clock()
        jobs=self.rows("SELECT * FROM jobs WHERE kind!='controller' AND state IN ('submitting','active','unknown','ambiguous')")
        absent=[j['job_id'] for j in jobs if j['job_id'] and j['job_id'] not in live];states=self.accounting(absent)
        for j in jobs:
            t=dict(self.db.execute('SELECT * FROM tasks WHERE key=?',(j['task_key'],)).fetchone())
            live_match=any(r['name']==j['name'] or (j['job_id'] and r['base']==j['job_id']) for r in q)
            # A validated completion survives loss of the sbatch job ID. Still
            # wait for any matching live job before retiring its journal entry.
            if not live_match and (t['status']=='complete' or self.marker(t,j['job_id'])):
                self.finish(j,t,True,'');continue
            if not j['job_id']:
                job=self.recover_id(j,q)
                if job:j['job_id']=job;j['state']='active'
                else:
                    if now-j['submitted']>self.cfg['visibility_grace']:
                        with self.db:
                            self.db.execute("UPDATE jobs SET state='ambiguous' WHERE token=?",(j['token'],))
                            self.db.execute("UPDATE tasks SET status='ambiguous',error=? WHERE key=?",('No unique Slurm job found for '+j['name']+'; do not resubmit blindly.',t['key']))
                    continue
            if live_match or j['job_id'] in live:
                with self.db:self.db.execute("UPDATE jobs SET state='active',missing_since=NULL WHERE token=?",(j['token'],))
                continue
            if t['status']=='complete' or self.marker(t,j['job_id']):self.finish(j,t,True,'');continue
            state=states.get(j['job_id']);missing=j['missing_since'] if j['missing_since'] is not None else now
            with self.db:self.db.execute("UPDATE jobs SET state='unknown',missing_since=? WHERE token=?",(missing,j['token']))
            if state in TERMINAL:
                if state=='COMPLETED' and now-missing<120:continue
                self.finish(j,t,False,'Slurm '+state+' without a valid completion receipt')
            elif state=='REQUEUED':
                # A historical allocation can remain REQUEUED after its live
                # replacement disappeared. Two queue snapshots bracket the
                # duplicate accounting query; active/unknown duplicate states
                # take precedence in accounting() and never enter this branch.
                if now-max(missing,j['submitted'])<self.cfg['visibility_grace']:continue
                fresh=self.queue()
                if any(r['base']==j['job_id'] or r['name']==j['name'] for r in fresh):
                    with self.db:
                        self.db.execute("UPDATE jobs SET state='active',missing_since=NULL WHERE token=?",(j['token'],))
                        self.db.execute("UPDATE tasks SET status='active' WHERE key=?",(t['key'],))
                    continue
                atomic_json(self.area/('requeued_recovery_'+j['token']+'.json'),
                  dict(job=j,task=t,decision='retry_orphan_requeued',observed=now,
                       first_queue=q,second_queue=fresh,accounting=self.last_accounting_evidence))
                self.finish(j,t,False,'Orphan REQUEUED allocation absent in two fresh queue checks after visibility grace')
            elif now-missing>self.cfg['visibility_grace']:
                with self.db:
                    self.db.execute("UPDATE tasks SET status='ambiguous',error=? WHERE key=?",('Job '+j['job_id']+' absent from squeue and no terminal accounting state; inspect squeue/sacct.',t['key']))
                    self.db.execute("UPDATE jobs SET state='ambiguous' WHERE token=?",(j['token'],))

    def submit_job(self,kind,task=None,dependency=None,action='continue'):
        token=uuid.uuid4().hex;short=token[:10]
        label=(task['method']+'_%06d'%task['index_num']) if kind=='gene' else (kind+('_%d'%task['index_num'] if task else ''))
        name='snuhome_'+label+'_'+short;now=self.clock();key=task['key'] if task else None
        with self.db:
            self.db.execute('INSERT INTO jobs(token,task_key,kind,name,state,submitted) VALUES (?,?,?,?,?,?)',(token,key,kind,name,'submitting',now))
            if task:self.db.execute("UPDATE tasks SET status='active',attempts=attempts+1,job_token=?,error=NULL WHERE key=?",(token,key))
        # Preparation validates a complete saved gene at a time before dispatch.
        mem=self.cfg['memory'] if kind in ('gene','controller') else (40960 if kind=='analysis' else 8192)
        logs=self.out/'logs';logs.mkdir(exist_ok=True)
        args=['sbatch','--parsable','--job-name='+name,'--account='+self.cfg['account'],
          '--partition=caslake','--qos=caslake','--nodes=1','--ntasks=1','--cpus-per-task=1',
          '--mem=%dM'%mem,'--time=23:00:00','--chdir='+str(self.project),
          '--output='+str(logs/(name+'_%j.out')),'--error='+str(logs/(name+'_%j.err'))]
        if dependency:args.append('--dependency=afterany:'+str(dependency))
        args += [str(self.project/'slider_fit_npmle_unimod/runtime/job.sh'),str(self.project),kind]
        if kind=='gene':args += [task['method'],str(task['index_num'])]
        if kind=='analysis':args.append(str(task['index_num']))
        if kind=='controller':args.append(action)
        try:
            result=self.runner(args);ids=re.findall(r'(?m)^(\d+)(?:;[^\s]+)?\s*$',result)
            if len(ids)!=1:raise RuntimeError('Ambiguous sbatch response: '+result)
            with self.db:self.db.execute("UPDATE jobs SET job_id=?,state='active' WHERE token=?",(ids[0],token))
            return ids[0]
        except Exception as e:
            with self.db:self.db.execute('UPDATE jobs SET error=? WHERE token=?',(str(e),token))
            print('Submission journaled for reconciliation:',name,str(e),flush=True);return None

    def status(self):
        counts=self.rows('SELECT kind,status,count(*) AS n FROM tasks GROUP BY kind,status')
        info=dict(updated=datetime.datetime.now(datetime.timezone.utc).isoformat(),run_id=self.run_id,
          poll_seconds=self.cfg['poll_seconds'],max_fit_jobs=self.cfg['max_jobs'],counts=counts,
          phase=self.get('phase','not_started'),paused=(self.area/'PAUSE').exists())
        atomic_json(self.area/'progress.json',info)
        atomic_json(self.area/'failures.json',self.rows("""SELECT t.key,t.status,t.attempts,t.error,
          j.job_id,j.name AS job_name,j.token AS job_token,j.state AS job_state,
          j.submitted,j.missing_since,j.error AS submission_error FROM tasks t
          LEFT JOIN jobs j ON j.token=COALESCE(t.job_token,
            (SELECT token FROM jobs WHERE task_key=t.key ORDER BY submitted DESC LIMIT 1))
          WHERE t.status IN ('failed','ambiguous')"""))
        print(json.dumps(info,sort_keys=True),flush=True);return info

    def tick(self):
        q=self.queue();self.reconcile(q)
        jobs=self.rows("SELECT * FROM jobs WHERE kind!='controller' AND state IN ('active','submitting','unknown','ambiguous')")
        if (self.area/'PAUSE').exists():self.put('phase','paused');self.status();return 'paused'
        pending=self.rows("SELECT * FROM tasks WHERE kind='gene' AND status!='complete'")
        if pending or any(j['kind']=='gene' for j in jobs):kind='gene';cap=self.cfg['max_jobs']
        else:
            gate=dict(self.db.execute("SELECT * FROM tasks WHERE key='check'").fetchone())
            kind='check' if gate['status']!='complete' or any(j['kind']=='check' for j in jobs) else 'analysis'
            cap=1 if kind=='check' else self.cfg['analysis_parallel']
        # Unresolved submissions reserve capacity too: they may have been accepted.
        active=sum(j['kind']==kind for j in jobs)
        visible={r['base'] for r in q}
        invisible=sum(not j['job_id'] or j['job_id'] not in visible for j in jobs)
        slots=max(0,min(cap-active,self.cfg['user_job_limit']-len(q)-invisible-1))
        waiting=self.rows("SELECT * FROM tasks WHERE kind=? AND status='pending' ORDER BY index_num,method",(kind,))
        if kind=='analysis':waiting=[t for t in waiting if t['index_num'] in self.cfg['analysis_tasks']]
        submitted=0
        for t in waiting[:slots]:
            job=self.submit_job(kind,t);submitted+=1
            if job is None:break
        self.put('phase',kind);self.status()
        sql="SELECT * FROM tasks WHERE kind!='analysis' OR index_num IN (%s)"%','.join('?' for _ in self.cfg['analysis_tasks'])
        required=self.rows(sql,tuple(self.cfg['analysis_tasks']))
        if all(t['status']=='complete' for t in required) and not jobs and not submitted:
            self.put('phase','complete');self.status();return 'complete'
        if (not waiting or active>=cap) and not submitted and not any(j['state']!='ambiguous' for j in jobs):
            if any(t['status'] in ('failed','ambiguous') for t in required):
                self.put('phase','needs_attention');self.status();return 'needs_attention'
        return 'running'

    def control(self,action,initialized=False,started_at=None):
        start=self.clock() if started_at is None else started_at
        if not initialized:self.initialize(action)
        failures=0
        while True:
            begin=self.clock()
            try:result=self.tick();failures=0
            except (RuntimeError,subprocess.SubprocessError,OSError) as e:
                failures+=1;print('Polling failed; preserving job state:',str(e),flush=True)
                if failures>=5:raise
                result='running'
            if result in ('complete','paused','needs_attention'):return 0 if result in ('complete','paused') else 1
            if self.clock()-start>=self.cfg['controller_seconds']:
                parent=os.environ.get('SLURM_JOB_ID')
                if not parent:raise RuntimeError('Automatic handoff requires SLURM_JOB_ID')
                job=self.submit_job('controller',dependency=parent)
                if not job:raise RuntimeError('Controller handoff ambiguous; use status/resume after reconciliation')
                print('Handing off controller to',job,'; gene jobs continue independently.',flush=True);return 0
            time.sleep(max(1,self.cfg['poll_seconds']-(self.clock()-begin)))


def launch(project,action,runner=command):
    s=Scheduler(project,runner);q=s.queue()
    if action=='status':
        names={j['name'] for j in s.rows('SELECT name FROM jobs')}
        live=[]
        for r in q:
            if r['name'] in names:live.append(r)
        path=s.area/'progress.json'
        snapshot=json.loads(path.read_text()) if path.exists() else None
        # Keep the controller timestamp intact: querying status is not a heartbeat.
        info=dict(observed=datetime.datetime.now(datetime.timezone.utc).isoformat(),
          controller_snapshot=snapshot,live_jobs=live,
          reuse_progress=read_row(s.out/'reuse_progress.csv'),
          completion_receipts={m:len(list((s.out/m/'receipts').glob('gene_*.rds'))) for m in ('npmle','unimodal')},
          note='Snapshot counts are from the last controller poll. Receipt counts do not revalidate contents.')
        print(json.dumps(info,indent=2,sort_keys=True));return info
    if action=='pause':
        (s.area/'PAUSE').write_text('Pause requested; submitted gene jobs may finish.\n')
        print('Controller stops refilling at its next one-minute poll; resume with the same launcher.');return
    live={r['base'] for r in q}
    for j in s.rows("SELECT * FROM jobs WHERE kind='controller' AND state IN ('active','submitting')"):
        if not j['job_id']:j['job_id']=s.recover_id(j,q)
        if j['job_id'] in live:print('Controller already submitted/running:',j['job_id']);return
        if not j['job_id']:raise RuntimeError('Unresolved controller submission '+j['name']+'; inspect squeue/sacct before retry')
        if s.accounting([j['job_id']]).get(j['job_id']) not in TERMINAL:raise RuntimeError('Previous controller is not yet terminal in Slurm accounting; retry later')
        with s.db:s.db.execute("UPDATE jobs SET state='complete' WHERE token=?",(j['token'],))
    s.cfg=options();s.put('options',s.cfg)
    if (s.area/'PAUSE').exists():(s.area/'PAUSE').unlink()
    job=s.submit_job('controller',action=action)
    if not job:raise RuntimeError('Controller submission needs reconciliation; see scheduler/state.sqlite and squeue')
    print('Controller:',job,'| one job per gene/method | poll: 60 seconds | fit-job limit:',s.cfg['max_jobs'])
    print('Outputs:',s.out);return job


def main(argv=None):
    p=argparse.ArgumentParser();p.add_argument('action',choices=['start','resume','analysis','status','pause','control'])
    p.add_argument('--project',required=True);p.add_argument('--resume-action',default='continue',choices=['start','resume','analysis','continue'])
    a=p.parse_args(argv);output=Path(a.project)/'slider_fit_npmle_unimod/current'
    if not (output/'MIGRATION_COMPLETE.rds').is_file():
        raise RuntimeError('Run bash slider_fit_npmle_unimod/run.sh start first to consolidate the saved scan.')
    area=output/'scheduler';area.mkdir(parents=True,exist_ok=True)
    name='.controller.lock' if a.action=='control' else '.launch.lock'
    with (area/name).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if a.action!='status':
            with sqlite3.connect(str(area/'state.sqlite')) as guard:
                row=guard.execute("SELECT value FROM meta WHERE name='migration_reconciled'").fetchone()
            if not row or json.loads(row[0]) is not True:
                raise RuntimeError('Consolidation reconciliation is incomplete; rerun bash slider_fit_npmle_unimod/run.sh resume.')
        if a.action=='control':return Scheduler(a.project).control(a.resume_action)
        launch(a.project,a.action)
    return 0


if __name__=='__main__':raise SystemExit(main())
