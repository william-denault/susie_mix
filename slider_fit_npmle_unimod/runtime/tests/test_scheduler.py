"""Deterministic Slurm mocks. No real scheduler calls or wall-clock sleeps."""
import contextlib
import csv
import importlib.util
import io
import json
import os
from pathlib import Path
import sqlite3
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

if os.name=='nt':sys.modules['fcntl']=types.SimpleNamespace()
path=Path(__file__).resolve().parents[1]/'scan/scheduler.py'
spec=importlib.util.spec_from_file_location('ns_scheduler',path)
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)


def csv_write(path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


class MockSlurm:
    def __init__(self,root):
        self.root=root;self.calls=[];self.jobs={};self.next_id=1000
        self.time=1796382000.;self.lose_response=False;self.reject_submission=False
    def __call__(self,args):
        args=list(map(str,args));self.calls.append(args)
        if args[0]=='Rscript':return ''
        if args[0]=='squeue':
            return '\n'.join('%s|%s|%s|%s'%(i,j['name'],j['state'],j.get('reason','None')) for i,j in self.jobs.items() if j.get('visible',False))
        if args[0]=='sacct':
            name=next((a.split('=',1)[1] for a in args if a.startswith('--name=')),None)
            if name is not None:
                return '\n'.join('%s|%s|%s'%(i,j['name'],j['state']) for i,j in self.jobs.items() if j['name']==name and j.get('accounted',True))
            ids=args[args.index('-j')+1].split(',')
            return '\n'.join('%s|%s|0:0'%(i,j['state']) for i,j in self.jobs.items() if i in ids and j.get('accounted',True))
        if args[0]=='scancel':
            for i in args[1:]:self.jobs[i].update(state='CANCELLED',visible=False)
            return ''
        assert args[0]=='sbatch'
        name=next(a.split('=',1)[1] for a in args if a.startswith('--job-name='))
        # A durable intent MUST already exist before the remote side effect.
        with sqlite3.connect(str(self.root/'slider_fit_npmle_unimod/current/scheduler/state.sqlite')) as db:
            assert db.execute('SELECT state FROM jobs WHERE name=?',(name,)).fetchone()==('submitting',)
        if self.reject_submission:self.reject_submission=False;raise RuntimeError('transport failed before receipt')
        self.next_id+=1;i=str(self.next_id)
        self.jobs[i]=dict(name=name,state='PENDING',visible=True,args=args)
        if self.lose_response:self.lose_response=False;return 'lost job ID'
        return 'sbatch: Verification: ***PASSED***\n'+i+';cluster'
    def finish(self,i,state='COMPLETED'):
        self.jobs[i].update(state=state,visible=False)
    def submissions(self):return [a for a in self.calls if a[0]=='sbatch']


class SchedulerTest(unittest.TestCase):
    def setUp(self):
        self.env=patch.dict(os.environ,dict(NS_MAX_JOBS='2',NS_MAX_ATTEMPTS='3',NS_MEMORY_MIB='24576',NS_USER_JOB_LIMIT='300',NS_ANALYSIS_TASKS='1-8%2',SLURM_ACCOUNT='pi-dfreedman'));self.env.start()
        self.tmp=tempfile.TemporaryDirectory(prefix='scheduler_',dir=Path.cwd()/'tmp')
        self.root=Path(self.tmp.name);self.slurm=MockSlurm(self.root)
        self.s=mod.Scheduler(self.root,self.slurm,lambda:self.slurm.time)
        self.s.cfg=mod.options();self.s.put('options',self.s.cfg)
        self.output=contextlib.redirect_stdout(io.StringIO());self.output.__enter__()
    def tearDown(self):
        self.output.__exit__(None,None,None);self.s.db.close();self.env.stop()
        # SQLite handles opened by launch() are reclaimed before directory removal.
        import gc;gc.collect();self.tmp.cleanup()
    def inventory(self,n=3,completed=()):
        csv_write(self.s.area/'config.csv',[dict(run_id='fixture',n_genes=n,n_tasks=2*n)])
        csv_write(self.s.area/'tasks.csv',[dict(key='%s:%06d'%(m,i),index=i,method=m,gene='G%d'%i,complete='TRUE' if (m,i) in completed else 'FALSE') for i in range(1,n+1) for m in ('npmle','unimodal')])
        self.s.initialize('start')
    def task(self,key):return self.s.rows('SELECT * FROM tasks WHERE key=?',(key,))[0]
    def active(self,kind=None):
        return self.s.rows("SELECT * FROM jobs WHERE state='active'"+(" AND kind=?" if kind else ''),(kind,) if kind else ())
    def receipt(self,j):
        t=self.task(j['task_key'])
        if t['kind']=='gene':
            root=self.s.out/t['method'];name='gene_%06d'%t['index_num']
            result=root/'iteration_001/results'/(name+'.rds');receipt=root/'receipts'/(name+'.rds')
            for p in (result,receipt):p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b'R validates this in the native test')
            csv_write(root/'receipts'/(name+'.csv'),[dict(run_id='fixture',method=t['method'],index=t['index_num'],complete='TRUE',result_size=result.stat().st_size,result_mtime=result.stat().st_mtime,receipt_size=receipt.stat().st_size,receipt_mtime=receipt.stat().st_mtime)])
        else:
            name='check_complete.csv' if t['kind']=='check' else 'analysis_%d_complete.csv'%t['index_num']
            csv_write(self.s.area/name,[dict(run_id='fixture',job_id=j['job_id'],complete='TRUE',task=t['index_num'])])
        self.slurm.finish(j['job_id'])
    def test_refill_without_batch_barrier_and_automatic_summaries(self):
        self.inventory();self.assertEqual(self.s.tick(),'running')
        first=self.active('gene');self.assertEqual(len(first),2)
        keep=first[1]['job_id'];self.receipt(first[0]);self.slurm.time+=120;self.s.tick()
        self.assertTrue(self.slurm.jobs[keep]['visible']);self.assertEqual(len(self.active('gene')),2)
        self.assertEqual(len(self.slurm.submissions()),3)
        for _ in range(20):
            for j in self.active():self.receipt(j)
            self.slurm.time+=120;state=self.s.tick()
            self.assertLessEqual(len(self.active('gene')),2);self.assertLessEqual(len(self.active('analysis')),2)
            if self.active('analysis'):self.assertEqual(self.task('check')['status'],'complete')
            if state=='complete':break
        self.assertEqual(state,'complete')
        jobs=self.s.rows('SELECT * FROM jobs');self.assertEqual(len(jobs),15)
        genes=[j for j in jobs if j['kind']=='gene'];self.assertEqual(len({j['task_key'] for j in genes}),6)
        for j in genes:
            a=self.slurm.jobs[j['job_id']]['args'];self.assertFalse(any(x.startswith('--array') for x in a))
            self.assertIn('--account=pi-dfreedman',a);self.assertIn('--mem=24576M',a)
            self.assertEqual(a[-3],'gene');self.assertIn(a[-2],('npmle','unimodal'))
        self.assertEqual(self.s.get('phase'),'complete')
    def test_inventory_all_18263_genes_and_completed_resume(self):
        self.inventory(18263,completed=(('npmle',1),('unimodal',1),('npmle',18263)))
        self.assertEqual(len(self.s.rows("SELECT key FROM tasks WHERE kind='gene'")),36526)
        self.assertEqual(self.task('npmle:018263')['status'],'complete')
        self.assertEqual(self.task('unimodal:018263')['status'],'pending')
        self.s.tick();self.assertEqual({j['task_key'] for j in self.active()}, {'npmle:000002','unimodal:000002'})
    def test_marker_identity_metadata_and_attempt(self):
        self.inventory(1);self.s.tick();j=self.active()[0];self.receipt(j);t=self.task(j['task_key'])
        self.assertTrue(self.s.marker(t))
        wrong=dict(t,method='bogus');self.assertFalse(self.s.marker(wrong))
        p=self.s.out/t['method']/'iteration_001/results/gene_000001.rds';p.write_bytes(b'changed')
        self.assertFalse(self.s.marker(t))
        gate=self.task('check');csv_write(self.s.area/'check_complete.csv',[dict(run_id='fixture',job_id='old',complete='TRUE')])
        self.assertFalse(self.s.marker(gate,'new'));self.assertTrue(self.s.marker(gate,'old'))
    def test_restart_adopts_active_jobs_and_skips_validated_completed_pairs(self):
        self.inventory();self.s.tick();first=self.active('gene')
        self.receipt(first[0]);self.inventory(completed=(('npmle',1),))
        self.s.db.close();self.s=mod.Scheduler(self.root,self.slurm,lambda:self.slurm.time)
        self.s.initialize('resume');self.s.tick()
        self.assertEqual(len(self.slurm.submissions()),3)
        self.assertEqual(self.task('npmle:000001')['status'],'complete')
        self.assertEqual(self.task('unimodal:000001')['attempts'],1)
        self.assertTrue(self.slurm.jobs[first[1]['job_id']]['visible'])
    def test_ambiguous_accepted_submission_recovered_without_duplicate(self):
        self.inventory(1);self.slurm.lose_response=True;self.s.tick()
        self.assertEqual(len(self.slurm.submissions()),1)
        self.s.tick();self.assertEqual(len(self.slurm.submissions()),2)
        tasks=[j['task_key'] for j in self.active()];self.assertEqual(len(set(tasks)),2)
        self.assertEqual(self.task('npmle:000001')['attempts'],1)
    def test_unresolved_submission_quarantined_and_reserves_slot(self):
        self.inventory(1,completed=(('unimodal',1),));self.slurm.reject_submission=True;self.s.tick()
        self.slurm.time+=601;self.assertEqual(self.s.tick(),'needs_attention')
        self.assertEqual(len(self.slurm.submissions()),1)
        self.s.initialize('resume');self.s.tick();self.assertEqual(len(self.slurm.submissions()),1)
        self.assertEqual(self.task('npmle:000001')['status'],'ambiguous')
    def test_accounting_lag_no_duplicate_retry_then_retry_limit(self):
        self.inventory(1,completed=(('unimodal',1),));self.s.tick();j=self.active()[0]
        self.slurm.jobs[j['job_id']].update(visible=False,accounted=False)
        self.slurm.time+=120;self.s.tick();self.assertEqual(len(self.slurm.submissions()),1)
        self.slurm.jobs[j['job_id']].update(accounted=True,state='TIMEOUT')
        self.s.tick();self.assertEqual(len(self.slurm.submissions()),2)
        for _ in range(2):
            j=self.active()[0];self.slurm.finish(j['job_id'],'OUT_OF_MEMORY');state=self.s.tick()
        self.assertEqual(len(self.slurm.submissions()),3);self.assertEqual(state,'needs_attention')
        self.assertEqual(self.task('npmle:000001')['attempts'],3)
        self.s.initialize('continue');self.s.tick();self.assertEqual(len(self.slurm.submissions()),3)
        self.s.initialize('resume');self.s.tick();self.assertEqual(len(self.slurm.submissions()),4)
    def test_global_queue_capacity_and_pause(self):
        self.inventory();self.s.cfg['user_job_limit']=5
        for i in ('40','41','42'):self.slurm.jobs[i]=dict(name='unrelated',state='RUNNING',visible=True)
        self.s.tick();self.assertEqual(len(self.active()),1)
        (self.s.area/'PAUSE').write_text('pause');self.assertEqual(self.s.tick(),'paused')
        self.assertEqual(len(self.slurm.submissions()),1)
        (self.s.area/'PAUSE').unlink();self.slurm.jobs['40']['visible']=False
        self.s.tick();self.assertEqual(len(self.active()),2)
    def test_controller_60_second_poll_and_self_handoff(self):
        self.inventory();self.s.cfg['controller_seconds']=60;sleeps=[]
        def sleep(sec):sleeps.append(sec);self.slurm.time+=sec
        with patch.object(mod.time,'sleep',sleep),patch.dict(os.environ,SLURM_JOB_ID='900'):
            self.assertEqual(self.s.control('continue'),0)
        self.assertEqual(sleeps,[60]);handoff=self.active('controller')[0]
        args=self.slurm.jobs[handoff['job_id']]['args'];self.assertIn('--dependency=afterany:900',args)
        self.assertEqual(args[-2:],['controller','continue'])
    def test_launch_does_not_duplicate_live_controller_and_leaves_old_em(self):
        job=mod.launch(self.root,'start',self.slurm)
        self.assertIsNone(mod.launch(self.root,'resume',self.slurm));self.assertEqual(len(self.slurm.submissions()),1)
        self.slurm.finish(job);self.assertNotEqual(mod.launch(self.root,'resume',self.slurm),job)
        self.slurm.jobs['50']=dict(name='old_em',state='RUNNING',visible=True)
        self.slurm.jobs['51']=dict(name='old_worker',state='RUNNING',visible=True)
        self.slurm.jobs['52']=dict(name='old_summary',state='PENDING',reason='Dependency',visible=True)
        old=self.root/'slider_fit_npmle_unimod';old.mkdir(exist_ok=True)
        original=json.dumps([dict(jobs=[dict(id=51),dict(id=52)])])
        (old/'submissions.json').write_text(original)
        mod.launch(self.root,'resume',self.slurm)
        self.assertTrue(all(self.slurm.jobs[i]['visible'] for i in ('50','51','52')))
        self.assertEqual((old/'submissions.json').read_text(),original)
        self.assertFalse(any(a[0]=='scancel' for a in self.slurm.calls))

    def test_controller_budget_includes_import_time(self):
        self.inventory();self.s.cfg['controller_seconds']=60
        initialize=self.s.initialize
        def slow_import(action):
            initialize(action);self.slurm.time+=61
        with patch.object(self.s,'initialize',slow_import),patch.object(mod.time,'sleep') as sleep,patch.dict(os.environ,SLURM_JOB_ID='900'):
            self.assertEqual(self.s.control('continue'),0)
        sleep.assert_not_called()
        handoff=self.active('controller')[0]
        self.assertIn('--dependency=afterany:900',self.slurm.jobs[handoff['job_id']]['args'])

    def test_production_parallelism_refill_and_controller_reserve(self):
        with patch.dict(os.environ,{},clear=True):cfg=mod.options()
        self.assertEqual((cfg['max_jobs'],cfg['poll_seconds'],cfg['user_job_limit']),(300,60,1000))
        self.s.cfg=cfg;self.s.put('options',cfg);self.inventory(200)
        self.slurm.jobs['900']=dict(name='controller',state='RUNNING',visible=True)
        self.s.tick();self.assertEqual(len(self.active('gene')),300)
        for j in self.active('gene')[:20]:self.receipt(j)
        self.slurm.time+=60;self.s.tick()
        self.assertEqual(len(self.active('gene')),300)
        self.assertEqual(len(self.slurm.submissions()),320)
        self.assertEqual({self.task(j['task_key'])['method'] for j in self.active('gene')},{'npmle','unimodal'})
        # If a user supplies a smaller total queue budget, leave a handoff slot.
        self.s.cfg['user_job_limit']=302
        self.slurm.jobs['901']=dict(name='unrelated',state='RUNNING',visible=True)
        self.receipt(self.active('gene')[0]);self.s.tick()
        self.assertEqual(len(self.active('gene')),299)

    def test_status_preserves_controller_heartbeat_and_reports_receipts(self):
        self.inventory();self.s.tick();j=self.active('gene')[0];self.receipt(j)
        original=(self.s.area/'progress.json').read_bytes()
        report=mod.launch(self.root,'status',self.slurm)
        self.assertEqual((self.s.area/'progress.json').read_bytes(),original)
        self.assertEqual(report['completion_receipts']['npmle'],1)
        self.assertEqual(len(report['live_jobs']),1)
        self.assertEqual(report['controller_snapshot']['poll_seconds'],60)
    def test_bad_inventory_rejected(self):
        self.inventory(1);csv_write(self.s.area/'tasks.csv',[dict(key='npmle:000001',index=1,method='npmle',complete='FALSE')])
        with self.assertRaises(RuntimeError):self.s.initialize('resume')

    def test_validated_completion_survives_missing_submission_id(self):
        self.inventory(1,completed=(('unimodal',1),))
        self.slurm.reject_submission=True;self.s.tick()
        self.slurm.time+=601
        self.inventory(1,completed=(('npmle',1),('unimodal',1)))
        self.s.tick()
        self.assertEqual(self.task('npmle:000001')['status'],'complete')
        old=self.s.rows("SELECT * FROM jobs WHERE kind='gene'")
        self.assertEqual(len(old),1);self.assertEqual(old[0]['state'],'complete')
        self.assertIsNone(old[0]['job_id'])

    def test_orphan_requeued_retried_after_two_queue_observations_and_grace(self):
        self.inventory(1,completed=(('unimodal',1),));self.s.tick();job=self.active('gene')[0]
        self.slurm.finish(job['job_id'],'REQUEUED')
        self.s.tick();self.assertEqual(len(self.slurm.submissions()),1)
        self.slurm.time+=601;self.s.tick()
        self.assertEqual(len(self.slurm.submissions()),2)
        proof=json.loads((self.s.area/('requeued_recovery_'+job['token']+'.json')).read_text())
        self.assertEqual(proof['first_queue'],[]);self.assertEqual(proof['second_queue'],[])
        self.assertIn('REQUEUED',proof['accounting']['raw'])
        self.assertIn('--duplicates',proof['accounting']['command'])
        self.assertTrue(any(x.startswith('--starttime=') for x in proof['accounting']['command']))

    def test_active_duplicate_accounting_wins_over_requeued(self):
        self.inventory(1,completed=(('unimodal',1),));self.s.tick();job=self.active('gene')[0]
        self.slurm.finish(job['job_id'],'REQUEUED')
        def runner(args):
            if args[0]=='sacct' and '-j' in args:
                return '%s|REQUEUED|0:0\n%s|RUNNING|0:0'%(job['job_id'],job['job_id'])
            return self.slurm(args)
        self.s.runner=runner;self.s.tick();self.slurm.time+=601;self.s.tick()
        self.assertEqual(len(self.slurm.submissions()),1)
        self.assertEqual(self.task('npmle:000001')['status'],'ambiguous')
        self.assertFalse(list(self.s.area.glob('requeued_recovery_*.json')))

    def test_requeued_reappearing_in_second_queue_is_not_retried(self):
        self.inventory(1,completed=(('unimodal',1),));self.s.tick();job=self.active('gene')[0]
        self.slurm.finish(job['job_id'],'REQUEUED');self.s.tick();self.slurm.time+=601
        seen=[]
        def runner(args):
            if args[0]=='squeue':
                seen.append(True)
                if len(seen)==2:self.slurm.jobs[job['job_id']].update(visible=True,state='RUNNING')
            return self.slurm(args)
        self.s.runner=runner;self.s.tick()
        self.assertEqual(len(seen),2);self.assertEqual(len(self.slurm.submissions()),1)
        self.assertEqual(self.task('npmle:000001')['status'],'active')

    def test_failure_diagnostics_include_submission_identity_and_error(self):
        self.inventory(1,completed=(('unimodal',1),));self.slurm.reject_submission=True;self.s.tick()
        self.slurm.time+=601;self.s.tick()
        failure=json.loads((self.s.area/'failures.json').read_text())[0]
        self.assertEqual(failure['key'],'npmle:000001')
        self.assertTrue(failure['job_token']);self.assertTrue(failure['job_name'])
        self.assertIn('transport failed',failure['submission_error'])

    def test_live_unique_name_with_different_id_prevents_retry(self):
        self.inventory(1,completed=(('unimodal',1),));self.s.tick();job=self.active('gene')[0]
        self.slurm.finish(job['job_id'],'FAILED')
        self.slurm.jobs['5555']=dict(name=job['name'],state='RUNNING',visible=True)
        self.s.tick();self.slurm.time+=1000;self.s.tick()
        self.assertEqual(len(self.slurm.submissions()),1)
        self.assertEqual(self.task('npmle:000001')['status'],'active')
        self.assertEqual(self.active('gene')[0]['job_id'],job['job_id'])


if __name__=='__main__':unittest.main(verbosity=2)
