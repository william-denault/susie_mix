import contextlib
import copy
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

CODE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(CODE))
import runtime as r
import online_core as c

@contextlib.contextmanager
def fake_lock(path):yield

class Tests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='smooth_em_py_',dir='tmp')
        self.root=Path(self.temp.name).resolve()
        for p in ('inputs','jobs','logs','locks','errors'):(self.root/p).mkdir()
        self.cfg=dict(id='test',root=str(self.root),created_utc='2026-11-19T00:00:00',rho=.8,
          passes=4,batch_size=5,expected_genes=10,worker_cap=300,user_slot_budget=1000,poll_seconds=60)
        r.atomic(self.root/'config.json',self.cfg)
        self.tissues=['A','B']
        self.initial=dict(stage=0,S=None,priors=[[.2/17+(.8 if j==8 else 0) for j in range(17)], [1/17]*17],
          config_sha256=r.b.digest(self.root/'config.json'))
        r.atomic(self.root/'STATE.json',self.initial);r.atomic(self.root/'inputs/initial_state.json',self.initial)
        self.plan=c.make_plan(list(range(1,11)),4,5,7)
        r.atomic(self.root/'plan.json',self.plan);r.atomic(self.root/'READY.json',dict(tissues=self.tissues))
    def tearDown(self):self.temp.cleanup()
    def receipt(self,row,index):
        return dict(index=index,counts=[[float(j==8) for j in range(17)],[2/17]*17],tissues=self.tissues,n_fits=2)
    def test_production_plan(self):
        p=c.make_plan(list(range(1,18264)))
        self.assertEqual(len(p),244)
        self.assertEqual(p,c.make_plan(list(range(1,18264))))
        for it in range(4):
            rows=[x for x in p if x['iteration']==it]
            self.assertEqual(len(rows),61)
            self.assertEqual(sum(len(x['indices'])==300 for x in rows),24)
            self.assertEqual(sum(len(x['indices'])==299 for x in rows),37)
            self.assertEqual(sorted(i for x in rows for i in x['indices']),list(range(1,18264)))
        self.assertNotEqual(p[0]['indices'],p[61]['indices'])
    def test_first_and_later_online_count_updates(self):
        counts=[[30 if j==12 else 0 for j in range(17)], [0]*17]
        new=c.update(self.initial,counts,300,.8)
        self.assertEqual(new['priors'][1],self.initial['priors'][1])
        for j in range(17):self.assertAlmostEqual(new['priors'][0][j],.2*self.initial['priors'][0][j]+.8*(j==12))
        next_counts=[[10]*17,[0]*17];again=c.update(new,next_counts,299,.8)
        for j in range(17):self.assertAlmostEqual(again['S'][0][j],.2*new['S'][0][j]+.8*10/299)
        c.valid_matrix(again['priors'],2,True)
        with self.assertRaises(ValueError):c.update(new,counts,0,.8)
        with self.assertRaises(RuntimeError):c.update(new,[[math.nan]*17]*2,300,.8)
    def test_commit_crash_recovery_and_incomplete_rejection(self):
        row=self.plan[0];r.stage_input(self.root,row,self.initial,self.tissues)
        receipts=[self.receipt(row,i) for i in row['indices']]
        for z in receipts:r.atomic(c.receipt_file(self.root,row,z['index']),z)
        with self.assertRaises(RuntimeError):r.commit(self.root,row,self.initial,receipts[:-1],self.tissues,.8)
        real=r.atomic
        def interrupted(path,obj):
            if Path(path)==self.root/'STATE.json':raise OSError('simulated loss after durable COMMIT')
            real(path,obj)
        with patch.object(r,'atomic',interrupted):
            with self.assertRaises(OSError):r.commit(self.root,row,self.initial,receipts,self.tissues,.8)
        self.assertTrue((c.stage_dir(self.root,row)/'COMMIT.json').exists())
        self.assertEqual(r.state(self.root,self.plan)['stage'],0)
        new=r.commit(self.root,row,self.initial,[],self.tissues,.8)
        self.assertEqual(new['stage'],1);self.assertEqual(r.state(self.root,self.plan),new)
        self.assertEqual(new,c.update(self.initial,c.sum_counts(receipts,2),5,.8))
        r.publish(self.root,self.plan,new,self.tissues)
        self.assertEqual(len(r.csvrows(self.root/'prior_history.csv')),4)
        r.publish(self.root,self.plan,new,self.tissues)
        self.assertEqual(len(r.csvrows(self.root/'prior_history.csv')),4)
    def test_prior_input_tampering_rejected(self):
        row=self.plan[0];r.stage_input(self.root,row,self.initial,self.tissues)
        path=c.stage_dir(self.root,row)/'priors.csv';path.write_text('wrong')
        with self.assertRaises(RuntimeError):r.stage_input(self.root,row,self.initial,self.tissues)
    def test_24_48_requests_absolute_launcher_and_user_budget(self):
        row=self.plan[0];commands=[]
        def command(args):commands.append(args);return subprocess.CompletedProcess(args,0,'1234\n','')
        with patch.object(r.b,'queue',return_value=[]),patch.object(r.b,'command',side_effect=command):
            r.submit(self.root,self.cfg,'first','worker',row,row['indices'][:2],1)
            r.submit(self.root,self.cfg,'retry','worker',row,row['indices'][:1],2)
        for cmd,mem in zip(commands,('24G','48G')):
            self.assertIn('--account=pi-dfreedman',cmd);self.assertIn('--partition=caslake',cmd)
            self.assertIn('--mem='+mem,cmd);self.assertIn('--open-mode=append',cmd)
            self.assertEqual(cmd[-3],str(self.root/'code/job.sh'))
            self.assertFalse(any('scancel' in x or 'scontrol' in x for x in cmd))
        held=[dict(job=str(i),state='PENDING',reason='JobHeldUser') for i in range(1000)]
        with patch.object(r.b,'queue',return_value=held),patch.object(r.b,'command') as call:
            self.assertIsNone(r.submit(self.root,self.cfg,'blocked','worker',row,row['indices'][:1],1))
            call.assert_not_called()
    def test_lost_submission_ack_reconciles_without_duplicate(self):
        row=self.plan[0]
        with patch.object(r.b,'queue',return_value=[]),patch.object(r.b,'command',side_effect=subprocess.TimeoutExpired('sbatch',120)):
            with self.assertRaises(subprocess.TimeoutExpired):r.submit(self.root,self.cfg,'lost','worker',row,row['indices'][:2])
        self.assertTrue((self.root/'jobs/lost.intent.json').exists())
        q=[dict(job='700_0',name=r.b.job_name(self.cfg,'lost'))]
        with patch.object(r.b,'queue',return_value=q),patch.object(r.b,'command') as call:
            self.assertEqual(r.submit(self.root,self.cfg,'lost','worker',row,row['indices'][:2]),'700')
            call.assert_not_called()
        self.assertFalse((self.root/'jobs/lost.intent.json').exists())
    def test_retry_planner_does_not_duplicate_running_or_missing_accounting(self):
        records=[dict(kind='worker',indices=[1],time=10,job='500',attempt=1)]
        pending,failed=r.b.plan_work([1],records,[dict(job='500_0')],set(),{}, {'500_0':'FAILED'},{},1000)
        self.assertEqual(pending,[])
        pending,failed=r.b.plan_work([1],records,[],set(),{}, {},{},1000)
        self.assertEqual(pending,[])
        pending,failed=r.b.plan_work([1],records,[],set(),{}, {'500_0':'OUT_OF_MEMORY'},{'500_0':800},1000)
        self.assertEqual(pending,[(1,2)])
        records[0]['attempt']=3 # the controller maps its second attempt to exhausted
        pending,failed=r.b.plan_work([1],records,[],set(),{}, {'500_0':'FAILED'},{'500_0':800},1000)
        self.assertEqual(pending,[]);self.assertIn('1',failed)
    def test_full_controller_automatic_preflight_four_passes_and_stop(self):
        receipts={};submissions=[];jobid=[101]
        def submit(root,cfg,key,kind,row=None,indices=None,attempt=1,dependency=None,**kw):
            path=root/'jobs'/(key+'.json')
            if path.exists():return r.b.read(path)['job']
            jobid[0]+=1;job=str(jobid[0]);indices=list(indices or [])
            payload=dict(key=key,kind=kind,stage=row['stage'] if row else None,indices=indices,attempt=attempt,
              name=r.b.job_name(cfg,key),job=job,time=time.time())
            r.atomic(path,payload);submissions.append(payload)
            if kind=='worker':
                for index in indices:
                    value=self.receipt(row,index);receipts[(row['stage'],index)]=value
                    r.atomic(c.receipt_file(root,row,index),value)
            return job
        import time
        with patch.object(r,'source_environment'),patch.object(r,'ready',return_value={}), \
             patch.object(r.b,'lock',fake_lock),patch.object(r.b,'queue',return_value=[]), \
             patch.object(r.b,'accounting',return_value={}),patch.object(r,'submit',side_effect=submit), \
             patch.object(r,'complete',side_effect=lambda root,row,i,cfg,cache:receipts.get((row['stage'],i))), \
             patch.object(r.time,'sleep'),patch.dict(os.environ,{'SLURM_JOB_ID':'100'}):
            r.controller(self.root,self.cfg)
            before=len(submissions);r.controller(self.root,self.cfg);self.assertEqual(before,len(submissions))
        self.assertEqual(r.b.read(self.root/'DONE.json')['passes'],4)
        self.assertEqual(r.b.read(self.root/'DONE.json')['gene_fits'],40)
        self.assertTrue((self.root/'PREFLIGHT_PASS.json').exists())
        jobs=[x for x in submissions if x['kind']=='worker']
        self.assertEqual(len(jobs[0]['indices']),3)
        self.assertEqual(len(jobs[1]['indices']),2)
        self.assertEqual(sum(len(j['indices']) for j in jobs),40)
        self.assertEqual(r.state(self.root,self.plan)['stage'],8)
        self.assertTrue(all(x['completed']=='True' for x in r.csvrows(self.root/'iteration_summary.csv')))
    def test_job_shell_uses_explicit_root(self):
        shell=(CODE/'job.sh').read_text()
        self.assertIn('root=$1',shell);self.assertIn('"$root/code/runtime.py"',shell)
        self.assertNotIn('BASH_SOURCE',shell)

if __name__=='__main__':unittest.main()
