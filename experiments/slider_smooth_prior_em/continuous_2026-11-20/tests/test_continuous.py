import contextlib
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

CODE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(CODE))
import continuous as r


@contextlib.contextmanager
def unlocked(*args):
    yield


class Tests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='continuous_test_')
        self.root=Path(self.tmp.name).resolve();self.a=r.workspace(self.root)
        for d in ('jobs','logs','locks','inputs','code','errors'):(self.root/d).mkdir()
        for d in ('jobs','logs','updates','priors','errors','bindings'):(self.a/d).mkdir(parents=True,exist_ok=True)
        self.cfg=dict(root=str(self.root),id='test',rho=.8,passes=4,batch_size=300,worker_cap=300,
                      user_slot_budget=1000,expected_genes=350,created_utc='2026-11-19T00:00:00')
        r.atomic(self.root/'config.json',self.cfg)
        self.tissues=['A','B']
        self.scientific=dict(stage=0,S=None,priors=[[1/17]*17,[1/17]*17],config_sha256=r.b.digest(self.root/'config.json'))
        self.m=dict(initial_state=self.scientific,consumed=[],legacy={},legacy_rows={})
        r.atomic(self.a/'MIGRATION.json',self.m);r.atomic(self.a/'legacy_jobs.json',[])
        r.atomic(self.root/'inputs/initial_state.json',self.scientific)
        r.atomic(self.root/'READY.json',dict(tissues=self.tissues))
        self.plan=r.old.make_plan(list(range(1,351)),4,300,4)
        r.atomic(self.root/'plan.json',self.plan)
        r.RECEIPTS.clear();r.HISTORY_CACHE.clear()

    def tearDown(self):
        self.tmp.cleanup()

    def receipt(self,it,index,version=0):
        key=r.task(it,index)
        z=dict(task=key,iteration=it,index=index,gene='g'+str(index),stage=version+1,
               counts=[[float(j==index%17) for j in range(17)],[2/17]*17],tissues=self.tissues,
               n_fits=2,prior_version=version,time=float(index))
        r.atomic(r.receipt_path(self.root,key),z)
        return z

    def test_counts_update_and_final_remainder(self):
        s=r.initial_state(self.root,self.m)
        selected=[self.receipt(0,i) for i in range(1,301)]
        new=r.commit_completions(self.root,s,selected,self.tissues)
        expected=r.update(s['scientific'],r.sum_counts(selected,2),300,.8)
        self.assertEqual(new['scientific'],expected)
        for w in new['scientific']['priors']:self.assertAlmostEqual(sum(w),1)
        with self.assertRaises(RuntimeError):r.commit_completions(self.root,new,selected,self.tissues)
        with self.assertRaises(RuntimeError):r.commit_completions(self.root,new,[self.receipt(0,301)],self.tissues)
        tail=[self.receipt(0,i,1) for i in range(301,351)]
        last=r.commit_completions(self.root,new,tail,self.tissues,final=True)
        self.assertEqual(last['scientific']['stage'],2)
        self.assertEqual(len(last['consumed']),350)

    def test_commit_crash_recovery_exactly_once(self):
        s=r.initial_state(self.root,self.m)
        selected=[self.receipt(0,i) for i in range(1,301)]
        with patch.object(r,'publish_pointer',side_effect=RuntimeError('interrupted after durable commit')):
            with self.assertRaises(RuntimeError):r.commit_completions(self.root,s,selected,self.tissues)
        recovered=r.recover(self.root,self.m,self.tissues)
        self.assertEqual(len(recovered['consumed']),300)
        self.assertEqual(recovered,r.recover(self.root,self.m,self.tissues))
        p=r.receipt_path(self.root,r.task(0,1));r.atomic(p,dict(changed=True))
        with self.assertRaises(RuntimeError):r.recover(self.root,self.m,self.tissues)

    def test_freeze_at_worker_start_retry_and_stale_results(self):
        s=r.initial_state(self.root,self.m);r.publish_pointer(self.root,s,self.tissues)
        with patch.object(r,'state_lock',unlocked):x=r.bind(self.root,r.task(0,1),self.m,self.tissues)
        self.assertEqual(x['prior_version'],0)
        selected=[self.receipt(0,i) for i in range(2,302)]
        new=r.commit_completions(self.root,s,selected,self.tissues)
        with patch.object(r,'state_lock',unlocked):
            retry=r.bind(self.root,r.task(0,1),self.m,self.tissues)
            later=r.bind(self.root,r.task(0,302),self.m,self.tissues)
        self.assertEqual(x,retry);self.assertEqual(later['prior_version'],1)
        remaining=[self.receipt(0,1,0),self.receipt(0,302,1)]
        r.commit_completions(self.root,new,remaining,self.tissues,final=True)
        c=r.b.read(self.a/'updates/update_000002.json')
        self.assertEqual(c['maximum_prior_lag'],1)
        self.assertEqual(c['prior_version_min'],0);self.assertEqual(c['prior_version_max'],1)

    def test_cancel_only_verified_controllers(self):
        records=[dict(job='50',name='smem_test_controller',kind='controller'),
                 dict(job='51',name='smem_test_successor',kind='controller'),
                 dict(job='52',name='smem_test_worker',kind='worker')]
        rows=[dict(job=j['job'],name=j['name']) for j in records[:2]]
        rows += [dict(job='52_0',name='smem_test_worker'),dict(job='99',name='unrelated_held')]
        calls=[]
        def command(args):
            calls.append(args);rows[:]=[x for x in rows if x['job']!=args[1]]
            return subprocess.CompletedProcess(args,0,'','')
        with patch.object(r.old,'reconcile',return_value=records),patch.object(r.b,'queue',side_effect=lambda:list(rows)),\
             patch.object(r.b,'command',side_effect=command),patch.object(r.time,'sleep'):
            r.cancel_legacy_controllers(self.root,self.cfg)
        self.assertEqual(calls,[['scancel','50'],['scancel','51']])
        self.assertEqual({x['job'] for x in rows},{'52_0','99'})

    def test_no_cancellation_on_job_name_mismatch(self):
        with patch.object(r.old,'reconcile',return_value=[dict(job='50',name='owned',kind='controller')]),\
             patch.object(r.b,'queue',return_value=[dict(job='50',name='foreign')]),patch.object(r.b,'command') as call:
            with self.assertRaises(RuntimeError):r.cancel_legacy_controllers(self.root,self.cfg)
            call.assert_not_called()

    def test_live_handoff_preserves_state_workers_checkpoints_and_existing_counts(self):
        (self.a/'MIGRATION.json').unlink()
        r.atomic(self.root/'STATE.json',self.scientific)
        r.atomic(self.root/'PREFLIGHT_PASS.json',dict(indices=[1,2,3]))
        row=self.plan[0]
        r.old.stage_input(self.root,row,self.scientific,self.tissues)
        worker=dict(key='gene_old',kind='worker',job='11',name='smem_test_genes',row=row,
                    indices=row['indices'],time=1,attempt=1)
        controller=dict(key='c_old',kind='controller',job='10',name='smem_test_controller')
        records=[controller,worker]
        queue=[dict(job='10',name=controller['name']),dict(job='11_0',name=worker['name'])]
        key=r.task(0,row['indices'][0]);f=r.fit_path(self.root,key);f.write_bytes(b'partial native checkpoint')
        before={str(p):p.read_bytes() for p in (f,self.root/'config.json',self.root/'STATE.json',
                                                r.old.stage_dir(self.root,row)/'priors.csv')}
        cancelled=[]
        def command(args):
            cancelled.append(args);queue[:]=[q for q in queue if q['job']!=args[1]]
            return subprocess.CompletedProcess(args,0,'','')
        with patch.object(r.b,'lock',unlocked),patch.object(r.old,'source_environment'),patch.object(r.old,'ready'),\
             patch.object(r.old,'reconcile',return_value=records),patch.object(r.b,'queue',side_effect=lambda:list(queue)),\
             patch.object(r.b,'command',side_effect=command),patch.object(r.time,'sleep'):
            m=r.takeover(self.root,self.cfg)
        self.assertEqual(cancelled,[['scancel','10']])
        self.assertEqual(queue,[dict(job='11_0',name=worker['name'])])
        self.assertEqual(m['initial_state'],self.scientific)
        self.assertEqual(m['consumed'],[]);self.assertIn(key,m['legacy'])
        for p,value in before.items():self.assertEqual(Path(p).read_bytes(),value)
        self.assertEqual(r.takeover(self.root,self.cfg),m)
        bad=dict(self.scientific,stage=0,priors=[[.5]+[.5/16]*16,[1/17]*17])
        r.atomic(self.root/'STATE.json',bad)
        with self.assertRaises(RuntimeError):r.takeover(self.root,self.cfg)

    def test_job_rejects_duplicate_submission_identity(self):
        payload=dict(kind='worker',indices=[1],iteration=0,key='x')
        r.atomic(self.a/'jobs/x.intent.json',payload)
        r.atomic(self.a/'jobs/x.seen.json',dict(job='12'))
        env=dict(SLURM_JOB_ID='13',SLURM_ARRAY_JOB_ID='13',SLURM_JOB_ACCOUNT='pi-dfreedman',SLURM_JOB_PARTITION='caslake')
        with patch.dict(os.environ,env),patch.object(r,'worker') as worker:
            with self.assertRaises(RuntimeError):r.run_job(self.root,self.cfg,'x')
            worker.assert_not_called()

    def test_handoff_recovers_a_legacy_commit_before_using_completions(self):
        (self.a/'MIGRATION.json').unlink()
        r.atomic(self.root/'STATE.json',self.scientific)
        r.atomic(self.root/'PREFLIGHT_PASS.json',dict(indices=[1,2,3]))
        row=self.plan[0];r.old.stage_input(self.root,row,self.scientific,self.tissues)
        receipts=[self.receipt(0,i) for i in row['indices']]
        real=r.old.atomic
        def interrupted(path,value):
            if path==self.root/'STATE.json':raise RuntimeError('interrupted pointer')
            real(path,value)
        with patch.object(r.old,'atomic',side_effect=interrupted):
            with self.assertRaises(RuntimeError):r.old.commit(self.root,row,self.scientific,receipts,self.tissues,.8)
        with patch.object(r.b,'lock',unlocked),patch.object(r.old,'source_environment'),patch.object(r.old,'ready'),\
             patch.object(r,'cancel_legacy_controllers'),patch.object(r.old,'reconcile',return_value=[]):
            m=r.takeover(self.root,self.cfg)
        self.assertEqual(m['initial_state']['stage'],1)
        self.assertEqual(set(m['consumed']),{r.task(0,i) for i in row['indices']})
        self.assertEqual(r.b.read(self.root/'STATE.json'),m['initial_state'])

    def test_submission_memory_account_idempotence_and_lost_ack(self):
        calls=[]
        def command(args):
            calls.append(args);return subprocess.CompletedProcess(args,0,str(100+len(calls))+'\n','')
        with patch.object(r.b,'queue',return_value=[]),patch.object(r.b,'command',side_effect=command):
            r.submit(self.root,self.cfg,'a','worker',0,[1,2],1)
            r.submit(self.root,self.cfg,'b','worker',0,[3],2)
            r.submit(self.root,self.cfg,'a','worker',0,[1,2],1)
        self.assertEqual(len(calls),2)
        for cmd,mem in zip(calls,('24G','48G')):
            self.assertIn('--mem='+mem,cmd);self.assertIn('--account=pi-dfreedman',cmd)
            self.assertIn('--partition=caslake',cmd);self.assertEqual(cmd[-3],str(self.a/'code/job.sh'))
        with patch.object(r.b,'queue',return_value=[{}]*1000),patch.object(r.b,'command') as call:
            self.assertIsNone(r.submit(self.root,self.cfg,'full','worker',0,[4]))
            call.assert_not_called()
        with patch.object(r.b,'queue',return_value=[]),patch.object(r.b,'command',side_effect=subprocess.TimeoutExpired('sbatch',120)):
            with self.assertRaises(subprocess.TimeoutExpired):r.submit(self.root,self.cfg,'lost','worker',0,[4])
        self.assertTrue((self.a/'jobs/lost.intent.json').exists())
        with patch.object(r.b,'queue',return_value=[dict(job='777_0',name='smec_test_lost')]),patch.object(r.b,'command') as call:
            self.assertEqual(r.submit(self.root,self.cfg,'lost','worker',0,[4]),'777')
            call.assert_not_called()

    def test_refill_before_first_batch_finishes_and_previous_pass_dependency(self):
        orders=[list(range(1,351))]*4
        rec=dict(kind='worker',job='100',time=1,attempt=1,iteration=0,indices=list(range(1,301)))
        rows=[dict(job='100_'+str(i-1)) for i in range(196,301)]
        done={r.task(0,i):{} for i in range(1,196)}
        candidates,failures=r.candidate_work(orders,[rec],rows,done,{}, {},1000)
        self.assertEqual(failures,{})
        self.assertEqual([x[1] for x in candidates if x[0]==0],list(range(301,351)))
        self.assertEqual([x[1] for x in candidates if x[0]==1],list(range(1,196)))
        self.assertFalse(any(it>1 for it,i,a in candidates))
        # A receipt may appear just before its Slurm task exits. Do not overlap same-gene fits.
        rows.append(dict(job='100_0'))
        candidates,_=r.candidate_work(orders,[rec],rows,done,{}, {},1000)
        self.assertNotIn((1,1,1),candidates)

    def test_missing_accounting_and_retry_exhaustion(self):
        orders=[[1],[],[],[]]
        rec=dict(kind='worker',job='100',time=1,attempt=1,iteration=0,indices=[1])
        self.assertEqual(r.candidate_work(orders,[rec],[],{}, {},{},1000),([],{}))
        ready,failed=r.candidate_work(orders,[rec],[],{}, {'100_0':'OUT_OF_MEMORY'},{'100_0':1},1000)
        self.assertEqual(ready,[(0,1,2)]);self.assertFalse(failed)
        rec['attempt']=2
        ready,failed=r.candidate_work(orders,[rec],[],{}, {'100_0':'FAILED'},{'100_0':1},1000)
        self.assertFalse(ready);self.assertIn(r.task(0,1),failed)

    def test_legacy_prior_and_receipt_reuse(self):
        row=self.plan[0];row=dict(row,indices=[1])
        r.old.stage_input(self.root,row,self.scientific,self.tissues)
        self.m['legacy'][r.task(0,1)]=row['stage'];self.m['legacy_rows'][str(row['stage'])]=row
        result=r.fit_path(self.root,r.task(0,1));result.parent.mkdir(parents=True,exist_ok=True);result.write_bytes(b'preserved fit')
        value=self.receipt(0,1)
        value.update(config_sha256=r.b.digest(self.root/'config.json'),cached_input_sha256='cache',
          result_sha256=r.b.digest(result),input_sha256=r.b.digest(r.old.stage_dir(self.root,row)/'input.json'))
        r.atomic(r.receipt_path(self.root,r.task(0,1)),value)
        before=result.read_bytes()
        with patch.object(r.old,'gene_cache',return_value='cache'):
            completed=r.completion(self.root,r.task(0,1),self.m,{},self.tissues)
        self.assertEqual(completed['prior_version'],0)
        binding=r.bind(self.root,r.task(0,1),self.m,self.tissues)
        self.assertTrue(binding['legacy']);self.assertEqual(before,result.read_bytes())
        (r.old.stage_dir(self.root,row)/'priors.csv').write_text('tampered')
        with self.assertRaises(RuntimeError):r.bind(self.root,r.task(0,1),self.m,self.tissues)

    def test_rolling_controller_four_passes_and_all_results_used_once(self):
        done={r.task(0,i):self.receipt(0,i) for i in range(1,196)}
        inherited=dict(key='old_workers',kind='worker',job='700',name='smem_test_genes',
                       time=1,attempt=1,row=dict(self.plan[0],iteration=0),indices=list(range(1,301)))
        r.atomic(self.a/'legacy_jobs.json',[inherited])
        queue=[dict(job='700_'+str(i-1),name=inherited['name'],state='RUNNING') for i in range(196,301)]
        running={r.task(0,i):dict(job='700_'+str(i-1),age=0,version=0) for i in range(196,301)}
        serial=[800];ticks=[0];submitted=[];max_active=[len(queue)]
        def fake_submit(root,cfg,key,kind,it=None,indices=None,attempt=1,**kwargs):
            existing=self.a/'jobs'/(key+'.json')
            if existing.exists():return r.b.read(existing)['job']
            serial[0]+=1;job=str(serial[0]);indices=list(indices or []);name='smec_test_'+key
            payload=dict(key=key,kind=kind,job=job,name=name,iteration=it,indices=indices,attempt=attempt,time=2+ticks[0])
            r.atomic(existing,payload)
            if kind=='worker':
                for k,i in enumerate(indices):
                    tk=r.task(it,i)
                    self.assertNotIn(tk,done);self.assertNotIn(tk,running)
                    if it:self.assertIn(r.task(it-1,i),done)
                    version=r.b.read(self.a/'STATE.json')['scientific']['stage']
                    running[tk]=dict(job=job+'_'+str(k),age=0,version=version)
                    queue.append(dict(job=job+'_'+str(k),name=name,state='RUNNING'))
                submitted.extend((it,i,ticks[0]) for i in indices)
                max_active[0]=max(max_active[0],len(queue))
            return job
        def tick(seconds):
            ticks[0]+=1
            if ticks[0]>40:raise RuntimeError('Simulation did not finish')
            for key,x in list(running.items()):
                x['age']+=1;it,i=r.split_task(key)
                # Slow inherited work overlaps multiple completion-driven updates.
                delay=5 if it==0 and i in range(196,301) else 1
                if x['age']>=delay:
                    z=self.receipt(it,i,x['version']);z['time']=ticks[0]*1000+i
                    r.atomic(r.receipt_path(self.root,key),z);done[key]=z
                    queue[:]=[q for q in queue if q['job']!=x['job']];del running[key]
        with patch.object(r.b,'lock',unlocked),patch.object(r,'state_lock',unlocked),\
             patch.object(r,'takeover',return_value=self.m),patch.object(r.old,'ready',return_value={}),\
             patch.object(r.old,'source_environment'),patch.object(r.b,'queue',side_effect=lambda:list(queue)),\
             patch.object(r.b,'accounting',return_value={}),patch.object(r,'collect',side_effect=lambda *args:dict(done)),\
             patch.object(r,'submit',side_effect=fake_submit),patch.object(r.time,'sleep',side_effect=tick),\
             patch.dict(os.environ,{'SLURM_JOB_ID':'750'}):
            r.controller(self.root,self.cfg)
        final=r.b.read(self.a/'STATE.json')
        self.assertEqual(len(final['consumed']),1400);self.assertEqual(len(set(final['consumed'])),1400)
        self.assertEqual(max_active[0],300)
        self.assertTrue(any(it==0 and i>300 and tick==0 for it,i,tick in submitted))
        self.assertTrue(any(it==1 and tick==0 for it,i,tick in submitted))
        self.assertEqual([r.b.read(p)['n_genes'] for p in sorted((self.a/'updates').glob('*.json'))],[300]*4+[200])
        self.assertTrue((self.root/'DONE.json').exists())
        self.assertEqual(sum(i in range(1,196) and it==0 for it,i,t in submitted),0)


if __name__=='__main__':unittest.main()
