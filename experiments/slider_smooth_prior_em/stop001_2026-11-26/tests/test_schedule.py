import contextlib
import copy
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

CODE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(CODE))
import schedule_runtime as s
# Tests run against the delivered predecessor. Installed runs load their own
# immutable predecessor under root/inner100_2026-11-23/code.
if 'INNER100_TEST_CODE' in os.environ:
    base=Path(os.environ['INNER100_TEST_CODE'])
else:
    candidates=[x/'output/slider_smooth_prior_em_inner100_midway3_2026-11-23' for x in CODE.parents]
    candidates += [x/'inner100_2026-11-23/code' for x in CODE.parents]
    base=next(x for x in candidates if (x/'patch_runtime.py').exists())
s.load_runtime(base)
r,b,p=s.r,s.b,s.p

@contextlib.contextmanager
def unlocked(*args): yield


class Tests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name).resolve();self.a=r.workspace(self.root)
        self.tissues=['A'];self.orders=[list(range(1,351)) for _ in range(2)]
        for folder in (self.a/'updates',self.a/'priors',self.a/'jobs',self.a/'errors',self.a/'logs',s.area(self.root),
                       self.root/'inputs',self.root/'locks'):
            folder.mkdir(parents=True,exist_ok=True)
        self.cfg=dict(id='test',user_slot_budget=1000,expected_genes=350,created_utc='2026-11-24T00:00:00')
        r.atomic(self.root/'config.json',self.cfg)
        self.science=dict(stage=0,S=None,priors=[[1/17]*17],config_sha256=b.digest(self.root/'config.json'))
        self.m=dict(initial_state=self.science,consumed=[],legacy={},legacy_rows={})
        r.atomic(self.root/'inputs/initial_state.json',self.science)
        r.atomic(self.root/'plan.json',r.old.make_plan(self.orders[0],4))
        r.atomic(self.a/'MIGRATION.json',self.m);r.atomic(self.a/'legacy_jobs.json',[])
        r.atomic(s.area(self.root)/'TRANSITION.json',dict(old_update_hashes=[],schedule_sha256=s.manifest()))
        self.state=r.initial_state(self.root,self.m);r.publish_pointer(self.root,self.state,self.tissues)
        r.RECEIPTS.clear();s.HASHES.clear()

    def tearDown(self): self.tmp.cleanup()

    def receipt(self,it,i,version=0):
        key=r.task(it,i)
        row=dict(task=key,iteration=it,index=i,prior_version=version,time=float(i),
                 counts=[[float(j==(i+it)%17) for j in range(17)]])
        r.atomic(r.receipt_path(self.root,key),row)
        return row

    def done(self,iterations):
        return {r.task(it,i):self.receipt(it,i) for it in iterations for i in self.orders[it]}

    def consume(self,state,done):
        while True:
            selected=s.selected_update(state,done,self.orders)
            if not selected: return state
            state=s.commit(self.root,state,selected,self.tissues,self.orders)

    def test_preserve_old_updates_then_switch_rho_without_resetting_S(self):
        done=self.done((0,1))
        selected=sorted(done.values(),key=lambda z:(z['iteration'],z['index']))[:300]
        old=r.commit_completions(self.root,self.state,selected,self.tissues)
        path=self.a/'updates/update_000001.json';original=path.read_bytes()
        r.atomic(s.area(self.root)/'TRANSITION.json',dict(old_update_hashes=[b.digest(path)]))
        next_group=s.selected_update(old,done,self.orders)
        new=s.commit(self.root,old,next_group,self.tissues,self.orders)
        self.assertEqual(new['scientific'],r.update(old['scientific'],r.sum_counts(next_group,1),300,.3))
        final=self.consume(new,done)
        self.assertEqual(s.phase_for(final,self.orders),2)
        records=[b.read(f) for f in sorted((self.a/'updates').glob('*.json'))]
        self.assertEqual([x['rho'] for x in records],[.8,.3,.3])
        self.assertEqual([x['n_genes'] for x in records],[300,300,100])
        self.assertEqual(path.read_bytes(),original)
        self.assertEqual(s.recover(self.root,self.m,self.tissues,self.orders),final)

    def test_end_prior_export_is_idempotent_and_later_workers_forbidden(self):
        state=self.consume(self.state,self.done((0,1)))
        learned=s.freeze(self.root,state,self.tissues,self.orders)
        before=(self.a/'STATE.json').read_bytes()
        self.assertEqual(s.freeze(self.root,state,self.tissues,self.orders),learned)
        self.assertEqual(s.selected_update(state,{},self.orders),[])
        with self.assertRaises(RuntimeError):s.commit(self.root,state,[dict(task=r.task(2,1))],self.tissues,self.orders)
        self.assertEqual((self.a/'STATE.json').read_bytes(),before)
        self.assertEqual(b.digest(self.root/'learned_priors_after_001.csv'),learned['prior_sha256'])
        for it in (2,3):
            with self.assertRaisesRegex(RuntimeError,'stops after iteration 001'):
                s.bind(self.root,r.task(it,1),self.m,self.tissues)
            with patch.object(b,'resolve',return_value=None):
                with self.assertRaises(RuntimeError):s.submit(self.root,self.cfg,'forbidden','worker',it,[1],1)
        self.assertFalse((self.root/'iteration_002').exists())

    def test_forbid_early_pass_and_short_partial_group(self):
        with patch.object(r,'state_lock',unlocked):
            for it in (2,3):
                with self.assertRaises(RuntimeError):s.bind(self.root,r.task(it,1),self.m,self.tissues)
        with self.assertRaises(RuntimeError):s.commit(self.root,self.state,[self.receipt(1,1)],self.tissues,self.orders)
        self.assertEqual(s.selected_update(self.state,{r.task(1,1):self.receipt(1,1)},self.orders),[])

    def test_restart_replays_mixed_rho_exactly_once(self):
        selected=[self.receipt(0,i) for i in range(1,301)]
        with patch.object(r,'publish_pointer',side_effect=RuntimeError('power loss after commit')):
            with self.assertRaises(RuntimeError):s.commit(self.root,self.state,selected,self.tissues,self.orders)
        recovered=s.recover(self.root,self.m,self.tissues,self.orders)
        self.assertEqual(len(recovered['consumed']),300)
        self.assertEqual(s.recover(self.root,self.m,self.tissues,self.orders),recovered)
        with self.assertRaises(RuntimeError):s.commit(self.root,recovered,selected,self.tissues,self.orders)
        file=self.a/'updates/update_000001.json';c=b.read(file);c['rho']=.8;r.atomic(file,c)
        with self.assertRaises(RuntimeError):s.recover(self.root,self.m,self.tissues,self.orders)

    def test_old_prefix_must_remain_byte_identical(self):
        selected=[self.receipt(0,i) for i in range(1,301)]
        state=r.commit_completions(self.root,self.state,selected,self.tissues)
        path=self.a/'updates/update_000001.json'
        r.atomic(s.area(self.root)/'TRANSITION.json',dict(old_update_hashes=[b.digest(path)]))
        self.assertEqual(s.recover(self.root,self.m,self.tissues,self.orders),state)
        path.write_text(path.read_text()+'\n')
        with self.assertRaises(RuntimeError):s.recover(self.root,self.m,self.tissues,self.orders)

    def test_accept_prior_final002_rho03_commits_without_rewriting_them(self):
        # The user may already have started the immediately previous bundle.
        selected=[self.receipt(1,i) for i in range(1,301)]
        with patch.object(s,'manifest',return_value=b.digest(s.HERE/'final002_SHA256SUMS')):
            state=s.commit(self.root,self.state,selected,self.tissues,self.orders)
        path=self.a/'updates/update_000001.json';original=path.read_bytes()
        r.atomic(s.area(self.root)/'TRANSITION.json',dict(old_update_hashes=[b.digest(path)]))
        self.assertEqual(s.recover_legacy(self.root,self.m,self.tissues),state)
        self.assertEqual(s.recover(self.root,self.m,self.tissues,self.orders),state)
        self.assertEqual(path.read_bytes(),original)
        c=b.read(path);c['schedule_sha256']='unrecognized';r.atomic(path,c)
        with self.assertRaisesRegex(RuntimeError,'original completion-update'):
            s.recover_legacy(self.root,self.m,self.tissues)

    def test_handoff_only_registered_old_controllers(self):
        records=[dict(job='1',name='old',kind='controller',runtime_patch_sha256=p.manifest()),
                 dict(job='2',name='worker',kind='worker'),dict(job='3',name='new',kind='controller',schedule_sha256=s.manifest())]
        rows=[dict(job='1',name='old'),dict(job='2_0',name='worker'),dict(job='3',name='new'),dict(job='9',name='unrelated')]
        calls=[]
        def command(args):
            calls.append(args);rows[:]=[x for x in rows if x['job']!=args[1]]
            return subprocess.CompletedProcess(args,0,'','')
        with patch.dict(os.environ,SLURM_JOB_ID='3'),patch.object(r,'reconcile',return_value=records),\
             patch.object(b,'queue',side_effect=lambda:list(rows)),patch.object(b,'command',side_effect=command),patch.object(s.time,'sleep'):
            s.stop_old_controllers(self.root,self.cfg)
        self.assertEqual(calls,[['scancel','1']]);self.assertEqual({z['job'] for z in rows},{'2_0','3','9'})

    def test_reject_preexisting_future_work(self):
        s.assert_future_unstarted(self.root,[])
        path=r.fit_path(self.root,r.task(2,1));path.parent.mkdir(parents=True);path.write_bytes(b'preserve')
        with self.assertRaises(RuntimeError):s.assert_future_unstarted(self.root,[])
        self.assertEqual(path.read_bytes(),b'preserve')

    def test_submission_resources_and_idempotence(self):
        calls=[]
        def command(args): calls.append(args);return subprocess.CompletedProcess(args,0,str(100+len(calls))+'\n','')
        with patch.object(b,'queue',return_value=[]),patch.object(b,'command',side_effect=command):
            s.submit(self.root,self.cfg,'w_test','worker',1,[1,2],1)
            s.submit(self.root,self.cfg,'w_test','worker',1,[1,2],1)
            s.submit(self.root,self.cfg,'w_retry','worker',1,[3],2)
        self.assertEqual(len(calls),2)
        for args,memory in zip(calls,('24G','48G')):
            self.assertIn('--mem='+memory,args);self.assertIn('--account=pi-dfreedman',args)
            self.assertEqual(args[-3],str(s.area(self.root)/'code/job.sh'))

    def test_install_adds_only_adapter_and_is_idempotent(self):
        # Remove only the empty synthetic adapter fixture, then use the real installer.
        (s.area(self.root)/'TRANSITION.json').unlink();s.area(self.root).rmdir()
        before={x:x.read_bytes() for x in self.root.rglob('*') if x.is_file()}
        with patch.object(p,'configuration',return_value=(self.cfg,{})),patch.object(b,'lock',unlocked),\
             patch.object(r,'reconcile',return_value=[]),patch.object(s,'verify_predecessor'),patch.object(s,'launch'):
            s.install(self.root);s.install(self.root)
        self.assertEqual(before,{x:x.read_bytes() for x in before})
        b.verify_code(s.area(self.root)/'code')
        self.assertEqual(b.read(s.area(self.root)/'config.json')['schedule'],s.SCHEDULE)

    def test_history_uses_correct_rho_without_duplicate_stages(self):
        state=self.consume(self.state,self.done((0,1)))
        s.freeze(self.root,state,self.tissues,self.orders);s.publish_history(self.root,state,self.m,self.tissues)
        history=r.old.csvrows(self.root/'prior_history.csv')
        self.assertEqual(len(history),len({(z['stage'],z['tissue']) for z in history}))
        self.assertEqual({z['rho'] for z in history if z['prior_role']=='updated'},{'0.3'})
        self.assertFalse((self.root/'iteration_002/prior_history.csv').exists())

    def test_hash_cache_tracks_atomic_replacement(self):
        path=self.root/'fit';path.write_bytes(b'one')
        old=s.stable_hash(path);replacement=self.root/'replacement';replacement.write_bytes(b'two')
        os.utime(replacement,ns=(path.stat().st_atime_ns,path.stat().st_mtime_ns));os.replace(replacement,path)
        self.assertNotEqual(s.stable_hash(path),old)

    def test_controller_runs_phases_and_resumes_existing_completions(self):
        orders=[list(range(1,4)) for _ in range(2)]
        cfg=dict(self.cfg,expected_genes=3)
        r.atomic(self.root/'plan.json',r.old.make_plan(orders[0],4))
        r.atomic(self.root/'READY.json',dict(tissues=self.tissues))
        done={r.task(0,i):self.receipt(0,i) for i in orders[0]}
        done[r.task(1,1)]=dict(self.receipt(1,1),gene='G1',result_sha256='preserved',
            fit_controls=dict(mode='capped100',max_iter=100,tol=.001),audit=[dict(tissue='A',status='ok')])
        r.atomic(r.binding_path(self.root,r.task(1,1)),dict(prior_version=0,prior_sha256='preserved_prior'))
        records=[];submissions=[]
        def submit(root,cfg,key,kind,it=None,indices=None,attempt=1,**kwargs):
            job=str(1000+len(records));records.append(dict(kind=kind,key=key,job=job,indices=indices or [],iteration=it,name=key))
            if kind=='worker':
                state=b.read(self.a/'STATE.json');phase=s.phase_for(state,orders)
                self.assertEqual(it,phase)
                submissions.append((it,list(indices)))
                for index in indices:
                    task=r.task(it,index);row=self.receipt(it,index,state['scientific']['stage'])
                    binding=s.bind(self.root,task,self.m,self.tissues)
                    row.update(gene='G'+str(index),result_sha256='test',fit_controls=dict(mode='capped100',max_iter=100,tol=.001),
                               audit=[dict(tissue='A',status='ok')],n_converged=1,n_iteration_cap=0)
                    done[task]=row
            return job
        def candidates(orders,records,rows,done,*args):
            return [(it,i,1) for it in range(2) for i in orders[it] if r.task(it,i) not in done and
                    (it==0 or r.task(it-1,i) in done)],{}
        with patch.dict(os.environ,SLURM_JOB_ID='10'),patch.object(b,'lock',unlocked),\
             patch.object(r,'state_lock',unlocked),patch.object(r.old,'ready',return_value={}),\
             patch.object(r.old,'source_environment'),patch.object(s.subprocess,'check_call'),\
             patch.object(s,'stop_old_controllers'),patch.object(s,'transition'),\
             patch.object(s,'repair_known_fit'),patch.object(r,'takeover',return_value=self.m),\
             patch('receipt_audit.audit_committed_receipts'),\
             patch.object(r,'reconcile',side_effect=lambda *a:list(records)),patch.object(b,'queue',return_value=[]),\
             patch.object(b,'accounting',return_value={}),patch.object(s,'collect_startup',side_effect=lambda *a:dict(done)),\
             patch.object(r,'collect',side_effect=lambda *a:dict(done)),patch.object(r,'candidate_work',side_effect=candidates),\
             patch.object(s,'submit',side_effect=submit),patch.object(s.time,'sleep'):
            s.controller(self.root,cfg,explicit_resume=True)
        self.assertEqual([(it,sorted(indices)) for it,indices in submissions],[(1,[2,3])])
        self.assertEqual(b.read(self.root/'DONE.json')['genes_per_iteration'],3)
        self.assertEqual(b.read(self.a/'STATE.json')['scientific']['stage'],1)
        self.assertEqual(b.read(self.root/'DONE.json')['stopped_after_iteration'],1)
        self.assertFalse(b.read(self.root/'DONE.json')['common_prior_refit'])
        self.assertFalse((self.root/'iteration_002').exists())
        before=len(submissions)
        with patch.object(r,'reconcile',return_value=[]),patch.object(b,'queue',return_value=[]),patch.object(b,'lock',unlocked),patch.object(s,'submit',side_effect=AssertionError('must not restart')):
            s.launch(self.root,cfg)
        self.assertEqual(before,len(submissions))
        self.assertEqual(len(r.old.csvrows(self.root/'iteration_001/completed_results_manifest.csv')),3)
        self.assertEqual(b.digest(self.root/'learned_priors_after_001.csv'),b.read(s.area(self.root)/'END_PRIOR.json')['prior_sha256'])


if __name__=='__main__': unittest.main()
