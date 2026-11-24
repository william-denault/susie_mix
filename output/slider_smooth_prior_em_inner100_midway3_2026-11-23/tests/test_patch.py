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

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import patch_runtime as p
r=p.r


@contextlib.contextmanager
def unlocked(*args):yield


class Tests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.root=Path(self.tmp.name).resolve();self.a=r.workspace(self.root)
        for d in ('jobs','logs','errors','bindings','priors','updates'):(self.a/d).mkdir(parents=True)
        for d in ('locks','inputs'):(self.root/d).mkdir()
        p.area(self.root).mkdir()
        self.cfg=dict(id='test',user_slot_budget=1000,created_utc='2026-11-20T00:00:00')
        r.atomic(self.root/'config.json',self.cfg)
        self.m=dict(legacy={},legacy_rows={})

    def tearDown(self):self.tmp.cleanup()

    def row(self,status='iteration_cap',niter='100',converged='FALSE'):
        z=dict(tissue='A',index='1',stage='56',config_sha256='cfg',result_md5='result',
               status=status,niter=niter,converged=converged,elbo='-100',free_mass='1',
               fit_policy='capped100',inner_max_iter='100',inner_tol='0.001')
        z.update({c:str(1/17) for c in r.old.COLS});return z

    def test_new_policy_only_next_pass_and_retry_is_frozen(self):
        old=p.bind_policy(self.root,r.task(0,1),self.m)
        new=p.bind_policy(self.root,r.task(1,1),self.m)
        self.assertEqual((old['mode'],old['max_iter'],old['tol']),('strict',5000,1e-5))
        self.assertEqual((new['mode'],new['max_iter'],new['tol']),('capped100',100,.001))
        self.assertEqual(p.bind_policy(self.root,r.task(1,1),self.m),new)
        self.assertEqual(p.bind_policy(self.root,r.task(3,1),self.m)['mode'],'capped100')

    def test_preserve_existing_future_binding_and_partial_checkpoint(self):
        key=r.task(1,2);r.atomic(r.binding_path(self.root,key),dict(prior_version=55))
        key2=r.task(1,3);f=r.fit_path(self.root,key2);f.parent.mkdir(parents=True);f.write_bytes(b'partial RDS')
        before={x:x.read_bytes() for x in [r.binding_path(self.root,key),f,self.root/'config.json']}
        self.assertEqual(p.bind_policy(self.root,key,self.m)['mode'],'strict')
        self.assertEqual(p.bind_policy(self.root,key2,self.m)['mode'],'strict')
        self.assertEqual(before,{x:x.read_bytes() for x in before})

    def test_converged_and_capped_counts_preserve_false_flag(self):
        for status,n,flag in [('ok','63','TRUE'),('iteration_cap','100','FALSE')]:
            rows=[self.row(status,n,flag)];before=copy.deepcopy(rows)
            counts,audit,h=p.validate_rows(rows,1,56,['A'],'cfg',dict(mode='capped100'))
            self.assertAlmostEqual(sum(counts[0]),1)
            self.assertEqual(audit[0]['converged'],flag);self.assertEqual(audit[0]['status'],status)
            self.assertEqual(rows,before)

    def test_invalid_caps_and_nonfinite_fits_rejected(self):
        changes=[dict(niter='99'),dict(niter='101'),dict(converged='TRUE'),dict(elbo='nan'),
                 dict(inner_tol='0.00001'),dict(fit_policy='strict'),dict(status='ok'),dict(w_01='nan')]
        for change in changes:
            z=self.row();z.update(change)
            with self.assertRaises((RuntimeError,ValueError)):
                p.validate_rows([z],1,56,['A'],'cfg',dict(mode='capped100'))
        with self.assertRaises(RuntimeError):
            p.validate_rows([self.row()],1,56,['A'],'cfg',dict(mode='strict'))

    def test_handoff_only_exact_old_controllers(self):
        records=[dict(job='10',name='smec_test_old',kind='controller'),
                 dict(job='11',name='smec_test_standby',kind='controller'),
                 dict(job='12',name='smec_test_worker',kind='worker'),
                 dict(job='20',name='smec_test_new',kind='controller',runtime_patch_sha256=p.manifest())]
        queue=[dict(job='10',name='smec_test_old'),dict(job='11',name='smec_test_standby'),
               dict(job='12_0',name='smec_test_worker'),dict(job='99',name='other_user_held'),
               dict(job='20',name='smec_test_new')]
        calls=[]
        def command(args):
            calls.append(args);queue[:]=[z for z in queue if z['job']!=args[1]]
            return subprocess.CompletedProcess(args,0,'','')
        with patch.dict(os.environ,SLURM_JOB_ID='20'),patch.object(r,'reconcile',return_value=records),\
             patch.object(r.b,'queue',side_effect=lambda:list(queue)),patch.object(r.b,'command',side_effect=command),\
             patch.object(p.time,'sleep'):
            p.stop_old_controllers(self.root,self.cfg)
        self.assertEqual(calls,[['scancel','10'],['scancel','11']])
        self.assertEqual({z['job'] for z in queue},{'12_0','99','20'})

    def test_wrong_controller_name_is_not_cancelled(self):
        with patch.dict(os.environ,SLURM_JOB_ID='20'),\
             patch.object(r,'reconcile',return_value=[dict(job='10',name='expected',kind='controller')]),\
             patch.object(r.b,'queue',return_value=[dict(job='10',name='different')]),patch.object(r.b,'command') as cmd:
            with self.assertRaises(RuntimeError):p.stop_old_controllers(self.root,self.cfg)
            cmd.assert_not_called()

    def test_new_submission_keeps_resources_and_spooled_absolute_launcher(self):
        calls=[]
        def command(args):
            calls.append(args);return subprocess.CompletedProcess(args,0,str(100+len(calls))+'\n','')
        with patch.object(r.b,'queue',return_value=[]),patch.object(r.b,'command',side_effect=command):
            p.submit(self.root,self.cfg,'w_1','worker',1,[1,2],1)
            p.submit(self.root,self.cfg,'w_2','worker',1,[3],2)
            p.submit(self.root,self.cfg,'w_1','worker',1,[1,2],1)
        self.assertEqual(len(calls),2)
        for args,mem in zip(calls,['24G','48G']):
            self.assertIn('--mem='+mem,args);self.assertIn('--account=pi-dfreedman',args)
            self.assertIn('--partition=caslake',args)
            self.assertEqual(args[-3],str(p.area(self.root)/'code/job.sh'))
        self.assertEqual(r.b.read(self.a/'jobs/w_1.json')['runtime_patch_sha256'],p.manifest())

    def test_receipt_requires_policy_identity_but_old_receipts_remain_valid(self):
        key=r.task(1,1)
        with patch.object(p,'BASE_COMPLETION',return_value=dict(index=1)):
            self.assertEqual(p.completion(self.root,key,self.m,None,[]),dict(index=1))
        controls=p.bind_policy(self.root,key,self.m)
        good=dict(index=1,numerical_policy_sha256=r.b.digest(p.policy_path(self.root,key)),fit_controls=controls)
        with patch.object(p,'BASE_COMPLETION',return_value=good):
            self.assertEqual(p.completion(self.root,key,self.m,None,[]),good)
        with patch.object(p,'BASE_COMPLETION',return_value=dict(index=1)):
            with self.assertRaises(RuntimeError):p.completion(self.root,key,self.m,None,[])

    def test_existing_completed_gene_not_refitted(self):
        payload=dict(indices=[1],iteration=1,attempt=1)
        r.atomic(self.a/'MIGRATION.json',self.m);r.atomic(self.root/'READY.json',dict(tissues=['A']))
        with patch.dict(os.environ,SLURM_ARRAY_TASK_ID='0'),patch.object(r.old,'source_environment'),\
             patch.object(r.old,'ready'),patch.object(r.b,'lock',unlocked),\
             patch.object(p,'completion',return_value=dict(index=1)),patch.object(p,'bind_policy') as bind,\
             patch.object(p.subprocess,'check_call') as fit:
            p.worker(self.root,self.cfg,payload)
            bind.assert_not_called();fit.assert_not_called()

    def test_capped_worker_publishes_valid_receipt_without_retry(self):
        payload=dict(indices=[1],iteration=1,attempt=1)
        key=r.task(1,1);result=r.fit_path(self.root,key)
        r.atomic(self.a/'MIGRATION.json',self.m);r.atomic(self.root/'READY.json',dict(tissues=['A']))
        prior=self.a/'priors/prior_000055.csv';prior.write_text('unchanged frozen prior\n')
        x=dict(stage=56,batch=56,prior_version=55,prior_file=str(prior),prior_sha256=r.b.digest(prior),legacy=False)
        def bind(*args):
            r.atomic(r.binding_path(self.root,key),x);return x
        def fit(args,env):
            self.assertEqual(Path(args[2]).name,'engine_capped.R')
            self.assertEqual(env['SCAN_JOB_MEMORY_MIB'],'24576')
            result.parent.mkdir(parents=True);result.write_bytes(b'valid simulated fit output')
        def rows(*args):
            z=self.row();z.update(gene='G',result_md5=r.b.digest(result,'md5'),
                                 config_sha256=r.b.digest(self.root/'config.json'));return [z]
        with patch.dict(os.environ,SLURM_ARRAY_TASK_ID='0',SLURM_JOB_ID='51'),\
             patch.object(r.old,'source_environment'),patch.object(r.old,'ready'),\
             patch.object(r.old,'gene_cache',return_value='cache'),patch.object(r.b,'lock',unlocked),\
             patch.object(p,'completion',side_effect=lambda root,k,*a: {'complete':True} if k==r.task(0,1) else None),\
             patch.object(r,'bind',side_effect=bind),patch.object(p.subprocess,'check_call',side_effect=fit),\
             patch.object(r.old,'csvrows',side_effect=rows):
            p.worker(self.root,self.cfg,payload)
        receipt=r.b.read(r.receipt_path(self.root,key))
        self.assertEqual(receipt['n_iteration_cap'],1);self.assertEqual(receipt['n_converged'],0)
        self.assertEqual(receipt['n_fits'],1);self.assertEqual(receipt['audit'][0]['converged'],'FALSE')
        self.assertEqual(receipt['fit_controls']['max_iter'],100)
        with patch.object(r.old,'gene_cache',return_value='cache'):
            self.assertEqual(p.completion(self.root,key,self.m,None,['A'])['n_iteration_cap'],1)

    def test_install_is_idempotent_and_preserves_old_bytes(self):
        # Real checksum verification, simulated baseline identity and Slurm launcher only.
        p.area(self.root).rmdir()
        (self.a/'code').mkdir()
        (self.a/'code/SHA256SUMS').write_bytes((p.HERE/'continuous_baseline_SHA256SUMS').read_bytes())
        r.atomic(self.a/'MIGRATION.json',self.m)
        r.atomic(self.a/'STATE.json',dict(stage=55,retained='journal pointer'))
        before={q:q.read_bytes() for q in self.root.rglob('*') if q.is_file()}
        with patch.object(p,'BASE_CONFIGURATION',return_value=(self.cfg,{})),\
             patch.object(r.b,'lock',unlocked),patch.object(p,'launch'):
            p.install(self.root);p.install(self.root)
        self.assertEqual(before,{q:q.read_bytes() for q in before})
        r.b.verify_code(p.area(self.root)/'code')
        self.assertEqual(r.b.read(p.area(self.root)/'config.json')['policy'],p.POLICY)


if __name__=='__main__':unittest.main()
