import copy
from pathlib import Path
import subprocess
import unittest
from unittest.mock import patch
import test_schedule as fixture
s,r,b,p,unlocked=fixture.s,fixture.r,fixture.b,fixture.p,fixture.unlocked
from repair_fit import repair


class RepairTests(unittest.TestCase):
    setUp=fixture.Tests.setUp
    tearDown=fixture.Tests.tearDown
    def setup_receipt(self,consumed=False):
        key='001:000262';fit=r.fit_path(self.root,key);fit.parent.mkdir(parents=True)
        fit.write_bytes(b'current RDS bytes, different from receipt hash')
        cachefile=self.root/'cached_gene';cachefile.write_bytes(b'original expression')
        cache=dict(genes={'262':dict(path=str(cachefile),sha256=b.digest(cachefile))})
        prior=self.a/'priors/prior_000090.csv';r.old.prior_csv(prior,self.tissues,[[1/17]*17])
        binding=dict(stage=91,batch=91,prior_file=str(prior),prior_sha256=b.digest(prior),prior_version=90)
        r.atomic(r.binding_path(self.root,key),binding)
        policy=dict(mode='capped100',max_iter=100,tol=.001)
        r.atomic(p.policy_path(self.root,key),policy)
        z=dict(index=262,gene='G',config_sha256=b.digest(self.root/'config.json'),tissues=self.tissues,
               stage=91,result_sha256='old checksum',cached_input_sha256=b.digest(cachefile),fit_controls=policy,
               numerical_policy_sha256=b.digest(p.policy_path(self.root,key)),
               continuous_binding_sha256=b.digest(r.binding_path(self.root,key)),
               counts=[[1/17]*17],audit=[dict(index=262,gene='G',tissue='A',status='ok')])
        r.atomic(r.receipt_path(self.root,key),z)
        if consumed:
            st=copy.deepcopy(self.state);st['consumed']=[key];r.atomic(self.a/'STATE.json',st)
        jobs=[dict(kind='worker',job='123',iteration=1,indices=[262],attempt=1,time=1,name='worker')]
        return key,fit,cache,jobs,z

    def invoke(self,cache,jobs,verdict=True,rows=None,crash_move=False):
        directory=s.area(self.root)/'repair_gene_000262'
        def validate(*args,**kwargs):
            r.old.writecsv(directory/'validation_result.csv',[dict(valid='TRUE' if verdict else 'FALSE',reason='test')])
            return subprocess.CompletedProcess(args,0,'','')
        with patch.object(p,'configuration',return_value=(self.cfg,{})),\
             patch.object(r,'reconcile',return_value=jobs),patch.object(b,'queue',return_value=rows or []),\
             patch.object(b,'lock',unlocked),patch.object(p,'completion',return_value={}),\
             patch('repair_fit.subprocess.run',side_effect=validate):
            repair(self.root,p,r,b,s.HERE,s.area(self.root),'001:000262',self.m,cache,self.tissues)

    def test_equivalent_fit_receipt_repair_preserves_counts_and_rds(self):
        key,fit,cache,jobs,z=self.setup_receipt();fitbytes=fit.read_bytes()
        old=r.receipt_path(self.root,key).read_bytes();state=(self.a/'STATE.json').read_bytes()
        self.invoke(cache,jobs)
        new=b.read(r.receipt_path(self.root,key))
        self.assertEqual(new['counts'],z['counts']);self.assertEqual(new['audit'],z['audit'])
        self.assertEqual(new['result_sha256'],b.digest(fit));self.assertEqual(fit.read_bytes(),fitbytes)
        self.assertEqual((s.area(self.root)/'repair_gene_000262/original_receipt.json').read_bytes(),old)
        self.assertEqual((self.a/'STATE.json').read_bytes(),state)
        self.invoke(cache,jobs) # idempotent, no further changes
        self.assertEqual(b.read(r.receipt_path(self.root,key)),new)

    def test_invalid_fit_is_preserved_and_only_one_task_gets_refit_allowance(self):
        key,fit,cache,jobs,z=self.setup_receipt();before=fit.read_bytes()
        self.invoke(cache,jobs,verdict=False)
        self.assertFalse(fit.exists());self.assertFalse(r.receipt_path(self.root,key).exists())
        self.assertEqual((s.area(self.root)/'repair_gene_000262/quarantined_fit.rds').read_bytes(),before)
        adjusted=s.recovery_records(self.root,jobs)
        self.assertEqual(adjusted[0]['indices'],[-262]);self.assertEqual(jobs[0]['indices'],[262])
        self.assertEqual(s.recovery_records(self.root,[dict(jobs[0],job='124')])[0]['indices'],[262])

    def test_consumed_corruption_is_not_auto_repaired(self):
        key,fit,cache,jobs,z=self.setup_receipt(consumed=True)
        before=r.receipt_path(self.root,key).read_bytes()
        with self.assertRaisesRegex(RuntimeError,'already consumed'):self.invoke(cache,jobs)
        self.assertEqual(r.receipt_path(self.root,key).read_bytes(),before)
        self.assertTrue(fit.exists())

    def test_changed_cache_or_active_worker_blocks_repair(self):
        key,fit,cache,jobs,z=self.setup_receipt()
        with self.assertRaisesRegex(RuntimeError,'still active'):
            self.invoke(cache,jobs,rows=[dict(job='123_0')])
        Path(cache['genes']['262']['path']).write_bytes(b'changed')
        with self.assertRaisesRegex(RuntimeError,'Cached expression changed'):self.invoke(cache,jobs)
        self.assertTrue(fit.exists())

    def test_changed_prior_blocks_repair(self):
        key,fit,cache,jobs,z=self.setup_receipt()
        binding=b.read(r.binding_path(self.root,key));Path(binding['prior_file']).write_bytes(b'changed')
        with self.assertRaisesRegex(RuntimeError,'Frozen prior'):self.invoke(cache,jobs)
        self.assertTrue(fit.exists())

    def test_interrupted_quarantine_finishes_without_deleting_evidence(self):
        key,fit,cache,jobs,z=self.setup_receipt();directory=s.area(self.root)/'repair_gene_000262'
        directory.mkdir()
        receipt=r.receipt_path(self.root,key)
        intent=dict(fit_sha256=b.digest(fit),receipt_sha256=b.digest(receipt),outcome=dict(action='quarantined_for_refit'))
        r.atomic(directory/'QUARANTINE_INTENT.json',intent)
        fit.rename(directory/'quarantined_fit.rds')
        self.invoke(cache,jobs)
        self.assertFalse(receipt.exists());self.assertTrue((directory/'quarantined_receipt.json').exists())
        self.assertEqual(b.read(directory/'REPAIR.json'),intent['outcome'])


if __name__=='__main__': unittest.main()
