import copy
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import test_schedule as fixture
import receipt_audit as a
s,r,b,p=fixture.s,fixture.r,fixture.b,fixture.p


class AuditTests(unittest.TestCase):
    setUp=fixture.Tests.setUp
    tearDown=fixture.Tests.tearDown

    def prepare(self):
        selected=[]
        for index in range(1,301):
            key=r.task(1,index)
            z=dict(task=key,iteration=1,index=index,prior_version=0,time=1.,job='10',tissues=['A'],
                   counts=[[float(j==index%17) for j in range(17)]])
            r.atomic(r.receipt_path(self.root,key),z);selected.append(z)
        state=r.commit_completions(self.root,self.state,selected,self.tissues)
        commit=self.a/'updates/update_000001.json';old_bytes=commit.read_bytes()
        key=r.task(1,1);receipt=r.receipt_path(self.root,key);z=b.read(receipt)
        z['time']=145.;z['job']='11';r.atomic(receipt,z)
        fit=r.fit_path(self.root,key);fit.parent.mkdir(parents=True);fit.write_bytes(b'unchanged scientific fit')
        return key,receipt,commit,old_bytes,state

    def audit(self,valid=True):
        def native(root,directory,key,receipt,*args):
            if not valid: raise RuntimeError('Native validator rejected posterior')
            directory.mkdir(parents=True,exist_ok=True)
            source=r.receipt_path(root,key);backup=directory/'current_receipt.json'
            backup.write_bytes(source.read_bytes())
            result=directory/'validation_result.csv';r.old.writecsv(result,[dict(valid='TRUE')])
            return dict(receipt_sha256=b.digest(source),result_sha256=b.digest(r.fit_path(root,key)),
                        validation_file=str(result),validation_sha256=b.digest(result),receipt_backup=str(backup),time=123.)
        with patch.object(r,'reconcile',return_value=[]),patch.object(p,'configuration',return_value=(self.cfg,{})),\
             patch.object(b,'queue',return_value=[]),patch.object(p,'completion',return_value={}),\
             patch.object(a,'validate_native',side_effect=native):
            a.audit_committed_receipts(self.root,s.area(self.root),s.HERE,self.m,{},self.tissues,p,r,b,s.manifest())

    def test_metadata_rewrite_replayed_without_editing_receipt_or_history(self):
        key,receipt,commit,original,state=self.prepare();current=receipt.read_bytes()
        self.audit()
        self.assertEqual(commit.read_bytes(),original);self.assertEqual(receipt.read_bytes(),current)
        self.assertEqual(s.recover_legacy(self.root,self.m,self.tissues),state)
        r.atomic(s.area(self.root)/'TRANSITION.json',dict(old_update_hashes=[b.digest(commit)]))
        self.assertEqual(s.recover(self.root,self.m,self.tissues,self.orders),state)
        self.audit() # validated alias reuse is idempotent
        self.assertEqual(s.recover_legacy(self.root,self.m,self.tissues),state)

    def test_changed_counts_are_never_aliased(self):
        key,receipt,commit,original,state=self.prepare();z=b.read(receipt)
        z['counts'][0][0]+=.01;r.atomic(receipt,z)
        with self.assertRaisesRegex(RuntimeError,'Committed counts differ'):self.audit()
        self.assertFalse(a.alias_path(s.area(self.root),key).exists())
        self.assertEqual(commit.read_bytes(),original)

    def test_invalid_native_fit_is_never_aliased(self):
        key,receipt,commit,original,state=self.prepare()
        with self.assertRaisesRegex(RuntimeError,'Native validator rejected'):self.audit(valid=False)
        self.assertFalse(a.alias_path(s.area(self.root),key).exists())
        with self.assertRaisesRegex(RuntimeError,'without a verified alias'):s.recover_legacy(self.root,self.m,self.tissues)

    def test_changed_evidence_or_fit_rejected_on_replay(self):
        key,receipt,commit,original,state=self.prepare();self.audit()
        alias=b.read(a.alias_path(s.area(self.root),key));validation=Path(alias['native_validation']['validation_file'])
        before=validation.read_bytes();validation.write_bytes(b'valid\nFALSE\n')
        with self.assertRaisesRegex(RuntimeError,'native-validation proof'):s.recover_legacy(self.root,self.m,self.tissues)
        validation.write_bytes(before)
        r.fit_path(self.root,key).write_bytes(b'changed fit')
        with self.assertRaisesRegex(RuntimeError,'Audited committed fit changed'):s.recover_legacy(self.root,self.m,self.tissues)

    def test_subsequent_receipt_change_rejected(self):
        key,receipt,commit,original,state=self.prepare();self.audit()
        z=b.read(receipt);z['time']+=1;r.atomic(receipt,z)
        with self.assertRaisesRegex(RuntimeError,'Invalid committed-receipt audit'):s.recover_legacy(self.root,self.m,self.tissues)

    def test_write_once_duplicate_keeps_original_bytes(self):
        path=self.root/'receipt.json';z=dict(job='1',time=1.,counts=[[1,2]],result_sha256='x')
        a.write_once_receipt(path,z,b);before=path.read_bytes()
        a.write_once_receipt(path,dict(z,job='2',time=145.),b)
        self.assertEqual(path.read_bytes(),before)
        with self.assertRaisesRegex(RuntimeError,'refusing to overwrite'):
            a.write_once_receipt(path,dict(z,counts=[[1,3]]),b)
        self.assertEqual(path.read_bytes(),before)
        self.assertEqual(list(self.root.glob('receipt.json.new.*')),[])

    def test_unique_v2_submission_does_not_resolve_to_old_failed_job(self):
        old=dict(key='c_finish_resume_0001',kind='controller',job='100',name='old',runtime_patch_sha256=p.manifest())
        r.atomic(self.a/'jobs/c_finish_resume_0001.json',old)
        with patch.object(b,'lock',fixture.unlocked),patch.object(b,'queue',return_value=[]),\
             patch.object(b,'command',return_value=subprocess.CompletedProcess([],0,'200\n','')):
            s.launch(self.root,self.cfg)
        record=b.read(self.a/'jobs/c_finish_v2_resume_0001.json')
        self.assertEqual(record['job'],'200');self.assertTrue(record['explicit_resume'])
        self.assertEqual(b.read(self.a/'jobs/c_finish_resume_0001.json'),old)

    def test_worker_entrypoint_uses_write_once_publication(self):
        key='w_finish_v2_000001'
        r.atomic(self.a/'jobs'/(key+'.json'),dict(kind='worker',job='300',schedule_sha256=s.manifest()))
        dest=r.receipt_path(self.root,r.task(1,1));first=dict(job='a',time=1,counts=[[1]],result_sha256='fit')
        def worker(*args):
            r.atomic(dest,first);before=dest.read_bytes()
            r.atomic(dest,dict(first,job='b',time=2))
            self.assertEqual(dest.read_bytes(),before)
        with patch.dict(os.environ,SLURM_JOB_ID='300',SLURM_JOB_ACCOUNT='pi-dfreedman',SLURM_JOB_PARTITION='caslake'),\
             patch.object(p,'worker',side_effect=worker):
            s.run_job(self.root,self.cfg,key)
        self.assertIs(r.atomic,s.BASE_ATOMIC)


if __name__=='__main__': unittest.main()
