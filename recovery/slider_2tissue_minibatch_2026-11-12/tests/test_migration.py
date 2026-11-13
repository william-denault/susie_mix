import contextlib,hashlib,json,sys,tempfile,unittest
from pathlib import Path
from unittest import mock
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE/'runtime'))
import installation,migrate,support,experiment,minibatch as mb,batch_experiment as ex

@contextlib.contextmanager
def unlocked(*args):yield

class MigrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.base=Path(self.tmp.name)
        self.root=self.base/'project';self.root.mkdir();self.here=self.base/'bundle';self.here.mkdir()
        self.repair=self.root/'repairs/test';self.repair.mkdir(parents=True)
        self.cfg=dict(id='two_tissue_20261112',algorithm='full_cohort_SQUAREM_method3_variational_bound_safeguard')
        mb.atomic(self.root/'config.json',self.cfg)
        mb.atomic(self.root/'PROJECT.json',dict(workflow='slider_2tissue_2026-11-12'))
        mb.atomic(self.root/'cache/prepared/aggregate.json',dict(complete=True))
        self.settings=mb.read(HERE/'settings.json');mb.atomic(self.here/'settings.json',self.settings)
        arm=dict(name='Kidney_thyroid_start',study='A_thyroid_start',tissue='Kidney',grid=[-1.,0.,1.],
            weights=[.2,.5,.3],genes=['T','F']+['g'+str(i) for i in range(59)])
        self.old=experiment.initialize([arm]);e=experiment.request(self.old,dict(max_cycles=30,max_evaluations=120))
        self.d=self.root/'evaluations/eval_00001';self.d.mkdir(parents=True)
        e.update(directory=str(self.d),started=1);self.old['current']=e
        mb.atomic(self.d/'input.json',e);(self.d/'input.rds').write_bytes(b'prior')
        for g in ('T','F'):
            files={}
            for sub in ('results','summaries'):
                f=self.d/sub/(g+'.rds');f.parent.mkdir(exist_ok=True);f.write_bytes(b'validated')
                files[sub+'/'+g+'.rds']=dict(stamp=mb.stamp(f))
            mb.atomic(self.d/'receipts'/(g+'.json'),dict(gene=g,files=files,input_sha256=mb.sha(self.d/'input.rds')))
        mb.atomic(self.root/'state.json',self.old)
        (self.root/'prior_history.csv').write_text('keep this history\n')
        self.oldmanifest=self.code(self.root/'code','old')
        self.newmanifest=self.code(self.here/'runtime','new')
        (self.here/'baseline_SHA256SUMS').write_bytes(self.oldmanifest)
    def tearDown(self):self.tmp.cleanup()
    def code(self,path,value):
        path.mkdir();(path/'a.py').write_text(value)
        manifest=(mb.sha(path/'a.py')+'  a.py\n').encode()
        (path/'SHA256SUMS').write_bytes(manifest);return manifest
    def test_partial_full_scan_reused_not_committed(self):
        cfg,s,report=migrate.prepare(self.root,self.settings)
        self.assertEqual(s['stage'],1);self.assertIsNone(s['current'])
        self.assertEqual(s['arms'][0]['weights'],self.old['arms'][0]['weights'])
        self.assertEqual(set(s['arms'][0]['warm_by_gene']),{'T','F'})
        self.assertEqual(s['history'],[])
        self.assertEqual(report['arms']['Kidney_thyroid_start']['saved_warm_starts'],2)
        self.assertEqual(ex.request(s,cfg)['stage'],2)
        self.assertEqual(mb.read(self.root/'state.json'),self.old)
    def test_conversion_after_code_swap_interruption_rolls_forward(self):
        original=support.patch_code
        def interrupt(*a):original(*a);raise RuntimeError('simulated power loss')
        with mock.patch.object(support,'HERE',self.here),mock.patch.object(mb,'lock',unlocked):
            with mock.patch.object(support,'patch_code',side_effect=interrupt):
                with self.assertRaisesRegex(RuntimeError,'power loss'):
                    installation.install(self.root,mb,self.here,self.repair,lambda:True)
            self.assertEqual(mb.read(self.root/'state.json'),self.old)
            installation.install(self.root,mb,self.here,self.repair,lambda:True)
            installation.install(self.root,mb,self.here,self.repair,lambda:True)
        self.assertEqual(mb.read(self.root/'state.json')['minibatch_version'],1)
        self.assertEqual(mb.read(self.repair/'before/state.json'),self.old)
        self.assertEqual((self.root/'prior_history.csv').read_text(),'keep this history\n')
        self.assertEqual((self.d/'results/T.rds').read_bytes(),b'validated')
        self.assertEqual(mb.read(self.root/'minibatch_config.json')['sha256'],mb.sha(self.root/'config.json'))
    def test_active_workers_or_error_block_conversion(self):
        with self.assertRaisesRegex(RuntimeError,'still active'):
            installation.install(self.root,mb,self.here,self.repair,lambda:False)
        mb.atomic(self.root/'ERROR.json',dict(error='failure'))
        with self.assertRaisesRegex(RuntimeError,'Existing workflow'):
            installation.validate_baseline(self.root,mb,self.here)
    def test_changed_receipt_result_not_adopted(self):
        (self.d/'results/T.rds').write_bytes(b'changed')
        with self.assertRaisesRegex(RuntimeError,'Saved output changed'):
            migrate.prepare(self.root,self.settings)

if __name__=='__main__':unittest.main()
