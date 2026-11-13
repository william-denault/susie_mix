import contextlib,copy,sys,tempfile,unittest
from pathlib import Path
from unittest import mock
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE/'runtime'))
import installation,migrate,support,minibatch as mb,batch_experiment as ex,parallel_arms as pa
from test_batch import arms,result,CFG

@contextlib.contextmanager
def unlocked(*args):yield

class MigrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.base=Path(self.tmp.name)
        self.root=self.base/'project';self.root.mkdir();self.here=self.base/'bundle';self.here.mkdir()
        self.repair=self.root/'repairs/test';self.repair.mkdir(parents=True)
        self.cfg=dict(CFG,id='two_tissue_20261112',workers=298,algorithm=migrate.ALGORITHM,
            damping_start_updates={a['name']:1 for a in arms()})
        mb.atomic(self.root/'config.json',self.cfg)
        mb.atomic(self.root/'minibatch_config.json',dict(sha256=mb.sha(self.root/'config.json')))
        mb.atomic(self.root/'PROJECT.json',dict(workflow='slider_2tissue_2026-11-12'))
        mb.atomic(self.root/'cache/prepared/aggregate.json',dict(complete=True))
        self.settings=mb.read(HERE/'settings.json');mb.atomic(self.here/'settings.json',self.settings)
        self.old=ex.initialize(arms(),self.cfg)
        e=ex.request(self.old,self.cfg)
        self.d=self.root/'evaluations/eval_00001';self.d.mkdir(parents=True)
        e.update(directory=str(self.d),started=1);self.old['current']=e
        mb.atomic(self.d/'input.json',e);(self.d/'input.rds').write_bytes(b'frozen prior')
        (self.d/'results').mkdir();(self.d/'results/T.rds').write_bytes(b'finished fit')
        mb.atomic(self.root/'state.json',self.old)
        (self.root/'prior_history.csv').write_text('keep this history')
        self.oldmanifest=self.code(self.root/'code','old')
        self.newmanifest=self.code(self.here/'runtime','new')
        (self.here/'baseline_SHA256SUMS').write_bytes(self.oldmanifest)
    def tearDown(self):self.tmp.cleanup()
    def code(self,path,value):
        path.mkdir();(path/'a.py').write_text(value)
        manifest=(mb.sha(path/'a.py')+'  a.py'+chr(10)).encode()
        (path/'SHA256SUMS').write_bytes(manifest);return manifest
    def test_started_evaluation_retained_and_scientific_config_unchanged(self):
        cfg,s,r=migrate.prepare(self.root,self.settings)
        self.assertEqual(s['currents']['0'],self.old['current'])
        for k in ('arms','history','evaluations'):self.assertEqual(s[k],self.old[k])
        self.assertEqual({k:v for k,v in cfg.items() if k!='scheduler'},self.cfg)
        self.assertEqual(mb.read(self.root/'state.json'),self.old)
        self.assertEqual(pa.reserve(s,cfg,self.root)['currents']['0'],self.old['current'])
    def test_pending_trial_and_future_id_collision_preserved(self):
        a=self.old['arms'][0];a.update(phase='trial',p1=[.25,.45,.3],p2=[.3,.4,.3],eval0=str(self.d),eval1=str(self.d),candidate=[.4,.3,.3],alpha=2.,trials=1,bound1=-10.,bound2=-9.)
        self.old['current']=None;mb.atomic(self.root/'state.json',self.old)
        (self.root/'evaluations/eval_00009').mkdir()
        cfg,s,r=migrate.prepare(self.root,self.settings);s=pa.reserve(s,cfg,self.root)
        self.assertEqual(s['currents']['0']['phase'],'trial')
        self.assertEqual(s['currents']['0']['stage'],10)
        self.assertEqual(s['currents']['0']['weights'],a['candidate'])
    def install_with_failure(self,where):
        watched=[self.root/'prior_history.csv',self.d/'input.json',self.d/'input.rds',self.d/'results/T.rds']
        before={str(p):p.read_bytes() for p in watched}
        original=support.patch_code if where=='code' else installation.write
        def interrupt(*args):
            original(*args)
            if where=='code' or args[0]==self.root/where:raise RuntimeError('simulated power loss')
        with mock.patch.object(support,'HERE',self.here),mock.patch.object(mb,'lock',unlocked):
            with mock.patch.object(support if where=='code' else installation,'patch_code' if where=='code' else 'write',side_effect=interrupt):
                with self.assertRaisesRegex(RuntimeError,'power loss'):installation.install(self.root,mb,self.here,self.repair,lambda:True)
            installation.install(self.root,mb,self.here,self.repair,lambda:True)
            installation.install(self.root,mb,self.here,self.repair,lambda:True)
        self.assertEqual({str(p):p.read_bytes() for p in watched},before)
        self.assertEqual(mb.read(self.repair/'before/state.json'),self.old)
        self.assertEqual(mb.read(self.root/'state.json')['arms'],self.old['arms'])
        self.assertEqual(mb.read(self.root/'minibatch_config.json')['sha256'],mb.sha(self.root/'config.json'))
        self.assertEqual(mb.read(self.root/'state.json')['currents']['0'],self.old['current'])
    def test_code_swap_interruption_rolls_forward(self):self.install_with_failure('code')
    def test_state_write_interruption_rolls_forward(self):self.install_with_failure('state.json')
    def test_config_write_interruption_rolls_forward(self):self.install_with_failure('config.json')
    def test_changed_state_during_transaction_is_not_overwritten(self):
        original=support.patch_code
        def interrupt(*a):original(*a);raise RuntimeError('interrupted')
        with mock.patch.object(support,'HERE',self.here),mock.patch.object(mb,'lock',unlocked):
            with mock.patch.object(support,'patch_code',side_effect=interrupt):
                with self.assertRaisesRegex(RuntimeError,'interrupted'):installation.install(self.root,mb,self.here,self.repair,lambda:True)
            (self.root/'state.json').write_text('changed')
            with self.assertRaisesRegex(RuntimeError,'changed during conversion'):installation.install(self.root,mb,self.here,self.repair,lambda:True)
            self.assertEqual((self.root/'state.json').read_text(),'changed')
    def test_active_workers_and_error_block_installation(self):
        with self.assertRaisesRegex(RuntimeError,'still active'):installation.install(self.root,mb,self.here,self.repair,lambda:False)
        mb.atomic(self.root/'ERROR.json',dict(error='failure'))
        with self.assertRaisesRegex(RuntimeError,'Existing workflow'):installation.validate_baseline(self.root,mb,self.here)
    def test_changed_prior_and_second_conversion_rejected(self):
        self.old['current']['weights']=[.1,.6,.3];mb.atomic(self.root/'state.json',self.old)
        with self.assertRaisesRegex(RuntimeError,'identity changed'):migrate.prepare(self.root,self.settings)
        self.old['parallel_version']=1;mb.atomic(self.root/'state.json',self.old)
        with self.assertRaises(RuntimeError):migrate.prepare(self.root,self.settings)
    def test_altered_frozen_config_rejected(self):
        mb.atomic(self.root/'config.json',dict(self.cfg,rho0=.5))
        with self.assertRaisesRegex(RuntimeError,'configuration changed'):migrate.prepare(self.root,self.settings)

if __name__=='__main__':unittest.main()
