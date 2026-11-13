import contextlib,copy,sys,tempfile,unittest
from pathlib import Path
from unittest import mock
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE/'runtime'))
import installation,migrate,support,minibatch as mb,batch_experiment as ex
from test_batch import arms,result,CFG

@contextlib.contextmanager
def unlocked(*args):yield

class MigrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.base=Path(self.tmp.name)
        self.root=self.base/'project';self.root.mkdir();self.here=self.base/'bundle';self.here.mkdir()
        self.repair=self.root/'repairs/test';self.repair.mkdir(parents=True)
        self.cfg=dict(CFG,id='two_tissue_20261112',rho0=1.,rho_decay=0.,
            algorithm='minibatch_SQUAREM_method3_undamped_batch_bound')
        mb.atomic(self.root/'config.json',self.cfg)
        mb.atomic(self.root/'minibatch_config.json',dict(sha256=mb.sha(self.root/'config.json')))
        mb.atomic(self.root/'PROJECT.json',dict(workflow='slider_2tissue_2026-11-12'))
        mb.atomic(self.root/'cache/prepared/aggregate.json',dict(complete=True))
        self.settings=mb.read(HERE/'settings.json');mb.atomic(self.here/'settings.json',self.settings)
        self.old=ex.initialize(arms(),self.cfg)
        e=ex.request(self.old,self.cfg)
        e.pop('damping_step')  # The installed baseline predates this column.
        self.d=self.root/'evaluations/eval_00001';self.d.mkdir(parents=True)
        e.update(directory=str(self.d),started=1);self.old['current']=e
        mb.atomic(self.d/'input.json',e);(self.d/'input.rds').write_bytes(b'frozen prior')
        (self.d/'results').mkdir();(self.d/'results/T.rds').write_bytes(b'finished fit')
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
    def test_started_e0_keeps_rho_one_new_arms_start_at_quarter(self):
        cfg,s,report=migrate.prepare(self.root,self.settings)
        self.assertEqual(s,self.old)
        self.assertEqual(cfg['damping_start_updates'],dict(Kidney_A=2,Blood=1,Kidney_B=1,Muscle=1))
        self.assertEqual(ex.request(s,cfg),self.old['current'])
        self.assertEqual(ex.arm_rho(cfg,s['arms'][0]),1.)
        self.assertEqual(ex.arm_rho(cfg,s['arms'][1]),.25)
        for field in ('passes','batches','batch_seed','alpha_max','max_trials'):
            self.assertEqual(cfg[field],self.cfg[field])
        self.assertEqual(mb.read(self.root/'state.json'),self.old)
    def test_between_e0_e1_is_still_one_started_update(self):
        self.old=ex.advance(self.old,self.old['current'],result(self.old['current']),str(self.d),self.cfg)
        mb.atomic(self.root/'state.json',self.old)
        cfg,s,r=migrate.prepare(self.root,self.settings)
        self.assertEqual(ex.request(s,cfg)['phase'],'e1')
        self.assertEqual(ex.request(s,cfg)['rho'],1.)
        self.assertEqual(r['arms']['Kidney_A']['first_damped_update'],2)
    def test_legacy_started_evaluation_commits_then_switches(self):
        cfg,s,r=migrate.prepare(self.root,self.settings)
        for phase in ('e0','e1'):
            e=ex.request(s,cfg)
            self.assertEqual(e['phase'],phase);self.assertEqual(e['rho'],1.)
            s=ex.advance(s,e,result(e),str(self.d),cfg)
        self.assertEqual(s['history'][-1]['damping_step'],0)
        self.assertEqual(s['arms'][0]['update'],2)
        self.assertEqual(ex.arm_rho(cfg,s['arms'][0]),.25)
        self.assertEqual(ex.request(s,cfg)['rho'],.25)
    def test_pending_trial_is_preserved(self):
        # A valid serialized checkpoint may be between maps or already in trial.
        a=self.old['arms'][0];a.update(phase='trial',p1=[.25,.45,.3],p2=[.3,.4,.3],
            eval0=str(self.d),eval1=str(self.d),candidate=[.4,.3,.3],alpha=2.,trials=1,bound1=-10.,bound2=-9.)
        self.old['current']=None;mb.atomic(self.root/'state.json',self.old)
        cfg,s,r=migrate.prepare(self.root,self.settings)
        e=ex.request(s,cfg);self.assertEqual(e['phase'],'trial');self.assertEqual(e['rho'],1.)
        self.assertEqual(e['weights'],a['candidate']);self.assertEqual(s,self.old)
    def test_unstarted_update_can_switch_immediately(self):
        self.old['current']=None;mb.atomic(self.root/'state.json',self.old)
        cfg,s,r=migrate.prepare(self.root,self.settings)
        self.assertEqual(ex.request(s,cfg)['rho'],.25)
        self.assertEqual(set(cfg['damping_start_updates'].values()),{1})
    def test_conversion_after_code_swap_interruption_rolls_forward(self):
        watched=[self.root/'state.json',self.root/'prior_history.csv',self.d/'input.json',
                 self.d/'input.rds',self.d/'results/T.rds']
        before={str(p):p.read_bytes() for p in watched}
        original=support.patch_code
        def interrupt(*a):original(*a);raise RuntimeError('simulated power loss')
        with mock.patch.object(support,'HERE',self.here),mock.patch.object(mb,'lock',unlocked):
            with mock.patch.object(support,'patch_code',side_effect=interrupt):
                with self.assertRaisesRegex(RuntimeError,'power loss'):
                    installation.install(self.root,mb,self.here,self.repair,lambda:True)
            installation.install(self.root,mb,self.here,self.repair,lambda:True)
            installation.install(self.root,mb,self.here,self.repair,lambda:True)
        self.assertEqual({str(p):p.read_bytes() for p in watched},before)
        self.assertEqual(mb.read(self.repair/'before/state.json'),self.old)
        self.assertEqual(mb.read(self.root/'minibatch_config.json')['sha256'],mb.sha(self.root/'config.json'))
        self.assertEqual(mb.read(self.root/'damping_schedule.json')['arms']['Kidney_A']['first_damped_update'],2)
    def test_changed_state_during_transaction_is_not_overwritten(self):
        original=support.patch_code
        def interrupt(*a):original(*a);raise RuntimeError('interrupted')
        with mock.patch.object(support,'HERE',self.here),mock.patch.object(mb,'lock',unlocked):
            with mock.patch.object(support,'patch_code',side_effect=interrupt):
                with self.assertRaisesRegex(RuntimeError,'interrupted'):
                    installation.install(self.root,mb,self.here,self.repair,lambda:True)
            (self.root/'state.json').write_text('changed')
            with self.assertRaisesRegex(RuntimeError,'input changed'):
                installation.install(self.root,mb,self.here,self.repair,lambda:True)
            self.assertEqual((self.root/'state.json').read_text(),'changed')
    def test_interrupted_config_write_recovers_frozen_checksum(self):
        original=installation.write
        def interrupt(path,data):
            original(path,data)
            if path==self.root/'config.json':raise RuntimeError('after config write')
        with mock.patch.object(support,'HERE',self.here),mock.patch.object(mb,'lock',unlocked):
            with mock.patch.object(installation,'write',side_effect=interrupt):
                with self.assertRaisesRegex(RuntimeError,'after config write'):
                    installation.install(self.root,mb,self.here,self.repair,lambda:True)
            self.assertNotEqual(mb.read(self.root/'minibatch_config.json')['sha256'],mb.sha(self.root/'config.json'))
            installation.install(self.root,mb,self.here,self.repair,lambda:True)
        self.assertEqual(mb.read(self.root/'minibatch_config.json')['sha256'],mb.sha(self.root/'config.json'))
        self.assertEqual(mb.read(self.root/'state.json'),self.old)
    def test_active_workers_or_error_block_conversion(self):
        with self.assertRaisesRegex(RuntimeError,'still active'):
            installation.install(self.root,mb,self.here,self.repair,lambda:False)
        mb.atomic(self.root/'ERROR.json',dict(error='failure'))
        with self.assertRaisesRegex(RuntimeError,'Existing workflow'):
            installation.validate_baseline(self.root,mb,self.here)
    def test_altered_frozen_config_rejected(self):
        mb.atomic(self.root/'config.json',dict(self.cfg,rho0=.5))
        with self.assertRaises(RuntimeError):migrate.prepare(self.root,self.settings)
    def test_no_remaining_batch_budget_rejected(self):
        self.old['current']=None
        for a in self.old['arms']:a.update(pass_number=3,batch=1,update=7,status='pass_limit')
        mb.atomic(self.root/'state.json',self.old)
        with self.assertRaisesRegex(RuntimeError,'No unstarted batch'):migrate.prepare(self.root,self.settings)

if __name__=='__main__':unittest.main()
