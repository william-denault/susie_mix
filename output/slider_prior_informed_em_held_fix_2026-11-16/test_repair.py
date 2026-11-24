import ast, contextlib, hashlib, importlib.util, json, shutil, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BASE=ROOT/'output/slider_prior_informed_em_2026-11-16'
if not BASE.exists():BASE=HERE.parent/'slider_prior_informed_em_2026-11-16'
spec=importlib.util.spec_from_file_location('held_repair',HERE/'repair.py')
r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)

class RepairTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='informed-held-')
        self.project=Path(self.tmp.name)/'project';self.project.mkdir()
        self.bundle=Path(self.tmp.name)/'launch';shutil.copytree(BASE,self.bundle,ignore=shutil.ignore_patterns('__pycache__'))
        self.branch=self.project/'workflows/slider_prior_informed_em';self.branch.mkdir(parents=True)
        shutil.copytree(BASE,self.branch/'code',ignore=shutil.ignore_patterns('__pycache__'))
        (self.branch/'source_model.rds').write_bytes(b'frozen cohort model')
        (self.branch/'source_priors.csv').write_bytes(b'tissue names')
        self.cfg=dict(schema=1,source=str(self.project),branch=str(self.branch),source_iteration=-1,
            rho=.8,passes=10,batch_size=300,full_steps=0,seed=20261116,workers=298,id='testid',
            bundle_sha256=r.sha(BASE/'SHA256SUMS'),source_model_sha256=r.sha(self.branch/'source_model.rds'),
            source_priors_sha256=r.sha(self.branch/'source_priors.csv'))
        r.atomic(self.branch/'config.json',r.encode(self.cfg))
        self.old=self.project/'results_slide_prior_em';self.old.mkdir();(self.old/'sentinel').write_bytes(b'old results')
        self.mb=r.module(HERE/'minibatch.py')
        self.rows=[dict(job='50213600',name='slide_online_c_old',state='PENDING',reason='JobHeldUser',start='N/A')]
    def tearDown(self):self.tmp.cleanup()
    def install(self):
        with patch.object(r,'module',return_value=self.mb),patch.object(self.mb,'lock',return_value=contextlib.nullcontext()):
            r.install(self.project,self.bundle,queue_reader=lambda:self.rows)
    def test_patches_both_copies_and_identity_only(self):
        self.install()
        new=r.read(self.branch/'config.json');expected=dict(self.cfg,bundle_sha256=r.sha(HERE/'updated_SHA256SUMS'))
        self.assertEqual(new,expected)
        for folder in (self.bundle,self.branch/'code'):
            r.verify_manifest(folder,(HERE/'updated_SHA256SUMS').read_bytes())
        self.assertEqual((self.old/'sentinel').read_bytes(),b'old results')
        self.assertFalse((self.branch/'last_controller.json').exists())
        self.assertTrue((self.branch/'repairs'/r.TAG/'COMPLETE.json').exists())
        self.install()
        self.assertEqual(r.read(self.branch/'config.json'),new)
    def test_resume_each_interrupted_target_write(self):
        original=r.atomic
        targets=[self.bundle/'minibatch.py',self.bundle/'SHA256SUMS',self.branch/'code/minibatch.py',
                 self.branch/'code/SHA256SUMS',self.branch/'config.json']
        # Interruption before each remaining write; the same journal resumes.
        for target in targets:
            def interrupted(p,data):
                if Path(p)==target:raise RuntimeError('Simulated interruption')
                original(p,data)
            with patch.object(r,'atomic',side_effect=interrupted):
                with self.assertRaisesRegex(RuntimeError,'Simulated interruption'):self.install()
        self.install()
        self.assertEqual(r.read(self.branch/'config.json')['bundle_sha256'],r.sha(HERE/'updated_SHA256SUMS'))
    def test_refuses_running_and_pending_own_jobs(self):
        for state in ('RUNNING','PENDING'):
            self.rows=[dict(name=self.mb.names(self.cfg)[0],state=state)]
            with self.assertRaisesRegex(RuntimeError,'queued/running'):self.install()
        self.assertEqual(r.sha(self.bundle/'SHA256SUMS'),self.cfg['bundle_sha256'])
    def test_refuses_existing_state_or_ambiguous_submission(self):
        for name in ('state.rds','last_controller.json','pending_submission.json','ERROR.json'):
            p=self.branch/name;p.write_bytes(b'present')
            with self.assertRaisesRegex(RuntimeError,'original waiting launch'):self.install()
            p.unlink()
    def test_refuses_iteration_outputs_and_changed_cohort(self):
        d=self.project/'results_slide_prior_informed_em/iteration_000';d.mkdir(parents=True)
        with self.assertRaisesRegex(RuntimeError,'iteration folders'):self.install()
        d.rmdir()
        (self.branch/'source_model.rds').write_bytes(b'changed')
        with self.assertRaisesRegex(RuntimeError,'cohort copy changed'):self.install()
    def test_refuses_foreign_runtime_file(self):
        (self.branch/'code/engine.R').write_text('changed')
        with self.assertRaisesRegex(RuntimeError,'changed file'):self.install()
    def test_lock_blocks_waiting_launcher(self):
        with patch.object(r,'module',return_value=self.mb),patch.object(self.mb,'lock',side_effect=BlockingIOError):
            with self.assertRaises(BlockingIOError):r.install(self.project,self.bundle,queue_reader=lambda:self.rows)
        self.assertFalse((self.branch/'repairs'/r.TAG/'plan.json').exists())
    def test_only_two_scheduler_functions_changed(self):
        a=ast.parse((BASE/'minibatch.py').read_text());b=ast.parse((HERE/'minibatch.py').read_text())
        self.assertEqual(len(a.body),len(b.body))
        differences=[]
        for old,new in zip(a.body,b.body):
            if ast.dump(old)!=ast.dump(new):differences.append(getattr(old,'name','<module>'))
        self.assertEqual(differences,['legacy_jobs','safe_window'])

if __name__=='__main__':unittest.main()
