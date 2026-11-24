import ast, importlib.util, json, os, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[3]
CODE=ROOT/'output/slider_prior_informed_em_2026-11-16'
if not CODE.exists():CODE=Path(__file__).resolve().parents[1]
CODE=Path(os.environ.get('INFORMED_RUNTIME_DIR',str(CODE)))
spec=importlib.util.spec_from_file_location('informed_runtime',CODE/'minibatch.py')
mb=importlib.util.module_from_spec(spec);spec.loader.exec_module(mb)

class RuntimeTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='informed-')
        self.project=Path(self.temp.name);self.branch=self.project/'workflows/slider_prior_informed_em'
        self.branch.mkdir(parents=True);self.root=self.project/'results_slide_prior_informed_em';self.root.mkdir()
        self.cfg=dict(source=str(self.project),id='test123',batch_size=300,seed=20261116,workers=298,source_iteration=-1)
        mb.atomic(self.branch/'config.json',self.cfg)
    def tearDown(self):self.temp.cleanup()
    def test_full_cohort_plan(self):
        genes=['G%05d'%i for i in range(18263)]
        rows=mb.make_plan(self.branch,genes)
        self.assertEqual(len(rows),611)
        self.assertEqual((rows[0]['phase'],rows[0]['iteration'],rows[0]['rho']),('bootstrap',0,0))
        for i in range(1,11):
            current=[r for r in rows if r['iteration']==i]
            self.assertEqual(len(current),61);self.assertEqual({r['rho'] for r in current},{.8})
            batches=[(self.branch/r['genes_file']).read_text().splitlines() for r in current]
            self.assertEqual(sorted(sum(batches,[])),genes)
            self.assertEqual(sorted(map(len,batches)),[299]*37+[300]*24)
        self.assertEqual(mb.make_plan(self.branch,genes),rows)
        for r in rows:self.assertEqual((self.branch/r['group']).resolve().parent,self.root)
    def test_isolation_ownership_retention(self):
        old=self.project/'results_slide_prior_em/iteration_000/results';old.mkdir(parents=True)
        (old/'T.rds').write_bytes(b'old')
        mb.assert_owned_iteration(self.branch,0)
        d=self.root/'iteration_000/results';d.mkdir();(d/'T.rds').write_bytes(b'new')
        mb.retire(self.branch,dict(iteration=10),[])
        self.assertEqual((old/'T.rds').read_bytes(),b'old')
        self.assertEqual((d/'T.rds').read_bytes(),b'new')
        (self.root/'iteration_001').mkdir()
        with self.assertRaisesRegex(RuntimeError,'outside this workflow'):mb.assert_owned_iteration(self.branch,1)
    def test_other_slider_controllers_block_submission(self):
        own=mb.names(self.cfg)
        rows=[dict(name=own[0],state='RUNNING'),dict(name='slide_online_c_abcdef',state='RUNNING')]
        self.assertFalse(mb.safe_window(rows,self.cfg))
        self.assertTrue(mb.safe_window(rows[:1],self.cfg))
        self.assertEqual(mb.submission_budget(rows,self.cfg),299)
    def test_python36_syntax_and_hashes(self):
        for p in CODE.glob('*.py'):ast.parse(p.read_text(),feature_version=(3,6))
        mb.verify_code(CODE)
    def test_pending_user_hold_is_idle_but_consumes_quota(self):
        rows=[dict(job='50213600',name='slide_online_c_abcdef',state='PENDING',reason='JobHeldUser',start='N/A'),
              dict(job='50213868',name='susie_AR',state='RUNNING',reason='None',start='N/A'),
              dict(job='50213867',name='susie_Lo',state='RUNNING',reason='None',start='N/A')]
        self.assertTrue(mb.safe_window(rows,self.cfg))
        self.assertEqual(len(rows),3)
        self.assertEqual(mb.submission_budget(rows,self.cfg),299)
        # A subsequent scheduler snapshot after release blocks submission again.
        for state,reason in [('RUNNING','JobHeldUser'),('PENDING','Priority'),
                             ('PENDING','Resources'),('PENDING','JobHeldAdmin')]:
            changed=[dict(rows[0],state=state,reason=reason)]+rows[1:]
            self.assertFalse(mb.safe_window(changed,self.cfg))
    def test_held_legacy_job_does_not_fail_controller(self):
        row=dict(name='slide_inplace_control',state='PENDING',reason='JobHeldUser')
        self.assertEqual(mb.legacy_jobs([row]),[])
        self.assertEqual(mb.legacy_jobs([dict(row,state='RUNNING')]),[dict(row,state='RUNNING')])
    def test_full_queue_still_refuses_with_held_job(self):
        rows=[dict(name='slide_online_c_old',state='PENDING',reason='JobHeldUser')]
        rows += [dict(name='unrelated',state='RUNNING') for i in range(299)]
        self.assertTrue(mb.safe_window(rows,self.cfg))
        with self.assertRaisesRegex(RuntimeError,'300-job budget'):
            mb.submit(self.branch,'controller',rows)
        self.assertFalse((self.branch/'pending_submission.json').exists())
    def test_no_handoff_or_seed_reuse(self):
        self.assertTrue(mb.finish_source(self.branch))
        source=(CODE/'minibatch.py').read_text()
        module=ast.parse(source)
        launch=next(n for n in module.body if isinstance(n,ast.FunctionDef) and n.name=='launch')
        launch_text=ast.get_source_segment(source,launch)
        self.assertNotIn('handoff.begin',launch_text)
        self.assertNotIn('pin(',launch_text)
        self.assertEqual(mb.result_root(self.branch),self.root)

if __name__=='__main__':unittest.main()
