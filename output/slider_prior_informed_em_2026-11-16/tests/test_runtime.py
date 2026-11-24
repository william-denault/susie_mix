import ast, importlib.util, json, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[3]
CODE=ROOT/'output/slider_prior_informed_em_2026-11-16'
if not CODE.exists():CODE=Path(__file__).resolve().parents[1]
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
