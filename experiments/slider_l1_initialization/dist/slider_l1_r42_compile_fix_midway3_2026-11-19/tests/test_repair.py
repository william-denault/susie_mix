import importlib.util
from pathlib import Path
import sys
import tarfile
import unittest
from unittest.mock import patch

BUNDLE=Path(__file__).resolve().parents[1]
BASE=BUNDLE.parent/'slider_l1_susie_native_midway3_2026-11-19'
sys.path.insert(0,str(BASE/'tests'))
import test_runtime as fixture
spec=importlib.util.spec_from_file_location('compiler_repair',str(BUNDLE/'repair.py'))
repair=importlib.util.module_from_spec(spec);spec.loader.exec_module(repair)
r=fixture.r

class CompilerRepairTests(unittest.TestCase):
    setUp=fixture.RepairTests.setUp
    tearDown=fixture.RepairTests.tearDown
    command=fixture.RepairTests.command
    start=fixture.RepairTests.start

    def ready(self):
        self.start();self.rows=[];self.states='101|FAILED\n'
        return patch.object(repair,'native',return_value=r)

    def test_submit_only_compiler_preserves_native_code_config_and_old_fits(self):
        with self.ready():
            old=self.source.parent/'run_2026-11-19/genes/gene_000001';old.mkdir(parents=True)
            (old/'completed.json').write_text('old fit')
            before={p:p.read_bytes() for p in self.root.rglob('*') if p.is_file()}
            repair.start(self.root)
            self.assertEqual(before,{p:p.read_bytes() for p in before})
            self.assertEqual((old/'completed.json').read_text(),'old fit')
            jobs=r.b.jobs(repair.target(self.root));self.assertEqual(len(jobs),1)
            self.assertEqual(jobs[0]['kind'],'compiler');self.assertIn('--mem=16G',jobs[0]['command'])
            self.assertFalse((self.root/'FULL_ENABLED.json').exists())
            self.assertEqual(len(r.b.jobs(self.root)),1)

    def test_repeated_start_does_not_duplicate_active_compiler(self):
        with self.ready():
            repair.start(self.root);before=len(self.calls);repair.start(self.root)
            self.assertEqual(len(self.calls),before)

    def test_active_native_job_blocks(self):
        cfg=self.start()
        with patch.object(repair,'native',return_value=r):
            with self.assertRaisesRegex(RuntimeError,'active jobs'):repair.start(self.root)
        self.assertFalse(repair.target(self.root).exists())

    def test_existing_native_checkpoint_blocks_package_change(self):
        with self.ready():
            p=self.root/'genes/gene_000001/checkpoint.rds';p.parent.mkdir();p.write_bytes(b'preserve fit')
            with self.assertRaisesRegex(RuntimeError,'fits already exist'):repair.start(self.root)
            self.assertEqual(p.read_bytes(),b'preserve fit')

    def test_full_enabled_blocks(self):
        with self.ready():
            (self.root/'FULL_ENABLED.json').write_text('{}')
            with self.assertRaisesRegex(RuntimeError,'Full scan already enabled'):repair.start(self.root)

    def test_dry_run_failure_does_not_submit_compiler(self):
        with self.ready():
            self.fail_dry=True
            with self.assertRaisesRegex(RuntimeError,'dry run rejected'):repair.start(self.root)
            self.assertEqual(r.b.jobs(repair.target(self.root)),[])

    def test_submission_acknowledgement_failure_recovers_without_duplicate(self):
        with self.ready():
            self.ambiguous=True
            with self.assertRaises(Exception):repair.start(self.root)
            self.ambiguous=False;count=len(self.calls);repair.start(self.root)
            self.assertEqual(len(self.calls),count)
            self.assertEqual(len(r.b.jobs(repair.target(self.root))),1)

class SourceTests(unittest.TestCase):
    def test_only_header_includes_change_and_numerical_code_is_identical(self):
        original=BASE/'source/susieRSlidePrior_0.3.0.tar.gz'
        changed=BUNDLE/'source/susieRSlidePrior_0.3.0.tar.gz'
        def files(p):
            with tarfile.open(p) as t:return {m.name:t.extractfile(m).read() for m in t if m.isfile()}
        a,b=files(original),files(changed)
        self.assertEqual(set(b)-set(a),{'susieRSlidePrior/src/rmath_beta_compat.hpp'})
        modified=[]
        for name,data in a.items():
            if data!=b[name]:
                modified.append(name)
                self.assertEqual(data.replace(b'#include <cpp11armadillo.hpp>',b'#include "rmath_beta_compat.hpp"'),b[name])
        self.assertEqual(len(modified),4)
        self.assertEqual(a['susieRSlidePrior/src/Makevars'],b['susieRSlidePrior/src/Makevars'])

if __name__=='__main__':unittest.main(verbosity=2)
