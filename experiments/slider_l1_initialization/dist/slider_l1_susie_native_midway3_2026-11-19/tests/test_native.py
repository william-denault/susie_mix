import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import test_runtime as fixture
import environment_support as environment

r=fixture.r

class NativeTests(unittest.TestCase):
    setUp=fixture.RepairTests.setUp
    tearDown=fixture.RepairTests.tearDown
    command=fixture.RepairTests.command
    start=fixture.RepairTests.start
    prepare=fixture.RepairTests.prepare
    gene_receipt=fixture.RepairTests.gene_receipt

    def test_old_fits_stay_in_separate_directory_and_are_not_completed(self):
        old=self.source.parent/'run_2026-11-19/genes/gene_000001'
        old.mkdir(parents=True)
        (old/'completed.json').write_text('{"old":"completed"}')
        (old/'checkpoint.rds').write_bytes(b'old optimizer tissues')
        before={p:p.read_bytes() for p in old.iterdir()}
        cfg=self.prepare()
        self.assertFalse(r.complete(self.root,1,cfg))
        self.assertFalse((self.root/'genes/gene_000001').exists())
        self.assertEqual(before,{p:p.read_bytes() for p in old.iterdir()})

    def test_legacy_completed_receipt_is_rejected(self):
        cfg=self.prepare();self.gene_receipt(1)
        p=self.root/'genes/gene_000001/completed.json';data=r.b.read(p);data.pop('model');r.atomic(p,data)
        with self.assertRaisesRegex(RuntimeError,'not from this native'):r.complete(self.root,1,cfg)

    def test_legacy_R_receipt_is_rejected(self):
        cfg=self.prepare();self.gene_receipt(1)
        d=self.root/'genes/gene_000001';(d/'completed.json').unlink()
        p=d/'DONE.tsv';p.write_text(p.read_text().replace('susie_slider_L1_EM','legacy_L1_direct_ML'))
        with patch.dict(os.environ,{'SLURM_ARRAY_TASK_ID':'0'}),patch.object(r.subprocess,'check_call') as call:
            with self.assertRaisesRegex(RuntimeError,'Non-SuSiE gene receipt'):
                r.worker(self.root,cfg,dict(indices=[1],attempt=1))
            call.assert_not_called()
        self.assertFalse((d/'completed.json').exists())

    def test_environment_failure_prevents_cache_prepare_and_gene_launch(self):
        cfg=self.start();before=len(self.calls)
        with patch.object(r,'ensure_environment',side_effect=RuntimeError('package probe failed')), \
             patch.object(r.subprocess,'check_call') as call:
            with self.assertRaisesRegex(RuntimeError,'package probe'):r.prepare(self.root,cfg)
            call.assert_not_called()
        self.assertFalse((self.root/'READY.json').exists());self.assertEqual(len(self.calls),before)

    def test_environment_change_prevents_worker_execution(self):
        cfg=self.prepare()
        with patch.object(r,'verify_environment',side_effect=RuntimeError('environment changed')), \
             patch.object(r.subprocess,'check_call') as call:
            with self.assertRaisesRegex(RuntimeError,'environment changed'):
                r.worker(self.root,cfg,dict(indices=[1],attempt=1))
            call.assert_not_called()

class EnvironmentTests(unittest.TestCase):
    def test_certificate_reuse_and_changed_library_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);env=root/'environment';lib=root/'private_library';env.mkdir()
            (lib/'susieRSlidePrior').mkdir(parents=True)
            package=lib/'susieRSlidePrior/DESCRIPTION';package.write_text('Package: susieRSlidePrior\nVersion: 0.3.0\n')
            (root/'config.json').write_text('config')
            (env/'library.path').write_text(str(lib));(env/'synthetic_fit.csv').write_text('converged\nTRUE\n')
            (env/'sessionInfo.txt').write_text('validated session')
            environment.certify_environment(root,r.b)
            with patch.object(environment.subprocess,'check_call') as call:
                environment.ensure_environment(root,r.b);call.assert_not_called()
            package.write_text('different implementation')
            with self.assertRaisesRegex(RuntimeError,'environment changed'):environment.verify_environment(root,r.b)

    def test_failed_probe_never_certified(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            with patch.object(environment.subprocess,'check_call',side_effect=RuntimeError('probe failed')):
                with self.assertRaisesRegex(RuntimeError,'probe failed'):environment.ensure_environment(root,r.b)
            self.assertFalse((root/'environment/ENV_READY.json').exists())

if __name__=='__main__':unittest.main(verbosity=2)
