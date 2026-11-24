import ast
import contextlib
import copy
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE = Path('output/slider_prior_informed_midway3_packages_2026-11-17').resolve()
sys.path.insert(0, str(BUNDLE))
import smoke as s


@contextlib.contextmanager
def unlocked(path):
    yield


class SmokeTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='midway3-smoke-')
        self.root = Path(self.temp.name).resolve()
        self.project = self.root / 'project'
        self.branch = self.project / 'workflows/slider_prior_informed_em'
        self.branch.mkdir(parents=True)
        shutil.copytree(BUNDLE / 'runtime', self.branch / 'code')
        self.work = self.root / 'scratch/smoke'
        self.source_cfg = dict(branch=str(self.branch), source=str(self.project),
                               mode='online_from_zero', rho=.8,
                               bundle_sha256=s.sha(self.branch / 'code/SHA256SUMS'))
        s.atomic(self.branch / 'config.json', self.source_cfg)
        (self.branch / 'model.rds').write_bytes(b'frozen model')
        (self.branch / 'state.rds').write_bytes(b'active scientific state')
        (self.branch / 'progress.csv').write_bytes(b'stage\n1\n')
        s.atomic(self.branch / 'frozen_inputs.json', {name:s.sha(self.branch / name)
                 for name in ('config.json', 'model.rds')})
        self.calls = []
        self.serial = 100
        self.reject = False
        self.timeout = False
        self.states = '101_1|COMPLETED\n101_2|OUT_OF_MEMORY\n101_3|TIMEOUT\n'

    def tearDown(self):
        self.temp.cleanup()

    def protected(self):
        return {str(p):s.sha(p) for p in self.project.rglob('*') if p.is_file()}

    def command(self, args):
        self.calls.append(args)
        self.assertIn(args[0], ('sbatch', 'sacct'))
        if args[0] == 'sacct':
            return SimpleNamespace(returncode=0, stdout=self.states, stderr='')
        self.assertIn('--partition=caslake', args)
        self.assertIn('--account=pi-dfreedman', args)
        self.assertIn('--cpus-per-task=' + ('2' if any(a.endswith('/setup_job') or a.endswith('\\setup_job') for a in args) else '1'), args)
        if '--test-only' in args:
            return SimpleNamespace(returncode=int(self.reject), stdout='', stderr='invalid account' if self.reject else '')
        if self.timeout:
            raise subprocess.TimeoutExpired(args,120)
        jid = str(self.serial)
        self.serial += 1
        return SimpleNamespace(returncode=0, stdout=jid+'\n', stderr='')

    @contextlib.contextmanager
    def mocks(self):
        with patch.object(s.socket, 'gethostname', return_value='midway3-login1'), \
             patch.object(s, 'lock', side_effect=unlocked), patch.object(s, 'command', side_effect=self.command):
            yield

    def ready(self):
        s.start(self.branch, self.work, 'R/4.2.0')
        (self.work / 'ENVIRONMENT_PASS.txt').write_text('PASS')
        (self.work / 'genes.csv').write_text('index,gene\n1,A\n2,T\n3,C\n')

    def test_start_submits_only_setup_and_preserves_active_run(self):
        before = self.protected()
        with self.mocks():
            s.start(self.branch, self.work, 'R/4.2.0')
        self.assertEqual(before, self.protected())
        self.assertEqual(len(self.calls),2)
        self.assertIn('--test-only',self.calls[0])
        self.assertIn('--mem=16G',self.calls[1])
        self.assertFalse(any('--array=' in arg for cmd in self.calls for arg in cmd))

    def test_repeat_start_does_not_duplicate(self):
        with self.mocks():
            s.start(self.branch,self.work,'R/4.2.0')
            count=len(self.calls)
            s.start(self.branch,self.work,'R/4.2.0')
        self.assertEqual(count,len(self.calls))

    def test_midway2_rejected_before_output_or_submission(self):
        with patch.object(s.socket,'gethostname',return_value='midway2-login1'), self.assertRaisesRegex(RuntimeError,'Midway3'):
            s.start(self.branch,self.work,'R/4.2.0')
        self.assertFalse(self.work.exists())

    def test_source_corruption_blocks_before_submission(self):
        (self.branch / 'code/engine.R').write_text('changed')
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'Changed or missing'):
            s.start(self.branch,self.work,'R/4.2.0')
        self.assertFalse(self.calls)

    def test_model_corruption_blocks_before_submission(self):
        (self.branch / 'model.rds').write_bytes(b'changed')
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'Frozen input changed'):
            s.start(self.branch,self.work,'R/4.2.0')
        self.assertFalse(self.calls)

    def test_output_inside_project_rejected(self):
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'outside the active'):
            s.start(self.branch,self.project/'new-smoke','R/4.2.0')
        self.assertFalse(self.calls)

    def test_dry_run_rejection_submits_nothing(self):
        self.reject=True
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'Slurm rejected'):
            s.start(self.branch,self.work,'R/4.2.0')
        self.assertEqual(len(self.calls),1)
        self.assertFalse((self.work/'setup_submission_pending.json').exists())

    def test_ambiguous_submission_preserved_and_not_replayed(self):
        self.timeout=True
        with self.mocks(),self.assertRaises(subprocess.TimeoutExpired):
            s.start(self.branch,self.work,'R/4.2.0')
        self.assertTrue((self.work/'setup_submission_pending.json').exists())
        count=len(self.calls)
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'Unresolved submission'):
            s.start(self.branch,self.work,'R/4.2.0')
        self.assertEqual(len(self.calls),count)

    def test_no_gene_submission_before_environment_pass(self):
        with self.mocks():
            s.start(self.branch,self.work,'R/4.2.0')
            count=len(self.calls)
            with self.assertRaisesRegex(RuntimeError,'Environment check'):
                s.submit_fits(self.work)
        self.assertEqual(len(self.calls),count)

    def test_three_24g_tasks_after_setup_no_duplicates_or_active_mutation(self):
        before=self.protected()
        with self.mocks():
            self.ready()
            s.submit_fits(self.work)
            count=len(self.calls)
            s.submit_fits(self.work)
        self.assertEqual(before,self.protected())
        self.assertEqual(len(self.calls),count)
        self.assertIn('--array=1,2,3%3',self.calls[-1])
        self.assertIn('--mem=24G',self.calls[-1])

    def test_oom_only_retry_48g_and_no_repeat(self):
        with self.mocks():
            self.ready();s.submit_fits(self.work);s.retry_oom(self.work)
            sbatch=[c for c in self.calls if c[0]=='sbatch']
            self.assertIn('--mem=48G',sbatch[-1]);self.assertIn('--array=2%3',sbatch[-1])
            count=len(sbatch);s.retry_oom(self.work)
            self.assertEqual(len([c for c in self.calls if c[0]=='sbatch']),count)

    def test_retry_waits_for_original_running_tasks(self):
        self.states='101_1|RUNNING\n101_2|OUT_OF_MEMORY\n101_3|COMPLETED\n'
        with self.mocks():
            self.ready();s.submit_fits(self.work)
            count=len([c for c in self.calls if c[0]=='sbatch'])
            with self.assertRaisesRegex(RuntimeError,'Wait for all three'):
                s.retry_oom(self.work)
            self.assertEqual(len([c for c in self.calls if c[0]=='sbatch']),count)

    def test_timeout_not_retried_and_completed_summary_protected(self):
        with self.mocks():
            self.ready();s.submit_fits(self.work)
            (self.work/'summary_2.csv').write_text('already validated')
            count=len([c for c in self.calls if c[0]=='sbatch'])
            s.retry_oom(self.work)
            self.assertEqual(len([c for c in self.calls if c[0]=='sbatch']),count)

    def test_worker_never_calls_production_python_or_commit(self):
        for name in ('setup_job','fit_job'):
            text=(BUNDLE/name).read_text()
            self.assertNotIn('minibatch.py',text)
            self.assertNotIn(' commit ',text)
            self.assertIn('OPENBLAS_NUM_THREADS=1',text)
            self.assertIn('SLURM_JOB_ACCOUNT',text)
        self.assertNotIn('install.packages',(BUNDLE/'smoke.R').read_text())

    def test_packaged_checksums_zip_and_syntax(self):
        s.verify_bundle()
        ast.parse((BUNDLE/'smoke.py').read_text(),feature_version=(3,6))
        archive=BUNDLE.parent/'slider_prior_informed_midway3_packages_rcc_2026-11-17.zip'
        with zipfile.ZipFile(archive) as z:
            self.assertIsNone(z.testzip())
            for item in z.infolist():
                path=BUNDLE/item.filename.split('/',1)[1]
                self.assertEqual(z.read(item),path.read_bytes())
                if path.parent==BUNDLE and (path.suffix=='.sh' or path.name.endswith('_job')):
                    self.assertEqual(item.external_attr>>16,0o100755)
                    self.assertNotIn(b'\r\n',z.read(item))


if __name__=='__main__':
    unittest.main()
