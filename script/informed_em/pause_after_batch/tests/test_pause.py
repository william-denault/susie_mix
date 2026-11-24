import copy
import hashlib
import io
import contextlib
import shutil
import sys
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

BUNDLE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BUNDLE))
import support as s
import pause as p
from fixture import AccountTests


class PauseTests(unittest.TestCase):
    def setUp(self):
        self.f = AccountTests(methodName='runTest')
        self.f.setUp()
        self.mb = self.f.mb
        self.branch = self.f.branch
        original = BUNDLE.parent / 'slider_prior_informed_dfreedman_2026-11-17'
        shutil.copytree(original, self.branch / 'resource_controls' / s.TAG)
        self.d = self.f.receipts.parent
        (self.d / 'input.rds').write_bytes(b'frozen active batch input')
        (self.branch / 'plan').mkdir()
        (self.branch / 'plan/batch1.txt').write_text('G1\nG2\nG3\nG4\nG5\n')
        (self.branch / 'plan/batch2.txt').write_text('NEXT\n')
        self.nextdir = self.d.parent / 'batch_002'
        self.mb.writecsv(self.branch / 'stages.csv', [
            dict(stage=1,iteration=0,batch=1,phase='minibatch',directory=str(self.d),genes_file='plan/batch1.txt'),
            dict(stage=2,iteration=0,batch=2,phase='minibatch',directory=str(self.nextdir),genes_file='plan/batch2.txt')])
        frozen = self.mb.read(self.branch / 'frozen_inputs.json')
        frozen['stages.csv'] = s.sha(self.branch / 'stages.csv')
        self.mb.atomic(self.branch / 'frozen_inputs.json', frozen)

    def tearDown(self):
        self.f.tearDown()

    def arm(self):
        with self.f.mocks():
            p.install(self.branch)

    def finish(self):
        for name in ('commit.rds', 'prior_after.csv', 'history.csv'):
            (self.d / name).write_bytes(b'completed validated batch')
        (self.branch / 'latest_priors.csv').write_bytes(b'updated prior')
        (self.branch / 'state.rds').write_bytes(b'new committed state')
        self.mb.writecsv(self.branch / 'progress.csv', [dict(stage=1)])

    def test_install_preserves_all_workers_and_scientific_files(self):
        before = self.f.protected()
        workers = self.f.other_jobs()
        self.arm()
        self.assertEqual(before, self.f.protected())
        self.assertEqual(workers, self.f.other_jobs())
        self.assertEqual([c for c in self.f.commands if c[0]=='scancel'], [['scancel','101'], ['scancel','100']])
        request = self.mb.read(p.record(self.branch) / 'REQUEST.json')
        self.assertEqual(request['target_stage'], 1)
        self.assertIn('--account=pi-dfreedman', self.f.commands[-1])
        self.assertIn('--mem=16384', self.f.commands[-1])
        self.assertIn(str(self.branch / 'resource_controls' / p.TAG / 'controller_job'), self.f.commands[-1])

    def test_repeat_arm_does_not_extend_target_or_duplicate(self):
        self.arm()
        before = copy.deepcopy(self.f.commands)
        self.arm()
        self.assertEqual(self.f.commands, before)
        self.assertEqual(self.mb.read(p.record(self.branch) / 'REQUEST.json')['target_stage'], 1)

    def test_commit_stops_before_immediate_next_batch_loop(self):
        self.arm()
        with patch.object(self.mb, 'control_once', side_effect=lambda branch:self.finish()) as once, \
             patch.object(self.mb.time, 'sleep', side_effect=AssertionError('must stop after commit')):
            p.bounded_control(self.mb, self.branch)
        self.assertEqual(once.call_count, 1)
        self.assertTrue((p.record(self.branch) / 'PAUSED.json').exists())
        self.assertFalse(self.nextdir.exists())
        self.assertFalse((self.branch / 'ERROR.json').exists())
        self.assertFalse((self.branch / 'DONE.json').exists())

    def test_incomplete_batch_keeps_polling_until_commit(self):
        self.arm()
        calls = []
        def tick(branch):
            calls.append(branch)
            if len(calls)==2:self.finish()
        with patch.object(self.mb, 'control_once', side_effect=tick), patch.object(self.mb.time, 'sleep') as sleep:
            p.bounded_control(self.mb, self.branch)
        self.assertEqual(len(calls), 2)
        sleep.assert_called_once_with(60)
        self.assertTrue((p.record(self.branch) / 'PAUSED.json').exists())

    def test_successor_exits_without_any_control_once_or_submit(self):
        self.arm(); self.finish()
        with patch.object(self.mb, 'control_once', side_effect=AssertionError('successor must not prepare next batch')), \
             patch.object(self.mb, 'submit', side_effect=AssertionError('no submissions')):
            p.bounded_control(self.mb, self.branch)
            p.bounded_control(self.mb, self.branch)
        self.assertTrue((p.record(self.branch) / 'PAUSED.json').exists())

    def test_rotation_successor_uses_same_pause_adapter(self):
        self.arm()
        with self.f.mocks():
            self.mb.ensure_controller_successor(self.branch,'300')
        cmd = self.f.commands[-1]
        self.assertIn('--dependency=afterany:300',cmd)
        self.assertIn(str(self.branch/'resource_controls'/p.TAG/'controller_job'),cmd)
        self.assertIn('--account=pi-dfreedman',cmd)

    def test_interrupted_commit_uses_original_recovery_before_pausing(self):
        self.arm()
        (self.d / 'commit.rds').write_bytes(b'atomic commit exists; history not yet published')
        modes = []
        def rrun(branch, mode, *args):
            modes.append(mode)
            if mode=='history': self.finish()
        with self.f.mocks(), patch.dict(self.mb.os.environ, {'SLURM_JOB_ID':'300'}), \
             patch.object(self.mb, 'ensure_controller_successor'), patch.object(self.mb, 'rrun', side_effect=rrun):
            p.bounded_control(self.mb, self.branch)
        self.assertEqual(modes, ['commit','history'])
        self.assertTrue((p.record(self.branch) / 'PAUSED.json').exists())

    def test_history_failure_is_not_a_successful_pause(self):
        self.arm()
        with patch.object(self.mb, 'control_once', side_effect=RuntimeError('history write failed')), self.assertRaisesRegex(RuntimeError, 'history'):
            p.bounded_control(self.mb, self.branch)
        self.assertFalse((p.record(self.branch) / 'PAUSED.json').exists())

    def test_existing_error_is_preserved_and_blocks_pause(self):
        (self.branch / 'ERROR.json').write_text('{"error":"investigate"}')
        with self.f.mocks(), self.assertRaisesRegex(RuntimeError,'ERROR.json'):
            p.install(self.branch)
        self.assertFalse(self.f.commands)
        self.assertEqual((self.branch / 'ERROR.json').read_text(), '{"error":"investigate"}')

    def test_slurm_preflight_failure_leaves_every_job(self):
        self.f.fail_preflight = True
        before = self.f.get_queue()
        with self.f.mocks(), self.assertRaisesRegex(RuntimeError,'preflight'):
            p.install(self.branch)
        self.assertEqual(before, self.f.get_queue())
        self.assertFalse(any(c[0]=='scancel' for c in self.f.commands))

    def test_completed_boundary_pauses_without_new_batch_or_controller(self):
        self.finish()
        self.arm()
        self.assertTrue((p.record(self.branch) / 'PAUSED.json').exists())
        self.assertEqual(self.mb.read(p.record(self.branch) / 'REQUEST.json')['target_stage'], 1)
        self.assertFalse(any(c[0]=='sbatch' and '--test-only' not in c for c in self.f.commands))

    def test_24g_first_attempt_48g_retry_policy_retained(self):
        self.arm()
        self.assertEqual(s.task_memory(self.branch, dict(stage=1,genes=['NEW']),mb=self.mb), 24576)
        self.assertEqual(s.task_memory(self.branch, dict(stage=1,genes=['RETRY']),mb=self.mb), 49152)

    def test_resume_uses_original_adapter_in_separate_process(self):
        self.arm(); self.finish()
        value = p.request(self.mb,self.branch)
        p.mark_paused(self.mb,self.branch,value)
        with patch.object(s, 'load_runtime', return_value=self.mb), patch.object(s.subprocess, 'check_call') as call:
            p.resume(self.branch)
        self.assertEqual(call.call_args[0][0], [sys.executable, str(self.branch/'resource_controls'/s.TAG/'install.py'), '--branch', str(self.branch)])
        self.assertTrue((p.record(self.branch) / 'RESUMED.json').exists())
        before = len(self.f.commands)
        with self.f.mocks(), self.assertRaisesRegex(RuntimeError,'already resumed'):
            p.install(self.branch)
        self.assertEqual(len(self.f.commands),before)

    def test_cannot_resume_before_pause_or_reuse_past_target(self):
        self.arm()
        with patch.object(s,'load_runtime',return_value=self.mb), self.assertRaisesRegex(RuntimeError,'Wait for PAUSED'):
            p.resume(self.branch)
        self.mb.writecsv(self.branch/'progress.csv',[dict(stage=2)])
        with self.assertRaisesRegex(RuntimeError,'advanced beyond'):
            p.request(self.mb,self.branch)

    def test_midway3_host_rejected_before_actions(self):
        with patch.object(p.socket,'gethostname',return_value='midway3-login1'), self.assertRaisesRegex(RuntimeError,'Midway2'):
            p.main()
        self.assertFalse(self.f.commands)

    def test_manifest_and_zip_match(self):
        s.verify_self()
        archive = BUNDLE.parent/'slider_prior_informed_pause_after_batch_rcc_2026-11-17.zip'
        with zipfile.ZipFile(archive) as z:
            self.assertIsNone(z.testzip())
            for item in z.infolist():
                file = BUNDLE/item.filename.split('/',1)[1]
                self.assertEqual(z.read(item),file.read_bytes())


if __name__=='__main__':
    unittest.main()
