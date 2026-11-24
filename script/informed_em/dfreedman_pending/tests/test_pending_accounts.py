import ast
import contextlib
import copy
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE = Path(os.environ.get('PENDING_ACCOUNT_BUNDLE', 'output/slider_prior_informed_dfreedman_pending_2026-11-17')).resolve()
ADAPTER = BUNDLE.parent / 'slider_prior_informed_dfreedman_2026-11-17'
BASE = BUNDLE.parent / 'slider_prior_informed_online_zero_v2_2026-11-17/runtime'
sys.path.insert(0, str(BUNDLE))
import pending_accounts as p


@contextlib.contextmanager
def unlocked(path):
    yield


class PendingAccountTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='informed-pending-account-')
        self.project = Path(self.temp.name).resolve()
        self.branch = self.project / 'workflows/slider_prior_informed_em'
        self.branch.mkdir(parents=True)
        shutil.copytree(BASE, self.branch / 'code')
        self.adapter = self.branch / 'resource_controls' / p.ADAPTER_TAG
        shutil.copytree(ADAPTER, self.adapter)
        cfg = dict(source=str(self.project), branch=str(self.branch), mode='online_from_zero', rho=.8,
                   batch_size=300, passes=10, poll_seconds=60, workers=298, id='test123',
                   bundle_sha256=hashlib.sha256((BASE / 'SHA256SUMS').read_bytes()).hexdigest())
        (self.branch / 'config.json').write_text(json.dumps(cfg))
        (self.branch / 'INITIALIZED.json').write_text('{}')
        for name in ('model.rds', 'state.rds', 'stages.csv', 'initial_priors.csv', 'progress.csv'):
            (self.branch / name).write_bytes(('preserved ' + name).encode())
        (self.branch / 'frozen_inputs.json').write_text(json.dumps({name: self.sha(self.branch / name)
                          for name in ('config.json', 'model.rds', 'stages.csv')}))
        results = self.project / 'results_slide_prior_informed_em/iteration_000/results'
        results.mkdir(parents=True)
        (results / 'FINISHED.rds').write_bytes(b'completed gene fit')
        self.s, self.mb, unused = p.load_environment(self.branch)
        self.controller, self.worker = self.mb.names(cfg)
        self.register('200', ['G1', 'G2', 'G3', 'G4', 'G5'])
        self.register('198', ['RETRY'])
        self.register('201', ['RETRY'])
        self.rows = [self.row('200_1', 'RUNNING', 'None', '24G'),
                     self.row('200_2', 'PENDING', 'Resources', '24G'),
                     self.row('200_3', 'PENDING', 'JobHeldUser', '24G'),
                     self.row('200_4', 'PENDING', 'JobHeldAdmin', '24G'),
                     self.row('200_5', 'PENDING', 'Priority', '24G', 'pi-dfreedman'),
                     self.row('201_1', 'PENDING', 'Resources', '48G')]
        self.rows += [dict(self.row('100', 'RUNNING', 'None', '16G', 'pi-dfreedman'), name=self.controller),
                      dict(self.row('101', 'PENDING', 'Dependency', '16G', 'pi-dfreedman'), name=self.controller),
                      dict(self.row('9', 'PENDING', 'JobHeldUser', '16G'), name='slide_online_c_other'),
                      dict(self.row('10', 'PENDING', 'Resources', '32G'), name='another_workflow')]
        self.mb.atomic(self.branch / 'last_controller.json', dict(job='101', requested_account='pi-dfreedman',
                  command=['--account=pi-dfreedman', '--dependency=afterany:100', str(self.adapter / 'controller_job')]))
        self.mb.atomic(self.branch / 'heartbeat.json', dict(job='100'))
        self.commands = []
        self.before_hold = None
        self.hold_interrupt = False
        self.fail_update = False
        self.partial_update = False
        self.update_timeout = False
        self.fail_release = False
        self.record = self.branch / 'repairs' / p.TAG

    def tearDown(self):
        self.temp.cleanup()

    def sha(self, path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    def register(self, jid, genes):
        directory = self.branch / 'tasks' / ('task_' + jid)
        directory.mkdir(parents=True)
        task = dict(directory=str(directory), genes=genes, stage=1, input_sha256='preserved')
        self.mb.atomic(directory / 'task.json', task)
        self.mb.atomic(directory / 'submission.json', dict(job=jid, task=task))

    def row(self, jid, state, reason, memory, account='pi-mstephens'):
        return dict(job=jid, array=jid.split('_')[0], name=self.worker, state=state,
                    reason=reason, memory=memory, account=account, start='N/A')

    def get_queue(self):
        return copy.deepcopy(self.rows)

    def by_id(self, jid):
        return next(r for r in self.rows if r['job'] == jid)

    def protected(self):
        return {str(path): self.sha(path) for path in self.project.rglob('*')
                if path.is_file() and 'repairs' not in path.parts}

    def command(self, cmd):
        self.commands.append(cmd)
        self.assertEqual(cmd[0], 'scontrol')
        self.assertIn(cmd[1], ('hold', 'update', 'release'))
        ids = cmd[2][6:].split(',') if cmd[1] == 'update' else cmd[2].split()
        self.assertTrue(all(re.fullmatch(r'\d+_\d+', jid) for jid in ids))
        if cmd[1] == 'hold' and self.before_hold:
            self.before_hold()
        rows = [r for r in self.rows if r['job'] in ids]
        self.assertTrue(all(r['name'] == self.worker for r in rows))
        if cmd[1] == 'hold':
            for row in rows:
                self.assertNotIn(row['reason'], p.HELD)
                row['reason'] = 'JobHeldUser'
            if self.hold_interrupt:
                raise KeyboardInterrupt('simulated interruption after successful hold')
        elif cmd[1] == 'update':
            self.assertEqual(cmd[3:], ['Account=pi-dfreedman'])
            self.assertTrue(all(r['state'] == 'PENDING' and r['reason'] == 'JobHeldUser' for r in rows))
            if not self.fail_update:
                for row in (rows[:1] if self.partial_update else rows):
                    row['account'] = 'pi-dfreedman'
            if self.update_timeout:
                raise subprocess.TimeoutExpired(cmd, 120)
        elif cmd[1] == 'release':
            if not self.fail_release:
                for row in rows:
                    row['reason'] = 'None' if row['state'] == 'RUNNING' else 'Resources'
        failure = (cmd[1] == 'update' and (self.fail_update or self.partial_update)) or (cmd[1] == 'release' and self.fail_release)
        return SimpleNamespace(returncode=int(failure), stdout='', stderr='simulated Slurm failure' if failure else '')

    @contextlib.contextmanager
    def mocks(self):
        with patch.object(p, 'load_environment', return_value=(self.s, self.mb, self.adapter)), \
             patch.object(self.mb, 'lock', side_effect=unlocked), \
             patch.object(self.s, 'queue', side_effect=lambda mb: self.get_queue()), \
             patch.object(self.s, 'command', side_effect=self.command):
            yield

    def assert_released(self):
        self.assertTrue(all(self.mb.read(path)['released'] for path in self.record.glob('holds_*.json')))
        self.assertEqual(self.by_id('200_3')['reason'], 'JobHeldUser')
        self.assertEqual(self.by_id('200_4')['reason'], 'JobHeldAdmin')
        self.assertEqual(self.by_id('9')['reason'], 'JobHeldUser')

    def test_switch_changes_only_pending_account_and_preserves_results_registry_and_controllers(self):
        before = self.protected()
        old = {r['job']: r for r in self.get_queue()}
        with self.mocks():
            p.switch(self.branch)
        self.assertEqual(before, self.protected())
        for row in self.rows:
            expected = old[row['job']]
            if row['job'] in ('200_2', '201_1'):
                expected['account'] = 'pi-dfreedman'
            self.assertEqual(expected, row)
        self.assertEqual(self.mb.read(self.record / 'LAST_RUN.json')['updated'], ['200_2', '201_1'])
        self.assert_released()

    def test_repeat_does_not_resubmit_or_remutate(self):
        with self.mocks():
            p.switch(self.branch)
            count = len(self.commands)
            p.switch(self.branch)
        self.assertEqual(len(self.commands), count)
        self.assert_released()

    def test_task_starts_during_hold_remains_running_under_old_account(self):
        self.before_hold = lambda: self.by_id('200_2').update(state='RUNNING', reason='None')
        with self.mocks():
            p.switch(self.branch)
        row = self.by_id('200_2')
        self.assertEqual((row['state'], row['account'], row['memory'], row['reason']), ('RUNNING', 'pi-mstephens', '24G', 'None'))
        self.assert_released()

    def test_task_completes_before_hold_is_not_updated(self):
        self.before_hold = lambda: setattr(self, 'rows', [r for r in self.rows if r['job'] != '200_2'])
        with self.mocks():
            p.switch(self.branch)
        updates = [cmd[2] for cmd in self.commands if cmd[1] == 'update']
        self.assertEqual(updates, ['JobId=201_1'])
        self.assert_released()

    def test_account_rejection_releases_holds_and_preserves_progress(self):
        before = self.protected()
        self.fail_update = True
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'not confirmed'):
            p.switch(self.branch)
        self.assertEqual(before, self.protected())
        self.assertEqual(self.by_id('200_2')['account'], 'pi-mstephens')
        self.assert_released()

    def test_partial_update_is_journaled_and_repeat_moves_only_remaining(self):
        self.partial_update = True
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'not confirmed'):
            p.switch(self.branch)
        journal = self.mb.read(next(self.record.glob('holds_*.json')))
        self.assertEqual(journal['updated'], ['200_2'])
        self.assert_released()
        self.partial_update = False
        self.commands = []
        with self.mocks():
            p.switch(self.branch)
        self.assertEqual([c[2] for c in self.commands if c[1] == 'update'], ['JobId=201_1'])
        self.assert_released()

    def test_lost_update_ack_is_recovered_without_replaying_already_moved_jobs(self):
        self.update_timeout = True
        with self.mocks(), self.assertRaises(subprocess.TimeoutExpired):
            p.switch(self.branch)
        self.assert_released()
        self.update_timeout = False
        count = len(self.commands)
        with self.mocks():
            p.switch(self.branch)
        self.assertEqual(len(self.commands), count)

    def test_interrupt_after_hold_runs_release_cleanup(self):
        self.hold_interrupt = True
        with self.mocks(), self.assertRaises(KeyboardInterrupt):
            p.switch(self.branch)
        self.assert_released()
        self.assertFalse(any(c[1] == 'update' for c in self.commands))

    def test_release_failure_journal_is_recoverable_without_new_account_changes(self):
        self.fail_release = True
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'Temporary holds remain'):
            p.switch(self.branch)
        self.assertFalse(self.mb.read(next(self.record.glob('holds_*.json')))['released'])
        self.fail_release = False
        self.commands = []
        with self.mocks():
            p.switch(self.branch, release_only=True)
        self.assertEqual([c[1] for c in self.commands], ['release'])
        self.assert_released()

    def test_release_recovery_precedes_controller_validation(self):
        self.fail_release = True
        with self.mocks(), self.assertRaises(RuntimeError):
            p.switch(self.branch)
        self.fail_release = False
        self.rows = [r for r in self.rows if r['name'] != self.controller]
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'No active Freedman controller'):
            p.switch(self.branch)
        self.assert_released()

    def test_already_held_jobs_not_released_when_another_account_update_fails(self):
        self.fail_update = True
        with self.mocks(), self.assertRaises(RuntimeError):
            p.switch(self.branch)
        targeted = ' '.join(' '.join(c) for c in self.commands)
        self.assertNotIn('200_3', targeted)
        self.assertNotIn('200_4', targeted)
        self.assert_released()

    def test_new_manual_hold_between_candidate_scan_and_group_is_skipped(self):
        count = [0]
        def changing_queue():
            count[0] += 1
            if count[0] == 2:
                self.by_id('200_2')['reason'] = 'JobHeldUser'
            return self.get_queue()
        self.record.mkdir(parents=True)
        p.migrate_pending(self.s, self.mb, self.branch, self.record, changing_queue, self.command)
        self.assertEqual(self.by_id('200_2')['reason'], 'JobHeldUser')
        self.assertFalse(any('200_2' in ' '.join(c) for c in self.commands))

    def test_unknown_worker_registry_blocks_before_holds(self):
        self.rows.append(self.row('999_1', 'PENDING', 'Resources', '24G'))
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'Unregistered worker'):
            p.switch(self.branch)
        self.assertFalse(self.commands)

    def test_memory_policy_mismatch_blocks_group_without_resizing(self):
        self.by_id('200_2')['memory'] = '32G'
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'Unexpected worker memory'):
            p.switch(self.branch)
        self.assertFalse(self.commands)

    def test_mib_formatted_memory_is_preserved(self):
        self.by_id('200_2')['memory'] = '24576'
        self.by_id('201_1')['memory'] = '49152M'
        with self.mocks():
            p.switch(self.branch)
        self.assertEqual(self.by_id('200_2')['memory'], '24576')
        self.assertEqual(self.by_id('201_1')['memory'], '49152M')

    def test_bounded_groups_and_only_expanded_ids(self):
        self.register('300', ['EXTRA' + str(i) for i in range(85)])
        self.rows.extend(self.row('300_' + str(i + 1), 'PENDING', 'Resources', '24G') for i in range(85))
        with self.mocks():
            p.switch(self.branch)
        holds = [c[2].split() for c in self.commands if c[1] == 'hold']
        self.assertEqual([len(ids) for ids in holds], [40, 40, 7])
        self.assertEqual(len(self.mb.read(self.record / 'LAST_RUN.json')['updated']), 87)
        self.assert_released()

    def test_controller_wrong_account_blocks_before_mutation(self):
        self.by_id('100')['account'] = 'pi-mstephens'
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'No active Freedman controller'):
            p.switch(self.branch)
        self.assertFalse(self.commands)

    def test_completed_run_and_workflow_error_do_not_move_jobs(self):
        self.mb.atomic(self.branch / 'DONE.json', {})
        with self.mocks():
            p.switch(self.branch)
        self.assertFalse(self.commands)
        (self.branch / 'DONE.json').unlink()
        self.mb.atomic(self.branch / 'ERROR.json', {'original': 'preserve'})
        with self.mocks(), self.assertRaisesRegex(RuntimeError, 'ERROR.json'):
            p.switch(self.branch)
        self.assertEqual(self.mb.read(self.branch / 'ERROR.json'), {'original': 'preserve'})
        self.assertFalse(self.commands)

    def test_installed_adapter_and_scientific_input_checksums_are_verified(self):
        path = self.adapter / 'support.py'
        original = path.read_bytes()
        path.write_bytes(original + b'\n# local change\n')
        with self.assertRaisesRegex(RuntimeError, 'Changed bundle file'):
            p.load_environment(self.branch)
        path.write_bytes(original)
        (self.branch / 'model.rds').write_bytes(b'changed model')
        with self.assertRaises(RuntimeError):
            p.load_environment(self.branch)

    def test_packaged_manifest_python36_syntax_and_zip_integrity(self):
        p.verify(BUNDLE, (BUNDLE / 'SHA256SUMS').read_bytes())
        self.assertEqual((BUNDLE / 'adapter_SHA256SUMS').read_bytes(), (ADAPTER / 'SHA256SUMS').read_bytes())
        ast.parse((BUNDLE / 'pending_accounts.py').read_text(), feature_version=(3, 6))
        archive = BUNDLE.parent / 'slider_prior_informed_dfreedman_pending_rcc_2026-11-17.zip'
        with zipfile.ZipFile(archive) as z:
            self.assertIsNone(z.testzip())
            for info in z.infolist():
                name = info.filename.split('/', 1)[1]
                self.assertEqual(z.read(info), (BUNDLE / name).read_bytes())
                self.assertNotIn(b'\r\n', z.read(info))
                if name == 'start.sh':
                    self.assertEqual(info.external_attr >> 16, 0o100755)


if __name__ == '__main__':
    unittest.main()
