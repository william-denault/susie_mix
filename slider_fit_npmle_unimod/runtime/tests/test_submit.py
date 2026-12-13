"""Single public launcher routing without Slurm or R execution."""
import contextlib
import io
import json
import os
from pathlib import Path
import sqlite3
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

if os.name == 'nt' and 'fcntl' not in sys.modules:
    sys.modules['fcntl'] = types.SimpleNamespace()
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scan'))
import submit as mod


class SubmitTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='home_launcher_', dir=Path.cwd() / 'tmp')
        self.root = Path(self.tmp.name)
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)
        self.tmp.cleanup()

    def run_action(self, action):
        return mod.main([action, '--project', str(self.root)])

    def mark_ready(self, reconciled=True):
        target = self.root / mod.TARGET
        (target / 'scheduler').mkdir(parents=True)
        (target / 'MIGRATION_COMPLETE.rds').write_bytes(b'R completion marker')
        with sqlite3.connect(str(target / 'scheduler/state.sqlite')) as db:
            db.execute('CREATE TABLE meta(name TEXT PRIMARY KEY,value TEXT NOT NULL)')
            db.execute('INSERT INTO meta VALUES (?,?)', ('migration_reconciled', json.dumps(reconciled)))

    def test_status_before_consolidation_does_not_create_current(self):
        self.run_action('status')
        self.assertFalse((self.root / mod.TARGET).exists())
        self.assertFalse((self.root / mod.JOURNAL).exists())

    def test_start_and_resume_route_to_recovery_before_readiness(self):
        with patch.object(mod, 'Recovery') as recovery, patch.object(mod.scheduler, 'main') as scheduled:
            self.run_action('start'); self.run_action('resume')
            self.assertEqual(recovery.return_value.start.call_count, 2)
            scheduled.assert_not_called()

    def test_marker_without_ledger_reconciliation_remains_in_recovery(self):
        self.mark_ready(reconciled=False)
        with patch.object(mod, 'Recovery') as recovery, patch.object(mod.scheduler, 'main') as scheduled:
            self.run_action('status'); self.run_action('resume')
            recovery.return_value.status.assert_called_once()
            recovery.return_value.start.assert_called_once()
            scheduled.assert_not_called()

    def test_ready_home_routes_all_routine_actions_to_scheduler(self):
        self.mark_ready()
        with patch.object(mod.scheduler, 'main', return_value=0) as scheduled, patch.object(mod, 'Recovery') as recovery:
            for action in ('status', 'start', 'resume', 'pause', 'analysis'):
                self.run_action(action)
            self.assertEqual([call[0][0][0] for call in scheduled.call_args_list],
                             ['status', 'resume', 'resume', 'pause', 'analysis'])
            recovery.assert_not_called()

    def test_pause_before_consolidation_is_retained_until_resume(self):
        self.run_action('pause')
        marker = self.root / mod.JOURNAL / 'PAUSE'
        self.assertTrue(marker.exists())
        self.assertFalse((self.root / mod.TARGET).exists())
        with patch.object(mod, 'Recovery'):
            self.run_action('resume')
        self.assertFalse(marker.exists())

    def test_analysis_before_consolidation_explains_required_start(self):
        with self.assertRaisesRegex(RuntimeError, 'run.sh start'):
            self.run_action('analysis')
        self.assertFalse((self.root / mod.TARGET).exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
