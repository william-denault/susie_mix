"""Migration orchestration with deterministic Slurm/R mocks; no RCC access."""
import contextlib
import csv
import importlib.util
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

if os.name == 'nt':
    sys.modules['fcntl'] = types.SimpleNamespace()
scan = Path(__file__).resolve().parents[1] / 'scan'
sys.path.insert(0, str(scan))
import recovery as mod


def csv_write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class LegacyConnection(sqlite3.Connection):
    """Exercise the RCC API surface while retaining a real SQLite engine."""
    def __getattribute__(self, name):
        if name == 'backup':
            raise AttributeError("'sqlite3.Connection' object has no attribute 'backup'")
        return super().__getattribute__(name)


class RecoveryTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='migration_', dir=Path.cwd() / 'tmp')
        self.root = Path(self.tmp.name)
        self.now = 1796814000.
        self.calls, self.queue_rows, self.held = [], [], set()
        self.accounts = {'700': ('old_controller', 'COMPLETED'), '701': ('old_unimodal', 'REQUEUED')}
        self.repaired = False
        self.token = 'a' * 32
        self.env = patch.dict(os.environ, dict(NS_MAX_JOBS='300', NS_MAX_ATTEMPTS='3', NS_MEMORY_MIB='24576',
                                             NS_USER_JOB_LIMIT='1000', NS_ANALYSIS_TASKS='1-8%2',
                                             SLURM_ACCOUNT='pi-dfreedman', SLURM_JOB_ID='900'))
        self.env.start()
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

        @contextlib.contextmanager
        def fake_lock(path):
            path = str(path)
            if path in self.held:
                raise RuntimeError('Duplicate fixture lock')
            self.held.add(path)
            try:
                yield
            finally:
                self.held.remove(path)
        self.lock_patch = patch.object(mod, 'exclusive', fake_lock)
        self.lock_patch.start()
        s = mod.Scheduler(self.root, self.runner, lambda: self.now)
        s.put('run_id', 'fixture')
        with s.db:
            s.db.execute("INSERT INTO tasks(key,kind,index_num,method,status,attempts,job_token) VALUES ('npmle:000001','gene',1,'npmle','complete',1,NULL)")
            s.db.execute("INSERT INTO tasks(key,kind,index_num,method,status,attempts,job_token) VALUES ('unimodal:000001','gene',1,'unimodal','ambiguous',1,'gene-token')")
            s.db.execute("INSERT INTO tasks(key,kind,index_num,status) VALUES ('check','check',0,'complete')")
            for i in range(1, 9):
                s.db.execute("INSERT INTO tasks(key,kind,index_num,status) VALUES (?,'analysis',?,'complete')", ('analysis:%d' % i, i))
            for token, task, kind, name, jobid, state in (
                    ('controller-token', None, 'controller', 'old_controller', '700', 'active'),
                    ('gene-token', 'unimodal:000001', 'gene', 'old_unimodal', '701', 'ambiguous')):
                s.db.execute('INSERT INTO jobs(token,task_key,kind,name,job_id,state,submitted,missing_since) VALUES (?,?,?,?,?,?,?,?)',
                             (token, task, kind, name, jobid, state, self.now - 86400, self.now - 80000))
        s.db.close()
        target = self.root / mod.TARGET
        (target / 'manifest.rds').write_bytes(b'unchanged R fixture source manifest')
        result = target / 'npmle/iteration_001/results/gene_000001.rds'
        result.parent.mkdir(parents=True)
        result.write_bytes(b'completed fit bytes must stay identical')
        target.rename(self.root / mod.SOURCE)
        home = self.root / mod.HOME
        (home / 'manifest.rds').write_bytes(b'original strict scan manifest')
        legacy = home / 'npmle/iteration_001/results/gene_000001.rds'
        legacy.parent.mkdir(parents=True)
        legacy.write_bytes(b'original strict fit retained in archive')
        (home / 'runtime').mkdir()
        (home / 'runtime/fixture.txt').write_bytes(b'installed runtime')
        (home / 'run.sh').write_bytes(b'installed launcher')
        self.recovery = mod.Recovery(self.root, self.runner, lambda: self.now, lambda sec: None)

    def tearDown(self):
        self.lock_patch.stop()
        self.output.__exit__(None, None, None)
        self.env.stop()
        import gc
        gc.collect()
        self.tmp.cleanup()

    def runner(self, args):
        args = list(map(str, args))
        self.calls.append(args)
        if args[0] == 'squeue':
            return '\n'.join('%s|%s|%s|None' % (r['id'], r['name'], r['state']) for r in self.queue_rows)
        if args[0] == 'sacct':
            ids = args[args.index('-j') + 1].split(',') if '-j' in args else list(self.accounts)
            name_filter = next((x.split('=', 1)[1] for x in args if x.startswith('--name=')), None)
            rows = []
            for jobid in ids:
                if jobid not in self.accounts:
                    continue
                name, state = self.accounts[jobid]
                if name_filter and name_filter != name:
                    continue
                if 'JobName%128' in ''.join(args):
                    rows.append('|'.join((jobid, name, state, '0:0', '2026-12-06T12:00:00', '2026-12-06T12:00:00', '2026-12-06T12:00:07')))
                else:
                    rows.append('|'.join((jobid, state, '0:0')))
            return '\n'.join(rows)
        if args[0] == 'Rscript':
            if args[2].endswith('migrate.R'):
                source, target = self.root / mod.SOURCE, self.root / mod.TARGET
                home = self.root / mod.HOME
                initial = home / 'archive/initial_scan'
                for item in list(home.iterdir()):
                    if item.name not in ('runtime', 'run.sh', 'archive', 'current', 'maintenance', 'summaries'):
                        initial.mkdir(parents=True, exist_ok=True)
                        item.rename(initial / item.name)
                if source.exists():
                    source.rename(target)
                (target / 'MIGRATION_COMPLETE.rds').write_bytes(b'R-validated')
                csv_write(target / 'scheduler/config.csv', [dict(run_id='fixture', n_genes=1, n_tasks=2)])
                csv_write(target / 'scheduler/tasks.csv', [dict(key=m + ':000001', index=1, method=m, gene='G1',
                          complete='TRUE' if m == 'npmle' or self.repaired else 'FALSE') for m in ('npmle', 'unimodal')])
            return ''
        if args[0] == 'sbatch':
            journal = json.loads((self.root / mod.JOURNAL / 'latest.json').read_text())
            self.assertEqual(journal['state'], 'submitting')
            self.assertFalse((self.root / mod.TARGET).exists())
            self.queue_rows = [dict(id='900', name=journal['name'], state='PENDING')]
            return '900;fixture'
        raise AssertionError(args)

    def journal(self):
        area = self.root / mod.JOURNAL
        attempt = area / 'attempts' / self.token
        attempt.mkdir(parents=True)
        mod.atomic_json(area / 'latest.json', dict(token=self.token, name='snuhome_recovery_fixture', submitted=self.now - 30,
                                                 job_id='900', state='submitted'))
        return attempt

    def job(self):
        return mod.read_ledger(self.root / mod.SOURCE)['jobs'][1]

    def records(self, *states):
        return [dict(id='701', name='old_unimodal', state=state) for state in states]

    def test_requeued_requires_absence_grace_and_no_active_duplicates(self):
        job = self.job()
        proof = mod.classify(job, self.records('REQUEUED', 'CANCELLED'), [[], []], self.now)
        self.assertEqual(proof['reason'], 'orphan_requeued')
        for records in ([], self.records('REQUEUED', 'RUNNING'), self.records('REQUEUED', 'UNKNOWN')):
            with self.assertRaises(RuntimeError):
                mod.classify(job, records, [[], []], self.now)
        young = dict(job, missing_since=self.now - 100)
        with self.assertRaises(RuntimeError):
            mod.classify(young, self.records('REQUEUED'), [[], []], self.now)
        live = dict(id='999', base='999', name=job['name'], state='RUNNING')
        with self.assertRaises(RuntimeError):
            mod.classify(job, self.records('REQUEUED'), [[], [live]], self.now)

    def test_submission_is_journaled_and_duplicate_start_does_not_submit(self):
        self.assertEqual(self.recovery.start(), '900')
        self.assertEqual(self.recovery.start(), '900')
        self.assertEqual(sum(x[0] == 'sbatch' for x in self.calls), 1)
        self.assertTrue((self.root / mod.SOURCE).exists())
        self.assertFalse((self.root / mod.TARGET).exists())

    def test_conflicting_destination_is_refused_without_submission(self):
        (self.root / mod.TARGET).mkdir()
        with self.assertRaises(RuntimeError):
            self.recovery.start()
        self.assertFalse(any(x[0] == 'sbatch' for x in self.calls))

    def test_active_accounting_omitted_from_queue_prevents_rename(self):
        self.journal()
        self.accounts['701'] = ('old_unimodal', 'RUNNING')
        with self.assertRaisesRegex(RuntimeError, 'Nonterminal'):
            self.recovery.control(self.token)
        self.assertTrue((self.root / mod.SOURCE).exists())
        self.assertFalse((self.root / mod.TARGET).exists())
        self.assertFalse(any(x[0] == 'Rscript' for x in self.calls))

    def test_migration_retries_only_missing_gene_preserves_fit_and_unlocks_status(self):
        attempt = self.journal()
        original = self.root / mod.SOURCE / 'npmle/iteration_001/results/gene_000001.rds'
        before_bytes, before_mtime = original.read_bytes(), original.stat().st_mtime_ns
        observed = {}

        def control(scheduler, action, initialized=False, started_at=None):
            observed['genes'] = scheduler.rows("SELECT key,status,attempts FROM tasks WHERE kind='gene' ORDER BY key")
            self.assertTrue(initialized)
            self.assertFalse(any(x.endswith('/.launch.lock') or x.endswith('\\.launch.lock') for x in self.held))
            self.assertTrue(any(x.endswith('/.controller.lock') or x.endswith('\\.controller.lock') for x in self.held))
            self.assertEqual(len(scheduler.rows("SELECT * FROM tasks WHERE kind IN ('check','analysis') AND status='pending'")), 9)
            self.assertEqual(len(scheduler.rows("SELECT * FROM jobs WHERE job_id='900' AND kind='controller' AND state='active'")), 1)
            scheduler.put('phase', 'complete')
            return 0

        with patch.object(mod.Scheduler, 'control', control):
            self.assertEqual(self.recovery.control(self.token), 0)
        self.assertEqual(observed['genes'], [dict(key='npmle:000001', status='complete', attempts=1),
                                           dict(key='unimodal:000001', status='pending', attempts=1)])
        result = self.root / mod.TARGET / 'npmle/iteration_001/results/gene_000001.rds'
        self.assertEqual(result.read_bytes(), before_bytes)
        self.assertEqual(result.stat().st_mtime_ns, before_mtime)
        self.assertFalse((self.root / mod.SOURCE).exists())
        home = self.root / mod.HOME
        self.assertEqual((home / 'archive/initial_scan/manifest.rds').read_bytes(), b'original strict scan manifest')
        self.assertEqual((home / 'archive/initial_scan/npmle/iteration_001/results/gene_000001.rds').read_bytes(),
                         b'original strict fit retained in archive')
        self.assertEqual((home / 'runtime/fixture.txt').read_bytes(), b'installed runtime')
        self.assertEqual((home / 'run.sh').read_bytes(), b'installed launcher')
        with sqlite3.connect(str(attempt / 'scheduler_before.sqlite')) as backup:
            self.assertEqual(backup.execute('PRAGMA integrity_check').fetchone()[0], 'ok')
            self.assertEqual(backup.execute("SELECT status FROM tasks WHERE key='unimodal:000001'").fetchone()[0], 'ambiguous')
        self.assertTrue((attempt / 'after_validation/queue_1.json').exists())
        self.assertTrue((attempt / 'after_validation/queue_2.json').exists())
        plan = json.loads((attempt / 'reconciliation_applied.json').read_text())
        self.assertTrue(plan['analysis_reset'])
        self.assertIn('orphan_requeued', json.dumps(plan))

    def test_repaired_complete_result_gets_no_retry_and_analysis_reset_is_once(self):
        attempt = self.journal()
        self.repaired = True

        def control(scheduler, action, **kwargs):
            self.assertEqual(len(scheduler.rows("SELECT * FROM tasks WHERE kind='gene' AND status='complete'")), 2)
            with scheduler.db:
                scheduler.db.execute("UPDATE tasks SET status='complete' WHERE key='analysis:1'")
            scheduler.put('phase', 'analysis')
            return 0

        with patch.object(mod.Scheduler, 'control', control):
            self.recovery.control(self.token)
        # Reconciliation is idempotent; it does not invalidate later analysis work.
        scheduler = mod.Scheduler(self.root, self.runner, lambda: self.now)
        try:
            before = mod.read_ledger(self.root / mod.TARGET)
            self.recovery.reconcile(scheduler, before, [[], []], {}, attempt, '900')
            self.assertEqual(scheduler.rows("SELECT status FROM tasks WHERE key='analysis:1'")[0]['status'], 'complete')
        finally:
            scheduler.db.close()

    def test_invalid_existing_backup_is_refused(self):
        attempt = self.journal()
        (attempt / 'scheduler_before.sqlite').write_bytes(b'not a sqlite database')
        with self.assertRaises(sqlite3.DatabaseError):
            self.recovery.backup(self.root / mod.SOURCE, attempt)

    def test_legacy_python_runs_full_migration_without_refitting_completed_gene(self):
        connect = sqlite3.connect
        def legacy_connect(*args, **kwargs):
            kwargs['factory'] = LegacyConnection
            return connect(*args, **kwargs)
        with patch.object(mod.sqlite3, 'connect', legacy_connect):
            self.test_migration_retries_only_missing_gene_preserves_fit_and_unlocks_status()

    def test_legacy_backup_preserves_committed_wal_and_exact_rows(self):
        attempt = self.journal()
        source_path = self.root / mod.SOURCE / 'scheduler/state.sqlite'
        connect = sqlite3.connect
        writer = connect(str(source_path))
        try:
            writer.execute('PRAGMA journal_mode=WAL')
            writer.execute('PRAGMA wal_autocheckpoint=0')
            value = "Original gene's error: \u03b2\nnext line"
            with writer:
                writer.execute("UPDATE tasks SET error=? WHERE key='unimodal:000001'", (value,))
                writer.execute('INSERT INTO meta VALUES (?,?)', ('unicode_fixture', json.dumps(dict(value=value, empty=None))))
                writer.execute("UPDATE jobs SET submitted=? WHERE token='gene-token'", (1796807237.1105826,))
            self.assertTrue(Path(str(source_path) + '-wal').is_file())
            before = {table: writer.execute('SELECT * FROM ' + table + ' ORDER BY 1').fetchall()
                      for table in ('meta', 'tasks', 'jobs')}
            def legacy_connect(*args, **kwargs):
                kwargs['factory'] = LegacyConnection
                return connect(*args, **kwargs)
            with patch.object(mod.sqlite3, 'connect', legacy_connect):
                self.recovery.backup(self.root / mod.SOURCE, attempt)
            with connect(str(attempt / 'scheduler_before.sqlite')) as saved:
                for table, expected in before.items():
                    self.assertEqual(saved.execute('SELECT * FROM ' + table + ' ORDER BY 1').fetchall(), expected)
                self.assertEqual(saved.execute('PRAGMA integrity_check').fetchone()[0], 'ok')
                with self.assertRaises(sqlite3.IntegrityError):
                    saved.execute("INSERT INTO meta VALUES ('unicode_fixture','duplicate')")
            for table, expected in before.items():
                self.assertEqual(writer.execute('SELECT * FROM ' + table + ' ORDER BY 1').fetchall(), expected)
        finally:
            writer.close()

    def test_legacy_backup_uses_one_read_snapshot_during_concurrent_commit(self):
        attempt = self.journal()
        connect = sqlite3.connect
        writer = connect(str(self.root / mod.SOURCE / 'scheduler/state.sqlite'))
        try:
            writer.execute('PRAGMA journal_mode=WAL')
            with writer:
                writer.execute("INSERT INTO meta VALUES ('snapshot_fixture','before')")
            class ConcurrentExport(LegacyConnection):
                def iterdump(self):
                    with writer:
                        writer.execute("UPDATE meta SET value='after' WHERE name='snapshot_fixture'")
                    return super().iterdump()
            def legacy_connect(*args, **kwargs):
                kwargs['factory'] = ConcurrentExport
                return connect(*args, **kwargs)
            with patch.object(mod.sqlite3, 'connect', legacy_connect):
                self.recovery.backup(self.root / mod.SOURCE, attempt)
            with connect(str(attempt / 'scheduler_before.sqlite')) as saved:
                self.assertEqual(saved.execute("SELECT value FROM meta WHERE name='snapshot_fixture'").fetchone()[0], 'before')
            self.assertEqual(writer.execute("SELECT value FROM meta WHERE name='snapshot_fixture'").fetchone()[0], 'after')
        finally:
            writer.close()

    def test_failed_legacy_export_does_not_publish_backup_or_move_fits(self):
        attempt = self.journal()
        connect = sqlite3.connect
        class BrokenExport(LegacyConnection):
            def iterdump(self):
                yield 'BEGIN TRANSACTION;'
                raise RuntimeError('Injected export interruption')
        def legacy_connect(*args, **kwargs):
            kwargs['factory'] = BrokenExport
            return connect(*args, **kwargs)
        with patch.object(mod.sqlite3, 'connect', legacy_connect):
            with self.assertRaisesRegex(RuntimeError, 'Injected export interruption'):
                self.recovery.backup(self.root / mod.SOURCE, attempt)
        self.assertFalse((attempt / 'scheduler_before.sqlite').exists())
        self.assertTrue((self.root / mod.SOURCE / 'manifest.rds').exists())
        self.assertFalse((self.root / mod.TARGET).exists())
        # A later attempt safely ignores incomplete temporary exports.
        self.recovery.backup(self.root / mod.SOURCE, attempt)
        self.assertTrue((attempt / 'scheduler_before.sqlite').is_file())

    def test_original_prefix_job_blocks_archive_without_touching_results(self):
        self.journal()
        self.queue_rows = [dict(id='888', name='snuf_gene_legacy', state='RUNNING')]
        with self.assertRaisesRegex(RuntimeError, 'still live'):
            self.recovery.control(self.token)
        self.assertTrue((self.root / mod.HOME / 'manifest.rds').exists())
        self.assertTrue((self.root / mod.SOURCE).exists())
        self.assertFalse(any(x[0] == 'Rscript' for x in self.calls))

    def test_original_legacy_submission_id_blocks_even_unrecognized_name(self):
        self.journal()
        mod.atomic_json(self.root / mod.HOME / 'submissions.json', [dict(jobs=[dict(id='888')])])
        self.queue_rows = [dict(id='888_2', name='historical_worker', state='PENDING')]
        with self.assertRaisesRegex(RuntimeError, 'still live'):
            self.recovery.control(self.token)
        self.assertTrue((self.root / mod.HOME / 'submissions.json').exists())
        self.assertFalse(any(x[0] == 'Rscript' for x in self.calls))

    def test_original_job_appearing_in_second_snapshot_blocks_archive(self):
        self.journal()
        def sleeper(seconds):
            self.queue_rows = [dict(id='888', name='snuf_newly_visible', state='RUNNING')]
        self.recovery.sleeper = sleeper
        with self.assertRaisesRegex(RuntimeError, 'still live'):
            self.recovery.control(self.token)
        self.assertTrue((self.root / mod.HOME / 'manifest.rds').exists())
        self.assertFalse(any(x[0] == 'Rscript' for x in self.calls))

    def test_previous_short_destination_is_refused(self):
        (self.root / 'slider_fit_npmle_unimod_reuse').mkdir()
        with self.assertRaisesRegex(RuntimeError, 'previous migration destination'):
            self.recovery.start()
        self.assertFalse(any(x[0] == 'sbatch' for x in self.calls))


if __name__ == '__main__':
    unittest.main(verbosity=2)
