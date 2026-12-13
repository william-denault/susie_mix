"""Journaled, compute-node migration and targeted Slurm reconciliation.

No fit is deleted. R validates and moves the saved scan; this module owns locks,
Slurm evidence, scheduler backup, and the one-time ledger transition.
"""
import argparse
import contextlib
import datetime
import fcntl
import getpass
import json
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import time
import uuid

from scheduler import Scheduler, TERMINAL, atomic_json, command, options

SOURCE = 'slider_fit_npmle_unimod_reuse100_20261206'
TARGET = 'slider_fit_npmle_unimod/current'
CODE = 'slider_fit_npmle_unimod/runtime'
JOURNAL = 'slider_fit_npmle_unimod/maintenance/consolidation_20261209'
HOME = 'slider_fit_npmle_unimod'
RUN_PREFIXES = ('snuf_', 'snuf100_', 'snur100_', 'snureuse_', 'snuhome_', 'snurecovery_')
UNRESOLVED = {'submitting', 'active', 'unknown', 'ambiguous'}


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


@contextlib.contextmanager
def exclusive(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a') as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            yield handle
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def read_ledger(root):
    path = root / 'scheduler/state.sqlite'
    if not path.is_file():
        raise RuntimeError('Existing scheduler ledger is required: ' + str(path))
    db = sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)
    db.row_factory = sqlite3.Row
    try:
        return {table: [dict(r) for r in db.execute('SELECT * FROM ' + table)]
                for table in ('jobs', 'tasks', 'meta')}
    finally:
        db.close()


def matches(job, row):
    return row['name'] == job['name'] or bool(job.get('job_id') and row['base'] == str(job['job_id']))


def classify(job, records, queues, now, grace=600):
    """Return a retry proof; empty accounting and active states never qualify."""
    if len(queues) != 2:
        raise RuntimeError('Two fresh queue observations are required.')
    if any(matches(job, row) for queue in queues for row in queue):
        raise RuntimeError('Job is still in squeue: ' + job['name'])
    accepted = [r for r in records if r['name'] == job['name'] and
                (not job.get('job_id') or r['id'] == str(job['job_id']))]
    ids = {r['id'] for r in accepted}
    if len(ids) != 1:
        raise RuntimeError('No unique accounting allocation for ' + job['name'] + '; keeping it quarantined.')
    states = {r['state'] for r in accepted}
    if states and states <= TERMINAL:
        return dict(reason='terminal_accounting', job_id=next(iter(ids)), states=sorted(states))
    if states and states <= TERMINAL | {'REQUEUED'} and 'REQUEUED' in states:
        missing = job.get('missing_since')
        reference = max(float(job['submitted']), float(missing) if missing is not None else float(job['submitted']))
        if now - reference < grace:
            raise RuntimeError('REQUEUED job is still within visibility grace: ' + job['name'])
        return dict(reason='orphan_requeued', job_id=next(iter(ids)), states=sorted(states),
                    absent_for_at_least_seconds=now - reference)
    raise RuntimeError('Nonterminal or unrecognized accounting states for ' + job['name'] + ': ' + ', '.join(sorted(states)))


class Recovery:
    def __init__(self, project, runner=command, clock=time.time, sleeper=time.sleep):
        self.project = Path(project).resolve()
        self.source = self.project / SOURCE
        self.target = self.project / TARGET
        self.area = self.project / JOURNAL
        self.runner, self.clock, self.sleeper = runner, clock, sleeper
        self.legacy_ids, self.legacy_names = set(), set()

    def root(self):
        if (self.project / 'slider_fit_npmle_unimod_reuse').exists():
            raise RuntimeError('A previous migration destination exists; refusing to combine independently migrated scans.')
        if self.source.exists() and self.target.exists():
            raise RuntimeError('Both source and destination exist; refusing to merge or overwrite either scan.')
        root = self.source if self.source.exists() else self.target
        if not root.is_dir() or not (root / 'manifest.rds').is_file():
            raise RuntimeError('Cannot find the existing scan manifest in source or destination.')
        if root.is_symlink():
            raise RuntimeError('Scan root must be a real directory for this migration.')
        return root

    def legacy_guard_inventory(self):
        """Include original rolling and pre-rolling jobs before archiving them."""
        home = self.project / HOME
        self.legacy_ids, self.legacy_names = set(), set()
        for location in (home, home / 'archive/initial_scan'):
            if (location / 'scheduler/state.sqlite').is_file():
                for job in read_ledger(location)['jobs']:
                    if job.get('job_id'):
                        self.legacy_ids.add(str(job['job_id']))
                    self.legacy_names.add(job['name'])
            submissions = location / 'submissions.json'
            if submissions.is_file():
                for submission in json.loads(submissions.read_text()):
                    for job in submission['jobs']:
                        self.legacy_ids.add(str(job['id']).split('_', 1)[0])
                        if job.get('name'):
                            self.legacy_names.add(job['name'])

    def assert_no_legacy_jobs(self, queue, current_id):
        for row in queue:
            if current_id and row['base'] == str(current_id):
                continue
            if (row['base'] in self.legacy_ids or row['name'] in self.legacy_names or
                    row['name'].startswith(RUN_PREFIXES)):
                raise RuntimeError('A scan job is still live; consolidation cannot move its files: ' + row['id'] + ' ' + row['name'])

    def queue(self):
        raw = self.runner(['squeue', '--array', '-h', '--user=' + getpass.getuser(), '-o', '%i|%j|%T|%r'])
        rows = []
        for line in raw.splitlines():
            if not line.strip():
                continue
            v = line.strip().split('|', 3)
            if len(v) != 4 or not re.match(r'^\d+', v[0]):
                raise RuntimeError('Unrecognized squeue response: ' + line)
            rows.append(dict(id=v[0], base=re.match(r'^\d+', v[0]).group(), name=v[1], state=v[2], reason=v[3]))
        return rows

    def accounting(self, job):
        since = datetime.datetime.fromtimestamp(float(job['submitted']) - 86400).strftime('%Y-%m-%dT%H:%M:%S')
        args = ['sacct', '-n', '-P', '-X', '--duplicates', '--user=' + getpass.getuser(),
                '--starttime=' + since, '--format=JobIDRaw,JobName%128,State%40,ExitCode,Submit,Start,End']
        args += ['-j', str(job['job_id'])] if job.get('job_id') else ['--name=' + job['name']]
        raw = self.runner(args)
        records = []
        for line in raw.splitlines():
            if not line.strip():
                continue
            v = line.split('|')
            if len(v) < 7 or not v[0].isdigit() or not v[2].strip():
                raise RuntimeError('Unrecognized allocation accounting response: ' + line)
            records.append(dict(id=v[0], name=v[1], state=v[2].split()[0].rstrip('+'),
                                exit_code=v[3], submit=v[4], start=v[5], end=v[6]))
        return dict(observed=utc(), command=args, raw=raw, records=records)

    def evidence(self, jobs, folder, current_id=None):
        """Take two fresh snapshots around accounting, preserving raw evidence."""
        folder.mkdir(parents=True, exist_ok=True)
        first = self.queue()
        atomic_json(folder / 'queue_1.json', dict(observed=utc(), rows=first))
        self.assert_no_legacy_jobs(first, current_id)
        evidence = {}
        for j in jobs:
            if current_id and str(j.get('job_id')) == str(current_id):
                continue
            if any(matches(j, r) for r in first):
                raise RuntimeError('Source scan still has a live job: ' + j['name'])
            if j['state'] in UNRESOLVED:
                item = self.accounting(j)
                evidence[j['token']] = item
                atomic_json(folder / ('accounting_' + str(len(evidence)) + '.json'), dict(job=j, evidence=item))
        self.sleeper(2)
        second = self.queue()
        atomic_json(folder / 'queue_2.json', dict(observed=utc(), rows=second))
        self.assert_no_legacy_jobs(second, current_id)
        for j in jobs:
            if current_id and str(j.get('job_id')) == str(current_id):
                continue
            if any(matches(j, r) for r in second):
                raise RuntimeError('Source scan became live during recovery: ' + j['name'])
        return [first, second], evidence

    def status(self):
        latest = self.area / 'latest.json'
        value = json.loads(latest.read_text()) if latest.exists() else dict(state='not_started')
        value = dict(value, source_exists=self.source.exists(), destination_exists=self.target.exists(),
                     migration_complete=(self.target / 'MIGRATION_COMPLETE.rds').exists())
        print(json.dumps(value, indent=2, sort_keys=True))
        return value

    def start(self):
        self.area.mkdir(parents=True, exist_ok=True)
        with exclusive(self.area / '.launch.lock'):
            latest = self.area / 'latest.json'
            if latest.exists():
                previous = json.loads(latest.read_text())
                job = dict(previous, state='active', token=previous['token'])
                q = self.queue()
                if any(matches(job, r) for r in q):
                    print('Recovery already submitted/running:', previous.get('job_id') or previous['name'])
                    return previous.get('job_id')
                proof = self.accounting(job)
                atomic_json(self.area / 'previous_submission_accounting.json', proof)
                classified = classify(job, proof['records'], [q, self.queue()], self.clock())
                if previous.get('state') == 'complete':
                    print('Migration and all requested analyses already completed.')
                    return previous.get('job_id')
                previous['last_retry_proof'] = classified
                atomic_json(self.area / 'previous_submission.json', previous)
            self.root()
            token = uuid.uuid4().hex
            name = 'snuhome_recovery_' + token[:12]
            row = dict(token=token, name=name, submitted=self.clock(), job_id=None, state='submitting', updated=utc())
            attempt = self.area / 'attempts' / token
            attempt.mkdir(parents=True, exist_ok=True)
            atomic_json(attempt / 'submission.json', row)
            atomic_json(latest, row)
            cfg = options()
            args = ['sbatch', '--parsable', '--job-name=' + name, '--account=' + cfg['account'],
                    '--partition=caslake', '--qos=caslake', '--nodes=1', '--ntasks=1', '--cpus-per-task=1',
                    '--mem=%dM' % cfg['memory'], '--time=23:00:00', '--chdir=' + str(self.project),
                    '--output=' + str(attempt / 'recovery_%j.out'), '--error=' + str(attempt / 'recovery_%j.err'),
                    str(self.project / 'slider_fit_npmle_unimod/runtime/job.sh'), str(self.project), 'recovery', token]
            try:
                raw = self.runner(args)
                ids = re.findall(r'(?m)^(\d+)(?:;[^\s]+)?\s*$', raw)
                if len(ids) != 1:
                    raise RuntimeError('Ambiguous recovery sbatch response: ' + raw)
                row.update(job_id=ids[0], state='submitted', updated=utc())
                # The job can start before sbatch returns; retain compute-side progress.
                disk = json.loads(latest.read_text())
                if disk.get('token') == token and disk.get('state') not in ('submitting', 'submitted'):
                    row = dict(disk, job_id=ids[0])
                atomic_json(attempt / 'submission.json', row)
                atomic_json(latest, row)
            except Exception as exc:
                row.update(error=str(exc), updated=utc())
                atomic_json(attempt / 'submission.json', row)
                atomic_json(latest, row)
                raise
            print('Recovery job:', row['job_id'])
            print('Migration journal and logs:', self.area)
            return row['job_id']

    def backup(self, root, attempt):
        path = attempt / 'scheduler_before.sqlite'
        if path.exists():
            check = sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)
            try:
                if check.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                    raise RuntimeError('Existing scheduler backup is invalid; preserve it for inspection.')
            finally:
                check.close()
            return
        temporary = path.with_name(path.name + '.tmp.' + uuid.uuid4().hex)
        source = sqlite3.connect((root / 'scheduler/state.sqlite').as_uri() + '?mode=ro', uri=True)
        destination = sqlite3.connect(str(temporary))
        try:
            copy = getattr(source, 'backup', None)
            if callable(copy):
                copy(destination)
            else:
                # Older RCC Python lacks Connection.backup(). Export through
                # SQLite under one read transaction so committed WAL contents
                # and all three scheduler tables belong to the same snapshot.
                print('Creating scheduler backup with a compatible SQLite snapshot.', flush=True)
                source.execute('BEGIN')
                try:
                    source.execute('SELECT count(*) FROM sqlite_master').fetchone()
                    destination.executescript('\n'.join(source.iterdump()))
                    # Do not publish a merely well-formed but incomplete export.
                    # Check every value, including NULLs and error/provenance text.
                    for table, key in (('meta', 'name'), ('tasks', 'key'), ('jobs', 'token')):
                        query = 'SELECT * FROM "' + table + '" ORDER BY "' + key + '"'
                        original = source.execute(query)
                        restored = destination.execute(query)
                        while True:
                            expected = original.fetchmany(1000)
                            actual = restored.fetchmany(1000)
                            if expected != actual:
                                raise RuntimeError('SQLite snapshot differs in scheduler table: ' + table)
                            if not expected:
                                break
                finally:
                    source.rollback()
            if destination.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                raise RuntimeError('Scheduler backup did not pass SQLite integrity_check.')
        finally:
            destination.close()
            source.close()
        os.replace(str(temporary), str(path))

    def reconcile(self, scheduler, before, queues, evidence, attempt, current_id):
        """Plan all decisions first, then commit one targeted ledger transaction."""
        now = self.clock()
        decisions = []
        for job in before['jobs']:
            if job['state'] not in UNRESOLVED or str(job.get('job_id')) == current_id:
                continue
            task = scheduler.rows('SELECT * FROM tasks WHERE key=?', (job['task_key'],)) if job['task_key'] else []
            task = task[0] if task else None
            if task and task['kind'] == 'gene' and task['status'] == 'complete':
                proof = dict(reason='validated_complete_fit', job_id=job.get('job_id'))
                result = 'complete'
            else:
                records = evidence.get(job['token'], {}).get('records', [])
                proof = classify(job, records, queues, now, scheduler.cfg['visibility_grace'])
                result = 'failed' if job['kind'] != 'controller' else 'complete'
            decisions.append(dict(job=job, task=task, result=result, proof=proof))
        # A failed task from an older attempt may have no unresolved job row.
        covered = {d['task']['key'] for d in decisions if d['task']}
        for task in scheduler.rows("SELECT * FROM tasks WHERE kind='gene' AND status!='complete'"):
            if task['key'] in covered or task['status'] == 'pending':
                continue
            raise RuntimeError('Incomplete task lacks a reconciled Slurm attempt: ' + task['key'])
        atomic_json(attempt / 'reconciliation_plan.json', dict(created=utc(), decisions=decisions))
        first_transition = not scheduler.get('migration_reconciled', False)
        with scheduler.db:
            for d in decisions:
                job, task, proof = d['job'], d['task'], d['proof']
                scheduler.db.execute('UPDATE jobs SET state=?,job_id=COALESCE(job_id,?),error=? WHERE token=?',
                                     (d['result'], proof.get('job_id'), 'Recovery: ' + proof['reason'], job['token']))
                if task and task['kind'] == 'gene':
                    state = 'complete' if task['status'] == 'complete' else 'pending'
                    # Preserve original attempt count and every historical job row.
                    scheduler.db.execute('UPDATE tasks SET status=?,job_token=NULL,error=? WHERE key=?',
                                         (state, None if state == 'complete' else 'Recovery retry: ' + proof['reason'], task['key']))
            if first_transition:
                scheduler.db.execute("UPDATE tasks SET status='pending',attempts=0,job_token=NULL,error=NULL WHERE kind IN ('check','analysis')")
            scheduler.db.execute('INSERT OR REPLACE INTO meta VALUES (?,?)', ('migration_reconciled', json.dumps(True)))
        atomic_json(attempt / 'reconciliation_applied.json', dict(applied=utc(), decisions=decisions,
                                                                 analysis_reset=first_transition))

    def control(self, token):
        if not re.fullmatch(r'[0-9a-f]{32}', token):
            raise RuntimeError('Invalid recovery token.')
        current_id = os.environ.get('SLURM_JOB_ID', '')
        if not current_id.isdigit():
            raise RuntimeError('Recovery must run in its submitted Slurm allocation.')
        latest = self.area / 'latest.json'
        row = json.loads(latest.read_text())
        if row.get('token') != token or (row.get('job_id') and str(row['job_id']) != current_id):
            raise RuntimeError('Recovery submission journal does not match this Slurm allocation.')
        attempt = self.area / 'attempts' / token
        started = self.clock()

        def publish(state, **extra):
            row.update(state=state, job_id=current_id, updated=utc(), **extra)
            atomic_json(attempt / 'submission.json', row)
            atomic_json(latest, row)

        scheduler = None
        try:
            with contextlib.ExitStack() as stack:
                stack.enter_context(exclusive(self.area / '.control.lock'))
                root = self.root()
                self.legacy_guard_inventory()
                original_locks = stack.enter_context(contextlib.ExitStack())
                original_scheduler = self.project / HOME / 'scheduler'
                if original_scheduler.is_dir():
                    original_locks.enter_context(exclusive(original_scheduler / '.launch.lock'))
                    original_locks.enter_context(exclusive(original_scheduler / '.controller.lock'))
                # These same lock inodes remain held across the directory rename.
                launch_locks = stack.enter_context(contextlib.ExitStack())
                launch_locks.enter_context(exclusive(root / 'scheduler/.launch.lock'))
                stack.enter_context(exclusive(root / 'scheduler/.controller.lock'))
                publish('preflight')
                before = read_ledger(root)
                self.backup(root, attempt)
                queues, evidence = self.evidence(before['jobs'], attempt / 'before_migration', current_id)
                # No unresolved allocation may report active or unknown state
                # when the directory moves, even if squeue currently omits it.
                for job in before['jobs']:
                    if job['state'] in UNRESOLVED and str(job.get('job_id')) != current_id:
                        classify(job, evidence.get(job['token'], {}).get('records', []), queues, self.clock())
                publish('validating_and_migrating')
                migrate = ['Rscript', '--vanilla', str(self.project / CODE / 'scan/migrate.R'), str(self.project)]
                if self.runner is command:
                    # Stream lengthy validation progress directly to the Slurm log.
                    subprocess.run(migrate, check=True)
                else:
                    self.runner(migrate)
                if self.source.exists() or not (self.target / 'MIGRATION_COMPLETE.rds').is_file():
                    raise RuntimeError('R migration did not publish its completion marker and canonical destination.')
                scheduler = Scheduler(self.project, self.runner, self.clock)
                scheduler.cfg = options()
                scheduler.put('options', scheduler.cfg)
                scheduler.initialize('continue')
                # R validation can take time; use new observations for retry decisions.
                queues, evidence = self.evidence(before['jobs'], attempt / 'after_validation', current_id)
                self.reconcile(scheduler, before, queues, evidence, attempt, current_id)
                if (self.area / 'PAUSE').exists():
                    (scheduler.area / 'PAUSE').write_text('Pause requested during consolidation.\n')
                with scheduler.db:
                    scheduler.db.execute('INSERT OR REPLACE INTO jobs(token,task_key,kind,name,job_id,state,submitted) VALUES (?,?,?,?,?,?,?)',
                                         ('recovery:' + token, None, 'controller', row['name'], current_id, 'active', row['submitted']))
                publish('controller_running', run_id=scheduler.run_id)
                # status/resume use .launch.lock; release it once the registered
                # live controller prevents duplicate launch. Keep .controller.lock.
                launch_locks.close()
                original_locks.close()
                result = scheduler.control('continue', initialized=True, started_at=started)
                phase = scheduler.get('phase')
                with scheduler.db:
                    scheduler.db.execute("UPDATE jobs SET state='complete' WHERE token=?", ('recovery:' + token,))
                publish('complete' if phase == 'complete' else 'controller_exited', phase=phase, exit_code=result)
                return result
        except Exception as exc:
            publish('failed', error=str(exc))
            raise
        finally:
            if scheduler is not None:
                scheduler.db.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('start', 'status', 'control'))
    parser.add_argument('--project', required=True)
    parser.add_argument('--token')
    args = parser.parse_args()
    recovery = Recovery(args.project)
    if args.action == 'status':
        recovery.status()
        return 0
    if args.action == 'start':
        recovery.start()
        return 0
    if not args.token:
        parser.error('control requires --token')
    return recovery.control(args.token)


if __name__ == '__main__':
    raise SystemExit(main())
