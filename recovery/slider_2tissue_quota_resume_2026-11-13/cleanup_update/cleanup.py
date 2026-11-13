#!/usr/bin/env python3
"""Archive verified obsolete slider files; keep every directory and iterations >=023.

Python 3.6+. No fitting, code changes, Slurm submissions, job cancellation or
directory removal. CLI modes: plan, apply, status. Archive data is uncompressed.
"""
import argparse
import contextlib
import csv
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import sqlite3
import stat
import subprocess
import sys
import tarfile
import time

sys.dont_write_bytecode = True
BUNDLE = Path(__file__).resolve().parent
DEFAULT_PROJECT = '/project2/mstephens/wdenault/susie_mix'
DEFAULT_ARCHIVE = '/project2/mstephens/wdenault/susie_mix_archives/slider_cleanup_000_022_2026-11-13'
WORKFLOW = 'workflows/slider_online_015_025'
EXPECTED = {
    'minibatch.py': 'af5c1b43551ab2eb8b8490db22cb5e2b64fe93c25ffb746c454eee3d08e7b308',
    'engine.R': 'bf40d692a07fe96befa78523c5efed3cc13b5d2bbdc79387dbc5471276903b8c',
    'submission_receipts.py': 'fc39011265343f22fbcccc2f4f74aeedaa894d4e7c06f12d9f1b360b40c116c0',
}
TASK_CACHE = {}


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def atomic(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp')
    with tmp.open('w') as f:
        json.dump(value, f, indent=2, sort_keys=True)
        f.write('\n'); f.flush(); os.fsync(f.fileno())
    os.replace(str(tmp), str(path))
    sync_directory(path.parent)


def sync_directory(path):
    if os.name != 'nt':
        fd = os.open(str(path), os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


def read(path):
    return json.loads(Path(path).read_text())


def csvrows(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f))


def safe_path(root, relative, missing=False):
    rel = PurePosixPath(relative)
    if rel.is_absolute() or not rel.parts or '..' in rel.parts or '\\' in relative:
        raise RuntimeError('Unsafe relative path: ' + relative)
    p = root
    for part in rel.parts:
        p = p / part
        try:
            s = p.lstat()
        except FileNotFoundError:
            if missing and p == root.joinpath(*rel.parts):
                return p
            raise
        if stat.S_ISLNK(s.st_mode):
            raise RuntimeError('Symlink is never a cleanup target: ' + str(p))
    return p


def quiet_queue():
    command = ['squeue', '--noheader', '--array', '--states=all', '--user', os.environ['USER'],
               '--format=%i|%100j|%T|%r|%Z|%o']
    out = subprocess.check_output(command, universal_newlines=True, stderr=subprocess.PIPE, timeout=60)
    current = os.environ.get('SLURM_JOB_ID', '')
    for line in out.splitlines():
        if not line.strip():
            continue
        fields = [x.strip() for x in line.split('|')]
        if len(fields) != 6:
            raise RuntimeError('Unexpected queue response; no cleanup.')
        jid, name, state, reason, workdir, command = fields
        if jid == current:
            continue
        if state == 'PENDING' and reason == 'JobHeldUser':
            continue
        two = '/project2/mstephens/wdenault/susie_mix_2tissue'
        allowed = {'slide_online_c_two_tissue_20261112': two + '/code/controller_job',
                   'slide_online_f_two_tissue_20261112': two + '/code/worker_job'}
        if name in allowed and workdir == two and command.split() and command.split()[0] == allowed[name]:
            continue
        raise RuntimeError('Keep other jobs stopped/held during cleanup: ' + line)


@contextlib.contextmanager
def locks(project, archive):
    import fcntl
    paths = [archive / '.cleanup.lock', project / WORKFLOW / '.controller.lock']
    legacy = project / 'results_slide_prior_em/.prepare.lock'
    if legacy.exists():
        paths.append(legacy)
    handles = []
    try:
        for p in paths:
            f = p.open('a' if p == paths[0] else 'r')
            handles.append(f)
            fcntl.flock(f.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield
    finally:
        for f in reversed(handles):
            f.close()


def verify_runtime(project):
    branch = project / WORKFLOW
    for name, expected in EXPECTED.items():
        if digest(safe_path(branch, 'code/' + name)) != expected:
            raise RuntimeError('Installed code differs from audited RCC version: ' + name)
    for marker in ('pending_submission.json', 'ERROR.json', 'DONE.json'):
        if (branch / marker).exists():
            raise RuntimeError('Unexpected slider checkpoint marker: ' + marker)
    if not (branch / 'seed/READY.json').is_file():
        raise RuntimeError('Initial capture was not committed')
    frozen = read(branch / 'frozen_inputs.json')
    for rel, wanted in frozen.items():
        if digest(safe_path(branch, rel)) != wanted:
            raise RuntimeError('Frozen input changed: ' + rel)
    rows = csvrows(branch / 'stages.csv')
    stages = {int(r['stage']): r for r in rows}
    progress = int(csvrows(branch / 'progress.csv')[0]['stage'])
    if progress + 1 not in stages or int(stages[progress + 1]['iteration']) != 25:
        raise RuntimeError('This cleanup is for the paused iteration-025 checkpoint only')
    return stages, progress


def inspect(project, archive, prefix):
    subprocess.check_call([os.environ.get('RSCRIPT', 'Rscript'), '--vanilla',
                           str(BUNDLE / 'inspect_restart.R'), str(project), str(archive), prefix])
    return set((archive / (prefix + '_warm_paths.txt')).read_text().splitlines())


def guarded_files(project, archive):
    branch = project / WORKFLOW
    paths = {branch / n for n in ('state.rds', 'model.rds', 'progress.csv', 'stages.csv',
                                  'config.json', 'frozen_inputs.json', 'seed/READY.json')}
    paths.update(branch / rel for rel in read(branch / 'frozen_inputs.json'))
    paths.update(Path(p) for p in (archive / 'before_history_paths.txt').read_text().splitlines())
    # Preserve registration and task numbering, including obsolete tasks.
    for td in (branch / 'tasks').glob('task_*'):
        paths.update(p for p in (td / 'task.json', td / 'submission.json') if p.is_file())
    root = project / 'results_slide_prior_em'
    for p in root.glob('*.csv'):
        paths.add(p)
    # Preserve per-iteration top-level scientific metadata and prior histories.
    for i in range(26):
        d = root / ('iteration_%03d' % i)
        if d.is_dir():
            paths.update(p for p in d.iterdir() if p.is_file() and p.suffix in ('.csv', '.rds', '.json'))
    return {str(p): digest(p) for p in sorted(paths)}


def verify_guards(archive):
    for p, expected in read(archive / 'guards.json').items():
        if digest(p) != expected:
            raise RuntimeError('Retained checkpoint/history changed: ' + p)


def iteration_category(tail):
    # No broad recursive cleanup: only these file families are eligible.
    name = tail[-1]
    if name.endswith(('.out', '.err')):
        return 'old_worker_logs'
    if len(tail) == 2 and tail[0] == 'results' and name.endswith('.rds'):
        return 'old_fits'
    if tail[:3] == ('recovery', 'parallel', 'summaries') and len(tail) == 4 and name.endswith('.rds'):
        return 'old_gene_summaries'
    if tail[:3] == ('recovery', 'parallel', 'validation_attempts') and len(tail) == 4 and name.endswith('.rds'):
        return 'old_validation_attempts'
    if tail[:2] == ('recovery', 'attempts') and len(tail) == 3 and name.endswith('.rds'):
        return 'old_fit_attempts'
    if len(tail) == 4 and tail[0] == 'batches' and re.fullmatch(r'batch_\d+|full_step', tail[1]):
        suffix = {'summaries': '.rds', 'success': '.csv', 'receipts': '.json', 'attempts': '.json'}.get(tail[2])
        if suffix and name.endswith(suffix):
            return 'old_batch_' + tail[2]
    return None


def classification(project, rel, stages, progress):
    parts = PurePosixPath(rel).parts
    if len(parts) >= 3 and parts[0] == 'results_slide_prior_em':
        match = re.fullmatch(r'iteration_(\d{3})', parts[1])
        if not match or int(match[1]) > 22:
            return None
        category = iteration_category(parts[2:])
        return (parts[1], category) if category else None
    prefix = tuple(PurePosixPath(WORKFLOW).parts)
    if parts[:2] != prefix:
        return None
    if len(parts) == 4 and parts[2] == 'gene_locks':
        match = re.fullmatch(r'(\d+)_[A-Za-z0-9_.-]+\.lock', parts[3])
        stage = int(match[1]) if match else -1
        row = stages.get(stage)
        if row and stage <= progress and int(row['iteration']) <= 22:
            return ('workflow_%03d' % int(row['iteration']), 'old_gene_locks')
    if len(parts) == 5 and parts[2] == 'tasks' and re.fullmatch(r'task_\d+', parts[3]):
        match = re.fullmatch(r'worker_(\d+)_(\d+)\.(out|err)', parts[4])
        if not match:
            return None
        td = project.joinpath(*parts[:4])
        key = str(td)
        if key not in TASK_CACHE:
            if not (td / 'task.json').is_file() or not (td / 'submission.json').is_file():
                return None
            task = read(td / 'task.json'); submission = read(td / 'submission.json')
            TASK_CACHE[key] = (task, submission)
        task, submission = TASK_CACHE[key]
        if submission.get('task') != task or str(submission.get('job')) != match[1]:
            return None
        stage = int(task['stage']); row = stages.get(stage)
        if row and stage <= progress and int(row['iteration']) <= 22 and 1 <= int(match[2]) <= len(task['genes']):
            expected = (project / WORKFLOW / row['directory']).resolve()
            if Path(task['stage_dir']).resolve() == expected:
                return ('workflow_%03d' % int(row['iteration']), 'old_registered_worker_logs')
    return None


def walk_files(base):
    if not base.exists():
        return
    if base.is_symlink():
        raise RuntimeError('Symlink in cleanup scope: ' + str(base))
    def fail(exc):
        raise exc
    for directory, dirs, files in os.walk(str(base), followlinks=False, onerror=fail):
        for name in dirs:
            if (Path(directory) / name).is_symlink():
                raise RuntimeError('Symlink directory in cleanup scope')
        for name in files:
            yield Path(directory) / name


def database(archive):
    db = sqlite3.connect(str(archive / 'manifest.sqlite'))
    db.row_factory = sqlite3.Row
    db.execute('PRAGMA synchronous=FULL')
    db.execute('PRAGMA cache_size=-65536')
    db.execute('CREATE TABLE IF NOT EXISTS files (path TEXT PRIMARY KEY, unit TEXT, category TEXT, '
               'size INTEGER, mtime INTEGER, dev TEXT, ino TEXT, sha256 TEXT, removed INTEGER DEFAULT 0)')
    db.execute('CREATE INDEX IF NOT EXISTS by_unit ON files(unit)')
    db.commit()
    return db


def same_file(p, row):
    s = p.lstat()
    if not stat.S_ISREG(s.st_mode) or (s.st_size, s.st_mtime_ns, str(s.st_dev), str(s.st_ino)) != (
            row['size'], row['mtime'], row['dev'], row['ino']):
        raise RuntimeError('Planned file changed: ' + str(p))
    return s


def show(db):
    print('\nUNIT                      FILES       LOGICAL GiB', flush=True)
    for r in db.execute('SELECT unit, count(*) AS n, sum(size) AS bytes FROM files GROUP BY unit ORDER BY unit'):
        print('%-25s %9d %15.3f' % (r['unit'], r['n'], r['bytes'] / 1024 ** 3), flush=True)
    print('\nCATEGORIES', flush=True)
    for r in db.execute('SELECT category, count(*) AS n FROM files GROUP BY category ORDER BY n DESC'):
        print('%9d %s' % (r['n'], r['category']), flush=True)
    r = db.execute('SELECT count(*) AS n, coalesce(sum(size),0) AS bytes, coalesce(sum(removed),0) AS gone FROM files').fetchone()
    print('Selected files: %d; logical bytes to archive: %.3f GiB; removed after verification: %d.' %
          (r['n'], r['bytes'] / 1024 ** 3, r['gone']), flush=True)
    print('ALL directories are retained. Iterations 023 and later are excluded, including their workflow task logs.', flush=True)
    return dict(files=r['n'], logical_bytes=r['bytes'], removed=r['gone'])


def plan(project, archive, db, stages, progress):
    TASK_CACHE.clear()
    if (archive / 'PLAN.json').exists():
        verify_guards(archive); show(db); return
    if db.execute('SELECT count(*) FROM files WHERE removed != 0').fetchone()[0]:
        raise RuntimeError('Incomplete plan has deletions; inspect journal')
    db.execute('DELETE FROM files'); db.commit()
    warm = inspect(project, archive, 'before')
    guards = guarded_files(project, archive)
    atomic(archive / 'guards.json', guards)
    roots = [project / 'results_slide_prior_em' / ('iteration_%03d' % i) for i in range(23)]
    roots += [project / WORKFLOW / 'tasks', project / WORKFLOW / 'gene_locks']
    count = 0
    for root in roots:
        for p in walk_files(root):
            rel = p.relative_to(project).as_posix()
            choice = classification(project, rel, stages, progress)
            if choice is None:
                continue
            p = safe_path(project, rel)
            if str(p.resolve()) in warm or str(p) in guards:
                raise RuntimeError('Candidate intersects retained restart metadata: ' + rel)
            s = p.lstat()
            if not stat.S_ISREG(s.st_mode):
                raise RuntimeError('Not a regular file: ' + rel)
            db.execute('INSERT INTO files(path,unit,category,size,mtime,dev,ino) VALUES(?,?,?,?,?,?,?)',
                       (rel, choice[0], choice[1], s.st_size, s.st_mtime_ns, str(s.st_dev), str(s.st_ino)))
            count += 1
            if count % 5000 == 0:
                db.commit()
            if count % 50000 == 0:
                print('Planned %d files; no source files changed.' % count, flush=True)
        db.commit()
    quiet_queue(); verify_guards(archive)
    summary = show(db)
    atomic(archive / 'PLAN.json', dict(project=str(project), progress=progress, created=time.time(),
                                      summary=summary, manifest_sha256=digest(archive / 'manifest.sqlite'),
                                      keep_all_directories=True, protected_iterations='023 and later'))
    print('Plan complete. Run the separate apply command to archive, verify and remove these loose copies.', flush=True)


class HashingReader:
    def __init__(self, f):
        self.f = f; self.hash = hashlib.sha256()
    def read(self, size=-1):
        b = self.f.read(size); self.hash.update(b); return b


def archive_unit(project, archive, db, unit, check):
    tarpath = archive / (unit + '.tar')
    ready = archive / (unit + '.ARCHIVED.json')
    if ready.exists():
        if not tarpath.exists():
            raise RuntimeError('Archived payload is missing: ' + unit)
        return
    if db.execute('SELECT count(*) FROM files WHERE unit=? AND removed!=0', (unit,)).fetchone()[0]:
        raise RuntimeError('Cannot recreate archive after unlinking started')
    check()
    tmp = archive / (unit + '.tar.partial')
    n = 0
    with tmp.open('wb') as out:
        with tarfile.open(fileobj=out, mode='w|', format=tarfile.PAX_FORMAT) as tar:
            for row in db.execute('SELECT * FROM files WHERE unit=? ORDER BY path', (unit,)):
                p = safe_path(project, row['path']); s = same_file(p, row)
                info = tarfile.TarInfo(row['path']); info.size = s.st_size
                info.mode = stat.S_IMODE(s.st_mode); info.uid = s.st_uid; info.gid = s.st_gid
                info.mtime = s.st_mtime
                info.pax_headers = {'mtime': '%d.%09d' % divmod(s.st_mtime_ns, 1000000000)}
                with p.open('rb') as source:
                    reader = HashingReader(source); tar.addfile(info, reader)
                    sha = reader.hash.hexdigest()
                same_file(p, row)
                db.execute('UPDATE files SET sha256=? WHERE path=?', (sha, row['path']))
                tar.members[:] = []  # Keep RAM bounded on Python 3.6.
                n += 1
                if n % 5000 == 0:
                    db.commit(); print('%s: archived %d files' % (unit, n), flush=True)
                if n % 25000 == 0:
                    check()
        out.flush(); os.fsync(out.fileno())
    db.commit()
    os.replace(str(tmp), str(tarpath)); sync_directory(archive)
    atomic(ready, dict(files=n, bytes=tarpath.stat().st_size, created=time.time()))


def verify_archive(archive, db, unit):
    ready = read(archive / (unit + '.ARCHIVED.json'))
    rows = iter(db.execute('SELECT path,size,sha256 FROM files WHERE unit=? ORDER BY path', (unit,)))
    count = 0
    with tarfile.open(str(archive / (unit + '.tar')), mode='r|') as tar:
        for member in tar:
            row = next(rows, None)
            if row is None or not member.isfile() or member.name != row['path'] or member.size != row['size'] or not row['sha256']:
                raise RuntimeError('Archive manifest mismatch: ' + unit)
            h = hashlib.sha256()
            with tar.extractfile(member) as f:
                for block in iter(lambda: f.read(1024 * 1024), b''):
                    h.update(block)
            if h.hexdigest() != row['sha256']:
                raise RuntimeError('Archive content checksum mismatch: ' + member.name)
            tar.members[:] = []
            count += 1
            if count % 10000 == 0:
                print('%s: verified %d archived files' % (unit, count), flush=True)
    if next(rows, None) is not None or count != ready['files']:
        raise RuntimeError('Incomplete archive: ' + unit)
    atomic(archive / (unit + '.VERIFIED.json'), dict(files=count, verified=time.time()))


def unlink_unit(project, archive, db, unit, stages, progress, check):
    # Called only after a fresh complete archive read/checksum verification.
    check(); n = 0; parents = set()
    for row in db.execute('SELECT * FROM files WHERE unit=? AND removed=0 ORDER BY path', (unit,)):
        choice = classification(project, row['path'], stages, progress)
        if choice != (unit, row['category']):
            raise RuntimeError('Path no longer satisfies the exact cleanup scope: ' + row['path'])
        p = safe_path(project, row['path'], missing=True)
        if p.exists():
            same_file(p, row); p.unlink(); parents.add(p.parent)
        db.execute('UPDATE files SET removed=1 WHERE path=?', (row['path'],))
        n += 1
        if n % 1000 == 0:
            for parent in parents:
                sync_directory(parent)
            parents.clear(); db.commit(); check()
        if n % 10000 == 0:
            print('%s: removed %d verified loose copies this run' % (unit, n), flush=True)
    for parent in parents:
        sync_directory(parent)
    db.commit()
    atomic(archive / (unit + '.COMPLETE.json'), dict(completed=time.time(), directories_removed=0))


def apply(project, archive, db, stages, progress):
    TASK_CACHE.clear()
    saved = read(archive / 'PLAN.json')
    if saved['project'] != str(project) or saved['progress'] != progress:
        raise RuntimeError('Checkpoint differs from the reviewed plan')
    verify_guards(archive); inspect(project, archive, 'pre_apply')
    # Manifest fingerprint is checked on the first apply, before any edits to it.
    if not (archive / 'APPLY_STARTED.json').exists():
        db.commit()
        if digest(archive / 'manifest.sqlite') != saved['manifest_sha256']:
            raise RuntimeError('Plan manifest changed')
        atomic(archive / 'APPLY_STARTED.json', dict(started=time.time()))
    guards = read(archive / 'guards.json')
    last_queue_check = [0.]
    def check():
        if time.monotonic() - last_queue_check[0] >= 60:
            quiet_queue(); last_queue_check[0] = time.monotonic()
        if digest(project / WORKFLOW / 'state.rds') != guards[str(project / WORKFLOW / 'state.rds')]:
            raise RuntimeError('Checkpoint changed during cleanup')
    units = [r[0] for r in db.execute('SELECT DISTINCT unit FROM files ORDER BY unit')]
    for unit in units:
        if (archive / (unit + '.COMPLETE.json')).exists():
            continue
        check(); verify_guards(archive)
        archive_unit(project, archive, db, unit, check)
        verify_archive(archive, db, unit)
        unlink_unit(project, archive, db, unit, stages, progress, check)
        print('Completed ' + unit + '; archive retained; ALL directories retained.', flush=True)
    if db.execute('SELECT count(*) FROM files WHERE removed=0').fetchone()[0]:
        raise RuntimeError('Completion markers disagree with the removal journal')
    verify_guards(archive); inspect(project, archive, 'after')
    summary = show(db)
    atomic(archive / 'COMPLETE.json', dict(completed=time.time(), summary=summary,
        current_restart_verified=True, directories_removed=0, jobs_submitted=0,
        protected_iterations='023 and later'))
    print('Cleanup finished. Original EM remains stopped/held; independent SQUAREM jobs may continue. No jobs were submitted by cleanup.', flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=['plan', 'apply', 'status'])
    p.add_argument('--project', default=DEFAULT_PROJECT)
    p.add_argument('--archive', default=DEFAULT_ARCHIVE)
    a = p.parse_args(); project = Path(a.project).resolve(); archive = Path(a.archive).resolve()
    if not project.is_dir() or project == archive or project in archive.parents or archive in project.parents:
        raise RuntimeError('Archive must be a separate folder outside the project')
    identity = dict(schema=1, project=str(project), archive=str(archive), version='2026-11-13', scope='000..022')
    if not archive.exists():
        if a.mode != 'plan':
            raise RuntimeError('Run plan first')
        archive.mkdir(parents=True)
        atomic(archive / 'OWNER.json', identity)
    if read(archive / 'OWNER.json') != identity:
        raise RuntimeError('Archive folder belongs to another cleanup')
    with contextlib.closing(database(archive)) as db:
        if a.mode == 'status':
            show(db); return
        quiet_queue()
        with locks(project, archive):
            stages, progress = verify_runtime(project)
            if a.mode == 'plan':
                plan(project, archive, db, stages, progress)
            else:
                apply(project, archive, db, stages, progress)


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print('STOP: ' + str(exc), file=sys.stderr, flush=True)
        sys.exit(1)
