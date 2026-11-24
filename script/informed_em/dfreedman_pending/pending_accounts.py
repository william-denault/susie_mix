"""Move registered, pending informed-EM workers to the installed Freedman account."""
import argparse
import hashlib
import importlib.util
import json
import re
import signal
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
DEFAULT_BRANCH = Path('/project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em')
TAG = 'dfreedman_pending_2026-11-17'
ADAPTER_TAG = 'dfreedman_2026-11-17'
OLD_ACCOUNT = 'pi-mstephens'
NEW_ACCOUNT = 'pi-dfreedman'
HELD = ('JobHeldUser', 'JobHeldAdmin')


def verify(folder, manifest):
    folder = Path(folder).resolve()
    for line in manifest.decode().splitlines():
        digest, name = line.split('  ', 1)
        path = folder / name
        if (path.is_symlink() or folder not in path.resolve().parents or
                hashlib.sha256(path.read_bytes()).hexdigest() != digest):
            raise RuntimeError('Changed bundle file: ' + str(path))


def load_environment(branch):
    adapter = branch / 'resource_controls' / ADAPTER_TAG
    expected = (HERE / 'adapter_SHA256SUMS').read_bytes()
    if adapter.is_symlink() or branch not in adapter.resolve().parents:
        raise RuntimeError('Unexpected installed account adapter path')
    if (adapter / 'SHA256SUMS').read_bytes() != expected:
        raise RuntimeError('Requires the installed, unchanged dfreedman_2026-11-17 adapter')
    verify(adapter, expected)
    spec = importlib.util.spec_from_file_location('informed_pending_account_support', adapter / 'support.py')
    support = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = support
    spec.loader.exec_module(support)
    mb = support.load_runtime(branch, adapter=adapter)
    return support, mb, adapter


def memory_mib(value):
    match = re.fullmatch(r'(\d+(?:\.\d+)?)([KMGT]?)', value.upper())
    if not match:
        raise RuntimeError('Unexpected memory request: ' + value)
    return float(match[1]) * {'K': 1 / 1024, '': 1, 'M': 1, 'G': 1024, 'T': 1024 ** 2}[match[2]]


def eligible(row, worker):
    return (row['name'] == worker and row['state'] == 'PENDING' and
            row['account'] == OLD_ACCOUNT and row['reason'] not in HELD)


def release_holds(mb, record, get_queue, run):
    """Recover only this patch's journaled holds, including after interruption."""
    for path in sorted(record.glob('holds_*.json')):
        data = mb.read(path)
        if data.get('released'):
            continue
        current = {row['job']: row for row in get_queue()}
        ids = [jid for jid in data['jobs'] if jid in current and
               current[jid]['name'] == data['worker_name'] and current[jid]['reason'] == 'JobHeldUser']
        # If a task started just before hold, clear the temporary flag without
        # suspending, cancelling, resizing or changing its account.
        if ids:
            result = run(['scontrol', 'release', ' '.join(ids)])
            current = {row['job']: row for row in get_queue()}
            remaining = [jid for jid in ids if jid in current and
                         current[jid]['reason'] == 'JobHeldUser']
            if remaining:
                raise RuntimeError('Temporary holds remain on ' + ','.join(remaining) +
                                   '; rerun this start.sh --release-only. ' + result.stderr.strip())
        mb.atomic(path, dict(data, released=True, release_time=time.time()))


def migrate_pending(s, mb, branch, record, get_queue, run):
    worker = mb.names(mb.read(branch / 'config.json'))[1]
    rows = get_queue()
    s.check_workers(mb, branch, rows)
    candidates = [r['job'] for r in rows if eligible(r, worker)]
    updated = []
    print('Eligible pending pi-mstephens workers: ' + str(len(candidates)), flush=True)
    for offset in range(0, len(candidates), 40):
        rows = get_queue()
        s.check_workers(mb, branch, rows)
        current = {r['job']: r for r in rows}
        ids = [jid for jid in candidates[offset:offset + 40] if jid in current and eligible(current[jid], worker)]
        if not ids:
            continue
        if any(memory_mib(current[jid]['memory']) not in (24576, 49152) for jid in ids):
            raise RuntimeError('Unexpected worker memory; no changes to this group')
        before = {jid: current[jid] for jid in ids}
        path = record / ('holds_%06d.json' % (len(list(record.glob('holds_*.json'))) + 1))
        # Write before contacting Slurm, so a lost acknowledgement is recoverable.
        mb.atomic(path, dict(jobs=ids, worker_name=worker, before=before,
                             released=False, target_account=NEW_ACCOUNT, time=time.time()))
        try:
            result = run(['scontrol', 'hold', ' '.join(ids)])
            current = {r['job']: r for r in get_queue()}
            pending = [jid for jid in ids if jid in current and current[jid]['name'] == worker and
                       current[jid]['state'] == 'PENDING' and current[jid]['reason'] == 'JobHeldUser' and
                       current[jid]['account'] == OLD_ACCOUNT]
            if result.returncode and not pending:
                raise RuntimeError('Could not hold pending workers: ' + result.stderr.strip())
            if pending:
                if any(memory_mib(current[j]['memory']) != memory_mib(before[j]['memory']) for j in pending):
                    raise RuntimeError('Memory changed concurrently; no account update for this group')
                result = run(['scontrol', 'update', 'JobId=' + ','.join(pending), 'Account=' + NEW_ACCOUNT])
                current = {r['job']: r for r in get_queue()}
                confirmed = [jid for jid in pending if jid in current and
                             current[jid]['name'] == worker and current[jid]['account'] == NEW_ACCOUNT and
                             memory_mib(current[jid]['memory']) == memory_mib(before[jid]['memory'])]
                mb.atomic(path, dict(mb.read(path), updated=confirmed,
                                     response=dict(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)))
                updated.extend(confirmed)
                if len(confirmed) != len(pending):
                    raise RuntimeError('Account update not confirmed for every pending worker. ' + result.stderr.strip())
                print('Moved ' + str(len(confirmed)) + ' pending workers to pi-dfreedman; memory preserved.', flush=True)
        finally:
            release_holds(mb, record, get_queue, run)
    return updated


def switch(branch, release_only=False):
    branch = Path(branch).resolve()
    s, mb, adapter = load_environment(branch)
    record = branch / 'repairs' / TAG
    if record.is_symlink() or branch not in record.resolve().parents:
        raise RuntimeError('Unexpected pending-account journal path')
    record.mkdir(parents=True, exist_ok=True)
    get_queue = lambda: s.queue(mb)
    # The live controller continues. No scientific state or submission registry
    # is rewritten, and existing task IDs remain active throughout the switch.
    with mb.lock(record / '.install.lock'), mb.lock(branch / '.launch.lock'):
        release_holds(mb, record, get_queue, s.command)
        if release_only:
            print('Released any remaining temporary holds owned by this patch.', flush=True)
            return
        if (branch / 'DONE.json').exists():
            print('Experiment complete; no jobs changed.', flush=True)
            return
        rows = get_queue()
        if not s.controller_is_adapted(mb, branch, adapter, rows):
            raise RuntimeError('No active Freedman controller confirmed; run the previous dfreedman start.sh first')
        if (branch / 'ERROR.json').exists():
            raise RuntimeError('Existing workflow ERROR.json; inspect before moving pending jobs')
        updated = migrate_pending(s, mb, branch, record, get_queue, s.command)
        rows = get_queue()
        worker = mb.names(mb.read(branch / 'config.json'))[1]
        remaining = sum(eligible(r, worker) for r in rows)
        mb.atomic(record / 'LAST_RUN.json', dict(updated=updated, target_account=NEW_ACCOUNT,
                  remaining_eligible=remaining, time=time.time()))
        print('Updated this invocation: %d; eligible pending pi-mstephens workers remaining: %d.' %
              (len(updated), remaining), flush=True)
        print('Controllers and running fits continue. Job IDs, 24G/48G memory, saved results and EM progress preserved.', flush=True)


def interrupted(signum, frame):
    raise KeyboardInterrupt('Received signal ' + str(signum))


def main():
    verify(HERE, (HERE / 'SHA256SUMS').read_bytes())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch', type=Path, default=DEFAULT_BRANCH)
    parser.add_argument('--release-only', action='store_true', help='Release only this patch\'s unfinished temporary holds.')
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    if hasattr(signal, 'SIGHUP'):
        signal.signal(signal.SIGHUP, interrupted)
    switch(args.branch, release_only=args.release_only)


if __name__ == '__main__':
    try:
        main()
    except (Exception, KeyboardInterrupt) as exc:
        print('STOP: ' + str(exc), file=sys.stderr)
        print('Rerun this start.sh to recover its temporary holds and retry; use --release-only for cleanup only.', file=sys.stderr)
        sys.exit(1)
