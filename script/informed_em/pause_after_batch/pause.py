"""Finish the current informed-prior EM minibatch, checkpoint, then stop."""
import argparse
import socket
from pathlib import Path
import support as s

TAG = 'pause_after_batch_2026-11-17'


def record(branch):
    return branch / 'repairs' / TAG


def progress(mb, branch):
    return int(mb.csvrows(branch / 'progress.csv')[0]['stage'])


def verify_freedman(branch):
    adapter = branch / 'resource_controls' / s.TAG
    manifest = (s.HERE / 'freedman_SHA256SUMS').read_bytes()
    if adapter.is_symlink() or (adapter / 'SHA256SUMS').read_bytes() != manifest:
        raise RuntimeError('Installed pi-dfreedman adapter differs from the reviewed version')
    s.verify(adapter, manifest)
    return adapter


def check_error(branch):
    for name in ('ERROR.json', 'pending_submission.json'):
        if (branch / name).exists():
            raise RuntimeError('Inspect ' + str(branch / name) + '; no error or submission journal was cleared')


def make_request(mb, branch):
    stages = mb.csvrows(branch / 'stages.csv')
    p = progress(mb, branch)
    if not 0 <= p <= len(stages):
        raise RuntimeError('Progress outside frozen stage plan')
    # If the last batch committed during controller handoff and the next batch
    # has not been prepared, pause at that boundary without starting extra genes.
    active = p < len(stages) and (branch / stages[p]['directory'] / 'input.rds').exists()
    target = p + int(active)
    row = stages[target - 1] if target else None
    return dict(target_stage=target, stage_at_request=p, active_batch=active,
                iteration=int(row['iteration']) if row else None,
                batch=int(row['batch']) if row else None,
                stages_sha256=mb.sha(branch / 'stages.csv'),
                config_sha256=mb.sha(branch / 'config.json'),
                created=mb.time.time())


def request(mb, branch):
    value = mb.read(record(branch) / 'REQUEST.json')
    stages = mb.csvrows(branch / 'stages.csv')
    if (value['stages_sha256'] != mb.sha(branch / 'stages.csv') or
            value['config_sha256'] != mb.sha(branch / 'config.json') or
            not 0 <= value['target_stage'] <= len(stages)):
        raise RuntimeError('Pause request does not match this frozen run')
    if progress(mb, branch) > value['target_stage']:
        raise RuntimeError('Run has advanced beyond this pause request; it cannot be reused')
    return value


class BatchPaused(Exception):
    pass


def mark_paused(mb, branch, value):
    check_error(branch)
    p = progress(mb, branch)
    if p != value['target_stage']:
        raise RuntimeError('Cannot mark pause before the target commit/history completes')
    if p:
        row = mb.csvrows(branch / 'stages.csv')[p - 1]
        d = branch / row['directory']
        for path in (d / 'commit.rds', d / 'prior_after.csv', d / 'history.csv', branch / 'latest_priors.csv'):
            if not path.is_file():
                raise RuntimeError('Missing completed checkpoint: ' + str(path))
    # In the frozen R engine progress.csv is published last, after the prior
    # update, histories and latest_priors.csv. No extra M-step is performed here.
    marker = record(branch) / 'PAUSED.json'
    if not marker.exists():
        mb.atomic(marker, dict(stage=p, iteration=value['iteration'], batch=value['batch'],
                              state_sha256=mb.sha(branch / 'state.rds'),
                              job=mb.os.environ.get('SLURM_JOB_ID'), time=mb.time.time()))
    print('PAUSED after committed stage %d (iteration %s, batch %s). No next batch submitted.' %
          (p, value['iteration'], value['batch']), flush=True)


def bounded_control(mb, branch):
    value = request(mb, branch)
    original = mb.control_once

    def once(path):
        check_error(path)
        p = progress(mb, path)
        if p > value['target_stage']:
            raise RuntimeError('Progress exceeded pause boundary')
        if p == value['target_stage']:
            mark_paused(mb, path, value)
            raise BatchPaused()
        original(path)
        if progress(mb, path) == value['target_stage']:
            mark_paused(mb, path, value)
            raise BatchPaused()

    mb.control_once = once
    try:
        mb.control(branch)
    except BatchPaused:
        return
    finally:
        mb.control_once = original


def install(branch):
    mb = s.load_runtime(branch)
    verify_freedman(branch)
    adapter = branch / 'resource_controls' / TAG
    rec = record(branch)
    for path in (adapter, rec):
        if path.is_symlink() or branch not in path.resolve().parents:
            raise RuntimeError('Unexpected pause adapter path')
    s.copy_adapter(adapter)
    rec.mkdir(parents=True, exist_ok=True)
    get_queue = lambda: s.queue(mb)
    with mb.lock(rec / '.install.lock'), mb.lock(branch / '.launch.lock'):
        check_error(branch)
        if (rec / 'RESUMED.json').exists():
            raise RuntimeError('This one-time pause was already resumed; no jobs changed')
        rows = get_queue()
        s.check_workers(mb, branch, rows)
        if (rec / 'REQUEST.json').exists():
            value = request(mb, branch)
            if (rec / 'PAUSED.json').exists():
                print('The requested pause checkpoint is already saved. No jobs changed.')
                return
            if s.controller_is_adapted(mb, branch, adapter, rows):
                print('Finish-current-batch pause already armed; no duplicate controller.')
                return
        if (branch / 'DONE.json').exists():
            print('Entire experiment already complete. No jobs changed.')
            return
        # Validate the replacement before stopping only the registered
        # controllers. Existing worker IDs, resources and holds are untouched.
        mb.atomic(rec / 'preflight.json', s.preflight_account(branch, adapter))
        s.stop_controllers(mb, branch, rec, get_queue)
        with s.wait_lock(mb, branch / '.controller.lock'):
            mb.verify_inputs(branch)
            check_error(branch)
            if (rec / 'REQUEST.json').exists():
                value = request(mb, branch)
            else:
                value = make_request(mb, branch)
                mb.atomic(rec / 'REQUEST.json', value)
            if progress(mb, branch) == value['target_stage']:
                mark_paused(mb, branch, value)
                return
            s.check_workers(mb, branch, get_queue())
            s.adapt(mb, adapter)
            rows = mb.submission_queue(branch, 1, 600)
            job = mb.submit(branch, 'controller', rows)
            mb.atomic(rec / 'ACTIVE.json', dict(job=job, target_stage=value['target_stage'], time=mb.time.time()))
            print('Pause armed: finish iteration %03d batch %03d (stage %d), save its prior update, then stop.' %
                  (value['iteration'], value['batch'], value['target_stage']), flush=True)
            print('Gene jobs unchanged. Same pi-dfreedman policy: 24G first attempts, 48G retries; rho=0.8.', flush=True)


def status(branch):
    mb = s.load_runtime(branch)
    rec = record(branch)
    p = progress(mb, branch)
    print('Committed stages: %d' % p)
    if not (rec / 'REQUEST.json').exists():
        print('Pause not armed. Run start.sh on Midway2.')
    else:
        value = mb.read(rec / 'REQUEST.json')
        if (rec / 'RESUMED.json').exists():
            print('RESUMED: the original pi-dfreedman controller policy was restored.')
        elif (rec / 'PAUSED.json').exists() and p == value['target_stage']:
            print('PAUSED: iteration %03d batch %03d prior update and checkpoint saved.' %
                  (value['iteration'] or 0, value['batch'] or 0))
        else:
            print('DRAINING toward stage %d: iteration %s batch %s.' %
                  (value['target_stage'], value['iteration'], value['batch']))
            if value['target_stage']:
                row = mb.csvrows(branch / 'stages.csv')[value['target_stage'] - 1]
                n = len((branch / row['genes_file']).read_text().splitlines())
                d = branch / row['directory']
                print('Target batch receipt files: %d/%d' % (len(list((d / 'receipts').glob('*.json'))), n))
    names = mb.names(mb.read(branch / 'config.json'))
    rows = [r for r in s.queue(mb) if r['name'] in names]
    workers = [r for r in rows if r['name'] == names[1]]
    print('Workers: %d running, %d pending, %d other; controllers: %d.' %
          (sum(r['state'] == 'RUNNING' for r in workers), sum(r['state'] == 'PENDING' for r in workers),
           sum(r['state'] not in ('RUNNING', 'PENDING') for r in workers), len(rows) - len(workers)))
    for name in ('ERROR.json', 'pending_submission.json'):
        if (branch / name).exists():
            print(name + ': ' + (branch / name).read_text())
    print('A reserved successor may briefly start after pausing, observe the checkpoint and exit without submitting genes.')


def resume(branch):
    mb = s.load_runtime(branch)
    original = verify_freedman(branch)
    rec = record(branch)
    check_error(branch)
    if not (rec / 'PAUSED.json').exists():
        raise RuntimeError('Wait for PAUSED before using this resume command')
    if not (rec / 'RESUMED.json').exists():
        request(mb, branch)
    # Execute in its own process, so its original support module and checksums
    # are used. The existing installer is idempotent and preserves all workers.
    s.subprocess.check_call([s.sys.executable, str(original / 'install.py'), '--branch', str(branch)])
    mb.atomic(rec / 'RESUMED.json', dict(time=mb.time.time(), progress=progress(mb, branch)))
    print('Resumed the same run with pi-dfreedman, 24G first attempts and 48G retries.')


def main():
    s.verify_self()
    if not socket.gethostname().split('.')[0].startswith('midway2-'):
        raise RuntimeError('Run this pause bundle on Midway2. No jobs changed.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['start', 'status', 'resume'])
    parser.add_argument('--branch', type=Path, default=s.DEFAULT_BRANCH)
    args = parser.parse_args()
    {'start': install, 'status': status, 'resume': resume}[args.action](args.branch.resolve())


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print('STOP: ' + str(exc), file=s.sys.stderr)
        s.sys.exit(1)
