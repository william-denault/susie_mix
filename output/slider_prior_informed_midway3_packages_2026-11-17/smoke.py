"""Isolated Midway3 environment check and three-gene replay; no EM mutations."""
import argparse
import contextlib
import csv
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
BRANCH = Path('/project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em')
ACCOUNT = 'pi-dfreedman'
LABEL = 'slider_prior_informed_midway3_packages_2026-11-17'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def atomic(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.tmp.' + str(os.getpid()))
    with temp.open('w') as f:
        json.dump(value, f, indent=2, sort_keys=True)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())
    os.replace(str(temp), str(path))


def verify(folder, manifest):
    folder = folder.resolve()
    for line in manifest.decode().splitlines():
        digest, name = line.split('  ', 1)
        path = folder / name
        if path.is_symlink() or folder not in path.resolve().parents or sha(path) != digest:
            raise RuntimeError('Changed or missing file: ' + str(path))


def verify_bundle():
    verify(HERE, (HERE / 'SHA256SUMS').read_bytes())


def check_host():
    if not socket.gethostname().split('.')[0].startswith('midway3-'):
        raise RuntimeError('Run this bundle on a Midway3 login node, not Midway2. No jobs submitted.')


@contextlib.contextmanager
def lock(path):
    import fcntl
    with Path(path).open('a') as f:
        fcntl.flock(f.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def command(args):
    return subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          universal_newlines=True, timeout=120)


def verify_source(branch):
    baseline = (HERE / 'runtime/SHA256SUMS').read_bytes()
    if (branch / 'code/SHA256SUMS').read_bytes() != baseline:
        raise RuntimeError('Installed EM runtime differs from the reviewed online-zero-v2 runtime')
    verify(branch / 'code', baseline)
    cfg = read(branch / 'config.json')
    if (Path(cfg['branch']).resolve() != branch or
            Path(cfg['source']).resolve() / 'workflows/slider_prior_informed_em' != branch or
            cfg.get('mode') != 'online_from_zero' or cfg.get('rho') != .8 or
            cfg.get('bundle_sha256') != hashlib.sha256(baseline).hexdigest()):
        raise RuntimeError('Unexpected active EM configuration')
    for name, digest in read(branch / 'frozen_inputs.json').items():
        path = branch / name
        if branch not in path.resolve().parents or sha(path) != digest:
            raise RuntimeError('Frozen input changed: ' + name)
    return cfg


def default_work(label):
    user = os.environ.get('USER', '')
    if not re.fullmatch(r'[A-Za-z0-9_-]+', user):
        raise RuntimeError('Missing/invalid USER')
    if not re.fullmatch(r'[A-Za-z0-9_-]+', label):
        raise RuntimeError('Invalid run label')
    return Path('/scratch/midway3') / user / (LABEL + '_' + label)


def submission_command(work, kind, indices=None, retry=False):
    cfg = read(work / 'config.json')
    args = ['sbatch', '--parsable', '--export=ALL', '--account=' + ACCOUNT,
            '--partition=caslake', '--nodes=1', '--ntasks=1', '--cpus-per-task=' + ('2' if kind == 'setup' else '1'),
            '--mem=' + ('16G' if kind == 'setup' else '48G' if retry else '24G'),
            '--time=' + ('02:00:00' if kind == 'setup' else '06:00:00'),
            '--job-name=slide_m3_smoke_' + kind, '--chdir=' + str(work),
            '--output=' + str(work / 'logs' / (kind + '_%A_%a.out')),
            '--error=' + str(work / 'logs' / (kind + '_%A_%a.err'))]
    if kind == 'fit':
        args += ['--array=' + ','.join(str(i) for i in indices) + '%3']
    args += [str(HERE / (kind + '_job')), str(HERE), str(work), cfg['branch'], cfg['r_module']]
    return args


def submit(work, key, args, dry_run=False):
    receipt = work / (key + '_submission.json')
    pending = work / (key + '_submission_pending.json')
    if receipt.exists():
        print('Already submitted ' + key + ': ' + read(receipt)['job'], flush=True)
        return read(receipt)['job']
    if pending.exists():
        raise RuntimeError('Unresolved submission acknowledgement: ' + str(pending) + '; inspect Slurm before retrying')
    if dry_run:
        checked = command(args[:1] + ['--test-only'] + args[1:])
        (work / 'submission_preflight.txt').write_text(checked.stdout + checked.stderr)
        if checked.returncode:
            raise RuntimeError('Slurm rejected the smoke-test request: ' + checked.stderr.strip())
    atomic(pending, dict(command=args, time=time.time()))
    result = command(args)
    # Preserve an ambiguous result; never silently replay a submission.
    if result.returncode or not re.fullmatch(r'\d+(?:;[A-Za-z0-9_.-]+)?\s*', result.stdout):
        raise RuntimeError('Submission not confirmed; retained journal. ' + result.stderr.strip())
    job = result.stdout.strip().split(';')[0]
    atomic(receipt, dict(job=job, command=args, time=time.time()))
    pending.unlink()
    print('Submitted ' + key + ' ' + job, flush=True)
    return job


def start(branch, work, r_module):
    check_host()
    branch = branch.resolve()
    work = work.resolve()
    if not re.fullmatch(r'R/[A-Za-z0-9_.+-]+', r_module):
        raise RuntimeError('Invalid R module')
    src = verify_source(branch)
    if work == Path(src['source']).resolve() or Path(src['source']).resolve() in work.parents:
        raise RuntimeError('Smoke outputs must be outside the active scientific project')
    work.mkdir(parents=True, exist_ok=True)
    (work / 'logs').mkdir(exist_ok=True)
    (work / 'r_library').mkdir(exist_ok=True)
    with lock(work / '.launch.lock'):
        cfg = dict(branch=str(branch), bundle=str(HERE), r_module=r_module,
                   bundle_sha256=sha(HERE / 'SHA256SUMS'), model_sha256=sha(branch / 'model.rds'))
        if (work / 'config.json').exists():
            if read(work / 'config.json') != cfg:
                raise RuntimeError('Existing smoke workspace differs; select a new --label')
        else:
            shutil.copyfile(str(branch / 'model.rds'), str(work / 'model.rds'))
            if sha(work / 'model.rds') != cfg['model_sha256']:
                raise RuntimeError('Model snapshot checksum mismatch')
            atomic(work / 'config.json', cfg)
        submit(work, 'setup', submission_command(work, 'setup'), dry_run=True)
    print('Smoke workspace: ' + str(work), flush=True)
    print('After environment checks pass, the setup job submits three 24G gene tasks. The active EM is untouched.', flush=True)


def verify_work(work):
    cfg = read(work / 'config.json')
    if cfg['bundle'] != str(HERE) or cfg['bundle_sha256'] != sha(HERE / 'SHA256SUMS'):
        raise RuntimeError('Wrong smoke bundle/workspace')
    if sha(work / 'model.rds') != cfg['model_sha256']:
        raise RuntimeError('Smoke model snapshot changed')
    return cfg


def submit_fits(work):
    check_host()
    verify_work(work)
    with lock(work / '.launch.lock'):
        if not (work / 'ENVIRONMENT_PASS.txt').is_file():
            raise RuntimeError('Environment check has not passed')
        with (work / 'genes.csv').open(newline='') as f:
            genes = list(csv.DictReader(f))
        if len(genes) != 3 or [r['index'] for r in genes] != ['1', '2', '3']:
            raise RuntimeError('Expected exactly three smoke-test genes')
        submit(work, 'fit', submission_command(work, 'fit', [1, 2, 3]))


def retry_oom(work):
    check_host()
    verify_work(work)
    with lock(work / '.launch.lock'):
        job = read(work / 'fit_submission.json')['job']
        result = command(['sacct', '-n', '-P', '-j', job, '--format=JobID%40,State%40'])
        if result.returncode:
            raise RuntimeError(result.stderr)
        states = {}
        for line in result.stdout.splitlines():
            fields = line.split('|')
            if len(fields) >= 2 and re.fullmatch(re.escape(job) + r'_[123]', fields[0].strip()):
                states[int(fields[0].strip().split('_')[1])] = fields[1].strip().split()[0].rstrip('+')
        terminal = {'COMPLETED', 'OUT_OF_MEMORY', 'FAILED', 'TIMEOUT', 'CANCELLED', 'NODE_FAIL', 'PREEMPTED'}
        if set(states) != {1, 2, 3} or any(s not in terminal for s in states.values()):
            raise RuntimeError('Wait for all three original smoke tasks to finish before retrying OOMs')
        indices = [i for i in sorted(states) if states[i] == 'OUT_OF_MEMORY' and not (work / ('summary_%d.csv' % i)).exists()]
        if not indices:
            print('No OUT_OF_MEMORY smoke tasks require a retry. No jobs submitted.')
            return
        submit(work, 'retry', submission_command(work, 'fit', indices, retry=True))


def status(work):
    print('Smoke workspace: ' + str(work))
    if not (work / 'config.json').is_file():
        print('Not started. Run start.sh on Midway3.')
        return
    jobs = [read(p)['job'] for p in sorted(work.glob('*_submission.json'))]
    for name in ('package_build_status.txt', 'PRIVATE_PACKAGES_PASS.txt', 'ENVIRONMENT_PASS.txt', 'setup_ERROR.txt', 'PACKAGE_ERROR.txt'):
        if (work / name).exists():
            print(name + ': ' + (work / name).read_text().strip())
    if (work / 'packages.csv').exists():
        with (work / 'packages.csv').open(newline='') as f:
            for row in csv.DictReader(f):
                print('Package %s: expected %s; actual %s; load %s' %
                      (row['package'], row['expected'], row['actual'], row['load']))
    if (work / 'setup_ERROR.txt').exists():
        for path in sorted((work / 'logs').glob('setup_*.err')):
            print(str(path) + ':\n' + '\n'.join(path.read_text(errors='replace').splitlines()[-15:]))
    if (work / 'setup_ERROR.txt').exists():
        logs = sorted((work / 'package_logs').glob('*.log'))
        if logs:
            print(str(logs[-1]) + ':\n' + '\n'.join(logs[-1].read_text(errors='replace').splitlines()[-20:]))
    if (work / 'private_packages.csv').exists():
        with (work / 'private_packages.csv').open(newline='') as f:
            for row in csv.DictReader(f):
                if row['actual'] != row['expected'] or row['load'] != 'OK' or row['private'] != 'TRUE':
                    print('Private package issue: ' + str(row))
    summaries = []
    for index in (1, 2, 3):
        path = work / ('summary_%d.csv' % index)
        if path.exists():
            with path.open(newline='') as f:
                row = next(csv.DictReader(f))
            summaries.append(row)
            print('%s: %s; %s tissues; %s elapsed seconds; comparison %s' %
                  (row['gene'], row['validation'], row['tissues'], row['elapsed_seconds'], row['comparison']))
        elif (work / ('fit_%d_ERROR.txt' % index)).exists():
            print((work / ('fit_%d_ERROR.txt' % index)).read_text().strip())
    if len(summaries) == 3:
        passed = all(r['validation'] == 'PASS' and r['comparison'] == 'MATCH' for r in summaries)
        print('OVERALL: ' + ('PASS - three validated full-gene replays agree within the stated tolerances.' if passed else
                            'REVIEW - see per-tissue comparisons before migration.'))
    else:
        print('Completed validated gene replays: %d/3' % len(summaries))
    if jobs:
        result = command(['sacct', '-j', ','.join(jobs), '--units=M', '-P',
                          '--format=JobID%30,JobName%30,Account%20,Partition,State,Elapsed,TotalCPU,MaxRSS,ExitCode'])
        print(result.stdout or result.stderr)
    print('Detailed diagnostics and logs are under the smoke workspace. MaxRSS is reported on .batch rows.')


def main():
    verify_bundle()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['start', 'submit-fits', 'status', 'retry-oom'])
    parser.add_argument('--label', default='baseline')
    parser.add_argument('--branch', type=Path, default=BRANCH)
    parser.add_argument('--r-module', default='R/4.2.0')
    parser.add_argument('--work', type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    work = (args.work or default_work(args.label)).resolve()
    if args.action == 'start':
        if args.work:
            raise RuntimeError('Use --label to select a fresh smoke workspace')
        start(args.branch, work, args.r_module)
    elif args.action == 'submit-fits':
        submit_fits(work)
    elif args.action == 'retry-oom':
        retry_oom(work)
    else:
        status(work)


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print('STOP: ' + str(exc), file=sys.stderr)
        sys.exit(1)
