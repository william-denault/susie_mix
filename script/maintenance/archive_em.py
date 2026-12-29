#!/usr/bin/env python3
"""Snapshot EM provenance, code and logs to a new private ZIP. Python 3.6+.

    python3 script/maintenance/archive_em.py --root . --out archive/em/metadata.zip

Use a new output name for each snapshot. Keep the ZIP on authorized storage.
It may contain internal paths and logs. It is not a checkpoint backup.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import stat
import sys
import tempfile
import time
import zipfile
from collections import Counter


# Explicit scope. Ignore baseline/raw results, source data, temporary trees,
# installed packages, enrichment and simulation results even inside a deployment.
ROOTS = re.compile(
    r'^(job|script|recovery|experiments|workflows|output|results_em|'
    r'results_slide_prior.*|summary_slider_em|slider_fit_npmle_unimod.*)$', re.I)
SCRIPTS = re.compile(
    r'^(scan_job|scan_tissue_attempt|informed_em|maintenance|analysis|'
    r'analysis_slider_.*|susie.*|slider.*|initialization.*)$', re.I)
OUTPUTS = re.compile(r'^(slider_(online|prior|smooth|rolling|storage|subset|2tissue|'
                     r'triangular|npmle|l1)|slide_prior_|em_|.*squarem|.*minibatch)', re.I)
OMIT = re.compile(
    r'^(results|raw|raw_data|data|input_data|genotypes?|phenotypes?|'
    r'fits?|checkpoints?|cache|__pycache__|vendor|library|r_library|packages|'
    r'temp.*|tmp.*|scratch.*|plink.*|plot[s_]?.*|descriptive_results|'
    r'followup|vs_susie.*|simulation.*|simulations?|archive|enrichment.*)$', re.I)
PRIVATE = re.compile(
    r'(^|[/_.-])(password|passwd|credential[s]?|private.key|secret[s]?|access.token|'
    r'api.key|id_rsa|id_ed25519|renviron|netrc|ssh|aws|env)([/_.-]|$)', re.I)
CODE = re.compile(r'\.(r|rmd|rscript|sh|bash|py|sbatch|slurm|pbs|job)$', re.I)
DOC = re.compile(r'^(readme.*|.*sha256sums.*|validation|decision|reproducibility|'
                 r'sessioninfo|versions|requirements)(\.(md|txt|csv))?$', re.I)
META = re.compile(
    r'(^|[_.-])(manifest|settings|config|state|history|priors?|weights|grid|'
    r'iteration_summary|source_audit|fit_audit|file_audit|import_audit|'
    r'provenance|timing|runtime|trace|elapsed|progress|status|scheduler|'
    r'jobs?|job_ids?|sacct|owner|metadata|sessioninfo|versions?|pooled_counts|'
    r'component_counts|chromosome_exclusions|batch(es)?|updates?|'
    r'failures|receipt|completed|summary_metadata)([_.-]|$)', re.I)
RDS = {'settings.rds', 'component_counts.rds', 'chromosome_scope.rds',
       'em_summary_metadata.rds', 'manifest.rds', 'priors.rds', 'pooled_counts.rds'}
LOG = re.compile(r'\.(log|out|err)(\.gz)?$', re.I)
TEXT = re.compile(r'\.(csv|txt|tsv|json|jsonl|yaml|yml)(\.gz)?$', re.I)


def is_link(info):
    # Junctions on Windows can look like ordinary directories.
    return stat.S_ISLNK(info.st_mode) or bool(getattr(info, "st_file_attributes", 0) & 0x400)


def category(parts):
    name = parts[-1].lower()
    if len(parts) == 1:
        if name in ('prior_history.csv', 'prior_history_long.csv', 'iteration_summary.csv'):
            return 'metadata'
        if name.startswith(('slurm-', 'em_susie_', 'slider_')) and LOG.search(name):
            return 'log'
        return None
    if LOG.search(name):
        return 'log'
    if name in RDS:
        return 'metadata'
    if 'completed' in parts or 'receipts' in parts:
        if name.endswith(('.done', '.csv', '.json', '.txt', '.complete')):
            return 'receipt'
    if name.endswith('.done') or name == 'complete':
        return 'receipt'
    if name == 'genes.csv' or (TEXT.search(name) and META.search(name)):
        return 'metadata'
    if CODE.search(name) or name.endswith('_job') or name == 'makefile':
        return 'code'
    if parts[0] == 'job' and '.' not in name and 'logs' not in parts:
        return 'launcher'
    if name.endswith('.md') or DOC.match(name):
        return 'documentation'
    return None


def candidates(root, counts, parts=()):
    with os.scandir(str(root.joinpath(*parts))) as entries:
        entries = sorted(entries, key=lambda entry: entry.name)
    for entry in entries:
        name = entry.name
        if name.startswith('.') or PRIVATE.search(name) or '\\' in name:
            continue
        path = parts + (name,)
        if not parts and not ROOTS.match(name) and not category(path):
            continue
        # Windows DirEntry.stat may return zero device and inode fields.
        info = os.lstat(entry.path) if os.name == 'nt' else entry.stat(follow_symlinks=False)
        if is_link(info):
            counts['links_skipped'] += 1
            continue
        if stat.S_ISDIR(info.st_mode):
            if OMIT.match(name) or (not parts and not ROOTS.match(name)):
                continue
            if parts == ('script',) and not SCRIPTS.match(name):
                continue
            if parts == ('output',) and not OUTPUTS.match(name):
                continue
            yield from candidates(root, counts, path)
        elif stat.S_ISREG(info.st_mode):
            kind = category(path)
            if kind:
                yield '/'.join(path), kind, info


def write_member(z, root, path, info):
    sha = hashlib.sha256()
    stamp = time.gmtime(info.st_mtime)[:6]
    if not 1980 <= stamp[0] <= 2107:
        stamp = (1980, 1, 1, 0, 0, 0)
    meta = zipfile.ZipInfo('files/' + path, stamp)
    meta.compress_type = zipfile.ZIP_DEFLATED
    meta.external_attr = (info.st_mode & 0xffff) << 16
    with open(str(root / path), 'rb') as source:
        if not os.path.samestat(info, os.fstat(source.fileno())):
            raise OSError('File changed during scan: ' + path)
        if meta.filename.endswith('/'):
            raise ValueError('Invalid member name: ' + path)
        remaining = info.st_size
        with z.open(meta, 'w', force_zip64=remaining >= 2**31 - 1) as dest:
            while remaining:
                block = source.read(min(1024 * 1024, remaining))
                if not block:
                    raise OSError('File truncated during scan: ' + path)
                sha.update(block)
                dest.write(block)
                remaining -= len(block)
        after = os.fstat(source.fileno())
    changed = after.st_mtime_ns != info.st_mtime_ns or after.st_size != info.st_size
    return sha.hexdigest(), 'changed_during_read' if changed else 'ok'


def archive(root, output, limit, select=candidates):
    root = root.resolve()
    if not root.is_dir():
        raise ValueError('Project root not found')
    output = output.absolute()
    if not output.name.lower().endswith('.zip'):
        raise ValueError('Choose a new .zip file')
    if os.path.lexists(str(output)):
        raise FileExistsError('Output already exists: ' + str(output))
    output.parent.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    # Publish atomically without replacing an existing name. Windows rename
    # fails if the destination exists. POSIX link has the same guarantee.
    with tempfile.TemporaryDirectory(dir=str(output.parent)) as work:
        work = Path(work)
        staged = work / 'snapshot.zip'
        with zipfile.ZipFile(str(staged), 'x', zipfile.ZIP_DEFLATED) as z:
            os.chmod(str(staged), 0o600)
            with (work / 'manifest.csv').open('w', newline='', encoding='utf-8') as mf, \
                    (work / 'indexed_only.csv').open('w', newline='', encoding='utf-8') as ix:
                manifest, excluded = csv.writer(mf), csv.writer(ix)
                fields = ['original_path', 'kind', 'bytes', 'modified_utc']
                manifest.writerow(fields + ['sha256', 'status'])
                excluded.writerow(fields + ['reason'])
                for path, kind, info in select(root, counts):
                    row = [path, kind, info.st_size,
                           time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(info.st_mtime))]
                    if info.st_size > limit:
                        excluded.writerow(row + ['above per-file byte limit %d' % limit])
                        counts['indexed_only'] += 1
                        continue
                    digest, status = write_member(z, root, path, info)
                    manifest.writerow(row + [digest, status])
                    counts['archived'] += 1
                    if status != 'ok':
                        counts[status] += 1
            if not counts['archived'] and not counts['indexed_only']:
                raise ValueError('No matching EM files under ' + str(root))
            for name in ('manifest.csv', 'indexed_only.csv'):
                z.write(str(work / name), name)
            z.writestr('README.txt',
                       'Selected EM provenance and job sources. Preserve privately.\n'
                       'Each manifest row corresponds to files/<original_path>.\n'
                       'Large matching files appear in indexed_only.csv with no payload.\n'
                       'Raw fits, data, links and temporary trees are outside this snapshot.\n'
                       'Repeat with a fresh output after active logs have stopped changing.\n')
        if os.name == 'nt':
            os.rename(str(staged), str(output))
        else:
            os.link(str(staged), str(output))
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path('.'))
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--max-mib', type=int, default=32,
                        help='Per-file limit in MiB, default 32')
    args = parser.parse_args()
    if args.max_mib < 1:
        parser.error('--max-mib must be positive')
    try:
        counts = archive(args.root, args.out, args.max_mib * 1024**2)
    except (OSError, ValueError, zipfile.LargeZipFile) as exc:
        print('Snapshot stopped: {}'.format(exc), file=sys.stderr)
        return 1
    print('{}: {} archived, {} large files indexed only, {} links skipped, {} changed during read'
          .format(args.out, counts['archived'], counts['indexed_only'], counts['links_skipped'],
                  counts['changed_during_read']))
    return 2 if counts['changed_during_read'] else 0


if __name__ == '__main__':
    sys.exit(main())
