#!/usr/bin/env python3
"""Read-only RCC inventory; Python 3.6+, standard library only.

No job commands, imports of workflow code, RDS reads, deletions or changes to
analysis files. The optional JSON report must be outside the project directory.
File categories are evidence for review, never a deletion recommendation.
"""
import argparse
import collections
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import time

sys.dont_write_bytecode = True

# Keep these scientific outputs entirely out of this inventory traversal.
PROTECTED = {
    'results', 'results_em', 'results_slide', 'simulation results',
    'simulation_results', '.git',
}


def category(filename, parents):
    lower = filename.lower()
    if lower.endswith(('.out', '.err', '.log')):
        return 'job_logs_REVIEW_ONLY'
    if filename.startswith(('.em_write_', '.two_write_')):
        return 'interrupted_save_REVIEW_ONLY'
    if 'temp_plink' in '/'.join(parents):
        return 'plink_workspace_REVIEW_ONLY'
    if filename.endswith('.lock') or 'locks' in parents or 'gene_locks' in parents:
        return 'locks_REVIEW_ONLY'
    if 'receipts' in parents or 'success' in parents:
        return 'completion_receipts_KEEP_UNTIL_DEPENDENCY_CHECK'
    if 'summaries' in parents:
        return 'gene_summaries_KEEP_UNTIL_DEPENDENCY_CHECK'
    if filename in ('task.json', 'submission.json', 'task_index.json'):
        return 'task_registration_KEEP'
    if 'results' in parents:
        return 'slider_fitted_results_KEEP'
    if 'history' in lower or 'prior' in lower or 'counts' in lower:
        return 'priors_history_counts_KEEP'
    return 'other_UNCLASSIFIED'


def workflow_metadata(project):
    reports = []
    base = project / 'workflows'
    if not base.is_dir() or base.is_symlink():
        return reports
    for branch in sorted(base.iterdir()):
        if not branch.is_dir() or branch.is_symlink():
            continue
        item = {'branch': str(branch), 'code_sha256': {}, 'markers': {}}
        for name in ('minibatch.py', 'engine.R', 'submission_receipts.py', 'run.py'):
            p = branch / 'code' / name
            if p.is_file() and not p.is_symlink():
                with p.open('rb') as f:
                    item['code_sha256'][name] = hashlib.sha256(f.read()).hexdigest()
        for name in ('ERROR.json', 'pending_submission.json', 'DONE.json', 'HANDOFF.json'):
            item['markers'][name] = (branch / name).exists()
        # Only the tiny progress and schedule CSVs; never deserialize state.rds.
        try:
            with (branch / 'progress.csv').open(newline='') as f:
                progress = next(csv.DictReader(f))
            item['progress'] = progress
            stage = int(progress['stage'])
            with (branch / 'stages.csv').open(newline='') as f:
                item['next_stage'] = next((r for r in csv.DictReader(f)
                                          if int(r['stage']) == stage + 1), None)
        except (OSError, KeyError, ValueError, StopIteration) as exc:
            item['progress_read_note'] = str(exc)
        reports.append(item)
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', default='/project2/mstephens/wdenault/susie_mix')
    parser.add_argument('--report', help='One JSON report outside the analysis folder')
    args = parser.parse_args()
    project = Path(args.project).resolve()
    if not project.is_dir():
        parser.error('Project folder does not exist: ' + str(project))
    report_path = Path(args.report).resolve() if args.report else None
    if report_path and (report_path == project or project in report_path.parents):
        parser.error('Write the report in HOME, outside the project.')
    if report_path and report_path.exists():
        parser.error('Report already exists; choose a new report filename.')
    started = time.time()
    counts = collections.defaultdict(collections.Counter)
    kinds = collections.Counter()
    excluded = []
    errors = []
    error_count = [0]
    seen = 0
    last_message = started
    device = project.stat().st_dev

    def error(exc):
        error_count[0] += 1
        if len(errors) < 30:
            errors.append(str(exc))

    def add(parts, kind, empty=False):
        # Roll up depths 1..3; never retain a per-file manifest in RAM.
        keys = {'/'.join(parts[:n]) for n in range(1, min(3, len(parts)) + 1)}
        if not keys:
            keys = {'[project root]'}
        for key in keys:
            counts[key][kind] += 1
            if empty:
                counts[key]['empty_directories'] += 1

    print('Read-only inventory. Protected result trees are skipped.', flush=True)
    stack = [(str(project), ())]
    while stack:
        directory, parts = stack.pop()
        empty = True
        try:
            with os.scandir(directory) as entries:
                for entry in entries:
                    empty = False
                    if not parts and entry.name in PROTECTED:
                        excluded.append(entry.name)
                        continue
                    try:
                        if entry.is_symlink():
                            add(parts, 'links')
                        elif entry.is_dir(follow_symlinks=False):
                            child_parts = parts + (entry.name,)
                            if os.stat(entry.path, follow_symlinks=False).st_dev != device:
                                excluded.append('/'.join(child_parts) + ' [different filesystem]')
                                continue
                            add(child_parts, 'directories')
                            stack.append((entry.path, child_parts))
                        else:
                            add(parts, 'files')
                            kinds[category(entry.name, parts)] += 1
                        seen += 1
                    except OSError as exc:
                        error(exc)
                    if seen % 10000 == 0 and time.time() - last_message >= 60:
                        print('Counted {:,} entries so far; still scanning.'.format(seen), flush=True)
                        last_message = time.time()
        except OSError as exc:
            error(exc)
            empty = False  # An unreadable directory is not an empty directory.
        if parts and empty:
            for n in range(1, min(3, len(parts)) + 1):
                counts['/'.join(parts[:n])]['empty_directories'] += 1

    rows = []
    for key, value in counts.items():
        row = {'directory': key, 'files': value['files'],
               'directories': value['directories'], 'links': value['links'],
               'empty_directories': value['empty_directories']}
        row['entries'] = row['files'] + row['directories'] + row['links']
        rows.append(row)
    rows.sort(key=lambda r: (-r['entries'], r['directory']))
    top = [r for r in rows if '/' not in r['directory']]
    detail = [r for r in rows if '/' in r['directory']]
    print('\nMAIN FOLDERS (protected outputs excluded)')
    print('{:>12} {:>12} {:>12}  {}'.format('ENTRIES', 'FILES', 'EMPTY DIRS', 'FOLDER'))
    for r in top[:35]:
        print('{entries:12,d} {files:12,d} {empty_directories:12,d}  {directory}'.format(**r))
    print('\nLARGEST SUBFOLDERS (depth up to 3; do not add these to the main totals)')
    for r in detail[:40]:
        print('{entries:12,d} {files:12,d} {empty_directories:12,d}  {directory}'.format(**r))
    print('\nFILE CATEGORIES (classification does NOT authorize removal)')
    for name, count in kinds.most_common():
        print('{:12,d}  {}'.format(count, name))
    print('\nSkipped:', ', '.join(sorted(excluded)))
    print('Traversal errors:', error_count[0])
    for message in errors:
        print('  ' + message)
    metadata = workflow_metadata(project)
    print('\nINSTALLED WORKFLOW CHECKPOINTS / CODE HASHES')
    print(json.dumps(metadata, indent=2))
    report = dict(project=str(project), started=started, finished=time.time(),
                  inventory_only=True, deletion_candidates_approved=False,
                  protected_or_untraversed=sorted(excluded), entries_scanned=seen,
                  top_level=top, subfolders=detail[:1000], file_categories=dict(kinds),
                  traversal_error_count=error_count[0], traversal_errors=errors,
                  workflows=metadata,
                  note='Directory-entry counts, not unique quota inodes. Counts can change during the scan.')
    if report_path:
        with report_path.open('x') as f:
            json.dump(report, f, indent=2)
            f.write('\n')
        print('\nReport:', report_path)
    print('No analysis files or jobs were changed. No cleanup is approved by this report.')


if __name__ == '__main__':
    main()
