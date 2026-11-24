"""Preserve iteration 025 and resume five online scans at rho=0.8."""
import csv
import io
import re
from pathlib import Path
from support import read

TAG = 'rho08_026_030_2026-11-15'


def csv_bytes(rows):
    buf = io.StringIO(newline='')
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader(); writer.writerows(rows)
    return buf.getvalue().encode()


def baseline_schedule():
    rows = []
    for i in range(15, 31):
        online = i <= 20 or 24 <= i <= 28
        count = (9 if i <= 16 else 18 if i <= 20 else 61) if online else 1
        rho = (.3 if i <= 16 else .5 if i <= 20 else .8 if i <= 26 else .5 if i == 27 else .3) if online else 1.
        index = (i-14 if i <= 20 else i-20 if i <= 23 else i-17 if online else i-25)
        rows.append(dict(iteration=i, phase='minibatch' if online else 'full',
                         batches=count, rho=rho, pass_index=index))
    return rows


def prepare(branch, mb, state):
    cfg = read(branch/'config.json'); old = mb.csvrows(branch/'stages.csv')
    checkpoint = mb.csvrows(state/'checkpoint.csv')[0]
    progress = int(checkpoint['stage']); published = int(mb.csvrows(branch/'progress.csv')[0]['stage'])
    genes = (state/'cohort.txt').read_text().splitlines(); cohort = set(genes)
    if int(checkpoint['genes']) != 18263 or len(genes) != 18263 or len(cohort) != 18263:
        raise RuntimeError('Unexpected expanded gene cohort')
    if any(not re.fullmatch(r'[A-Za-z0-9_.-]+', g) or g in ('.', '..') for g in genes):
        raise RuntimeError('Unsafe gene identifier')
    if cfg.get('iteration_schedule') != baseline_schedule() or len(old) != 400 or \
       [int(r['stage']) for r in old] != list(range(1, 401)) or not 196 <= progress <= 215 or published not in (progress, progress-1):
        raise RuntimeError('Expected the 400-stage taper plan with 025 batch 42 or later committed')
    for setting in baseline_schedule():
        i = setting['iteration']; rows = [r for r in old if int(r['iteration']) == i]
        if len(rows) != setting['batches'] or [int(r['batch']) for r in rows] != list(range(1, len(rows)+1)):
            raise RuntimeError('Unexpected baseline batch numbering')
        selected = []
        for row in rows:
            group = '../../results_slide_prior_em/iteration_%03d' % i
            suffix = '/batches/batch_%02d' % int(row['batch']) if setting['phase'] == 'minibatch' else '/batches/full_step'
            if row['phase'] != setting['phase'] or int(row['pass']) != setting['pass_index'] or float(row['rho']) != setting['rho'] or \
               row['group'] != group or row['directory'] != group+suffix or row['results_dir'] != group+'/results':
                raise RuntimeError('Unexpected baseline stage definition')
            p = Path(row['genes_file'])
            if p.is_absolute() or '..' in p.parts or not p.parts or p.parts[0] != 'plan':
                raise RuntimeError('Unexpected gene-list path')
            members = (branch/p).read_text().splitlines()
            if not members or len(set(members)) != len(members):
                raise RuntimeError('Empty/duplicate baseline batch')
            selected += members
        if len(selected) != 18263 or set(selected) != cohort:
            raise RuntimeError('Baseline cohort differs across scans')
    root = Path(cfg['source'])/'results_slide_prior_em'
    for d in root.glob('iteration_*'):
        if not re.fullmatch(r'iteration_[0-9]+', d.name): continue
        i = int(d.name[10:])
        if i >= 26: raise RuntimeError('Iteration %03d already exists; no started work will be replaced' % i)
        if i >= 15 and (d.is_symlink() or d.resolve().parent != root.resolve() or
                        not (d/'ONLINE_OWNER.json').exists() or read(d/'ONLINE_OWNER.json').get('workflow_id') != cfg['id']):
            raise RuntimeError('Unexpected ownership of iteration '+str(i))
    for p in (branch/'tasks').glob('task_*/task.json'):
        if not 1 <= int(read(p)['stage']) <= 215:
            raise RuntimeError('A task for 026 or later already exists; current work is unchanged')
    prefix = [r.copy() for r in old if int(r['iteration']) <= 25]
    if len(prefix) != 215: raise RuntimeError('Unexpected protected stage prefix')
    new = prefix[:]; schedule = [r.copy() for r in baseline_schedule() if r['iteration'] <= 25]
    frozen = read(branch/'frozen_inputs.json')
    for i in range(26, 31):
        if i <= 28:
            for row in old:
                if int(row['iteration']) == i:
                    row = row.copy(); row['rho'] = '0.8'; new.append(row)
        else:
            # The November 10 taper retained the original frozen online plans.
            # Reuse their exact membership/order rather than resampling genes.
            selected = []
            for batch in range(1, 62):
                path = 'plan/extend_024_038_2026-11-09/iteration_%03d_batch_%02d.txt' % (i, batch)
                if path not in frozen or not (branch/path).is_file() or mb.sha(branch/path) != frozen[path]:
                    raise RuntimeError('Missing/changed original online batch: '+path)
                members = (branch/path).read_text().splitlines(); selected += members
                if len(members) != (300 if batch <= 24 else 299):
                    raise RuntimeError('Unexpected original online batch size')
                group = '../../results_slide_prior_em/iteration_%03d' % i
                row = prefix[-1].copy()
                row.update(stage=str(len(new)+1), iteration=str(i), phase='minibatch', batch=str(batch),
                           rho='0.8', group=group, directory=group+'/batches/batch_%02d'%batch,
                           results_dir=group+'/results', genes_file=path, **{'pass': str(i-17)})
                new.append(row)
            if len(selected) != 18263 or set(selected) != cohort:
                raise RuntimeError('Original online cohort differs across scans')
        schedule.append(dict(iteration=i, phase='minibatch', batches=61, rho=.8, pass_index=i-17))
    if new[:215] != old[:215] or len(new) != 520 or [int(r['stage']) for r in new] != list(range(1, 521)):
        raise RuntimeError('Protected prefix or new schedule changed unexpectedly')
    previous_schedule = cfg['iteration_schedule']; previous_change = cfg['schedule_change']
    cfg.update(passes=13, full_steps=3, iteration_schedule=schedule,
        online_schedule=[dict(iteration=r['iteration'], batches=r['batches'], rho=r['rho']) for r in schedule if r['phase']=='minibatch'],
        schedule_change=dict(tag=TAG, start_iteration=26, previous_change=previous_change,
            previous_schedule=previous_schedule, policy='preserve_every_started_iteration', final_iteration=30))
    summary = dict(start_iteration=26, kept_through_iteration=25, checkpoint_stage=progress,
        preserved_plan_stages=215, total_stages=520, final_iteration=30, genes=18263, batches=61,
        batch_sizes=[300]*24+[299]*37, runtime_order_file=cfg['runtime_order_file'],
        schedule=[r for r in schedule if r['iteration']>=25])
    return cfg, csv_bytes(new), {}, summary
