"""Add a read-only likelihood export to the existing Midway3 scan."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time
import uuid

sys.dont_write_bytecode = True
import baseline_runtime as base

HERE = Path(__file__).resolve().parent
SOURCE = Path('/project2/mstephens/wdenault/susie_mix/initialization_attempt')
DEFAULT_ROOT = SOURCE / 'likelihoods_2026-11-18'
INPUTS = ('SUMMARY_DONE.json', 'CONFIG_SHA256', 'inputs/READY.rds', 'inputs/genes.csv',
          'summary/lead_snps_details.rds', 'summary/lead_snps_all.rds', 'summary/lead_snps_all.csv.gz')


def source_config(source):
    if base.digest(source/'code/SHA256SUMS') != base.digest(HERE/'scan_baseline_SHA256SUMS'):
        raise RuntimeError('Scan model/code differs from the reviewed fixed-variance uniform-prior scan')
    return base.config(source)


def config(root):
    cfg = base.read(root/'config.json')
    if cfg['root'] != str(root.resolve()) or base.digest(root/'config.json') != (root/'CONFIG_SHA256').read_text().strip():
        raise RuntimeError('Export configuration changed')
    base.verify_code(root/'code')
    if base.digest(root/'code/SHA256SUMS') != cfg['bundle_manifest_sha256']:
        raise RuntimeError('Export code identity changed')
    source = Path(cfg['source'])
    source_config(source)
    if base.digest(source/'config.json') != cfg['source_config_sha256']:
        raise RuntimeError('Source scan identity changed')
    return cfg


def input_snapshot(source):
    marker = base.read(source/'SUMMARY_DONE.json')
    if marker.get('status') not in ('COMPLETE','COMPLETE_WITH_FAILURES') or marker.get('summary') != str(source/'summary/lead_snps_all.csv.gz'):
        raise RuntimeError('Unexpected source completion marker')
    return {name:base.digest(source/name) for name in INPUTS}


def validate_results(root, cfg):
    results = root/'results'
    base.verify_code(results)  # same hash-manifest format; read-only verification
    provenance = base.read(results/'provenance.json')
    if provenance['source'] != cfg['source'] or provenance['export_manifest_sha256'] != cfg['bundle_manifest_sha256']:
        raise RuntimeError('Export results belong to another source/code version')
    if provenance['source_sha256'] != input_snapshot(Path(cfg['source'])):
        raise RuntimeError('Source summaries changed after export')
    return provenance


def publish_done(root, cfg):
    provenance = validate_results(root,cfg)
    base.atomic(root/'DONE.json',dict(time=time.time(),results=str(root/'results'),
        source_status=provenance['source_status'],counts=provenance['counts'],
        output_manifest_sha256=base.digest(root/'results/SHA256SUMS')))


def export(root, cfg):
    source = Path(cfg['source'])
    if (root/'results').exists():
        publish_done(root,cfg);return  # recover interruption after atomic publication
    before = input_snapshot(source)
    stage = root/'staging'/('export_'+uuid.uuid4().hex)
    stage.mkdir(parents=True)
    subprocess.check_call(['Rscript','--vanilla',str(root/'code/export_likelihoods.R'),
                          str(source),str(stage),str(root/'code/likelihood_helpers.R')])
    if before != input_snapshot(source):
        raise RuntimeError('Source summaries changed during export; unpublished staging files retained')
    for name in ('lead_snps_all.rds','lead_snps_all.csv.gz'):
        if base.digest(stage/name) != before['summary/'+name]:
            raise RuntimeError('Six-column summary copy changed')
    with (stage/'export_counts.tsv').open(newline='') as f: counts=list(csv.DictReader(f,delimiter='\t'))
    if len(counts)!=1:raise RuntimeError('Invalid export counts')
    base.atomic(stage/'provenance.json',dict(source=str(source),source_sha256=before,
        source_status=base.read(source/'SUMMARY_DONE.json')['status'],counts=counts[0],
        export_manifest_sha256=cfg['bundle_manifest_sha256'],created_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())))
    files=sorted(p for p in stage.rglob('*') if p.is_file())
    (stage/'SHA256SUMS').write_text(''.join(base.digest(p)+'  '+p.relative_to(stage).as_posix()+'\n' for p in files))
    os.replace(str(stage),str(root/'results'))
    publish_done(root,cfg)


def reconcile(root, cfg):
    for p in sorted((root/'jobs').glob('*.intent.json')):base.resolve(root,p.name[:-12],cfg)
    return base.jobs(root)


def launch(root, cfg):
    records=reconcile(root,cfg);rows=base.queue();names={r['name'] for r in records}
    active=[r for r in rows if r['name'] in names]
    if active:
        print('Existing exporter job(s): '+', '.join(r['job'] for r in active));return
    if records:
        states=base.accounting([r['job'] for r in records])
        if any(states.get(r['job']) not in base.TERMINAL for r in records):
            print('Waiting for accounting confirmation; rerun start.sh. No duplicate submitted.');return
    if len(rows)>=1000:
        print('All 1000 queued/running user slots are occupied; rerun start.sh when a slot opens.');return
    key='likelihood_export_%05d'%(len(records)+1)
    base.submit(root,cfg,key,'aggregate',dry_run=True)


def start(root, resume=False):
    base.verify_code(HERE)
    if root != DEFAULT_ROOT.resolve():raise RuntimeError('This extension is scoped to '+str(DEFAULT_ROOT))
    source_cfg=source_config(SOURCE)
    if root.exists() and not (root/'config.json').exists() and any(root.iterdir()):
        raise RuntimeError('Nonempty unrecognized extension directory; no files overwritten')
    root.mkdir(parents=True,exist_ok=True)
    with base.lock(root/'.launch.lock'):
        if not (root/'config.json').exists():
            for d in ('code','jobs','logs','errors','staging'):(root/d).mkdir()
            for line in (HERE/'SHA256SUMS').read_text().splitlines():
                _,name=line.split('  ',1);dest=root/'code'/name;dest.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(str(HERE/name),str(dest))
            shutil.copyfile(str(HERE/'SHA256SUMS'),str(root/'code/SHA256SUMS'))
            cfg=dict(root=str(root),source=str(SOURCE),source_config_sha256=base.digest(SOURCE/'config.json'),
                     id=hashlib.sha256(str(root).encode()).hexdigest()[:8],created_utc=source_cfg['created_utc'],
                     bundle_manifest_sha256=base.digest(HERE/'SHA256SUMS'))
            base.atomic(root/'config.json',cfg)
            (root/'CONFIG_SHA256').write_text(base.digest(root/'config.json')+'\n')
        cfg=config(root)
        if cfg['bundle_manifest_sha256']!=base.digest(HERE/'SHA256SUMS'):raise RuntimeError('Different extension already installed')
        if (root/'results').exists():
            publish_done(root,cfg);print('Likelihood export is complete: '+str(root/'results'));return
        if (root/'ERROR.json').exists():
            if not resume:raise RuntimeError('Inspect export ERROR.json, then use resume.sh')
            os.replace(str(root/'ERROR.json'),str(root/'errors'/('previous_'+uuid.uuid4().hex+'.json')))
        launch(root,cfg)
    print('Exporter uses pi-dfreedman / caslake, 16G, one CPU; waits for the final scan summary if needed.')
    print('Original scan and its jobs are unchanged. Results: '+str(root/'results'))


def tick(root,cfg):
    source=Path(cfg['source'])
    if (root/'ERROR.json').exists():raise RuntimeError('Inspect export ERROR.json and use resume.sh')
    if (source/'SUMMARY_DONE.json').exists():
        base.atomic(root/'heartbeat.json',dict(time=time.time(),state='EXPORTING'))
        export(root,cfg);return True
    if (source/'ERROR.json').exists():raise RuntimeError('Original scan reports ERROR.json; repair that scan, then resume the exporter')
    scan=base.read(source/'heartbeat.json') if (source/'heartbeat.json').exists() else {}
    base.atomic(root/'heartbeat.json',dict(time=time.time(),state='WAITING_FOR_SCAN',scan=scan))
    return False


def run_job(root,key):
    cfg=config(root)
    if os.environ.get('SLURM_JOB_ACCOUNT')!='pi-dfreedman' or os.environ.get('SLURM_JOB_PARTITION')!='caslake':
        raise RuntimeError('Wrong exporter account/partition')
    current=os.environ['SLURM_JOB_ID'];seen=root/'jobs'/(key+'.seen.json')
    if seen.exists() and base.read(seen)['job']!=current:raise RuntimeError('Duplicate exporter identity')
    payload_path=root/'jobs'/(key+'.json')
    payload=base.read(payload_path if payload_path.exists() else root/'jobs'/(key+'.intent.json'))
    if payload['kind']!='aggregate' or payload.get('job',current)!=current:raise RuntimeError('Unexpected exporter job')
    base.atomic(seen,dict(job=current))
    with base.lock(root/'.export.lock'):
        deadline=time.monotonic()+5*3600
        while True:
            if tick(root,cfg):return
            if time.monotonic()>=deadline:
                # Only reserve a successor near rotation, not during the whole wait.
                if len(base.queue())<1000:
                    base.submit(root,cfg,'likelihood_after_'+current,'aggregate',dependency='afterany:'+current)
                    return
                if time.monotonic()>=deadline+1800:
                    raise RuntimeError('No free user slot for exporter successor; scan is untouched. Use resume.sh later.')
            time.sleep(60)


def status(root):
    cfg=config(root)
    print('Likelihood export: '+str(root))
    print('Source scan: '+cfg['source'])
    for name in ('heartbeat.json','ERROR.json','DONE.json'):
        if (root/name).exists():print(name+': '+(root/name).read_text().strip())
    names={j['name'] for j in base.jobs(root)}
    rows=[r for r in base.queue() if r['name'] in names]
    for r in rows:print('Job '+r['job']+': '+r['state']+' ('+r['reason']+')')
    if not rows and not (root/'DONE.json').exists():print('No exporter currently queued; inspect errors then use start.sh/resume.sh.')
    if any((root/'jobs').glob('*.intent.json')):print('Unresolved submission acknowledgement; start/resume reconciles without replay.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('start','resume','status','job'));p.add_argument('--root',type=Path,default=DEFAULT_ROOT)
    p.add_argument('--key');a=p.parse_args();root=a.root.resolve()
    if not socket.gethostname().startswith('midway3-'):raise RuntimeError('Run this bundle on Midway3')
    try:
        if a.action in ('start','resume'):start(root,resume=a.action=='resume')
        elif a.action=='status':status(root)
        else:run_job(root,a.key)
    except Exception as e:
        if a.action=='job' and root==DEFAULT_ROOT.resolve() and (root/'config.json').exists():
            base.atomic(root/'ERROR.json',dict(time=time.time(),job=os.environ.get('SLURM_JOB_ID'),error=str(e)))
        raise


if __name__=='__main__':main()
