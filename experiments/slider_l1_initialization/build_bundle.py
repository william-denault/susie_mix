"""Build the isolated L=1 Midway3 smoke/full bundle from verified scheduler code."""
import ast
import hashlib
from pathlib import Path
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT / 'output/slider_initialization_memory_fix_midway3_2026-11-18'
NAME = 'slider_l1_initialization_midway3_2026-11-19'
DEST = HERE / 'dist' / NAME
ARCHIVE = DEST.parent / 'slider_l1_initialization_midway3_rcc_2026-11-19.zip'

def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data if isinstance(data, bytes) else data.replace('\r\n', '\n').encode())

def replace(text, old, new):
    assert text.count(old) == 1, old
    return text.replace(old, new)

def build():
    for line in (BASE / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        assert hashlib.sha256((BASE / name).read_bytes()).hexdigest() == digest, name
    for name in ('baseline_runtime.py', 'scan_baseline_SHA256SUMS', 'scan_core.R',
                 'resource.R', 'prepare.R', 'job.sh'):
        write(DEST / name, (BASE / name).read_bytes())
    write(DEST / 'scheduler_baseline_SHA256SUMS', (BASE / 'SHA256SUMS').read_bytes())
    for name in ('l1_core.R', 'report.R', 'likelihood_helpers.R'):
        write(DEST / name, (HERE / 'src' / name).read_text())
    write(DEST / 'fit_mixsqp.R', (HERE/'src/mixsqp_solver.R').read_text()+'\n'+(HERE/'src/fit_mixsqp.R').read_text())
    for name in ('README.txt', 'VALIDATION.txt'):
        write(DEST / name, (HERE / name).read_text())
    runtime = (BASE / 'runtime.py').read_text()
    runtime = replace(runtime, 'DEFAULT_ROOT=SOURCE/\'repair_memory_2026-11-18\'',
        "DEFAULT_ROOT=SOURCE.parent/'experiments/slider_l1_initialization/run_2026-11-19'")
    runtime = runtime.replace('leads.rds', 'gene_likelihoods.rds').replace('leads_md5', 'likelihood_md5')
    runtime = runtime.replace('Cached-expression repair', 'L=1 cached-expression experiment')
    runtime = runtime.replace('Repair results:', 'L=1 experiment results:')
    runtime = runtime.replace('Only three smoke genes are authorized at start; no automatic full restart.',
                              'Only three smoke genes run at start; use launch_full.sh after smoke validation.')
    runtime = replace(runtime, "b.atomic=atomic  # unique across nodes as well as processes",
        "b.atomic=atomic  # unique across nodes as well as processes\n"
        "b.job_name=lambda cfg,key: 'l1_'+cfg['id']+'_'+key")
    runtime = runtime.replace("startswith('init_'+cfg['id']+'_')", "startswith('l1_'+cfg['id']+'_')")
    runtime = replace(runtime, "account='pi-dfreedman',partition='caslake')",
        "account='pi-dfreedman',partition='caslake',model='L1_uniform_ML_frozen_variances')")
    write(DEST / 'runtime.py', runtime)
    engine = (BASE / 'engine.R').read_text()
    engine = engine[:engine.index('  for(i in seq_along(ready$tissues)) {')]
    engine = replace(engine, 'source(file.path(root,"code/scan_core.R"),local=TRUE)',
        'source(file.path(root,"code/scan_core.R"),local=TRUE)\nsource(file.path(root,"code/l1_core.R"),local=TRUE)')
    engine += (HERE / 'src/worker_tail.R').read_text()
    write(DEST / 'engine.R', engine)
    for action, mode in (('start','start'),('status','status'),('resume','resume'),('launch_full','full')):
        write(DEST / (action+'.sh'), '#!/usr/bin/env bash\nset -euo pipefail\n'
          'cd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\n'
          'exec python3 runtime.py '+mode+' "$@"\n')
    inherited_test = (BASE / 'tests/test_runtime.py').read_text()
    inherited_test = inherited_test.replace('leads.rds','gene_likelihoods.rds').replace('leads_md5','likelihood_md5')
    write(DEST / 'tests/test_runtime.py', inherited_test)
    for p in (HERE / 'tests').glob('*'):
        if p.is_file(): write(DEST / 'tests' / p.name, p.read_text())
    for name in ('runtime.py','baseline_runtime.py'):
        ast.parse((DEST/name).read_text(), feature_version=(3,6))
    files = sorted(p for p in DEST.rglob('*') if p.is_file() and p.name != 'SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS', ''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    with zipfile.ZipFile(ARCHIVE, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for p in files+[DEST/'SHA256SUMS']:
            info=zipfile.ZipInfo(DEST.name+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(ARCHIVE) as z: assert z.testzip() is None
    print(ARCHIVE)
    print('SHA256 '+hashlib.sha256(ARCHIVE.read_bytes()).hexdigest())

if __name__ == '__main__': build()
