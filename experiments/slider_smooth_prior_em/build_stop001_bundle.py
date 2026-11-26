"""Build an immutable finishing adapter, leaving all previous bundles unchanged."""
from pathlib import Path
import ast
import hashlib
import json
import sys
import zipfile

REPO=Path(__file__).resolve().parents[2]
SRC=Path(__file__).resolve().parent/'stop001_2026-11-26'
BASE=REPO/'output/slider_smooth_prior_em_inner100_midway3_2026-11-23'
NAME='slider_smooth_prior_em_stop001_midway3_2026-11-26'
DEST=REPO/'output'/NAME
ARCHIVE=REPO/'output/slider_smooth_prior_em_stop001_midway3_rcc_2026-11-26.zip'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def write_manifest(folder):
    files=sorted(p for p in folder.rglob('*') if p.is_file() and p.name!='SHA256SUMS'
                 and '__pycache__' not in p.parts and p.suffix!='.pyc')
    (folder/'SHA256SUMS').write_bytes(''.join(sha(p)+'  '+p.relative_to(folder).as_posix()+'\n' for p in files).encode())

def prepare():
    (SRC/'inner100_SHA256SUMS').write_bytes((BASE/'SHA256SUMS').read_bytes())
    (SRC/'finish_v2_SHA256SUMS').write_bytes((REPO/'output/slider_smooth_prior_em_finish_v2_midway3_2026-11-24/SHA256SUMS').read_bytes())
    (SRC/'plot_progress_comparison.R').write_bytes((REPO/'output/plot_slider_prior_comparison_2026-11-26.R').read_bytes())
    (SRC/'final002_SHA256SUMS').write_bytes((REPO/'output/slider_smooth_prior_em_final002_midway3_2026-11-26/SHA256SUMS').read_bytes())
    for name,action in [('start','start'),('resume','resume'),('status','status'),('pause','pause')]:
        (SRC/(name+'.sh')).write_bytes(('#!/usr/bin/env bash\nset -euo pipefail\n'
            'cd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum --quiet -c SHA256SUMS\n'
            'exec python3 schedule_runtime.py '+action+'\n').encode())
    provenance=dict(previous_bundle=str(BASE.relative_to(REPO)),previous_manifest_sha256=sha(BASE/'SHA256SUMS'),
        finishing_predecessor='finish_v2_2026-11-24',finishing_manifest_sha256=sha(SRC/'finish_v2_SHA256SUMS'),
        worker_engine='Unchanged installed inner100 engine_capped.R and patch_runtime.worker',
        posterior_update='Unchanged online_core.update, preserving all old updates and using .3 for remaining 001 updates',
        stop='Finish 001 and export learned prior; no worker for 002/003; completed 001 fits retain their individual online prior versions',
        repair='Inherit the completed finish_v2 gene-262 quarantine/repair record; committed receipt aliases require exact aggregate equality and native validation',
        cancelled_tasks='Terminal CANCELLED jobs excluded only from planning; saved checkpoints and original attempt records retained; other failures keep their retry limits',
        receipt_publication='Atomic hard-link publication; existing receipts cannot be overwritten by late duplicate workers',
        historical_updates='Original update files and committed receipt files stay byte-identical; aliases are recorded separately')
    (SRC/'PROVENANCE.json').write_bytes((json.dumps(provenance,indent=2,sort_keys=True)+'\n').encode())
    for path in SRC.rglob('*'):
        if path.is_file() and path.suffix in ('.py','.R','.sh','.txt','.json'):
            path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    write_manifest(SRC)

def release():
    if DEST.exists() or ARCHIVE.exists(): raise RuntimeError('Do not overwrite a released bundle')
    prepare()
    for path in SRC.rglob('*.py'): ast.parse(path.read_text(),filename=str(path),feature_version=(3,6))
    DEST.mkdir(parents=True)
    for path in sorted(SRC.rglob('*')):
        if not path.is_file() or '__pycache__' in path.parts or path.suffix=='.pyc': continue
        out=DEST/path.relative_to(SRC);out.parent.mkdir(parents=True,exist_ok=True);out.write_bytes(path.read_bytes())
    write_manifest(DEST)
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for path in sorted(DEST.rglob('*')):
            if not path.is_file(): continue
            info=zipfile.ZipInfo(NAME+'/'+path.relative_to(DEST).as_posix(),date_time=(2026,11,26,0,0,0))
            info.create_system=3;info.external_attr=(0o100755 if path.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,path.read_bytes())
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for line in (DEST/'SHA256SUMS').read_text().splitlines():
            expected,name=line.split('  ',1);data=z.read(NAME+'/'+name)
            assert hashlib.sha256(data).hexdigest()==expected and b'\r\n' not in data
    print(ARCHIVE);print('SHA256 '+sha(ARCHIVE))

if __name__=='__main__':
    if '--prepare' in sys.argv: prepare()
    else: release()
