import ast
import hashlib
import zipfile
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
DEST=ROOT/'output/slider_initialization_attempt_midway3_2026-11-17'
BASE=ROOT/'output/slider_prior_informed_online_zero_v2_2026-11-17/runtime'


def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(data if isinstance(data,bytes) else data.replace('\r\n','\n').encode())


def build():
    for name in ('runtime.py','scan_core.R','engine.R','aggregate.R','plot_leads.R','job.sh','README.txt','VALIDATION.txt'):
        write(DEST/name,(HERE/name).read_text())
    name='script/scan_tissue_attempt/get_gene_annotations.R'
    expected=dict(line.split('  ',1)[::-1] for line in (BASE/'SHA256SUMS').read_text().splitlines())[name]
    assert hashlib.sha256((BASE/name).read_bytes()).hexdigest()==expected
    write(DEST/'get_gene_annotations.R',(BASE/name).read_bytes())
    for action in ('start','status','resume'):
        write(DEST/(action+'.sh'),'#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 runtime.py '+action+' "$@"\n')
    for path in (HERE/'tests').glob('*'):
        if path.is_file():write(DEST/'tests'/path.name,path.read_text())
    ast.parse((DEST/'runtime.py').read_text(),feature_version=(3,6))
    files=sorted(p for p in DEST.rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    archive=DEST.parent/'slider_initialization_attempt_midway3_rcc_2026-11-17.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(files+[DEST/'SHA256SUMS']):
            info=zipfile.ZipInfo(DEST.name+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    print(archive);print('SHA256 '+hashlib.sha256(archive.read_bytes()).hexdigest())


if __name__=='__main__':build()
