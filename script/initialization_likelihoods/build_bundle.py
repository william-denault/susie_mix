import ast
import hashlib
from pathlib import Path
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BASE=ROOT/'output/slider_initialization_attempt_midway3_2026-11-17'
DEST=ROOT/'output/slider_initialization_likelihoods_midway3_2026-11-18'
ARCHIVE=DEST.parent/'slider_initialization_likelihoods_midway3_rcc_2026-11-18.zip'

def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(data if isinstance(data,bytes) else data.replace('\r\n','\n').encode())

def build():
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split('  ',1)
        assert hashlib.sha256((BASE/name).read_bytes()).hexdigest()==expected
    for name in ('runtime.py','export_likelihoods.R','likelihood_helpers.R','job.sh','README.txt','VALIDATION.txt'):
        write(DEST/name,(HERE/name).read_text())
    write(DEST/'baseline_runtime.py',(BASE/'runtime.py').read_bytes())
    write(DEST/'scan_baseline_SHA256SUMS',(BASE/'SHA256SUMS').read_bytes())
    for action in ('start','status','resume'):
        write(DEST/(action+'.sh'),'#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 runtime.py '+action+' "$@"\n')
    for path in (HERE/'tests').glob('*'):
        if path.is_file():write(DEST/'tests'/path.name,path.read_text())
    for name in ('runtime.py','baseline_runtime.py'):ast.parse((DEST/name).read_text(),feature_version=(3,6))
    files=sorted(p for p in DEST.rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in files+[DEST/'SHA256SUMS']:
            info=zipfile.ZipInfo(DEST.name+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(ARCHIVE) as z:assert z.testzip() is None
    print(ARCHIVE);print('SHA256 '+hashlib.sha256(ARCHIVE.read_bytes()).hexdigest())

if __name__=='__main__':build()
