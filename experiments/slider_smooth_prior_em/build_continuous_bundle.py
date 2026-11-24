"""Package the tested non-destructive rolling-controller adapter; keep old releases intact."""
from pathlib import Path
import ast
import hashlib
import json
import zipfile

REPO=Path(__file__).resolve().parents[2]
SRC=Path(__file__).resolve().parent/'continuous_2026-11-20'
BASE=REPO/'output/slider_smooth_prior_em_midway3_2026-11-19'
NAME='slider_smooth_prior_em_continuous_midway3_2026-11-20'
DEST=REPO/'output'/NAME
ARCHIVE=REPO/'output/slider_smooth_prior_em_continuous_midway3_rcc_2026-11-20.zip'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def build():
    if DEST.exists() or ARCHIVE.exists():raise RuntimeError('Do not overwrite an existing release')
    provenance={}
    for target,source in [('baseline_runtime.py','baseline_runtime.py'),('environment_support.py','environment_support.py'),
                          ('online_core.py','online_core.py'),('legacy_runtime.py','runtime.py'),('baseline_SHA256SUMS','SHA256SUMS')]:
        if (SRC/target).read_bytes()!=(BASE/source).read_bytes():raise RuntimeError('Vendored baseline changed: '+target)
        provenance[target]=dict(source=str((BASE/source).relative_to(REPO)),sha256=sha(BASE/source))
    original=(BASE/'engine.R').read_text()
    before='priorfile <- file.path(batchdir,"priors.csv")'
    after='priorfile <- Sys.getenv("SMOOTH_PRIOR_FILE",unset=file.path(batchdir,"priors.csv"))'
    if original.count(before)!=1 or (SRC/'engine.R').read_text()!=original.replace(before,after):
        raise RuntimeError('Unexpected change to the scientific engine')
    provenance['engine.R']=dict(source=str((BASE/'engine.R').relative_to(REPO)),original_sha256=sha(BASE/'engine.R'),
                               change='Only allow an explicit immutable per-fit prior filename')
    for p in SRC.rglob('*.py'):
        ast.parse(p.read_text(),filename=str(p),feature_version=(3,6))
    DEST.mkdir(parents=True)
    for p in sorted(SRC.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or p.suffix=='.pyc':continue
        target=DEST/p.relative_to(SRC);target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    (DEST/'PROVENANCE.json').write_bytes((json.dumps(provenance,sort_keys=True,indent=2)+'\n').encode())
    files=sorted(p for p in DEST.rglob('*') if p.is_file())
    (DEST/'SHA256SUMS').write_bytes(''.join(sha(p)+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files).encode())
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in sorted(DEST.rglob('*')):
            if not p.is_file():continue
            info=zipfile.ZipInfo(NAME+'/'+p.relative_to(DEST).as_posix(),date_time=(2026,11,20,0,0,0))
            info.create_system=3;info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(ARCHIVE) as z:
        if z.testzip():raise RuntimeError('Corrupted ZIP member')
        for line in (DEST/'SHA256SUMS').read_text().splitlines():
            expected,name=line.split('  ',1);data=z.read(NAME+'/'+name)
            if hashlib.sha256(data).hexdigest()!=expected or b'\r\n' in data:raise RuntimeError('Release mismatch: '+name)
    print(ARCHIVE);print('SHA256 '+sha(ARCHIVE));print('Bytes '+str(ARCHIVE.stat().st_size))


if __name__=='__main__':build()
