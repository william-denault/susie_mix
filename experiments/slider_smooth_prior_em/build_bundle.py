"""Build the standalone smooth-prior online EM release without changing old bundles."""
from pathlib import Path
import hashlib
import json
import zipfile

REPO=Path(__file__).resolve().parents[2]
SRC=Path(__file__).resolve().parent/'midway3_2026-11-19'
NAME='slider_smooth_prior_em_midway3_2026-11-19'
DEST=REPO/'output'/NAME
ARCHIVE=REPO/'output'/'slider_smooth_prior_em_midway3_rcc_2026-11-19.zip'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def build():
    if DEST.exists() or ARCHIVE.exists():raise RuntimeError('Release already exists; do not overwrite a delivered bundle')
    DEST.mkdir(parents=True)
    sources={
      'baseline_runtime.py':'experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19/baseline_runtime.py',
      'environment_support.py':'experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19/environment_support.py',
      'scan_core.R':'experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19/scan_core.R',
      'load_slider.R':'experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19/load_slider.R',
      'slide_prior_em_utils.R':'output/slider_prior_informed_online_zero_v2_2026-11-17/runtime/script/scan_tissue_attempt/slide_prior_em_utils.R'}
    for name,source in sources.items():
        if (SRC/name).read_bytes()!=(REPO/source).read_bytes():raise RuntimeError('Vendored scientific/runtime helper changed: '+name)
    for p in sorted(SRC.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or p.suffix=='.pyc':continue
        out=DEST/p.relative_to(SRC);out.parent.mkdir(parents=True,exist_ok=True)
        out.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    provenance={name:dict(source=source,original_sha256=sha(REPO/source),release_sha256=sha(DEST/name)) for name,source in sources.items()}
    (DEST/'PROVENANCE.json').write_bytes((json.dumps(provenance,indent=2,sort_keys=True)+'\n').encode('utf-8'))
    files=sorted(p for p in DEST.rglob('*') if p.is_file())
    (DEST/'SHA256SUMS').write_bytes(''.join(sha(p)+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files).encode('utf-8'))
    files=sorted(p for p in DEST.rglob('*') if p.is_file())
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in files:
            info=zipfile.ZipInfo(NAME+'/'+p.relative_to(DEST).as_posix(),date_time=(2026,11,19,0,0,0))
            info.create_system=3;info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(ARCHIVE) as z:
        if z.testzip():raise RuntimeError('ZIP integrity failure')
        if any(b'\r\n' in z.read(name) for name in z.namelist()):raise RuntimeError('Non-Unix line endings')
        for line in (DEST/'SHA256SUMS').read_text().splitlines():
            expected,name=line.split('  ',1)
            if hashlib.sha256(z.read(NAME+'/'+name)).hexdigest()!=expected:raise RuntimeError('Archive manifest mismatch')
    print(ARCHIVE);print('SHA256 '+sha(ARCHIVE));print('Files: '+str(len(files)))
if __name__=='__main__':build()
