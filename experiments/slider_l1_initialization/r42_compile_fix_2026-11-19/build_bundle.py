import ast
import difflib
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile
import zipfile

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'dist/slider_l1_susie_native_midway3_2026-11-19'
NAME='slider_l1_r42_compile_fix_midway3_2026-11-19'
DEST=HERE.parent/'dist'/NAME
ZIP=DEST.parent/'slider_l1_r42_compile_fix_midway3_rcc_2026-11-19.zip'

def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(data if isinstance(data,bytes) else data.replace('\r\n','\n').encode())

def build():
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        sha,name=line.split('  ',1);assert hashlib.sha256((BASE/name).read_bytes()).hexdigest()==sha,name
    original=BASE/'source/susieRSlidePrior_0.3.0.tar.gz'
    changed={};patches=[]
    header=(HERE/'rmath_beta_compat.hpp').read_bytes()
    target=DEST/'source/susieRSlidePrior_0.3.0.tar.gz';target.parent.mkdir(parents=True,exist_ok=True)
    compressed=io.BytesIO()
    gz=gzip.GzipFile(filename='',mode='wb',fileobj=compressed,mtime=0)
    with tarfile.open(original) as src,tarfile.open(fileobj=gz,mode='w') as out:
        for member in src.getmembers():
            if not member.isfile():out.addfile(member);continue
            before=src.extractfile(member).read();after=before
            if member.name in ('susieRSlidePrior/src/caisa.cpp','susieRSlidePrior/src/mr_ash_rss.cpp',
                               'susieRSlidePrior/src/mr_ash.h','susieRSlidePrior/src/mr_ash_rss.h'):
                assert before.count(b'#include <cpp11armadillo.hpp>')==1
                after=before.replace(b'#include <cpp11armadillo.hpp>',b'#include "rmath_beta_compat.hpp"')
                patches.extend(difflib.unified_diff(before.decode().splitlines(True),after.decode().splitlines(True),fromfile='before/'+member.name,tofile='after/'+member.name))
                changed[member.name]=dict(before=hashlib.sha256(before).hexdigest(),after=hashlib.sha256(after).hexdigest())
            member.size=len(after);out.addfile(member,io.BytesIO(after))
        extra=tarfile.TarInfo('susieRSlidePrior/src/rmath_beta_compat.hpp');extra.size=len(header);extra.mode=0o644
        out.addfile(extra,io.BytesIO(header))
    gz.close();write(target,compressed.getvalue())
    assert len(changed)==4
    write(DEST/'SOURCE_PATCH.diff',''.join(patches)+'\nAdded susieRSlidePrior/src/rmath_beta_compat.hpp:\n'+header.decode())
    write(DEST/'PROVENANCE.json',json.dumps(dict(original_archive_sha256=hashlib.sha256(original.read_bytes()).hexdigest(),
      patched_archive_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),changed_includes=changed,
      added_header_sha256=hashlib.sha256(header).hexdigest(),science_code='R code and numerical C++ function bodies unchanged',
      reason='R 4.2 beta macro collision with C++17 std::beta'),indent=2,sort_keys=True)+'\n')
    write(DEST/'baseline_SHA256SUMS',(BASE/'SHA256SUMS').read_bytes())
    for name in ('repair.py','build_job.sh','build_slider.sh','check_dependencies.R','README.txt','VALIDATION.txt','rmath_beta_compat.hpp'):
        write(DEST/name,(HERE/name).read_bytes())
    for action in ('start','status','resume'):
        write(DEST/(action+'.sh'),'#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 repair.py '+action+'\n')
    for p in (HERE/'tests').glob('*'):
        if p.is_file():write(DEST/'tests'/p.name,p.read_bytes())
    files=sorted(p for p in DEST.rglob('*') if p.is_file() and p!=DEST/'SHA256SUMS' and '__pycache__' not in p.parts)
    for p in files:
        if p.suffix=='.py':ast.parse(p.read_text(),feature_version=(3,6))
    write(DEST/'SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    with zipfile.ZipFile(ZIP,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in files+[DEST/'SHA256SUMS']:
            info=zipfile.ZipInfo(NAME+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16;info.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(info,p.read_bytes())
    print(ZIP);print('SHA256 '+hashlib.sha256(ZIP.read_bytes()).hexdigest())
if __name__=='__main__':build()
