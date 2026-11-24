import ast
import hashlib
from pathlib import Path
import zipfile

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'dist/slider_l1_susie_resume_midway3_2026-11-19'
NAME='slider_l1_launch_fix_midway3_2026-11-19'
DEST=HERE.parent/'dist'/NAME
ZIP=DEST.parent/'slider_l1_launch_fix_midway3_rcc_2026-11-19.zip'
def sha(data):return hashlib.sha256(data).hexdigest()
def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(data if isinstance(data,bytes) else data.replace('\r\n','\n').encode())
def manifest_replace(data,name,value):
    lines=data.decode().splitlines();hits=0
    for i,line in enumerate(lines):
        _,entry=line.split('  ',1)
        if entry==name:lines[i]=sha(value)+'  '+name;hits+=1
    assert hits==1,name
    return ('\n'.join(lines)+'\n').encode()
def build():
    assert sha((BASE/'SHA256SUMS').read_bytes())=='87af7d88b06e86c0d077df8168396dd7663d5fdc13446bef393c61b720289539'
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1);assert sha((BASE/name).read_bytes())==digest,name
    before=(BASE/'job.sh').read_bytes()
    old=b'code=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)'
    new=b'code="$1/repairs/l1_susie_resume_2026-11-19"'
    assert before.count(old)==1
    after=before.replace(old,new)
    before_exec=(BASE/'EXECUTION_SHA256SUMS').read_bytes()
    after_exec=manifest_replace(before_exec,'job.sh',after)
    before_manifest=(BASE/'SHA256SUMS').read_bytes()
    after_manifest=manifest_replace(manifest_replace(before_manifest,'job.sh',after),'EXECUTION_SHA256SUMS',after_exec)
    for name,bef,aft in (('job.sh',before,after),('EXECUTION_SHA256SUMS',before_exec,after_exec),('SHA256SUMS',before_manifest,after_manifest)):
        write(DEST/'before'/name,bef);write(DEST/'after'/name,aft)
    for name in ('repair.py','README.txt','VALIDATION.txt'):
        write(DEST/name,(HERE/name).read_bytes())
    for action in ('start','resume','status'):
        write(DEST/(action+'.sh'),'#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 repair.py '+action+'\n')
    for path in (HERE/'tests').glob('*'):
        if path.is_file():write(DEST/'tests'/path.name,path.read_bytes())
    ast.parse((DEST/'repair.py').read_text(),feature_version=(3,6))
    files=sorted(p for p in DEST.rglob('*') if p.is_file() and p!=DEST/'SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS',''.join(sha(p.read_bytes())+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    with zipfile.ZipFile(ZIP,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in files+[DEST/'SHA256SUMS']:
            info=zipfile.ZipInfo(NAME+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16;info.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(info,p.read_bytes())
    print(ZIP);print('SHA256 '+sha(ZIP.read_bytes()))
if __name__=='__main__':build()
