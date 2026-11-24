import ast, hashlib, zipfile
from pathlib import Path
root=Path(__file__).resolve().parent;project=root.parents[1]
replacement=root/'replacement/full_repair.py'
replacement.write_bytes(replacement.read_bytes().replace(b'\r\n',b'\n'))
old=(root/'baseline_SHA256SUMS').read_bytes().replace(b'\r\n',b'\n')
new=[]
for line in old.decode().splitlines():
    h,name=line.split('  ',1)
    if name=='full_repair.py':h=hashlib.sha256(replacement.read_bytes()).hexdigest()
    new.append(h+'  '+name+'\n')
(root/'replacement_SHA256SUMS').write_bytes(''.join(new).encode())
files=sorted(p for p in root.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p!=root/'SHA256SUMS')
for p in files:
    data=p.read_bytes().replace(b'\r\n',b'\n');p.write_bytes(data)
    if p.suffix=='.py':ast.parse(data.decode(),feature_version=(3,6))
(root/'SHA256SUMS').write_bytes(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix()+'\n' for p in files).encode())
out=project/'output/slider_coordinator_fix_rcc_2026-11-13.zip'
with zipfile.ZipFile(str(out),'w',zipfile.ZIP_DEFLATED) as z:
    for p in files+[root/'SHA256SUMS']:
        info=zipfile.ZipInfo(root.name+'/'+p.relative_to(root).as_posix());info.create_system=3
        info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
        info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
with zipfile.ZipFile(str(out)) as z:
    assert z.testzip() is None
    for line in z.read(root.name+'/SHA256SUMS').decode().splitlines():
        h,name=line.split('  ',1);data=z.read(root.name+'/'+name)
        assert hashlib.sha256(data).hexdigest()==h and b'\r' not in data,name
print('Verified ZIP:',out,'bytes:',out.stat().st_size)
