import hashlib,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def build():
    files=sorted(p for p in HERE.rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    (HERE/'SHA256SUMS').write_bytes(''.join(digest(p)+'  '+p.relative_to(HERE).as_posix()+'\n' for p in files).encode())
    target=ROOT/'output/slider_package_restore_v2_rcc_2026-11-16.zip'
    with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED) as z:
        for p in files+[HERE/'SHA256SUMS']:z.write(p,HERE.name+'/'+p.relative_to(HERE).as_posix())
    with zipfile.ZipFile(target) as z:
        if z.testzip() is not None:raise RuntimeError('ZIP integrity check failed')
        for line in z.read(HERE.name+'/SHA256SUMS').decode().splitlines():
            expected,name=line.split('  ',1)
            if hashlib.sha256(z.read(HERE.name+'/'+name)).hexdigest()!=expected:
                raise RuntimeError('ZIP manifest check failed: '+name)
    print('Verified every ZIP entry against SHA256SUMS.')
    print(target);print('SHA256: '+digest(target))
if __name__=='__main__':build()
