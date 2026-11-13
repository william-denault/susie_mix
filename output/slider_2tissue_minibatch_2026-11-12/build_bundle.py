from pathlib import Path
import hashlib,shutil,zipfile
HERE=Path(__file__).resolve().parent
OUT=HERE.parents[1]/'output'

def files(root):
    return sorted(p for p in root.rglob('*') if p.is_file() and '__pycache__' not in p.parts)

def manifest(root):
    return ''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix()+'\n'
                   for p in files(root) if p!=root/'SHA256SUMS')

def build():
    # Normalize before hashing. The nested runtime manifest is itself covered.
    for p in files(HERE):p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    (HERE/'runtime/SHA256SUMS').write_bytes(manifest(HERE/'runtime').encode())
    (HERE/'SHA256SUMS').write_bytes(manifest(HERE).encode())
    OUT.mkdir(exist_ok=True);dest=OUT/HERE.name
    if dest.exists():
        expected={p.relative_to(HERE) for p in files(HERE)}
        if any(p.relative_to(dest) not in expected for p in files(dest)):
            raise RuntimeError('Output folder has extra files; refusing to hide them in a stale bundle')
    for p in files(HERE):
        q=dest/p.relative_to(HERE);q.parent.mkdir(parents=True,exist_ok=True);q.write_bytes(p.read_bytes())
    archive=OUT/'slider_2tissue_minibatch_rcc_2026-11-12.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in files(dest):z.write(p,(Path(HERE.name)/p.relative_to(dest)).as_posix())
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None:raise RuntimeError('ZIP CRC verification failed')
    print(archive);print(hashlib.sha256(archive.read_bytes()).hexdigest())

if __name__=='__main__':build()
