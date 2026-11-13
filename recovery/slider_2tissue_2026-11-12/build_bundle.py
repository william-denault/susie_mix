from pathlib import Path
import hashlib,shutil,zipfile
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1];OUT=ROOT/'output';NAME=HERE.name
def manifest(root):
    return ''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix()+'\n'
       for p in sorted(root.rglob('*')) if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
def build():
    (HERE/'code/SHA256SUMS').write_text(manifest(HERE/'code'),newline='\n')
    (HERE/'SHA256SUMS').write_text(manifest(HERE),newline='\n')
    dest=OUT/NAME;dest.mkdir(exist_ok=True)
    for p in HERE.rglob('*'):
        if p.is_file() and '__pycache__' not in p.parts:
            q=dest/p.relative_to(HERE);q.parent.mkdir(parents=True,exist_ok=True)
            q.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    (dest/'code/SHA256SUMS').write_text(manifest(dest/'code'),newline='\n')
    # Include the nested manifest in the outer manifest.
    entries=[p for p in dest.rglob('*') if p.is_file() and p!=dest/'SHA256SUMS' and '__pycache__' not in p.parts]
    (dest/'SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(dest).as_posix()+'\n' for p in sorted(entries)),newline='\n')
    zipname=OUT/'slider_2tissue_rcc_2026-11-12.zip'
    with zipfile.ZipFile(zipname,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(dest.rglob('*')):
            if p.is_file() and '__pycache__' not in p.parts:z.write(p,(Path(NAME)/p.relative_to(dest)).as_posix())
    print(zipname);print(hashlib.sha256(zipname.read_bytes()).hexdigest())
if __name__=='__main__':build()
