import ast, hashlib, zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
BASE=ROOT/'output/slider_prior_informed_em_2026-11-16'
DEST=ROOT/'output/slider_prior_informed_em_held_fix_2026-11-16'
def write(p,b):p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
def build():
    # Preserve the original uploaded ZIP and directory byte-for-byte.
    text=(BASE/'minibatch.py').read_text()
    overrides=(HERE.parent/'workflow_functions.py').read_text()
    changes={n.name:ast.get_source_segment(overrides,n) for n in ast.parse(overrides).body
             if isinstance(n,ast.FunctionDef) and n.name in ('safe_window','legacy_jobs')}
    lines=text.splitlines(keepends=True)
    nodes=[n for n in ast.parse(text).body if isinstance(n,ast.FunctionDef) and n.name in changes]
    assert len(nodes)==2
    for n in reversed(nodes):lines[n.lineno-1:n.end_lineno]=[changes[n.name]+'\n']
    patched=''.join(lines).replace('\r\n','\n').encode()
    baseline=(BASE/'SHA256SUMS').read_bytes()
    updated=''.join((hashlib.sha256(patched).hexdigest() if name=='minibatch.py' else digest)+'  '+name+'\n'
                    for digest,name in (line.split('  ',1) for line in baseline.decode().splitlines())).encode()
    write(DEST/'minibatch.py',patched)
    write(DEST/'baseline_SHA256SUMS',baseline);write(DEST/'updated_SHA256SUMS',updated)
    for name in ('repair.py','start.sh','README.txt','test_repair.py','VALIDATION.txt'):
        p=HERE/name
        if p.exists():write(DEST/name,p.read_text().replace('\r\n','\n').encode())
    write(DEST/'test_runtime.py',(HERE.parent/'tests/test_runtime.py').read_text().replace('\r\n','\n').encode())
    manifest=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n'
                     for p in sorted(DEST.iterdir()) if p.is_file() and p.name!='SHA256SUMS')
    write(DEST/'SHA256SUMS',manifest.encode())
    archive=ROOT/'output/slider_prior_informed_em_held_fix_rcc_2026-11-16.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(DEST.iterdir()):
            if not p.is_file():continue
            info=zipfile.ZipInfo(DEST.name+'/'+p.name);info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    print(archive);print('SHA256 '+hashlib.sha256(archive.read_bytes()).hexdigest())
if __name__=='__main__':build()
