"""Rebuild the RCC-only, code-only cleanup release from explicit sources."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import ast
import hashlib
import os


def build():
    src=Path(__file__).resolve().parent
    root=src.parents[2]
    names=("cleanup.py","planning.py","references.py","routes.py","transaction.py",
           "test_cleanup.py","test_references.py","test_routes.py","README.md","build.py")
    files={}
    for filename in names:
        p=src/filename
        data=p.read_bytes().replace(b"\r\n",b"\n")
        if p.suffix==".py":
            if os.sys.version_info >= (3,8):
                ast.parse(data,filename=filename,feature_version=6)
            else:
                ast.parse(data,filename=filename)
        files[p.relative_to(root).as_posix()]=data
    hashes="".join(hashlib.sha256(body).hexdigest()+"  "+name+"\n"
                   for name,body in sorted(files.items()))
    files[(src/"SHA256SUMS").relative_to(root).as_posix()]=hashes.encode()
    dest=root/"rcc_cleanup.zip"
    with ZipFile(str(dest),"w",ZIP_DEFLATED) as z:
        for name,data in sorted(files.items()):
            z.writestr(name,data)
    with ZipFile(str(dest)) as z:
        assert z.testzip() is None and set(z.namelist())==set(files)
        for line in hashes.splitlines():
            h,key=line.split("  ",1)
            assert hashlib.sha256(z.read(key)).hexdigest()==h
    print(dest, dest.stat().st_size,hashlib.sha256(dest.read_bytes()).hexdigest())


if __name__=="__main__":
    build()
