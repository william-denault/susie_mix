"""Only publish the selected aggregate tables after both priors are complete."""
import csv
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED

def pack(p):
    n = {"focus":2, "all":27}[p.name]
    rows = list(csv.DictReader((p/"contrasts.csv").open()))
    groups = {(r["tissue"],r["prior"]) for r in rows}
    if (len(groups)!=len(rows) or len(groups)!=2*n or
        {r["prior"] for r in rows}!={"npmle","unimodal"} or
        len({r["tissue"] for r in rows})!=n or
        not {"Thyroid","Adrenal Gland"} <= {r["tissue"] for r in rows}):
        raise ValueError("Incomplete table")
    names = [k+".csv" for k in "contrasts reference fits components filters tags unfiltered inputs".split()]
    names += ["provenance.txt"]
    if not all((p/f).stat().st_size for f in names):
        raise ValueError("Missing aggregate")
    out = p.parent/("focus.zip" if n==2 else "review.zip")
    tmp = out.with_suffix(".partial")
    if out.exists():
        raise FileExistsError(out)
    with ZipFile(str(tmp),"x",compression=ZIP_DEFLATED) as z:
        for f in names:
            z.write(str(p/f),p.parent.name+"/"+p.name+"/"+f)
    with ZipFile(str(tmp)) as z:
        if z.testzip() is not None or len(z.namelist())!=len(names):
            raise ValueError("Could not verify results")
    tmp.rename(out)
    print("Ready to sync",out)

if __name__=="__main__":
    pack(Path(sys.argv[1]))
