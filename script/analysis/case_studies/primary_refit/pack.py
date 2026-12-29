"""Publish only the allowlisted aggregate tables, never the fitted objects."""
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED

def pack(path):
    mode, job = (path/"COMPLETE").read_text().strip().split()
    if not job.isdigit() or mode not in ("main", "subsample") or path.name != "primary_refit_"+mode+"_"+job:
        raise ValueError("Wrong completion marker")
    tables = ("contrasts fits targets filters components tags unfiltered cyp_all_tissues"
              if mode == "main" else "subsample_draws subsample_summary")
    files = [s+".csv" for s in tables.split()] + ["provenance.txt","inputs.csv","COMPLETE"]
    if not all((path/f).stat().st_size > 0 for f in files):
        raise ValueError("Output missing or empty")
    tmp = path/"review.partial"
    with ZipFile(str(tmp),"x",compression=ZIP_DEFLATED) as z:
        for f in files:
            z.write(str(path/f),path.name+"/"+f)
    with ZipFile(str(tmp)) as z:
        if z.testzip() is not None or len(z.namelist()) != len(files):
            raise ValueError("Archive validation failed")
    if (path/"review.zip").exists():
        raise FileExistsError("Review archive already exists")
    tmp.rename(path/"review.zip")
    print("Sync",path/"review.zip")

if __name__=="__main__":
    pack(Path(sys.argv[1]))
