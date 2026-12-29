"""Write only the aggregate records for review."""
from pathlib import Path
import sys
import csv
from zipfile import ZipFile, ZIP_DEFLATED

out=Path(sys.argv[1])
job=(out/"COMPLETE").read_text().strip()
if not job.isdigit() or out.name!="cyp_stability_v1_"+job:
    raise ValueError("Stability check incomplete")
names="fits.csv components.csv tags.csv filters.csv unfiltered.csv inputs.csv provenance.txt COMPLETE".split()
with (out/"fits.csv").open(newline="") as f:
    rows=list(csv.DictReader(f))
if len(rows)!=72 or sum(row["stage"]=="replay" for row in rows)!=32:
    raise ValueError("Expected 32 replays, 32 extended fits and eight standalone comparisons")
with ZipFile(out/"review.partial","x",compression=ZIP_DEFLATED) as z:
    for name in names:
        z.write(out/name,out.name+"/"+name)
with ZipFile(out/"review.partial") as z:
    if z.testzip() is not None:raise ValueError("Invalid review archive")
if (out/"review.zip").exists():raise FileExistsError(out/"review.zip")
(out/"review.partial").rename(out/"review.zip")
print("Sync",out/"review.zip")
