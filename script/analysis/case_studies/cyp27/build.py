"""Pack the audited fixed-prior helpers with the CYP4F11 single-SNP analysis."""
import hashlib
from pathlib import Path
from runpy import run_path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

src = Path("script/analysis/case_studies/cyp27")
base = src.parent / "primary_refit"
orig = run_path(str(base / "build.py"))
read = orig["bytes_lf"]
files = {p:read(src/p) for p in ["run.R","contrast.R","test.R","pack.py","README.md"]}
files["helpers.R"] = orig["helpers"]()
files["models.R"] = read(base/"models.R")
files["score.R"] = read(base/"score.R").split(b"describe <- function")[0]
files["slider_em_utils.R"] = read(orig["old"]/"slider_em_utils.R")
files["run.sh"] = read(Path("job/analysis/cyp27.sh"))
tar = "vendor/susieR_0.14.2.tar.gz"
files[tar] = (orig["sim"]/tar).read_bytes()
digest = lambda x: hashlib.sha256(x).hexdigest()
prefix = "cyp27_v1/"
files["SHA256SUMS"] = "".join(digest(v)+"  "+prefix+k+"\n" for k,v in sorted(files.items())).encode()
out = Path(sys.argv[1])
out.parent.mkdir(exist_ok=True,parents=True)
with ZipFile(out,"x") as z:
    for k,raw in sorted(files.items()):
        rec = ZipInfo(prefix+k,(2026,12,28,20,0,0))
        rec.compress_type = ZIP_DEFLATED
        z.writestr(rec,raw)
with ZipFile(out) as z:
    assert z.testzip() is None and all(z.read(prefix+k)==v for k,v in files.items())
print(out,digest(out.read_bytes()))
