"""Build the self-contained one-gene RCC release from the project root."""
import csv
import hashlib
import io
from pathlib import Path
import zipfile

src = Path("script/analysis/case_studies/kank3_additive")
engine = Path("script/simulation_slider_small_delta")
analysis = Path("script/analysis_slider_npmle_unimod")

def build(dest):
    with Path("summary/analysis/case_lbf_66173564/sets.csv").open(encoding="utf-8-sig",newline="") as f:
        rows = [r for r in csv.DictReader(f) if (r["gene"],r["tissue"])==("KANK3","Testis")]
    assert len(rows)==4 and {(r["model"],r["cs"]) for r in rows}=={
        (m,c) for m in ("npmle","unimodal") for c in ("L1","L2")}
    expected=io.StringIO()
    writer=csv.DictWriter(expected,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    sources = {
        "run.sh":Path("job/analysis/kank3_additive.sh"),
        "refit.R":src/"refit.R", "README.md":src/"README.md",
        "pack.py":src/"pack.py","test.R":src/"test.R",
        "export.R":src.parent/"lbf"/"export.R",
        "slider_em_utils.R":analysis/"slider_em_utils.R",
        "case_panels.R":analysis/"case_panels.R",
        "fit_models.R":engine/"fit_models.R",
        "vendor/susieR_0.14.2.tar.gz":engine/"vendor/susieR_0.14.2.tar.gz",
    }
    files={k:p.read_bytes() if k.endswith("gz") else p.read_text(encoding="utf-8-sig").encode("utf8")
           for k,p in sources.items()}
    files["expected.csv"]=expected.getvalue().encode("utf8")
    files["SHA256SUMS"]="".join(hashlib.sha256(v).hexdigest()+"  kank3_additive/"+k+"\n"
                                 for k,v in sorted(files.items())).encode("ascii")
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in sorted(files.items()):
            info=zipfile.ZipInfo("kank3_additive/"+k,date_time=(2026,12,28,0,0,0))
            info.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(info,v)
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None and all(z.read("kank3_additive/"+k)==v for k,v in files.items())
    print(dest, dest.stat().st_size, hashlib.sha256(dest.read_bytes()).hexdigest())

if __name__=="__main__":
    build(Path("kank3_additive.zip"))
