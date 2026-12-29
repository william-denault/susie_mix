"""Build the optional read-only RCC export for missing native log BFs."""
import csv
from hashlib import sha256
from pathlib import Path
import re
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)


def pair(row):
    return row["gene"],row["tissue"]


def build(tag):
    assert re.fullmatch(r"[a-z0-9_]+",tag)
    root=Path("summary/analysis")/tag
    missing=[r for r in rows(root/"models.csv") if not r["component_lbf"] or not r["lead_lbf"]]
    wanted=set(map(pair,missing))
    got=set(map(pair,rows(Path("summary/analysis/validated_lbf_66173564_01/targets.csv"))))
    assert not wanted & got and len(wanted)==12 and len(missing)==41
    ids={}
    for method in ("npmle","unimodal"):
        index=Path("slider_fit_npmle_unimod/summaries")/method/"vs_susie1.0/plot/slider_case_index.csv"
        for r in rows(index):
            if r["gene"] in {g for g,t in wanted}:
                assert ids.setdefault(r["gene"],r["file"])==r["file"]
    files={"targets.csv":("gene,tissue,file\n"+"".join(f"{g},{t},{ids[g]}\n" for g,t in sorted(wanted))).encode(),
           "run.sh":Path("job/analysis/case_lbf_plus.sh").read_bytes().replace(b"case_lbf_plus",b"portfolio_lbf"),
           "export.R":Path("script/analysis/case_studies/lbf/export.R").read_bytes()}
    assert b'case_export("portfolio_lbf/targets.csv")' in files["run.sh"]
    files={"portfolio_lbf/"+k:v.replace(b"\r\n",b"\n") for k,v in files.items()}
    files["portfolio_lbf/SHA256SUMS"]="".join(f"{sha256(v).hexdigest()}  {k}\n" for k,v in files.items()).encode()
    output=root/"portfolio_lbf.zip"
    with ZipFile(output,"x") as f:
        for k,v in files.items():
            f.writestr(ZipInfo(k),v,compress_type=ZIP_DEFLATED)
    with ZipFile(output) as f:
        assert f.testzip() is None and all(f.read(k)==v for k,v in files.items())
    print("Verified 12 requested pairs and 41 component records in the local reference.")


if __name__=="__main__":
    build(sys.argv[1])
