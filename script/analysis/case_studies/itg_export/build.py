"""Package code and aggregate checks for a read-only ITGAD export."""
import csv
import hashlib
import io
import re
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

src = Path("script/analysis/case_studies/itg_export")
old = Path("script/analysis_slider_npmle_unimod")
tag = "chr16_31393250_T_C_b38_T"

def read(path):
    return path.read_text(encoding="utf-8-sig")

def helpers():
    # Keep the historical read-only routines and omit refits and drivers.
    selections = [
        (old/"case_panels.R", "cp_load_inputs <-", "# Same two coefficients"),
        (old/"slider_em_utils.R", "sem_snps <-", "sem_selected_cs <-"),
        (src.parent/"primary_refit/models.R", "make_design <-", "# The primary"),
        (src.parent/"kank3_additive/refit.R", "check_slider <-", "# September"),
        (src.parent/"lbf/export.R", "same <-", "read_reference <-"),
    ]
    blocks = []
    for path, start, end in selections:
        text = read(path)
        body = text[text.index(start):text.index(end,text.index(start))].rstrip()
        blocks.append(f"# From {path.as_posix()}\n{body}\n")
    return "\n".join(blocks)

def rows(base,name):
    with (base/name).open(encoding="utf-8-sig") as f:
        header = next(f)
        yield from csv.DictReader([header]+[s for s in f if '"ITGAD"' in s])

def checks():
    records = {}
    for prior in ("npmle","unimodal"):
        root = Path("slider_fit_npmle_unimod/summaries")/prior/"vs_susie1.0"
        sets = list(rows(root,"agreement_cs.csv"))
        regions = list(rows(root,"agreement_likelihood_audit.csv"))
        assert len(regions)==len({x["tissue"] for x in regions})==27
        for r in regions:
            assert r["gene"]=="ITGAD" and r["n_additive"]==r["n_slider"]
            assert r["n_snps_additive"]==r["n_snps_slider"]==r["n_common_snps"]
            t = r["tissue"]
            d = records.setdefault(t,dict(tissue=t,n=r["n_slider"],p=r["n_common_snps"]))
            assert d["n"]==r["n_slider"] and d["p"]==r["n_common_snps"]
            for model in ("additive","slider"):
                key = (prior if model=="slider" else model)+"_"
                selected = [s for s in sets if s["tissue"]==t and s["model"]==model]
                assert len(selected)==int(r["reported_n_cs_"+model])
                members = [s for s in selected if tag in s["members"].split(";")]
                pips = {s["lead_pip"] for s in members if s["lead_snp"]==tag}
                assert len(pips)<=1
                for field,value in dict(sets=len(selected),memberships=len(members),
                    hp=sum(float(s["purity"])>.5 for s in members),pip=next(iter(pips),"")).items():
                    assert d.setdefault(key+field,value)==value
    assert len(records)==27 and abs(float(records["Liver"]["npmle_pip"])-.982670815)<1e-8
    out = io.StringIO()
    w = csv.DictWriter(out,fieldnames=list(records["Liver"]),lineterminator="\n")
    w.writeheader()
    w.writerows(records[t] for t in sorted(records))
    return out.getvalue()

def build(run):
    if not re.fullmatch(r"itg_export_[0-9]+_[0-9]+",run):
        raise ValueError("Use a fresh itg_export_RUN_SUFFIX identifier")
    dest = Path("summary/analysis")/run/"itg_export.zip"
    files = {name:read(src/name) for name in ("export.R","test.R","README.md")}
    files.update({"run.sh":read(Path("job/analysis/itg_export.sh")),
                  "helpers.R":helpers(), "checks.csv":checks()})
    files = {"itg_export/"+k:v.encode("utf-8") for k,v in files.items()}
    files["itg_export/SHA256SUMS"] = "".join(
        hashlib.sha256(v).hexdigest()+"  "+k+"\n" for k,v in sorted(files.items())).encode()
    dest.parent.mkdir()
    with ZipFile(dest,"x") as z:
        for name,data in sorted(files.items()):
            z.writestr(ZipInfo(name,(2026,12,28,0,0,0)),data,compress_type=ZIP_DEFLATED)
    with ZipFile(dest) as z:
        assert z.testzip() is None and all(z.read(k)==v for k,v in files.items())
    print(dest, dest.stat().st_size, hashlib.sha256(dest.read_bytes()).hexdigest())

if __name__=="__main__":
    build(sys.argv[1])
