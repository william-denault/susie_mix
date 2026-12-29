"""Bundle a read-only Midway export of GTEx regional plots. Run from susie_mix."""
import csv
import hashlib
import io
from pathlib import Path
import re
import sys
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

SRC = Path("script/analysis/case_studies/case_inputs_05")
OLD = Path("script/analysis_slider_npmle_unimod")
SUMMARY = Path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0")
CASES = {
    "ITGAD": ["Liver"], "TSKS": ["Skin"], "CYP4F11": ["Thyroid","Small Intestine","Adrenal Gland"],
    "TPSD1": ["Small Intestine"], "TEKT3": ["Prostate"], "FAM118A": ["Thyroid"],
    "ZNF205": ["Blood"],
    "TCERG1L": ["Thyroid"],
}
TARGETS = [(g,t) for g,ts in CASES.items() for t in ts]


def read(p):
    return p.read_text(encoding="utf-8-sig")


def helpers():
    # Reuse the deployed case routines verbatim and omit plotting and optimization.
    blocks = []
    for path, start, end in [
        (OLD/"case_panels.R", "cp_load_inputs <-", "cp_profile <-"),
        (OLD/"slider_em_utils.R", "sem_bind <-", "sem_path <-"),
        (OLD/"slider_em_utils.R", "sem_snps <-", "sem_distance <-"),
    ]:
        text = read(path)
        body = text[text.index(start):text.index(end,text.index(start))].rstrip()
        blocks.append(f"# From {path.as_posix()}\n{body}\n")
    return "\n".join(blocks)


def subset(name):
    # Preserve CSV quoting and avoid loading the whole agreement file in memory.
    targets = set(TARGETS)
    patterns = tuple(f'"{g}","{t}"' for g,t in TARGETS)
    csv.field_size_limit(10_000_000)
    with (SUMMARY/name).open(encoding="utf-8-sig",newline="") as f:
        title = next(f)
        rows = csv.DictReader([title]+[s for s in f if any(q in s for q in patterns)])
        return [r for r in rows if (r["gene"],r["tissue"]) in targets]


def table(rows, fields):
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=fields.split(),extrasaction="ignore",lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def checks():
    regions = subset("agreement_likelihood_audit.csv")
    sets = subset("agreement_cs.csv")
    calls = subset("plot/slider_case_credible_sets.csv")
    assert len(CASES)==8 and len(regions)==len(TARGETS)==10
    assert len(sets)==32 and sum(int(s["n_snps"]) for s in sets)==1229
    assert len(calls)==19
    assert sum(int(s["n_slider"])*int(s["n_cs_slider"]) for s in regions)==5927
    assert sum(2*int(s["n_common_snps"]) for s in regions)==56666
    assert {(v["gene"],v["tissue"]) for v in regions}==set(TARGETS)
    for v in regions:
        assert v["n_additive"]==v["n_slider"] and v["n_snps_additive"]==v["n_common_snps"]==v["n_snps_slider"]
        for model in ["additive","slider"]:
            hits = [s for s in sets if s["gene"]==v["gene"] and s["tissue"]==v["tissue"] and s["model"]==model]
            assert len(hits)==int(v["reported_n_cs_"+model])
            assert sum(float(r["purity"])>.5 for r in hits)==int(v["n_cs_"+model])
            for r in hits:
                assert len(r["members"].split(";"))==int(r["n_snps"])
                if model=="slider":
                    z, = [s for s in calls if all(r[k]==s[k] for k in ("gene","tissue","cs","lead_snp"))]
                    assert sum(int(z[f"lead_n{g}"]) for g in range(3))==int(v["n_slider"])
                    assert abs(float(z["lead_pip"])-float(r["lead_pip"]))<1e-10
    assert all(x["reported_n_cs_slider"]==x["n_cs_slider"] for x in regions)
    assert sum(int(x["n_cs_slider"]) for x in regions)==len(calls)
    print(len(regions),"regions,",len(calls),"Slider sets,",
          sum(int(x["n_slider"])*int(x["n_cs_slider"]) for x in regions),"points,",
          sum(2*int(x["n_common_snps"]) for x in regions),"regional PIPs")
    return {
        "regions.csv":table(regions,"gene tissue n_slider n_common_snps reported_n_cs_additive n_cs_additive reported_n_cs_slider n_cs_slider"),
        "sets.csv":table(sets,"gene tissue model cs lead_snp lead_pip n_snps purity members"),
        "calls.csv":table(calls,"gene tissue cs lead_snp lead_n0 lead_n1 lead_n2 lead_delta_mean lead_lfsr cs_lfsr"),
    }


def build(tag):
    if not re.fullmatch(r"case_inputs_65958480_\d+",tag):
        raise ValueError("Supply a new case_inputs_65958480_SUFFIX identifier")
    dest = Path("summary/analysis")/tag/"case_inputs_05.zip"
    root = "case_inputs_05/"
    payload = {name:read(SRC/name) for name in ("export.R","test.R","README.md")}
    payload["run.sh"] = read(Path("job/analysis/case_inputs_05.sh"))
    assert "#SBATCH --mem=24G" in payload["run.sh"].splitlines()
    assert "export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432" in payload["run.sh"].splitlines()
    payload["helpers.R"] = helpers()
    payload.update(checks())
    files = {root+name:data.encode("utf8") for name,data in payload.items()}
    files[root+"SHA256SUMS"] = "".join(hashlib.sha256(b).hexdigest()+"  "+name+"\n"
                                        for name,b in sorted(files.items())).encode()
    dest.parent.mkdir()
    with ZipFile(dest,"x") as z:
        for name,data in sorted(files.items()):
            z.writestr(ZipInfo(name,(2026,12,29,0,0,0)),data,compress_type=ZIP_DEFLATED)
    with ZipFile(dest) as z:
        assert z.testzip() is None and all(z.read(name)==b for name,b in files.items())
    # Include a direct top-level copy in the project folder for WinSCP.
    published=dest.read_bytes()
    transfer=Path(dest.name)
    if transfer.exists():
        if transfer.read_bytes()!=published:
            raise FileExistsError(f"Different file already exists at {transfer}")
    else:
        with transfer.open("xb") as f:
            f.write(published)
    assert transfer.read_bytes()==published
    provenance = sorted(SRC.glob("*.*")) + [
        Path("job/analysis/case_inputs_05.sh"),
        OLD/"case_panels.R", OLD/"slider_em_utils.R",
        Path("slider_fit_npmle_unimod/runtime/scan/fit_helpers.R"),
        SUMMARY/"agreement_likelihood_audit.csv", SUMMARY/"agreement_cs.csv",
        SUMMARY/"plot/slider_case_credible_sets.csv", dest, transfer,
    ]
    with (dest.parent/"manifest.csv").open("x",newline="") as f:
        w = csv.writer(f)
        w.writerow(["file","sha256"])
        for path in provenance:
            h = hashlib.sha256()
            with path.open("rb") as stream:
                for chunk in iter(lambda:stream.read(1048576),b""):
                    h.update(chunk)
            w.writerow([path.as_posix(),h.hexdigest()])
    print(dest,transfer,hashlib.sha256(published).hexdigest())


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Use Python without -O so checks run")
    build(sys.argv[1])

