"""Check a complete GTEx portfolio from the project root. Pass the three run IDs."""
import csv
import hashlib
import io
from pathlib import Path
from statistics import mean
import sys
from zipfile import ZipFile

from pypdf import PdfReader
from critical_review import BASE, key, rows, shape


def inputs(path, cache):
    for rec in rows(path):
        p=Path(rec["path"])
        if p.parent==Path("."):
            p=path.parent/p
        if p not in cache:
            with p.open("rb") as f:
                cache[p]=hashlib.file_digest(f,"sha256").hexdigest()
        assert rec["sha256"]==cache[p],p


def verify(a,b,c):
    assert __debug__
    src=BASE/a
    num=BASE/b
    dest=Path("plot/analysis")/c
    cache={}
    for path in [src/"inputs.csv",num/"inputs.csv",dest/"manifest.csv"]:
        inputs(path,cache)
    audit=list(rows(src/"audit.csv"))
    calls=[r for r in audit if float(r["cs_lfsr"])<.05]
    assert len(calls)==1307 and len(set(map(key,calls)))==1277
    assert all(r["display_status"]=="ok" for r in calls)
    assert sum(r["strict"]=="True" for r in calls)==12
    assert sum(r["strict"]=="True" and r["low_prior_large_n"]=="True" for r in calls)==0
    # Brute force the plotted-point diagnostic independently for a small fixture.
    for y in [[[0,.1,.2],[1,1.1,1.2],[1.1,1.3,1.2]],[[0,-.1,-.2],[-.4,1.4,-.7],[-2,-1,-2]]]:
        v=shape(y,1)
        gaps=[]
        for k,group in enumerate(y):
            for j in range(len(group)):
                x=y.copy()
                x[k]=group[:j]+group[j+1:]
                a0,a1,a2=map(mean,x)
                gaps.append((a1-(a0+a2)/2)*(1 if a2>a0 else -1))
        assert abs(v["display_min_oriented_gap"]-min(gaps))<.000051
    doc=PdfReader(dest/"GTEx_cases.pdf")
    assert len(doc.pages)==len(doc.outline)==24 and len(doc.pages[0]["/Annots"])==15
    index=list(rows(dest/"case_index.csv"))
    assert len(index)==len({z["gene"] for z in index})==15
    table=list(rows(num/"models.csv"))
    for z in index:
        main=[r for r in table if key(r)==key(z) and r["model"] in ("npmle","unimodal")
              and r["retained"]=="True" and r["lead_snp"]==z["lead_snp"]]
        assert len(main)==2 and all(r["n_dup"]=="0" and r["lead_tied"]=="FALSE" for r in main)
        assert all(max(float(r["lead_lfsr"]),float(r["cs_lfsr"]))<.05 for r in main)
        assert all(sum(int(r["lead_n"+str(i)]) for i in range(3))==int(z["donors"]) for r in main)
        assert z["display_pass"]==str(z["gene"]!="CYP4F11") and float(z["display_min_oriented_gap"])>0
        assert z["lead_snp"] in doc.pages[int(z["casebook_page"])-1].extract_text()
    assert sum(bool(r["component_lbf"]) for r in index)==9
    assert sum(bool(r["component_logbf_uniform"]) for r in index)==2
    assert sum(r["same_members"]=="True" for r in index)==13
    assert sum(int(r["donors"])>=300 for r in index)==11
    assert sum(abs(float(r["lead_delta_mean"]))>.42 for r in index)==11
    it=[r for r in rows(num/"itgad.csv") if r["tissue"]=="Liver"]
    assert len(it)==4 and all(float(x["H4_p12_1e7_inverse"])>.992 for x in it)
    assert {x["top_snp"] for x in it}=={"chr16_31393250_T_C_b38"}
    paired=list(rows(dest/"coloc_scope.csv"))
    assert len(paired)==135 and sum(r["in_four_model"]=="True" for r in paired)==114
    with ZipFile(num/"portfolio_lbf.zip") as f:
        assert f.testzip() is None
        for line in f.read("portfolio_lbf/SHA256SUMS").decode().splitlines():
            digest,path=line.split()
            assert hashlib.sha256(f.read(path)).hexdigest()==digest
        target=list(csv.DictReader(io.StringIO(f.read("portfolio_lbf/targets.csv").decode())))
        assert len(target)==12 and set(map(key,target))=={key(r) for r in table if not r["component_lbf"]}
        assert f.read("portfolio_lbf/export.R")==Path("script/analysis/case_studies/lbf/export.R").read_bytes().replace(b"\r\n",b"\n")
    print("Verified",len(cache),"file hashes, 1,307 calls, 15 cases, 24 pages, GWAS scopes and the 12-pair RCC export.")


if __name__=="__main__":
    verify(*sys.argv[1:])
