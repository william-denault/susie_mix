"""Build the CYP4F11 PDF and interactive matched-lead report from the two R analyses."""
import csv, io, json, re, shutil, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen.canvas import Canvas
from gtex_shortlist import page_with_folio, digest
from gtex_case_graphics import W,H,fonts
from gtex_locus_review import membership, sharing

HERE=Path("script/plot/analysis")
D=Path("enrichment/comparison/lead_dnase_65958480_02")
C=Path("summary/analysis/cyp4f11_65958480_01")
BOOK=Path("plot/analysis/gtex_shortlist_66173564_04/shortlisted_cases.pdf")
TEMPLATE=HERE/"gtex_lead_review.html"
sources={Path("script/plot/functions/gtex_locus_review.py"),Path("script/plot/functions/gtex_case_graphics.py"),
         HERE/"gtex_shortlist.py", HERE/"gtex_lead_review.py",TEMPLATE,BOOK,C/"inputs.csv",D/"inputs.csv"}

def read(folder,name):
    p=folder/(name+".csv")
    sources.add(p)
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def make_pdf(dest):
    fonts()
    layer=io.BytesIO()
    cv=Canvas(layer,pagesize=(W,H),invariant=True,pageCompression=1)
    focus,leads,overlap,ell,pips=[read(C,n) for n in ("focus","shared_lead","adrenal_L2_overlaps","fit_scores","other_model_pips")]
    assert len(ell)==6 and all(r["status"]=="comparable" for r in ell)
    assert all(float(r["npmle_beta"])<0 and float(r["delta_mean"])<0 for r in leads)
    assert [sum(float(r["lfsr"])<.05 for r in leads if r["method"]==m) for m in ("npmle","unimodal")]==[13,14]
    assert all(r["n_dup"]=="0" for r in focus if r["model"] in ("npmle","unimodal") and
               (r["contains_15934939"]=="TRUE" or r["contains_15917047"]=="TRUE"))
    membership(cv,focus,pips,overlap,ell)
    sharing(cv,leads)
    cv.save()
    pages=PdfReader(layer).pages
    w=PdfWriter()
    w.add_metadata({"/Title":"GTEx | Two recurring signals at CYP4F11"})
    for i,title in enumerate(("Which SNPs are shared?","One lead across 20 tissues")):
        w.add_page(pages[i])
        w.add_outline_item(title,i)
    book=PdfReader(BOOK)
    for i,t in enumerate(("Thyroid","Adrenal Gland","Small Intestine"),3):
        ref=book.pages[24+i]
        txt=" ".join(ref.extract_text().split())
        assert "CYP4F11 / "+t in txt
        for r in ell:
            if r["tissue"]==t:
                assert f"{float(r['likelihood_difference']):+.2f}" in txt
        page_with_folio(w,ref,"CYP4F11 / "+t,f"{i:02d}   /   05")
    w.write(dest)
    test=PdfReader(dest)
    assert len(test.pages)==len(test.outline)==5

def build(label="gtex_lead_review_65958480_02"):
    assert __debug__ and re.fullmatch(r"[a-z0-9_]+",label)
    dest=Path("plot/analysis")/label
    if dest.exists():raise FileExistsError(dest)
    with TemporaryDirectory(dir=dest.parent) as temp:
        stage=Path(temp)/label
        stage.mkdir()
        make_pdf(stage/"CYP4F11.pdf")
        payload={n:read(D,n) for n in ("flow","summary","mass","changed")}
        keys="method gene tissue additive_cs slider_cs additive_lead slider_lead additive_dist slider_dist lead_distance_bp change clean cs_lfsr cs_delta_mean".split()
        payload["changed"]=[{k:r[k] for k in keys} for r in payload["changed"]]
        for p in [D/(n+".csv") for n in ("summary","changed","mass")]+[C/(n+".csv") for n in
            ("shared_lead","adrenal_L2_overlaps","focus","fit_scores")]:
            shutil.copyfile(p,stage/p.name)
        html=TEMPLATE.read_text(encoding="utf8").replace("__DATA__",json.dumps(payload,separators=(",",":")).replace("<",r"\u003c"))
        (stage/"index.html").write_text(html,encoding="utf8")
        with (stage/"manifest.csv").open("w",encoding="utf8",newline="") as f:
            writer=csv.writer(f)
            writer.writerow(["path","sha256"])
            for p in sorted(sources):writer.writerow([p.as_posix(),digest(p)])
            for p in sorted(stage.iterdir()):
                if p.name!="manifest.csv":writer.writerow([(dest/p.name).as_posix(),digest(p)])
        stage.rename(dest)
    print("Verified five case pages and",len(payload["changed"]),"changed-lead records in",dest)

if __name__=="__main__":build(*sys.argv[1:])
