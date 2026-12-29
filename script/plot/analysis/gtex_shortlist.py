"""Make the GTEx casebook, KANK3 and L1TD1 reports and an offline LBF browser.

Run at the project root with a fresh output label after regenerating the three galleries.
The casebook keeps original marks and plotting scales. Only running folios change.
"""
import csv, hashlib, io, json, re, shutil, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen.canvas import Canvas
from gtex_case_inputs import EXTRA, EVIDENCE, FOCAL, SAVED, N_COMPONENTS, N_PAIRS, AUDITS, fit_scores

SCRIPT = Path("script/plot/analysis/gtex_shortlist.py")
sys.path.insert(0, str(SCRIPT.resolve().parents[1] / "functions"))
from gtex_case_graphics import W, H, fonts, rect, text, SUB
from gtex_focal_graphics import l1td1_page, breast_page
from gtex_kank3_graphics import refit_page
sys.path.insert(0, str(Path("script/analysis/case_studies").resolve()))
import kank3_review as kank3

WEB = Path("html_reports/cases")
ROOT = Path("plot/analysis")
BOOKS = {
    "V": ROOT/"gtex_cases_visual_66127123_02/visual_cases.pdf",
    "E": ROOT/("gtex_case_extensions_66173564_01" if EXTRA else "gtex_case_extensions_66127123_01")/"case_extensions.pdf",
    "G": ROOT/("gtex_gain_examples_66173564_01" if EXTRA else "gtex_gain_examples_66173564_preview_02")/"gain_examples.pdf",
}
REGIONS = SAVED/"regions.csv"
# Relative page IDs provide an auditable crosswalk even for repeated genes.
GROUPS = [
    ("Five focal examples", "E3 V2 V3 V9 E16"),
    ("Additional candidates", "G6 V1 E2 V4 V5 V10 V11 E8 E9 V12 V13 V14"),
    ("Extra sets and sensitivity", "G2 G3 G4 G5 G7 G8 G9"),
    ("Other cross-tissue patterns", "V6 V7 V8 E13 E14 E15"),
    ("Further lead and set changes", "V15 V16 V17 V18 E5 E6 E7 E10 E11 E12 E17 E18 E19 E20 E21 E22")
]


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def page_with_folio(writer, page, title, folio):
    height = float(page.mediabox.height)
    assert page.mediabox.width == W and height >= H
    layer = io.BytesIO()
    cv = Canvas(layer, pagesize=(W,height), invariant=True)
    rect(cv, 757, height-39, 90, 22, "#ffffff")
    text(cv, W-30, height-32, folio, 11, SUB, True, "right")
    cv.showPage()
    cv.save()
    copy = writer.add_page(page)
    copy.merge_page(PdfReader(layer).pages[0])
    writer.add_outline_item(title, len(writer.pages)-1)


def l1td1_report(stage, gains):
    """Open with the shared lead and contrast the two 2-to-3 comparisons."""
    layer = io.BytesIO()
    cv = Canvas(layer, pagesize=(W, H), invariant=True, pageCompression=1)
    total = cv.total = 5 if EXTRA else 4
    with (FOCAL/"l1td1_shared.csv").open(encoding="utf-8-sig",newline="") as f:
        scores=fit_scores({("L1TD1",r["tissue"]) for r in csv.DictReader(f)})
    l1td1_page(cv, FOCAL, EVIDENCE, scores)
    if EXTRA:
        breast_page(cv, FOCAL, EVIDENCE, scores)
    cv.save()
    cover = PdfReader(layer)
    assert len(cover.pages) == total-3 and "L1TD1" in cover.pages[0].extract_text()
    writer = PdfWriter()
    writer.add_metadata({"/Title": "L1TD1 in GTEx | Shared and additional expression signals"})
    writer.add_page(cover.pages[0])
    writer.add_outline_item("L1TD1 / Across tissues", 0)
    for number, tissue in enumerate(("Blood Vessel", "Salivary Gland", "Lung"), 2):
        page = gains.pages[number-1]
        name, site = map(str.strip, page.extract_text().splitlines()[2].split("/", 1))
        assert (name, site) == ("L1TD1", tissue)
        page_with_folio(writer, page, f"L1TD1 / {tissue}", f"{len(writer.pages)+1:02d}   /   {total:02d}")
        if EXTRA and number==2:
            assert all(v in cover.pages[1].extract_text() for v in ("27.83","15.03","27.74","14.99"))
            writer.add_page(cover.pages[1])
            writer.add_outline_item("L1TD1 / Breast", 2)
    dest = stage/"L1TD1.pdf"
    writer.write(dest)
    check = PdfReader(dest)
    assert len(check.pages) == len(check.outline) == total
    assert all(check.get_destination_page_number(b) == i for i,b in enumerate(check.outline))


def gallery(stage, refit):
    fonts()
    books = {k: PdfReader(p) for k,p in BOOKS.items()}
    assert [len(b.pages) for b in books.values()] == [19,22,10]
    l1td1_report(stage, books["G"])
    order = [(group,tag) for group,codes in GROUPS for tag in codes.split()]
    expected = {k+str(n) for k,nums in [('V',range(1,19)),('E',range(2,23)),('G',range(2,10))]
                for n in nums if (k,n)!=('E',4)}  # One SLC37A3 page suffices.
    assert len(order) == len(expected) == 46 and {tag for _,tag in order} == expected
    pages = []
    featured = PdfWriter()
    featured.add_metadata({"/Title":"Four GTEx cases | Discovery, reprioritization, secondary signals and sharing"})
    w = PdfWriter()
    w.add_metadata({"/Title": "GTEx | Fine-mapping case studies and conditional association evidence"})
    for i, (group, tag) in enumerate(order, 1):
        key, n = tag[0], int(tag[1:])
        ref = books[key].pages[n-1]
        raw = ref.extract_text()
        gene, tissue = map(str.strip,raw.splitlines()[2].split('/',1))
        if tag == 'E2':
            assert (gene,tissue)==('TSKS','Two SNPs across tissues')
            tissue = "Across tissues"
        title = gene + " / " + tissue
        if key=="V" or (key=="E" and n<=18) or key=="G":
            assert "LBF" in raw or "log BF" in raw
        if i<=4:
            page_with_folio(featured, ref, title, f"{i:02d}   /   04")
        if tag=="G6":
            assert (gene,tissue)==("KANK3","Testis") and "0.0434" in raw and "0.3210" in raw
            single = PdfWriter()
            single.add_metadata({"/Title": "KANK3 in testis | SuSiE 1.0 and both Slider priors"})
            page_with_folio(single, ref, title, "01   /   02" if refit else "KANK3")
            if refit:
                assert "23.78" in raw and "+25.98" in raw and "+26.06" in raw
                layer=io.BytesIO()
                cv=Canvas(layer,pagesize=(W,H),invariant=True,pageCompression=1)
                refit_page(cv,refit)
                cv.save()
                single.add_page(PdfReader(layer).pages[0])
                single.add_outline_item("Five L2 candidates and both Slider priors",1)
            single.write(stage/"KANK3_testis.pdf")
        page_with_folio(w, ref, title, f"{i:02d}   /   {len(order):02d}")
        pages.append(dict(page=i,gene=gene,tissue=tissue,group=group,source=BOOKS[key].name,source_page=n))
    assert [z["gene"] for z in pages[:6]] == ["CKS1B","ZNF205","TSKS","MDGA1","TEKT3","KANK3"]
    assert len({(r["gene"],r["tissue"]) for r in pages})==len(pages)
    pdf=stage/"shortlisted_cases.pdf"
    w.write(pdf)
    out = PdfReader(pdf)
    assert len(out.pages)==len(out.outline)==len(pages)
    assert all(out.get_destination_page_number(b)==i and b.title.startswith(z["gene"]+" / ")
               for i,(b,z) in enumerate(zip(out.outline,pages)))
    featured.write(stage/"four_cases.pdf")
    four=PdfReader(stage/"four_cases.pdf")
    assert len(four.pages)==len(four.outline)==4
    assert all(pages[i]["gene"] in page.extract_text() for i,page in enumerate(four.pages))
    kbook=PdfReader(stage/"KANK3_testis.pdf")
    assert len(kbook.pages)==len(kbook.outline)==(2 if refit else 1)
    if refit:
        desc=kbook.pages[1].extract_text()
        assert all(v in desc for v in ["0.0758","0.4136","8,309,181","8,345,399","23.78","45.61","5.10"])
    with (stage/"shortlisted_cases.csv").open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=pages[0])
        writer.writeheader()
        writer.writerows(pages)
    subprocess.run(["pdftoppm","-scale-to","1630","-png",str(pdf),str(stage/"case")],check=True)
    assert all((stage/f"case-{i:02d}.png").stat().st_size>30000 for i in range(1,len(pages)+1))
    return pages


def focal_comparison(stage, rows, refit):
    """Pair the two Slider fits by gene, tissue and verified lead for the targeted loci."""
    with (FOCAL/"components.csv").open(encoding="utf-8-sig",newline="") as f:
        fits=list(csv.DictReader(f))
    with (Path("summary/analysis/gtex_gain_examples_65958480_01/targets.csv")).open(
            encoding="utf-8-sig",newline="") as f:
        targets={(z["gene"],z["tissue"]) for z in csv.DictReader(f)
                 if z["gene"] in {"KANK3","L1TD1"}}
    key=lambda z: (z["gene"], z["tissue"], z["model"], z["cs"])
    fits={key(z):z for z in fits if (z["gene"],z["tissue"]) in targets}
    bflist={key(z):z for z in rows if (z["gene"],z["tissue"]) in targets}
    assert len(fits)==40 and (set(bflist)==set(fits) if EXTRA else not bflist)
    if refit:
        fits.update({key(r):r for r in refit.components if r["model"]!="additive"})
        assert len(fits)==40
    paired=[]
    for (gene,tissue,model,cs),fit in sorted(fits.items()):
        if model!="npmle":
            continue
        alt=fits[gene,tissue,"unimodal",cs]
        assert alt["lead_snp"]==fit["lead_snp"]
        item=dict(gene=gene,tissue=tissue,cs=cs,lead_snp=fit["lead_snp"],
                  same_members=set(fit["members"].split(";"))==set(alt["members"].split(";")))
        for z in (fit,alt):
            bf=bflist.get(key(z),{})
            if bf:
                assert all(bf[k]==z[k] for k in ("lead_snp","n_snps","component"))
                assert abs(float(bf["lead_pip"])-float(z["lead_pip"]))<1e-7
            prefix=z["model"]+"_"
            for k in ("component_lbf","lead_lbf"):
                item[prefix+k]=bf.get(k,"")
            for k in ("cs_lfsr","cs_forced_mass","n_snps","lead_pip","lead_tied"):
                item[prefix+k]=z[k]
        paired.append(item)
    assert len(paired)==15 and sum(z["same_members"] for z in paired)==13
    with (stage/"KANK3_L1TD1.csv").open("w", encoding="utf8", newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(paired[0]))
        writer.writeheader()
        writer.writerows(paired)
    return paired


def lookup(stage,pages,refit):
    with EVIDENCE.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f))
    with REGIONS.open(encoding="utf-8-sig",newline="") as f:
        regions=list(csv.DictReader(f))
    pairs={(r["gene"],r["tissue"]) for r in regions}
    sets={(r["gene"],r["tissue"]) for r in rows}
    assert len(rows)==N_COMPONENTS and len(sets)==N_PAIRS-15 and len(pairs)==N_PAIRS and sets<pairs
    assert len(regions)==2*N_PAIRS
    assert all(r["gene"]=="TSKS" and r["n_cs_additive"]==r["n_cs_slider"]=="0"
               for r in regions if (r["gene"],r["tissue"]) not in sets)
    assert all(r["lbf_status"]=="ok" and r["lead_lbf"] and r["component_lbf"] for r in rows)
    kank=[r for r in rows if (r["gene"],r["tissue"])==("KANK3","Testis")]
    expected={(model,cs) for model in ("npmle","unimodal") for cs in ("L1","L2")}
    assert len(kank)==(4 if EXTRA else 0)
    assert {(r["model"],r["cs"]) for r in kank}==(expected if EXTRA else set())
    # The older additive set is historical context only. It supplies no matched LBF.
    with (FOCAL/"historical.csv").open(encoding="utf-8-sig",newline="") as f:
        history=[r for r in csv.DictReader(f) if (r["gene"],r["tissue"])==("KANK3","Testis")]
    assert len(history)==4 and {(r["model"],r["cs"]) for r in history}==expected
    assert all(r["paired"]=="FALSE" and r["historical_additive_size"]=="27" and
               (r["overlap"],r["slider_size"])=={"L1":("25","25"),"L2":("0","5")}[r["cs"]]
               for r in history)
    focal=focal_comparison(stage, rows, refit)
    if refit:
        # Extend this casebook only. Preserve the two source exports and all scan denominators.
        base,=[r for r in refit.sets if r["model"]=="additive"]
        rows.insert(rows.index(kank[0]),base)
        for i,z in enumerate(regions):
            if (z["gene"],z["tissue"])==kank3.PAIR:
                assert z["status"]=="fit_unavailable"
                match=refit.scores[z["method"]]
                assert abs(float(z["slider_ell"])-float(match["slider_ell"]))<1e-7
                regions[i]=match
        for m in ("npmle","unimodal"):
            status=[r["status"] for r in regions if r["method"]==m]
            assert len(status)==431 and status.count("comparable")==429 and status.count("matched_refit")==1
        with (stage/"KANK3_L2_pips.csv").open("w",encoding="utf8",newline="") as f:
            w=csv.writer(f)
            w.writerow(["snp","position","is_lead",*kank3.MODELS])
            for s in refit.second:
                p=refit.tracks["npmle"][s]
                w.writerow([s,p["position"],p["is_lead"],*[refit.tracks[m][s]["pip"] for m in kank3.MODELS]])
    with (stage/"case_fit_scores.csv").open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(regions[0]))
        writer.writeheader()
        writer.writerows(regions)
    fields="gene tissue model cs lead_snp n_snps purity lead_pip component_lbf lead_lbf".split()
    with (stage/"saved_lbf.csv").open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    payload = dict(pages=pages,records=[[r[k] for k in fields] for r in rows],extra=EXTRA,
                   focal=focal)
    template = SCRIPT.with_suffix(".html").read_text(encoding="utf8")
    template = (template.replace("__PAIRS__", f"{len(pairs):,}")
                        .replace("__WITH_SETS__", f"{len(sets):,}")
                        .replace("__COMPONENTS__", f"{len(rows):,}"))
    (stage/"shortlist.html").write_text(template.replace("__DATA__", json.dumps(payload,separators=(',',':')).replace("<",r"\u003c")),encoding="utf8")


def main(label):
    assert __debug__ and re.fullmatch("[a-z0-9_]+", label)
    if EXTRA:
        match=re.fullmatch(r"gtex_shortlist_(66173564_[0-9]+)",label)
        if match:
            suffix=match.group(1)
            if int(suffix.split("_")[-1]) >= 2:
                BOOKS["V"]=ROOT/("gtex_cases_visual_"+suffix)/"visual_cases.pdf"
            BOOKS.update(E=ROOT/("gtex_case_extensions_"+suffix)/"case_extensions.pdf",
                         G=ROOT/("gtex_gain_examples_"+suffix)/"gain_examples.pdf")
    else:
        match=re.fullmatch(r"gtex_shortlist_(66173564_preview_[0-9]+)",label)
        if match:
            BOOKS["G"]=ROOT/("gtex_gain_examples_"+match.group(1))/"gain_examples.pdf"
    dest = ROOT / label
    if dest.exists(): raise FileExistsError(dest)
    inputs = [SCRIPT, SCRIPT.with_suffix(".html"), SCRIPT.with_name("gtex_case_inputs.py"),
              SCRIPT.parents[1]/"functions/gtex_case_graphics.py",
              SCRIPT.parents[1]/"functions/gtex_focal_graphics.py", *sorted(FOCAL.glob("*.csv")),
              Path("summary/analysis/gtex_gain_examples_65958480_01/targets.csv"),
              SAVED/"COMPLETE", EVIDENCE, REGIONS, *BOOKS.values(), *AUDITS.values(),
              SCRIPT.parents[1]/"functions/gtex_model_table.py"]
    with TemporaryDirectory(dir=ROOT) as tmp:
        stage=Path(tmp)/label
        stage.mkdir()
        refit=kank3.load(EVIDENCE,FOCAL/"historical.csv") if EXTRA else None
        inputs.append(SCRIPT.parents[1]/"functions/gtex_kank3_graphics.py")
        if refit:
            inputs.extend(sorted(kank3.SOURCES))
        pages=gallery(stage,refit)
        lookup(stage,pages,refit)
        artifacts=sorted(stage.iterdir())
        with (stage/"manifest.csv").open("w",encoding="utf8",newline="") as f:
            writer=csv.writer(f)
            writer.writerow(["path","sha256"])
            for p in inputs: writer.writerow([p.as_posix(),digest(p)])
            for p in artifacts: writer.writerow([(dest/p.name).as_posix(),digest(p)])
        stage.rename(dest)
    for p in artifacts:
        shutil.copyfile(dest/p.name, WEB/p.name)
    print("Verified",len(pages),"illustrations for",len({p["gene"] for p in pages}),"genes.",WEB/"shortlist.html")


if __name__=="__main__": main(*sys.argv[1:])
