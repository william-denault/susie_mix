"""Recover the 15 NPMLE panels from their original GTEx vector graphics.

Run at the susie_mix root with python -B script/analysis/case_studies/shortlist_marks.py 01.
No observation-level coordinates or identifiers are exported.
"""
import csv
import gzip
import hashlib
import io
import sys
from collections import Counter, defaultdict
from pathlib import Path

from pypdf import PdfReader

HERE = Path(__file__).resolve().relative_to(Path.cwd())
PLOT = Path("script/plot")
sys.path[:0] = [str(PLOT/"functions"), str(PLOT/"analysis")]
from gtex_case_pdfs import check_page
from gtex_extension_graphics import marks

ROOT = Path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/plot")
CASES = [
    ("ITGAD", "Liver"), ("CYP4F11", "Thyroid"), ("CYP4F11", "Adrenal Gland"),
    ("CYP4F11", "Small Intestine"), ("TSKS", "Skin"), ("TEKT3", "Prostate"),
    ("FAM118A", "Thyroid"), ("ZNF205", "Blood"), ("MDGA1", "Small Intestine"),
    ("MDGA1", "Esophagus"), ("MDGA1", "Adrenal Gland"), ("MDGA1", "Thyroid"),
    ("MDGA1", "Blood"), ("TCERG1L", "Thyroid"), ("TPSD1", "Small Intestine"),
]


def select(path, sources):
    sources.add(path)
    rows = defaultdict(list)
    with path.open(newline="", encoding="utf-8-sig") as f:
        table = csv.reader(f)
        fields = next(table)
        i, j = fields.index("gene"), fields.index("tissue")
        for r in table:
            key = r[i], r[j]
            if key in CASES:
                rows[key].append(dict(zip(fields, r)))
    assert set(rows) == set(CASES)
    return rows


def write(path, rows):
    buffer = io.StringIO()
    w = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    raw = buffer.getvalue().encode("utf8")
    with path.open("xb") as f:
        f.write(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main(suffix):
    if not __debug__ or not suffix.isdigit():
        raise ValueError("Run without optimization using a fresh numeric suffix")
    dest = Path("summary/analysis")/("shortlist_marks_66277124_" + suffix)
    if dest.exists():
        raise FileExistsError(dest)
    files = {HERE, PLOT/"analysis/gtex_case_pdfs.py", PLOT/"functions/gtex_case_graphics.py",
             PLOT/"functions/gtex_extension_graphics.py", PLOT/"functions/gtex_model_table.py",
             Path("script/analysis_slider_npmle_unimod/case_panels.R")}
    sets = select(ROOT/"slider_case_credible_sets.csv", files)
    pages = select(ROOT/"slider_page_index.csv", files)
    counts = select(ROOT.parent/"agreement_likelihood_audit.csv", files)
    boxes, grey, rings, checks = [], [], [], []
    for key in CASES:
        g, tissue = key
        base = dict(gene=g, tissue=tissue)
        rs = [s for s in sets[key] if float(s["purity"]) > .5]
        audit, = counts[key]
        assert len(rs) == int(audit["n_cs_slider"]) and all(s["method"] == "npmle" for s in rs)
        n = int(audit["n_slider"])
        pg = next((x for x in pages[key] if x["folder"].startswith("slider_more_cs/")), pages[key][0])
        pdf = ROOT/pg["pdf"]
        files.add(pdf)
        with pdf.open("rb") as f:
            page = PdfReader(f).pages[int(pg["page"])-1]
            check_page(page, dict(**pg, method="npmle", donors=n), rs)
            tracks, groups, _ = marks(page, rs)
        # The original R code draws all markers in grey first, then redraws
        # CS members as rings. The two layers must remain separate.
        track = tracks[1]
        marked = Counter(m[0] for _, _, m in track if m)
        assert marked == Counter({s["cs"]: int(s["n_snps"]) for s in rs})
        assert len(track) - sum(marked.values()) == int(audit["n_snps_slider"])
        for x, y, ring in track:
            values = dict(bp=round(x*1e6), pip=round(min(1., max(0., y)), 8))
            if ring:
                rings.append(dict(**base, cs=ring[0], **values))
            else:
                grey.append(dict(**base, **values))
        for s in rs:
            cs = s["cs"]
            lead = s["lead_snp"]
            bp = int(lead.split("_")[1])
            pip = float(s["lead_pip"])
            matches = [(x*1e6-bp, y-pip) for x, y, m in track if m and m[0]==cs]
            err_x, err_y = min(matches, key=lambda r: abs(r[0])+1e5*abs(r[1]))
            assert abs(err_x)<100 and abs(err_y)<.0002, (key, cs, err_x, err_y)
            assert len(groups[cs])==3 and sum(len(v) for v, _ in groups[cs])==n
            for genotype, (observed, stats) in enumerate(groups[cs]):
                assert len(observed)==int(s["lead_n"+str(genotype)])
                lo, q1, median, q3, hi, mean = stats
                assert lo <= q1 <= median <= q3 <= hi
                boxes.append(dict(**base, cs=cs, lead_snp=lead, genotype=genotype, n=len(observed),
                                  **dict(zip(["lo","q1","median","q3","hi","mean"], map(lambda v:round(v,6), stats)))))
            checks.append(dict(**base, cs=cs, lead_snp=lead, n=n, grey=int(audit["n_snps_slider"]),
                               members=marked[cs], conditional=len(rs)>1, lead_bp_deviation=round(err_x,4),
                               lead_pip_deviation=round(err_y,8), source=pdf.as_posix(), page=pg["page"]))
    assert len(checks)==25 and len(boxes)==75 and len(rings)==156
    dest.mkdir()
    for name, rows in [("boxes.csv", boxes), ("background.csv.gz", grey), ("marks.csv", rings),
                       ("checks.csv", checks)]:
        write(dest/name, rows)
    files.update(dest.iterdir())
    write(dest/"manifest.csv",[dict(path=p.as_posix(), sha256=sha(p)) for p in sorted(files)])
    print("Regions, CSs, groups, grey marks, rings:",len(CASES),len(checks),len(boxes),len(grey),len(rings))
    print("Maximum lead deviations in bp and PIP:", max(abs(r["lead_bp_deviation"]) for r in checks),
          max(abs(r["lead_pip_deviation"]) for r in checks))


if __name__ == "__main__":
    main(sys.argv[1])

