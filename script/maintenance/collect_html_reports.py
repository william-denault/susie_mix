#!/usr/bin/env python3
"""Copy completed, local GTEx reports and their linked assets into html_reports/.

From the project root:
    python script/maintenance/collect_html_reports.py
    python script/maintenance/collect_html_reports.py --check

The case-study report has its own generator. Build it first, or pass
--pending-cases while preparing this collection. Existing outputs and
templates are never traversed. The catalogue below is the source manifest.
"""
import argparse
import csv
import hashlib
import html
import io
import os
import re
import stat
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[2]
DEST = ROOT / "html_reports"
CASES = "cases/index.html"

# Source file, short folder name in the collection, title and scope.
# Explicit paths avoid rediscovering copies, templates or generated views.
GROUPS = [
    ("gtex", "GTEx analyses", [
        ("plot/analysis/mix18_65958480_v3/index.html", "four_methods",
         "Four-method comparison",
         "Compare credible sets across 27 tissues, inspect posterior slider estimates and search the three GWAS traits."),
        ("plot/analysis/gtex_lead_review_65958480_02/index.html", "lead_dnase",
         "When the lead SNP changes",
         "Explore paired DNase overlap, TSS distances and the two recurring signals at CYP4F11."),
        ("plot/enrichment/slider_8f79c76c_20261222_01/index.html", "enrichment",
         "Functional enrichment",
         "Explore DNase, conservation and MPRA results for additive SuSiE and both Slider priors."),
        ("plot/coloc/slider_94cfcce8_20261222_01/index.html", "colocalization",
         "Changes in the top shared SNP",
         "Follow matched eQTL and GWAS signals when the top shared SNP changes between additive SuSiE and Slider."),
        ("expression_zeros.html", "expression",
         "Expression and zero counts",
         "Filter donors’ zero counts and compare fixed and recomputed expression ranks by tissue and prior."),
    ]),
    ("simulation", "Simulations", [
        ("plot/simulation/small_delta/by_k_purity_65717571_v1/by_k_purity.html", "causal_count",
         "Power and coverage by causal SNP count",
         "Compare the two simulation studies by effect size, sign, variance explained and number of causal SNPs."),
        ("plot/simulation/small_delta/k1_purity_65717571_v1/k1_purity.html", "one_causal",
         "One causal SNP",
         "Vary the purity threshold for a single signal with a selected slider value."),
        ("plot/simulation/weak_gtex/reference_65717571_v1/purity.html", "purity",
         "Purity thresholds and SNP-level MIX",
         "Compare the original component codings with SuSiE-MIX collapsed by SNP before forming credible sets."),
        ("plot/simulation/small_delta/historical_purity_65717571_v1/historical_purity.html", "native_purity",
         "Purity under each model’s own coding",
         "Track paired power differences as the minimum within-set correlation increases."),
        ("output/single_snp_partial/single_snp_partial.html", "normalization",
         "Sign concordance after normalization",
         "Compare the estimated signs of β and δ before and after rank normalization in single-SNP simulations."),
    ]),
    ("archive", "Earlier versions and sensitivity analyses", [
        ("plot/analysis/mix18_65958480_v2/index.html", "four_methods_v2",
         "Four-method comparison · v2",
         "Earlier report preceding the posterior slider histograms in v3."),
        ("output/slider_expression_zeros/pooled_summary.html", "expression_pooled",
         "Zero counts · pooled summary",
         "Earlier comparisons of the lower and upper halves of the expression distribution."),
        ("output/slider_expression_zeros_converged/expression_zeros_converged.html", "expression_subset",
         "Zero counts · restricted sample",
         "Sensitivity analysis restricted to the original convergence criterion."),
        ("expression.html", "expression_preview",
         "Expression by percentile · raw-read preview",
         "Original preview using average read counts. Use the GTEx zero-count report above for mean CPM."),
        ("output/slider_expression_20bins_preview/expression.html", "expression_preview_20",
         "Expression by percentile · 20-bin preview",
         "Earlier draft based on raw reads, retained to reproduce previous displays."),
    ]),
]


def guard(path):
    """Reject symlinks and Windows junctions, including in path prefixes."""
    q = ROOT
    for part in path.relative_to(ROOT).parts:
        if part == "..":
            raise ValueError(f"Outside project: {path}")
        q = q / part
        try:
            st = q.lstat()
        except FileNotFoundError:
            continue
        if stat.S_ISLNK(st.st_mode) or getattr(st, "st_file_attributes", 0) & 0x400:
            raise ValueError(f"Link or junction in report path: {q}")


class Links(HTMLParser):
    def __init__(self, data):
        super().__init__()
        self.links, self.ids = set(), set()
        self.feed(data)
        self.close()

    def handle_starttag(self, tag, attrs):
        for attr, value in attrs:
            if not value:
                continue
            if attr == "id":
                self.ids.add(value)
            if attr in ("src", "href"):
                url = urlsplit(value)
                if not url.scheme and not url.netloc:
                    self.links.add((unquote(url.path), unquote(url.fragment)))


def assets(source, key):
    text = source.read_text(encoding="utf-8-sig")
    doc = Links(text)
    files = set()
    for name, fragment in doc.links:
        if name:
            files.add(name)
        elif fragment and fragment not in doc.ids:
            raise ValueError(f"Broken anchor {fragment!r} in {source}")
    # The coloc gallery creates the image anchors in JavaScript from the
    # embedded JSON. Keep all those files as well as static href/src assets.
    if key == "colocalization":
        gallery = set(re.findall(r'"([\w.-]+\.png)"', text))
        if len(gallery) < 8:
            raise ValueError("Check the dynamic coloc gallery.")
        files.update("figures/" + name for name in gallery)
    for name in sorted(files):
        if name.startswith(("/", "\\")) or ":" in name or ".." in Path(name).parts:
            raise ValueError(f"Asset is not local to the report: {name}")
        asset = source.parent / name
        guard(asset)
        if not asset.is_file():
            raise FileNotFoundError(asset)
        yield asset


def inventory():
    entries = {}
    for section, _, reports in GROUPS:
        for path, key, _, _ in reports:
            source = ROOT / path
            guard(source)
            target = DEST / section / key / "index.html"
            if target in entries or source in entries.values():
                raise ValueError(f"Duplicate report {source}")
            entries[target] = source
            for asset in assets(source, key):
                entries[target.parent / asset.relative_to(source.parent)] = asset
    return entries


def digest(data):
    return hashlib.sha256(data).hexdigest()


def put(target, data, verify, previous=None):
    guard(target)
    if target.exists():
        current = target.read_bytes()
        if current == data:
            return
        if previous is not None and digest(current) != previous.get(target):
            raise ValueError(f"Local copy changed outside the collector: {target}")
    if verify:
        raise ValueError(f"Missing or stale output: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    temp = target.parent / (target.name + f".{os.getpid()}.tmp")
    with temp.open("xb") as handle:
        handle.write(data)
    temp.replace(target)


STYLE = """
*{box-sizing:border-box}
:root{--ink:#132C3D;--teal:#046B75;--muted:#496474;--line:#d4e3e6}
body{background:#fff;color:var(--ink);font:16px/1.5 "Segoe UI",Arial,sans-serif;margin:0}
main,header,footer{max-width:1080px;padding:0 34px;margin:auto}
header{padding-top:42px;border-top:5px solid var(--teal)}
.top,nav,.links,footer{display:flex;flex-wrap:wrap;gap:10px 23px;align-items:center}
.top,footer{justify-content:space-between}
.eyebrow{font-size:12px;letter-spacing:.13em;font-weight:700;text-transform:uppercase;color:var(--teal)}
h1{font-size:clamp(31px,4vw,44px);line-height:1.14;letter-spacing:-.035em;margin:21px 0 9px}
h2{font-size:23px;letter-spacing:-.02em;margin:0 0 13px}
p{color:var(--muted);margin:0}
a{color:var(--teal);text-underline-offset:.22em}
a:focus-visible{outline:3px solid #a86013;outline-offset:4px}
nav a,.links a,footer{font-size:14px}
nav a{text-decoration:none;font-weight:600}
a:hover,nav a:hover{text-decoration:underline}
.feature{background:#eef7f7;border-left:4px solid var(--teal);margin-top:30px;padding:22px 25px}
.feature h2{margin:0 0 10px}
.feature h2 a,.row strong{color:var(--ink);text-decoration:none}
.feature h2 a:hover,.row:hover strong{color:var(--teal);text-decoration:underline}
.links{margin-top:14px}
section{margin-top:33px;scroll-margin-top:18px}
.rows{border-top:2px solid var(--ink)}
.row{display:grid;grid-template-columns: minmax(210px,36fr) 60fr 17px;gap:18px;
align-items:center;padding:15px 2px;border-bottom:1px solid var(--line);text-decoration:none}
.row:hover{background:#f6fbfb;text-decoration:none}
.row strong{font-size:16px;font-weight:600}
.row em{display:inline-block;font-style:normal;font-weight:600;background:#ddf1ee;
font-size:11px;padding:2px 6px;border-radius:3px;vertical-align:middle;color:var(--teal);margin-left:5px}
.row span{font-size:14px;color:var(--muted)}
.row i{font-size:18px;font-style:normal}
footer{padding-top:32px;padding-bottom:38px;color:var(--muted)}
@media(max-width:670px){main,header,footer{padding-left:18px;padding-right:18px}
header{padding-top:25px}.feature{padding:17px}.row{grid-template-columns:1fr 16px;gap:5px}
.row i{grid-column:2;grid-row:1}.row span{grid-column:1}.top,nav,.links{gap:9px 15px}}
"""


def catalogue():
    body = []
    for section, title, reports in GROUPS:
        body.append(f'<section id="{section}"><h2>{html.escape(title)}</h2><div class="rows">')
        for _, key, name, description in reports:
            badge = '<em>Latest · v3</em>' if key == "four_methods" else ""
            body.append(f'<a class="row" href="{section}/{key}/index.html">'
                        f'<strong>{html.escape(name)}{badge}</strong>'
                        f'<span>{html.escape(description)}</span><i aria-hidden="true">→</i></a>')
        body.append("</div></section>")
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>GTEx fine-mapping reports</title><style>{STYLE}</style></head>
<body><header><div class="top"><div class="eyebrow">SuSiE &nbsp; / &nbsp; GTEx v8</div>
<nav aria-label="Report sections"><a href="#gtex">GTEx analyses</a>
<a href="#simulation">Simulations</a><a href="#archive">Archive</a></nav></div>
<h1>Fine-mapping reports</h1>
<p>Explore expression signals across 27 tissues and compare additive SuSiE, SuSiE-MIX and SuSiE-slider.</p>
</header><main>
<div class="feature">
<h2><a href="{CASES}">Explore the case studies &nbsp;→</a></h2>
<p>Inspect lead SNPs, credible sets and evidence for departures from additivity.</p>
<div class="links">
<a href="{CASES}#multiple">Multiple significant slider effects</a>
<a href="{CASES}#large">Large slider estimates</a>
<a href="{CASES}#shared">Shared SNPs across tissues</a>
</div></div>
{''.join(body)}
</main>
<footer><span>Offline collection · External references require internet access.</span>
<a href="manifest.csv">Source paths and checksums (CSV)</a></footer></body></html>
""".encode("utf-8")


def collect(verify=False, pending=False):
    guard(DEST)
    path = DEST / "manifest.csv"
    guard(path)
    previous = {}
    if path.is_file():
        with path.open(encoding="utf-8", newline="") as f:
            previous = {DEST / row["copy"]: row["sha256"] for row in csv.DictReader(f)}
    entries = inventory()
    index = catalogue()
    table = io.StringIO(newline="")
    writer = csv.writer(table, lineterminator="\n")
    writer.writerow(["copy", "source", "bytes", "sha256"])
    for target, source in sorted(entries.items()):
        data = source.read_bytes()
        put(target, data, verify, previous)
        writer.writerow([target.relative_to(DEST).as_posix(), source.relative_to(ROOT).as_posix(),
                         len(data), digest(data)])
    writer.writerow(["index.html", "script/maintenance/collect_html_reports.py", len(index), digest(index)])
    put(DEST / "index.html", index, verify, previous)
    put(path, table.getvalue().encode("utf-8"), verify)
    doc = Links(index.decode("utf-8"))
    case = DEST / CASES
    guard(case)
    case_ids = Links(case.read_text(encoding="utf-8-sig")).ids if case.is_file() else set()
    for url, fragment in doc.links:
        if url == CASES and pending:
            continue
        if url and not (DEST / url).is_file():
            raise FileNotFoundError(DEST / url)
        if fragment and fragment not in (case_ids if url == CASES else doc.ids):
            raise ValueError(f"Missing #{fragment} in {url or 'index.html'}")
    linked = {DEST / url for url, _ in doc.links if url.endswith(".html") and url != CASES}
    if linked != {p for p in entries if p.suffix == ".html"}:
        raise ValueError("Incorrect catalogue links")
    return len(linked), len(entries) - len(linked)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true", help="Verify without writing.")
    cli.add_argument("--pending-cases", action="store_true", help="Skip the case-study links.")
    args = cli.parse_args()
    if not args.check:
        collect(False, args.pending_cases)
    n, m = collect(True, args.pending_cases)
    print(f"Verified {n} report copies and {m} assets in {DEST}.")
    print("Case links pending." if args.pending_cases else "Verified the case index and both anchors.")
