"""Transfer tables and their provenance without private manifests or fit objects."""
import csv
import hashlib
import html
import pathlib
import sys
import tempfile
import zipfile


def index(base):
    out = ['<!doctype html><html lang="en"><meta charset="utf-8"><title>Slider enrichment</title>',
           '<style>body{font:16px system-ui;line-height:1.5;color:#1d3445;margin:3em auto;max-width:72em}'
           'h1,h2,a{color:#006964}td,th{padding:.4em .8em;text-align:right;border-bottom:1px solid #dde6ea}'
           'td:first-child,th:first-child{text-align:left}table{border-collapse:collapse}p{max-width:62em}</style>',
           '<h1>SuSiE Slider NPMLE versus SuSiE 1.0</h1>',
           '<p>High-purity matched signals. The paired difference is Slider minus additive. '
           'Each row uses its own measured denominator. For incomplete tracks, component scores condition '
           'on measured variants and require at least 80% posterior mass in each fit. Intervals use '
           '1 Mb TSS clusters. See the accompanying README for definitions and selection limits.</p>',
           '<p><a href="enrichment_report.pdf">Enrichment figures</a> · <a href="README.md">Methods and files</a>'
           ' · <a href="run_summary.csv">Run counts</a></p>']
    folder = base / "review/primary_npmle_vs_susie1.0"
    with (folder / "strata.csv").open(encoding="utf-8", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["comparison"] == "slider_minus_susie10"
                and r["mask"] == "all" and r["call"] == "NA"]
    for title, metric, leads in [("All matched components", "component", "NA"),
                                 ("Matched components with changed leads", "component", "changed"),
                                 ("Changed lead SNPs", "lead", "changed")]:
        out.append(f"<h2>{title}</h2><table><tr><th>Annotation</th><th>Measured / eligible</th>"
                   "<th>Blocks</th><th>Slider</th><th>Additive</th><th>Difference [95% interval]</th></tr>")
        def fmt(val):
            return "—" if val in ("NA", "") else f"{float(val):.4f}"
        for r in rows:
            if r["metric"] != metric or r["lead_group"] != leads:
                continue
            out.append(f'<tr><td>{html.escape(r["annotation"])}</td><td>{r["measured"]} / {r["eligible"]}</td>'
                       f'<td>{r["blocks"]}</td><td>{fmt(r["mean_slider"])}</td><td>{fmt(r["mean_reference"])}</td>'
                       f'<td>{fmt(r["difference"])} [{fmt(r["lo95"])}, {fmt(r["hi95"])}]</td></tr>')
        out.append("</table>")
    out.append("<p>Binary scores are fractions. The continuous Siraj score is absolute log2 allelic skew. "
               "eQTL Catalogue scores condition on variants reported in external credible sets.</p></html>")
    return "\n".join(out).encode("utf8")


def package(out, inputs):
    run = pathlib.Path((out/"enrichment/latest_verified.txt").read_text().strip()).resolve()
    if run.parent != (out/"enrichment").resolve():
        raise ValueError("Unexpected verified directory")
    files = {"index.html": index(run)}
    files["enrichment_report.pdf"] = (run/"review/primary_npmle_vs_susie1.0/enrichment_report.pdf").read_bytes()
    if not files["enrichment_report.pdf"].startswith(b"%PDF-"):
        raise ValueError("Missing primary figures")
    here = pathlib.Path(__file__).resolve().parent
    for item in ["README.md", "encode_v4.json", "SHA256SUMS.txt"]:
        files[item] = (here/item).read_bytes()
    for name in ["encode_classes.csv","mismatched_tissues.csv","siraj_audit.csv","eqtl_coverage.csv"]:
        if (inputs/name).exists():
            files[name] = (inputs/name).read_bytes()
    for name in ["settings.csv","annotations.csv","run_summary.csv","inputs.csv","review/session.txt"]:
        files[name] = (run/name).read_bytes()
    for path in (run/"review").glob("*/*.csv"):
        files[path.relative_to(run).as_posix()] = path.read_bytes()
    for scope in ("purity_gt_0.5", "all_reported"):
        for name in ("signal_counts.csv","fit_counts.csv","enrichment_contrasts.csv",
                     "enrichment_summary.csv","pip_contrasts.csv","pip_enrichment.csv",
                     "pip_annotation_audit.csv","mpra_hit_rates.csv"):
            if (run/scope/name).is_file():
                files[f"{scope}/{name}"] = (run/scope/name).read_bytes()
    files["REVIEW_SHA256SUMS.txt"] = "".join(
        f"{hashlib.sha256(b).hexdigest()}  {name}\n" for name,b in sorted(files.items())).encode()
    with tempfile.TemporaryDirectory(dir=out) as staging:
        archive = pathlib.Path(staging)/"review.zip"
        with zipfile.ZipFile(archive,"w",compression=zipfile.ZIP_DEFLATED) as z:
            for name,data in files.items():
                z.writestr(name,data)
        with zipfile.ZipFile(archive) as z:
            if z.testzip() is not None:
                raise ValueError("Bad review archive")
        archive.replace(out/"review.zip")
        flag = pathlib.Path(staging)/"COMPLETE"
        flag.write_text(str(run)+"\n")
        flag.replace(out/"COMPLETE")
    print("Transfer",out/"review.zip")


if __name__ == "__main__":
    package(*(pathlib.Path(x) for x in sys.argv[1:]))
