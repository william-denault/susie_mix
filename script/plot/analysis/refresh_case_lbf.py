"""Refresh the casebook from the two RCC exports and the KANK3 refit, without refitting.

Run from susie_mix with Python 3.11+, pypdf, reportlab, Node and pdftoppm.
python -B script/plot/analysis/refresh_case_lbf.py --check
python -B script/plot/analysis/refresh_case_lbf.py
The unified case tables start with revision 03. Use --revision 05 or higher
for a fresh rendering after code changes.
"""
import argparse
import csv
from hashlib import file_digest
from pathlib import Path
import shutil
import subprocess
import sys

BASE = Path("summary/analysis")
PLOTS = Path("plot/analysis")
HERE = Path("script/plot/analysis")
SOURCE = BASE / "case_lbf_66173564"
MERGED = BASE / "validated_lbf_66173564_01"
WEB = Path("html_reports/cases")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def sha(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def run(script, *args):
    subprocess.run([sys.executable, "-B", str(script), *args], check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="Verify raw inputs only. Do not publish.")
    ap.add_argument("--preview", action="store_true", help="Use the first export only with focal summaries.")
    ap.add_argument("--revision", type=int, default=4)
    args = ap.parse_args()
    if not __debug__ or args.revision < 1 or not (HERE/"gtex_shortlist.py").is_file():
        ap.error("Run from susie_mix without -O and with a positive revision.")
    if args.preview:
        if args.check or MERGED.exists() or (SOURCE/"sets.csv").exists():
            ap.error("Use --preview only before receiving the second export.")
    else:
        missing = [p for p in ("sets.csv", "regions.csv") if not (SOURCE/p).is_file()]
        if missing:
            raise SystemExit(f"Missing {', '.join(missing)} in {SOURCE}. "
                             "Use the results from RCC job 66173564. No changes made.")
        sys.path.insert(0, str(Path("script/analysis/case_studies").resolve()))
        import validate_lbf_plus as validator
        validator.load_export(SOURCE, validator.GAIN, 12, {"additive":15,"npmle":23,"unimodal":23})
        print("12 targeted pairs, 24 comparisons and 61 component rows found.", flush=True)
        import kank3_review
        if not kank3_review.SOURCE.is_file():
            raise SystemExit(f"Missing matched refit {kank3_review.SOURCE}")
        if MERGED.exists():
            kank3_review.load(MERGED/"evidence.csv",BASE/"focal_loci_66173564_01/historical.csv")
            print("KANK3 matched refit verified for 211 donors, 2491 SNPs and three models.",flush=True)
        if args.check:
            return
    for tool in ("node", "pdftoppm"):
        if not shutil.which(tool):
            raise SystemExit(f"Missing {tool} on PATH.")
    if args.preview:
        pass
    elif MERGED.exists():
        for row in read(MERGED/"inputs.csv"):
            if sha(Path(row["path"])) != row["sha256"]:
                raise SystemExit(f"Input changed since validation: {row['path']}. Keep the previous run intact.")
    else:
        run("script/analysis/case_studies/validate_lbf_plus.py", MERGED.name)
    from gtex_case_inputs import EXTRA, EVIDENCE
    expected = 1951 if args.preview else 2012
    if EXTRA == args.preview or len(read(EVIDENCE)) != expected:
        raise SystemExit("Incomplete merged evidence. No report published.")
    # Keep published versions archived in their own directories. A rerun after
    # an interrupted render can reuse completed stages only if hashes still match.
    suffix = ("66173564_preview_" if args.preview else "66173564_") + f"{args.revision:02d}"
    variants = [
        ("gtex_case_extensions", ["gtex_case_extensions_65958480_02"]),
        ("gtex_gain_examples", ["gtex_gain_examples_65958480_01","gtex_gain_recurrence_65958480_01"]),
    ]
    if not args.preview and args.revision >= 2:
        variants.extend([
            ("gtex_visual_cases", ["gtex_cases_65958480_01","gtex_leads_65958480_01"]),
            ("gtex_case_matrix", ["gtex_case_matrix_65958480_01"]),
        ])
    variants.append(("gtex_shortlist", []))
    for stem, inputs in variants:
        if args.preview and stem=="gtex_case_extensions":
            continue
        label = f"{stem}_{suffix}"
        if stem=="gtex_visual_cases":
            label = f"gtex_cases_visual_{suffix}"
        folder = PLOTS / label
        if not folder.exists():
            run(HERE/(stem+".py"), *inputs, label, *([suffix] if stem=="gtex_case_matrix" else []))
        if stem=="gtex_visual_cases":
            run(HERE/"gtex_case_review.py",*inputs,label)
        for record in read(folder/"manifest.csv"):
            p = Path(record.get("path") or record["source"])
            if sha(p) != record["sha256"]:
                raise SystemExit(f"File changed: {p}. Use a new --revision.")
            if p.parent == folder and (WEB/p.name).exists() and p.suffix in {".pdf",".png",".html"}:
                assert sha(WEB/p.name) == record["sha256"], p
        suite = "gtex_case_review" if stem=="gtex_visual_cases" else stem
        subprocess.run(["node",str(HERE/("test_"+suite+".cjs"))],check=True)
    run("script/maintenance/collect_html_reports.py","--check")
    if not args.preview and args.revision >= 3:
        run(HERE/"test_gtex_model_table.py",PLOTS/("gtex_cases_visual_"+suffix))
    assert len(read(WEB/"saved_lbf.csv")) == expected + int(EXTRA)
    for row in read(WEB/"saved_lbf.csv"):
        if row["gene"] in ("KANK3","L1TD1") and row["model"] == "npmle":
            print(row["gene"],row["tissue"],row["cs"],"component",row["component_lbf"],
                  "lead",row["lead_lbf"])
    print("Verified", WEB/"shortlist.html")


if __name__ == "__main__":
    main()
