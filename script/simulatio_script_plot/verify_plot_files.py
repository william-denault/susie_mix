"""Compare new PNG/PDF figures with preserved reference outputs.

Requires Pillow. If PDF bytes differ after removing date/ID metadata, uses
pdftoppm to compare rendered pages. All validation files are retained under tmp.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from PIL import Image, ImageChops


def pixels_match(left, right):
    with Image.open(left) as a, Image.open(right) as b:
        if a.size != b.size:
            return False
        a = a.convert("RGBA")
        b = b.convert("RGBA")
        return all(channel.getbbox() is None for channel in ImageChops.difference(a, b).split())


def normalized_pdf(path):
    data = path.read_bytes()
    data = re.sub(rb"/(CreationDate|ModDate)\s*\([^)]*\)", rb"/\1(DATE)", data)
    return re.sub(rb"/ID\s*\[\s*<[^>]*>\s*<[^>]*>\s*\]", b"/ID[ID]", data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="append")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    output = root / "plot/sim_plot"
    references = [Path(p).resolve() for p in args.reference] if args.reference else [root / "publication_plots/figures"]
    files = sorted(p for p in output.rglob("*") if p.suffix.lower() in (".png", ".pdf"))
    if len(files) != 68:
        raise RuntimeError(f"Expected 34 PNGs and 34 PDFs, found {len(files)} files")
    validation = Path(tempfile.mkdtemp(prefix="publication_file_comparison_", dir=root / "tmp"))
    renderer = shutil.which("pdftoppm")
    rows = []
    for r, reference in enumerate(references):
        for f, path in enumerate(files):
            relative = path.relative_to(output)
            previous = reference / relative
            matched = False
            mode = "missing reference"
            if previous.exists():
                if path.suffix.lower() == ".png":
                    matched = pixels_match(path, previous)
                    mode = "exact RGBA pixel comparison"
                elif normalized_pdf(path) == normalized_pdf(previous):
                    matched = True
                    mode = "identical PDF content after date/ID normalization"
                elif renderer:
                    images = []
                    for label, pdf in (("new", path), ("old", previous)):
                        prefix = validation / f"reference_{r}_file_{f}_{label}"
                        subprocess.run([renderer, "-r", "96", "-singlefile", "-png", str(pdf), str(prefix)], check=True, capture_output=True)
                        images.append(prefix.with_suffix(".png"))
                    matched = pixels_match(*images)
                    mode = "exact rendered PDF pixel comparison at 96 dpi"
                else:
                    mode = "PDF bytes differ; pdftoppm unavailable"
            rows.append(dict(reference=str(reference), file=str(relative), matched=matched, comparison=mode,
                             new_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        subset = [row for row in rows if row["reference"] == str(reference)]
        print(f"{reference}: {sum(row['matched'] for row in subset)}/{len(subset)} figures match", flush=True)
    report = output / "file_equivalence.csv"
    with report.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Report: {report}", flush=True)
    print(f"Retained validation renders: {validation}", flush=True)
    if not all(row["matched"] for row in rows):
        raise SystemExit("Some figures differ; inspect file_equivalence.csv.")


if __name__ == "__main__":
    main()
