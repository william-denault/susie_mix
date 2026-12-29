"""Collect archived, unaltered GTEx case pages for the local HTML review.

From the project root run
    python script/plot/analysis/gtex_case_pdfs.py gtex_cases_65958480_01

Needs pypdf. Each entry references the one-based page recorded in the source
tables. The two multiple-case documents follow the table order for that prior.
"""
import argparse
from bisect import bisect_left
from collections import defaultdict
import csv
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from pypdf import PdfReader, PdfWriter


SHORTLIST = [
    ("CEP192", "Colon"),
    ("EFHB", "Esophagus"),
    ("MDGA1", "Esophagus"),
    ("ERAP2", "Colon"),
    ("ERAP2", "Esophagus"),
]
PRIORS = {"npmle": "NPMLE", "unimodal": "Unimodal"}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def key(row):
    return row["method"], row["gene"], row["tissue"]


def check_page(page, row, sets):
    method, gene, tissue = key(row)
    text = page.extract_text()
    # The source PDF uses separate text elements that may split a gene symbol.
    compact = "".join(text.split()).replace("−", "-")
    expected = f"{gene}/{tissue}{PRIORS[method]}|{row['donors']}samples|"
    if not compact.startswith(expected.replace(" ", "")):
        raise ValueError(f"Wrong page for {key(row)}: {text[:85]}")
    for cs in sets:
        if cs["lead_snp"] not in compact:
            raise ValueError(f"Missing lead in {key(row)}: {cs['lead_snp']}")
    return text


def collect(path, title, rows, sets, run):
    if not rows or len(set(map(key, rows))) != len(rows):
        raise ValueError(f"Empty or repeated case in {title}")
    writer = PdfWriter()
    writer.add_metadata({"/Title": title, "/Subject": f"GTEx case review {run}"})
    sources = defaultdict(list)
    for pos, row in enumerate(rows):
        if not sets[key(row)] or any(
            (cs["pdf"], cs["page"]) != (row["pdf"], row["page"])
            for cs in sets[key(row)]
        ):
            raise ValueError(f"Inconsistent source page for {key(row)}")
        sources[row["pdf"]].append(pos)

    # Read each large PDF once, inserting pages back in case order.
    order = []
    original = {}
    for source, positions in sources.items():
        with Path(source).open("rb") as file:
            reader = PdfReader(file)
            for pos in positions:
                row = rows[pos]
                number = int(row["page"])
                if not 1 <= number <= len(reader.pages):
                    raise ValueError(f"Missing page {number} in {source}")
                page = reader.pages[number - 1]
                original[pos] = check_page(page, row, sets[key(row)])
                index = bisect_left(order, pos)
                writer.insert_page(page, index, excluded_keys=["/Annots"])
                order.insert(index, pos)
            writer.reset_translation(reader)
    for i, row in enumerate(rows):
        writer.add_outline_item(f"{row['gene']} / {row['tissue']} (n={row['donors']})", i)
    writer.write(str(path))
    with path.open("rb") as file:
        saved = PdfReader(file)
        if len(saved.pages) != len(rows) or len(saved.outline) != len(rows):
            raise ValueError(f"Incomplete review in {path}")
        for i, bookmark in enumerate(saved.outline):
            if (saved.get_destination_page_number(bookmark) != i
                    or saved.pages[i].extract_text() != original[i]):
                raise ValueError(f"Page or bookmark mismatch for {key(rows[i])}")
    print(f"{path.name}   {len(rows)} verified pages", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", help="Run ID under summary/analysis")
    run = parser.parse_args().run
    if not re.fullmatch(r"[A-Za-z0-9_-]+", run):
        parser.error("Use the run ID only")
    src = Path("summary/analysis") / run
    out = Path("html_reports/cases")
    sets = defaultdict(list)
    for row in read_csv(src / "sets.csv"):
        sets[key(row)].append(row)
    multiple = read_csv(src / "multiple.csv")
    expected = {k: sum(float(r["cs_lfsr"]) < .05 for r in group)
                for k, group in sets.items()}
    if (set(map(key, multiple)) != {k for k, n in expected.items() if n >= 2}
            or any(int(r["called"]) != expected[key(r)] for r in multiple)):
        raise ValueError("The multiple-case list disagrees with CS-level calls")
    shortlist = [sets[("npmle", gene, tissue)][0] for gene, tissue in SHORTLIST]
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as temp:
        stage = Path(temp)
        collect(stage / "shortlist.pdf", "GTEx selected cases | Slider NPMLE",
                shortlist, sets, run)
        for method, label in PRIORS.items():
            collect(stage / f"multiple_{method}.pdf",
                    f"GTEx multiple CS-level calls | Slider {label}",
                    [r for r in multiple if r["method"] == method], sets, run)
        for pdf in stage.glob("*.pdf"):
            pdf.replace(out / pdf.name)


if __name__ == "__main__":
    main()
