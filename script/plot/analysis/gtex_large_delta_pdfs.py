"""Select archived NPMLE plots for large effects and recurrent gene–SNP pairs.

Run at the project root with the same review ID as gtex_case_pdfs.py.
    python -B script/plot/analysis/gtex_large_delta_pdfs.py gtex_cases_65958480_01
"""
import argparse
from collections import defaultdict
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from pypdf import PdfReader, PdfWriter

from gtex_case_pdfs import collect, key, read_csv


CASES = [
    ("STAP2", "Nerve"),
    ("CRYM", "Muscle"),
    ("C2orf72", "Thyroid"),
    ("KIAA1549L", "Heart"),
    ("RGS11", "Blood Vessel"),
    ("RNF207", "Colon"),
    ("SLC37A3", "Colon"),
    ("PWP2", "Thyroid"),
    ("NUTM2A", "Colon"),
    ("TMEM191B", "Heart"),
    ("TMEM191B", "Nerve"),
    ("UGT2B17", "Colon"),
]
SHARED = [
    ("STAP2", "chr19_4332108_A_T_b38_A"),
    ("RGS11", "chr16_276040_A_T_b38_A"),
    ("ERAP2", "chr5_96916728_G_A_b38_G"),
    ("PWP2", "chr21_44036606_A_G_b38_A"),
    ("TMEM191B", "chr22_18542796_T_C_b38_T"),
    ("NPIPB2", "chr16_11976565_T_C_b38_T"),
    ("GTF2A1L", "chr2_48595242_G_A_b38_G"),
    ("EFHB", "chr3_19946945_G_C_b38_G"),
    ("PWP2", "chr21_44057219_G_A_b38_G"),
]
PROFILE = Path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/"
               "plot/multi_tissue_slider/tissue_profiles.pdf")


def collect_profiles(path, src, run):
    rows = {(r["gene"], r["snp"]): r for r in read_csv(src / "recurrent.csv")
            if r["method"] == "npmle"}
    reader = PdfReader(PROFILE)
    writer = PdfWriter()
    writer.add_metadata({"/Title": "GTEx shared SNPs across tissues | Slider NPMLE",
                         "/Subject": f"GTEx case review {run}"})
    originals = []
    for i, (gene, snp) in enumerate(SHARED):
        row = rows[gene, snp]
        n, page_no = int(row["nt"]), int(row["profile_page"])
        page = reader.pages[page_no - 1]
        text = page.extract_text()
        compact = "".join(text.split()).replace("−", "-")
        prefix = f"SLIDER/NPMLE/CROSS-TISSUEEVIDENCEPAGE{page_no}{gene}/{snp}Rank"
        expected = (f"Qualifyingtissues{n}total/{row['positive']}positive/"
                    f"{row['negative']}negative/{row['n_lead']}aslead/")
        if n < 2 or not compact.startswith(prefix) or expected not in compact:
            raise ValueError(f"Incorrect tissue profile for {gene} {snp}")
        originals.append(text)
        writer.add_page(page, excluded_keys=["/Annots"])
        writer.add_outline_item(f"{gene} / {snp} ({n} tissues)", i)
        print(f"Profile {i+1}  {gene}  {snp}  source page {page_no}")
    writer.write(str(path))
    saved = PdfReader(path)
    if len(saved.pages) != len(SHARED) or len(saved.outline) != len(SHARED):
        raise ValueError("Incomplete cross-tissue review")
    for i, bookmark in enumerate(saved.outline):
        if (saved.get_destination_page_number(bookmark) != i
                or saved.pages[i].extract_text() != originals[i]):
            raise ValueError(f"Page or bookmark mismatch for {SHARED[i]}")
    print(f"{path.name}   {len(SHARED)} verified pages", flush=True)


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
    selected = []
    for gene, tissue in CASES:
        matches = [r for r in sets["npmle", gene, tissue]
                   if abs(float(r["cs_delta_mean"])) > .5 and float(r["cs_lfsr"]) < .05]
        if not matches:
            raise ValueError(f"No large significant CS in {gene} {tissue}")
        selected.append(matches[0])
    for i in (0, 4):
        if (selected[i]["gene"], selected[i]["lead_snp"]) != SHARED[int(i > 0)]:
            raise ValueError("Lead differs from selected cross-tissue profile")
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as temp:
        stage = Path(temp)
        collect_profiles(stage / "shared_examples.pdf", src, run)
        collect(stage / "large_delta.pdf", "GTEx large slider estimates | NPMLE",
                selected, sets, run)
        for pdf in stage.glob("*.pdf"):
            pdf.replace(out / pdf.name)


if __name__ == "__main__":
    main()
