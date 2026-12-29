"""Regenerate the ITGAD platelet records and case bibliography from public snapshots.
From the project root run python -B script/analysis/case_studies/itg_refs.py NEW_DIR.
"""
import csv
import json
from pathlib import Path
import sys

KEY = dict(zip("43122383 41338218 40968291 40961144 38335181 40770095 40436827 37430141 39901012 39024449 31978220 34594039 34017140 32888493 32888494 27866706".split(),
               "otPlatform liverMultiome panUkb liverTpo tryptaseAssay ukbWgs jeeGwas urticaria huGwas vermaMvp plateletClearance sakaueGwas regenie chenBlood vuckovicBlood ecaviar".split()))
root = Path("summary/analysis")
snap = root/"itg_refs_65958480_01"
target = Path(sys.argv[1])
target.mkdir(parents=True,exist_ok=False)
records = json.loads((snap/"epmc.json").read_text(encoding="utf-8"))["resultList"]["result"]
assert {p["id"] for p in records} == set(KEY)
bib = []
for p in records:
    key = KEY[p["id"]]
    if key == "ukbWgs":
        author = "{UK Biobank Whole-Genome Sequencing Consortium}"
    else:
        names = []
        for name in p["authorString"].split(", ")[:3]:
            surname, initials = name.rsplit(" ",1)
            names.append(surname + ", " + " ".join(c+"." for c in initials))
        author = " and ".join(names+["others"]).replace("è", r"{\`e}")
    fields = dict(author=author,title="{"+p["title"].rstrip(".")+"}",journal=p["journalTitle"],
                  volume=p.get("journalVolume"),pages=p["pageInfo"].replace("-","--"),
                  year=p["pubYear"],doi=p["doi"])
    bib.append("@article{"+key+",\n"+",\n".join("  "+k+" = {"+v+"}" for k,v in fields.items() if v)+"\n}\n")
(target/"references_cases.bib").write_text("\n".join(bib),encoding="utf-8")
with (root/"itg_review_65958480_01/liver_platelets.csv").open(encoding="utf-8-sig") as f:
    data = sorted(csv.DictReader(f),key=lambda r:r["studyId"])
assert len(data)==len({r["studyId"] for r in data})==13
table = []
for row in data:
    assert row["leadVariantId"]=="16_31393250_T_C" and row["traitFromSource"].lower().startswith("platelet count")
    assert row["credibleSetId"]=="e89ec13e8becc6dba21838a65bee695e" and row["numberColocalisingVariants"]=="1"
    accession=row["studyId"]
    study=json.loads((snap/(accession+".json")).read_text(encoding="utf-8"))
    assert study["accession_id"]==accession and "platelet count" in study["disease_trait"].lower()
    key=KEY[str(study["pubmed_id"])]
    h4,clpp=float(row["h4"]),float(row["clpp"])
    assert .99945<h4<=1 and .625<clpp<1
    link=r"\href{https://www.ebi.ac.uk/gwas/studies/"+accession+"}{"+accession+"}"
    ot=r"\href{https://platform.opentargets.org/credible-set/"+row["otherCredibleSetId"]+"}{"+f"{h4:.6f}"+"}"
    name = "UK Biobank WGS" if key=="ukbWgs" else row["publicationFirstAuthor"].split()[0]
    if key=="vermaMvp":
        name += " (maximum)" if "maximum" in row["traitFromSource"] else " (mean)"
    table.append(link+" & "+name+r"~\citep{"+key+"} & "+ot+" & "+f"{clpp:.4f}"+r" \\")
(target/"itg_platelet_records.tex").write_text("\\newcommand{\\itgRows}{%\n"+"\n".join(table)+"%\n}\n",encoding="utf-8")
print("Verified",len(table),"platelet-count records and",len(bib),"articles.")
