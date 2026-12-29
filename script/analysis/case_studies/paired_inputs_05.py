"""Select the eight manuscript examples. Reuse checked plot inputs without refitting."""
from pathlib import Path
import csv,sys,hashlib
if len(sys.argv)!=2 or not sys.argv[1].isdigit():raise SystemExit("Usage: python paired_inputs_05.py 05")
source=Path('output/figure_manuscript/figures/slider_gt_cases_04/Reproduce')
out=Path('summary/analysis/paired_panels_66277124_'+sys.argv[1])
genes=set("ITGAD TSKS CYP4F11 TPSD1 TEKT3 FAM118A ZNF205 TCERG1L".split())
out.mkdir(exist_ok=False)
inputs=[]
for p in sorted((source/"data/cases").glob("*.csv"))+sorted((source/"data/observations").glob("*.csv")):
    inputs.append(p)
    with p.open(encoding="utf-8-sig",newline="") as f:
        r=csv.DictReader(f)
        rows=[row for row in r if "gene" not in row or row["gene"] in genes]
        fields=r.fieldnames
    if p.stem=='sets':
        assert {row["gene"] for row in rows}==genes and len(rows)==19
        assert len({(row['gene'],row['tissue']) for row in rows})==10
    if p.stem=='matched_tracks':
        tissue_names={'Adrenal Gland','Blood','Liver','Prostate','Skin','Small Intestine','Thyroid'}
        rows=[row for row in rows if row['tissue'] in tissue_names]
    if p.stem in ('points','boxes','regional'):
        assert len(rows)=={'points':5927,'boxes':57,'regional':56666}[p.stem]
    with (out/p.name).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(p.stem,len(rows))
with (out/'manifest.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['file','sha256'])
    for p in inputs+[Path('script/analysis/case_studies/paired_inputs_05.py')]+sorted(out.glob("*.csv")):
        if p.name!='manifest.csv':w.writerow([p.as_posix(),hashlib.sha256(p.read_bytes()).hexdigest()])
