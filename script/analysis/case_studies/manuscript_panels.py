"""Export aggregate tables for the nine GTEx figures. Run at the susie_mix root."""
import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd

suffix = sys.argv[1] if len(sys.argv) == 2 else ""
if not suffix.isdigit():
    raise SystemExit("Supply a new numeric release suffix, e.g. 01")
A = Path("summary/analysis")
B = A / "shortlist_marks_66277124_01"
P = Path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/plot")
U = P.parents[2] / "unimodal/vs_susie1.0/plot"
out = A / ("manuscript_panels_66277124_" + suffix)
inputs = set()

def read(path, **kwargs):
    inputs.add(path)
    return pd.read_csv(path, **kwargs)

keys = ["gene", "tissue", "cs"]
match = keys + ["lead_snp"]
boxes = read(B/"boxes.csv")
leads = boxes[match].drop_duplicates()
assert len(leads)==25 and len(boxes)==75
stats = ("n_snps purity lead_pip lead_delta_mean lead_lfsr cs_lfsr "
         "lead_n0 lead_n1 lead_n2 lead_delta_forced converged").split()
for folder in (P, U):
    d = read(folder/"slider_case_credible_sets.csv")
    d = leads.merge(d.loc[d.purity>.5,match+stats],on=match,validate="1:1")
    assert len(d)==25
    if folder==P:
        fits = d.copy()
    else:
        fits = fits.merge(d,on=match,suffixes=("","_uni"),validate="1:1")
e = read(A/"gtex_critical_65958480_01/audit.csv")[["gene","tss"]].drop_duplicates()
fits = fits.merge(e,on="gene",validate="m:1")
assert len(fits)==25
fits["bp"] = fits.lead_snp.str.split("_").str[1].astype(int)
counts = boxes.pivot(index=match,columns="genotype",values="n")
assert np.array_equal(counts.values,fits.set_index(match).loc[counts.index,stats[6:9]].values)

# Exact member positions come from the numerical CS export. Recover only the
# display heights of non-leads from the calibrated archived vector figures.
arch = read(B/"marks.csv")
cs = read(P.parent/"agreement_cs.csv",usecols=match+["model","members"])
cs = fits.merge(cs[cs.model=="slider"],on=match,validate="1:1")
assert len(cs)==25
marks = []
for row in cs.itertuples():
    z = arch[(arch.gene==row.gene)&(arch.tissue==row.tissue)&(arch.cs==row.cs)].sort_values("bp").copy()
    pos = sorted(int(s.split("_")[1]) for s in row.members.split(";"))
    assert len(z)==len(pos)==row.n_snps and np.max(np.abs(z.bp-pos))<60
    z["bp"] = pos
    z["lead"] = z.bp.eq(row.bp)
    assert z.lead.sum()==1 and abs(z.loc[z.lead,"pip"].iat[0]-row.lead_pip)<.0001
    z.loc[z.lead,"pip"] = row.lead_pip
    marks.append(z)
marks = pd.concat(marks)
bg = read(B/"background.csv.gz")
# Remove grey copies of coloured points before plotting at higher resolution.
remove = []
for row in arch.itertuples():
    z = bg[(bg.gene==row.gene)&(bg.tissue==row.tissue)&(~bg.index.isin(remove))]
    dist = ((z.bp-row.bp)/60)**2+((z.pip-row.pip)/.0001)**2
    if dist.min() < 1:
        remove.append(dist.idxmin())
bg = bg.drop(remove)
assert len(remove)==len(arch)
bg["pip"] = bg.pip.clip(0,1)

cols = "tissue pip n0 n1 n2 delta_mean delta_lo delta_hi lfsr".split()
it = A/"itg_review_65958480_01"
liver = read(it/"tissues.csv").query("npmle_role=='singleton'")
liver.columns = liver.columns.str.removeprefix("npmle_")
cyp = read(A/"cyp4f11_65958480_01/shared_lead.csv").query("method=='npmle'")
md = read(P/"multi_tissue_slider/high_purity_members.csv",usecols=cols+["gene","snp","lead"])
md = md[(md.gene=="MDGA1") & (md.snp=="chr6_37695848_T_C_b38_T") & md.lead]
assert (len(liver),len(cyp),len(md))==(4,20,15)
forest = pd.concat([v[cols].assign(gene=g) for g,v in
                    [("ITGAD",liver),("CYP4F11",cyp),("MDGA1",md)]])
assert forest.groupby(["gene","tissue"]).size().max()==1
co = read(it/"components.csv").query("tissue=='Liver' and signal==1")
co = co[["method"]+["H4_p12_1e%d"%j for j in range(5,10)]]
runs = read(A/"cyp_tsks_66277124_01/fits.csv")
runs = runs.loc[runs.prior.isin(["npmle","unimodal"]) & runs.fit.isin(
    ["full","primary_fixed","primary_only","secondary_fixed","secondary_only"]),
    "gene tissue n prior fit iterations total p_pip s_pip s_size".split()]
assert len(co)==2 and len(runs)==30
out.mkdir(exist_ok=False)
for name, df in dict(sets=fits,boxes=boxes,marks=marks,background=bg,forest=forest,
                     coloc=co,refits=runs).items():
    df.to_csv(out/(name+".csv"),index=False,float_format="%.12g")
    print(name,len(df))
def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
paths = sorted(inputs)+sorted(out.glob("*.csv"))+[Path("script/analysis/case_studies/manuscript_panels.py")]
pd.DataFrame([(p.as_posix(),digest(p)) for p in paths],columns=["source","sha256"]).to_csv(out/"manifest.csv",index=False)

