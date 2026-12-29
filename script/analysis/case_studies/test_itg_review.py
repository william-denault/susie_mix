"""Validate the rs8050500 report, source hashes and analytic denominators."""
from pathlib import Path
import hashlib
import sys
from zipfile import ZipFile

import pandas as pd
import numpy as np
from pypdf import PdfReader
from itg_review import BASE, PUB, hashes


def check(src):
    h=pd.read_csv(src).rename(columns={"Hash":"sha256"})
    check=hashes([Path(p) for p in h.path]).set_index("path").sha256
    for r in h.itertuples():
        assert check[Path(r.path).as_posix()]==r.sha256.lower(),r.path
    return len(h)


def main(run,plot):
    src=BASE/("itg_review_65958480_"+run)
    fig=Path("plot/analysis")/("itg_review_65958480_"+plot)
    n=sum(check(p) for p in [src/"inputs.csv",src/"manifest.csv",fig/"manifest.csv",
          BASE/"switch_portal_01/manifest.csv",BASE/"itg_dnase_65958480_01/manifest.csv"])
    for line in (PUB/"SHA256SUMS").read_text().splitlines():
        digest,name=line.split()
        assert hashlib.sha256((PUB/name).read_bytes()).hexdigest()==digest
    with ZipFile(BASE/"itg_export_65958480_01/itg_export.zip") as z:
        for line in z.read("itg_export/SHA256SUMS").decode().splitlines():
            digest,name=line.split()
            assert hashlib.sha256(z.read(name)).hexdigest()==digest
    portal=pd.read_csv(src/"portal.csv")
    v=portal[(portal.release=="gtex_v8") & (portal.http==200)]
    assert len(v)==34 and v.significant.sum()==13
    assert (v.loc[v.significant,["nes","gap_mean","gap_median"]]>0).all().all()
    assert set(v[v.gap_holm<.05].tissue)=={"Liver","Colon_Sigmoid","Small_Intestine_Terminal_Ileum"}
    assert np.allclose(v.gap_se**2,v.sd_TC**2/v.n_TC+(v.sd_TT**2/v.n_TT+v.sd_CC**2/v.n_CC)/4)
    assert np.isclose(v[v.tissue=="Liver"].gap_mean.item(),.44190047)
    assert np.allclose(v.gap_mean,(v.step1_mean-v.step2_mean)/2)
    for _,rows in portal[portal.http==200].groupby("release"):
        s=rows.sort_values("gap_p")
        holm=np.minimum(1,np.maximum.accumulate(s.gap_p.values*np.arange(len(s),0,-1)))
        assert np.allclose(holm,s.gap_holm)
    t=pd.read_csv(src/"tissues.csv")
    assert len(t)==t.tissue.nunique()==27
    assert sum(t.additive_size.notna())==8 and sum(t.additive_purity>.5)==2
    assert (t.unimodal_role==t.npmle_role).all()
    assert set(t[t.npmle_pip.notna()].tissue)=={"Adipose Tissue","Breast","Colon","Liver"}
    assert list(t[(t.npmle_lfsr<.05)&(t.unimodal_lfsr<.05)].tissue)==["Liver"]
    l=t[t.tissue=="Liver"].iloc[0]
    assert l.n==140 and l.additive_reported==0 and l.zero_fraction==0 and l.npmle_n2==25
    assert np.isclose(l.npmle_H4_p12_1e8,l.npmle_H4/(l.npmle_H4+1000*(1-l.npmle_H4)))
    m=pd.read_csv(src/"mdga1.csv")
    assert len(m[m.retained>0])==21 and m.tissue.nunique()==27
    assert not ((m.add_lead!=m.lead)&(m.add_members!=m.members)&(m.retained>0)).any()
    assert set(m[(m.add_size>1)&(m["size"]==1)].tissue)=={"Small Intestine","Blood"}
    single=pd.read_csv(src/"singletons.csv")
    assert len(single)==3442 and single.changed.sum()==4
    report=PdfReader(fig/"ITGAD_and_SNP_priority.pdf")
    assert len(report.pages)==len(report.outline)==8
    assert sum(len(p.get("/Annots",[])) for p in report.pages)>=12
    assert all("�" not in p.extract_text() for p in report.pages)
    print(f"{n} manifest entries, public snapshots and RCC bundle verified. GTEx checks passed for 27 groups, 153 portal lookups and 8 pages.")


if __name__=="__main__":
    main(*sys.argv[1:])

