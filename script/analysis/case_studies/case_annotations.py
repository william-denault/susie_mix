"""Export GTEx case-region annotations from the archived numerical fits and BED tracks.

From the susie_mix project root run
python -B script/analysis/case_studies/case_annotations.py 03

Requires Python 3.11+, pandas and numpy. No genotype or donor-level export.
"""
import csv
import gzip
import hashlib
import io
import itertools
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd

A = Path("summary/analysis")
B = Path("slider_fit_npmle_unimod/summaries")
TARGETS = {
    "ITGAD": ["Liver"],
    "TSKS": ["Skin"],
    "CYP4F11": ["Thyroid", "Small Intestine", "Adrenal Gland"],
    "TPSD1": ["Small Intestine"],
    "TEKT3": ["Prostate"],
    "FAM118A": ["Thyroid"],
    "ZNF205": ["Blood"],
    "MDGA1": ["Esophagus", "Small Intestine", "Adrenal Gland", "Blood", "Thyroid"],
    "TCERG1L": ["Thyroid"],
    "KIAA1549L": ["Heart"],
    "RGS11": ["Blood Vessel", "Muscle", "Adipose Tissue", "Skin"],
    "CKS1B": ["Liver"],
    "MYLK4": ["Lung"],
}
GT = ["gene", "tissue"]
SCOPE = pd.DataFrame([(g,t) for g,x in TARGETS.items() for t in x], columns=GT)
FILES = set()
STAT = ["n_snps", "purity", "lead_snp", "lead_pip", "members", "converged"]
KEY = GT + ["model", "cs"]


def read(path, **kwargs):
    FILES.add(path)
    return pd.read_csv(path, **kwargs)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def bp(name):
    return int(name.split("_")[1])


def case_tables():
    screen = read(A/"gtex_critical_65958480_01/audit.csv")
    tss = screen[["gene","tss"]].drop_duplicates().dropna()
    audit = SCOPE.merge(tss, on="gene", validate="m:1")
    audit.tss = audit.tss.astype(int)
    assert len(audit) == len(SCOPE)
    leads = []
    for method in ("npmle","unimodal"):
        folder = B/method/"vs_susie1.0"
        q = SCOPE.merge(read(folder/"agreement_likelihood_audit.csv"), on=GT, validate="1:1")
        assert (q.n_slider == q.n_additive).all() and (q.purity_threshold == .5).all()
        assert (q.n_snps_slider == q.n_common_snps).all() and (q.n_snps_additive == q.n_common_snps).all()
        assert len(q)==len(SCOPE) and q.purity_rule.eq(">").all()
        orig = ["n_additive", "n_common_snps", "additive_converged", "reported_n_cs_additive","n_cs_additive"]
        q = q.rename(columns={k:k.replace("slider",method) for k in q if "slider" in k})
        audit = audit.merge(q[GT+orig+[method+"_converged","reported_n_cs_"+method,"n_cs_"+method]],
                            on=GT+(orig if method=="unimodal" else []),validate="1:1")
        assert len(audit)==len(SCOPE)
        tbl = SCOPE.merge(read(folder/"agreement_cs.csv",usecols=KEY+STAT),on=GT)
        add = tbl[tbl.model=="additive"].reset_index(drop=True)
        if not leads:
            leads.append(add)
        else:
            pd.testing.assert_frame_equal(add,leads[0])
        leads.append(tbl[tbl.model=="slider"].assign(model=method))
    tbl = pd.concat(leads,ignore_index=True)
    tbl["hp"] = tbl.purity > .5
    tbl["bp"] = tbl.lead_snp.map(bp)
    tbl["chrom"] = tbl.lead_snp.str.split("_").str[0]
    assert not tbl.duplicated(KEY).any()
    for model,group in tbl.groupby("model"):
        for frame,prefix in [(group,"reported_n_cs_"),(group[group.hp],"n_cs_")]:
            count = audit.merge(frame.groupby(GT).size().rename("actual"),on=GT,how="left")
            assert (count[prefix+model]==count.actual.fillna(0)).all()
    audit = audit.rename(columns={"n_additive":"n"}).merge(tbl[GT+["chrom"]].drop_duplicates(),on=GT,validate="1:1")
    tbl = tbl.merge(audit[GT+["tss","n"]],on=GT,validate="m:1")
    assert len(audit)==len(SCOPE) and (tbl.bp.sub(tbl.tss).abs()<1e6).all()
    assert all(len(d.members.split(";"))==d.n_snps and d.lead_snp in d.members.split(";") for d in tbl.itertuples())
    return audit,tbl


def annotate(audit,tbl):
    pooled = Path("output/slider_followup_inputs/ucsc_hg38/wgEncodeRegDnaseClustered.bed")
    source = Path("tissue_dnase.zip")
    FILES.update([pooled,source])
    tracks, windows = [],[]
    def intersect(path,block,kind,expected=None):
        data = pd.read_csv(path, sep="\t", header=None, usecols=[0,1,2],names=["chrom","start","end"])
        if expected is not None:
            assert len(data)==expected
        # BED is zero-based, half-open. Export one-based inclusive GRCh38 endpoints.
        data["start"] += 1
        assert (data.start<=data.end).all()
        chroms = {c:d for c,d in data.groupby("chrom") if c in set(block.chrom)}
        for x in block.itertuples():
            d = chroms[x.chrom]
            z = d[(d.end>=x.tss-1_000_000)&(d.start<=x.tss+1_000_000)]
            windows.append(z.assign(gene=x.gene,tissue=x.tissue,track=kind))
            for p in tbl.loc[(tbl.gene==x.gene)&(tbl.tissue==x.tissue),"bp"].unique():
                hit = z[(z.start<=p)&(z.end>=p)]
                assert len(hit)<=1
                tracks.append(dict(gene=x.gene,tissue=x.tissue,bp=p,track=kind,
                                   dnase=len(hit)>0,start=hit.start.item() if len(hit) else None,
                                   end=hit.end.item() if len(hit) else None))

    intersect(pooled,audit,"pooled")
    with zipfile.ZipFile(source) as z:
        meta = pd.read_csv(z.open("tissue_dnase/tracks/manifest.csv"))
        assert len(meta)==27 and sum(meta.status=="ok")==22
        for item in meta.itertuples():
            block = audit[audit.tissue==item.tissue]
            if not len(block) or item.status!="ok":
                continue
            raw=z.read("tissue_dnase/tracks/"+item.path)
            assert hashlib.sha256(raw).hexdigest()==item.sha256
            with gzip.open(io.BytesIO(raw),"rb") as f:
                intersect(f,block,"matched",item.intervals)
    meta = meta[meta.tissue.isin(audit.tissue)][["tissue","status","sources","terms","files","files_with_warning","reason","sha256"]]
    calls = pd.DataFrame(tracks)
    for k in ["pooled","matched"]:
        block = calls[calls.track==k].drop(columns="track").rename(columns={c:k+"_"+c for c in ["dnase","start","end"]})
        tbl = tbl.merge(block,on=GT+["bp"],how="left",validate="m:1")
        for suffix in ("_start","_end"):
            tbl[k+suffix]=tbl[k+suffix].astype("Int64")
    check = tbl.merge(meta,on="tissue")
    assert check.pooled_dnase.notna().all() and (check.matched_dnase.isna()==check.status.eq("missing")).all()
    for g,t,p,want in [("ZNF205","Blood",3158913,True),("ZNF205","Blood",3116586,False),
                       ("TSKS","Skin",49761973,True),("TSKS","Skin",49762292,False),
                       ("TPSD1","Small Intestine",1245817,True)]:
        sel = tbl.loc[(tbl.gene==g)&(tbl.tissue==t)&(tbl.bp==p)]
        assert len(sel) and sel.pooled_dnase.eq(want).all()
    intervals = pd.concat(windows)[GT+["track","chrom","start","end"]].sort_values(GT+["track","start"])
    relevant = calls[calls.dnase].drop(columns=["dnase","bp"]).drop_duplicates()
    narrow = intervals.merge(relevant,on=GT+["track","start","end"],validate="1:1")
    assert len(narrow)==len(relevant)
    return tbl,intervals,narrow,meta


def r2_pairs(tbl):
    """Two-member additive CSs report the exact r^2 after squaring the stored purity.

    Larger complete CSs give only bounds. Slider purity is not used as dosage LD.
    """
    tags = read(A/"cyp_stability_review_66277124_01/tags.csv")
    tags = tags.query("stage=='extended' and model=='full' and prior=='npmle'")
    # Include all pairs of different additive/Slider leads, plus selected proxies.
    results=[]
    for (g,t),loc in tbl.groupby(GT):
        snps=set(loc.lead_snp)
        tagged = tags[(tags.gene==g)&(tags.tissue==t)]
        primary = tagged.loc[tagged.tag=="primary","snp"].tolist()
        direct = dict(zip(tagged.snp,tagged.primary_r2))
        for r in loc[loc.model=="additive"].itertuples():
            if r.n_snps==2:
                snps.update(r.members.split(";"))
        pairs=set(itertools.combinations(sorted(snps,key=bp),2))
        if primary:
            pairs.update(tuple(sorted((primary[0],v),key=bp)) for v in direct if v!=primary[0])
        for s1,s2 in sorted(pairs):
            measured = bound = None
            source = "unavailable"
            # Small sets only. No bound from sampled correlations in large sets.
            for r in loc[(loc.model=="additive")&(loc.n_snps<=100)].itertuples():
                if {s1,s2}.issubset(r.members.split(";")):
                    if r.n_snps==2:
                        measured = r.purity**2
                        source = "two SNP additive CS"
                    else:
                        bound=max(bound or 0., r.purity**2)
                        source="minimum in additive CS"
            if primary and primary[0] in (s1,s2):
                other = s1 if primary[0]==s2 else s2
                if other in direct:
                    if measured is not None:
                        assert np.isclose(measured,direct[other],atol=1e-5)
                    measured = direct[other]
                    source = "RCC dosage"
            if measured is not None and bound is not None:
                assert measured+1e-5>=bound
            results.append(dict(gene=g,tissue=t,snp1=s1,snp2=s2,bp1=bp(s1),bp2=bp(s2),
                                distance_bp=abs(bp(s1)-bp(s2)),r2=measured,r2_lower_bound=bound,source=source))
    return pd.DataFrame(results)


def extra(audit,tbl):
    v = read(A/"manuscript_candidates_65958480_01/variants.csv")
    rgs = v[(v.gene=="RGS11")&(v.snp=="chr16_276040_A_T_b38_A")].copy()
    assert len(rgs)==27 and (rgs.npmle_status=="lead").sum()==3 and (rgs.npmle_status=="member").sum()==1
    rgs = rgs[rgs.npmle_status.isin(["lead","member"])]
    assert (rgs.additive_status==rgs.npmle_status).all() and (rgs.unimodal_status==rgs.npmle_status).all()
    assert (rgs.npmle_n0+rgs.npmle_n1+rgs.npmle_n2==rgs.n).all()
    terms = []
    for m in ("npmle","unimodal"):
        frame = read(B/m/"vs_susie1.0/plot/slider_case_credible_sets.csv")
        z=frame[frame.gene.isin(["RGS11","CKS1B","KIAA1549L"])].assign(model=m)
        terms.append(z[KEY+["lead_snp","lead_n0","lead_n1","lead_n2","lead_delta_mean","lead_lfsr","cs_lfsr"]])
    a=tbl[(tbl.gene.isin(["CKS1B","KIAA1549L","RGS11"])) & tbl.hp].merge(pd.concat(terms),on=KEY+["lead_snp"],how="left")
    extra = read(A/"gtex_case_extensions_65958480_02/components.csv")
    a = a.merge(extra[KEY+["lead_snp","mix_pip","mix_recessive_share"]],on=KEY+["lead_snp"],how="left",validate="1:1")
    for m in ("npmle","unimodal"):
        for record in rgs[rgs.npmle_status=="lead"].to_dict("records"):
            idx=(a.model==m)&(a.tissue==record["tissue"])&(a.gene=="RGS11")
            assert idx.sum()==1
            for k in ("n0","n1","n2","delta_mean","lfsr","cs_lfsr"):
                o=k if k=="cs_lfsr" else "lead_"+k
                a.loc[idx,o]=record[m+"_"+k]
    ok=a[a.model.ne("additive")&a.tissue.ne("Skin")]
    assert (ok.lead_n0+ok.lead_n1+ok.lead_n2==ok.n).all()
    return a,rgs


def main(release):
    assert __debug__ and release.isdigit()
    out = A/("case_annotations_66277124_"+release)
    if out.exists():
        raise FileExistsError(out)
    audit,tbl = case_tables()
    tbl,windows,focus,meta = annotate(audit,tbl)
    r2 = r2_pairs(tbl)
    new,rgs = extra(audit,tbl)
    out.mkdir()
    for name,frame in dict(regions=audit,leads=tbl.drop(columns="members"),lead_intervals=focus,intervals=windows,
                           matched_tracks=meta,dosage_r2=r2,additional=new.drop(columns="members"),rgs11=rgs).items():
        frame.to_csv(out/(name+".csv"),index=False,float_format="%.12g")
        print(name,len(frame))
    FILES.add(Path(__file__).resolve().relative_to(Path.cwd()))
    FILES.update(out.glob("*.csv"))
    with (out/"manifest.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["path","sha256"])
        for p in sorted(FILES):
            w.writerow([p.as_posix(),digest(p)])


if __name__=="__main__":
    main(*sys.argv[1:])

