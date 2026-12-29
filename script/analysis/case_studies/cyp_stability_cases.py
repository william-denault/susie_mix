"""Audit matched interventions at CYP4F11 and TSKS using the archived regional fits."""
from pathlib import Path
import hashlib
import sys
from zipfile import ZipFile

import pandas as pd
import cyp_stability_review as review

base = Path("summary/analysis")
source = base / "cyp_stability_v2_66277124/review.zip"
inputs = [source, review.RELEASE, Path(__file__).resolve().relative_to(Path.cwd()),
          Path(review.__file__).resolve().relative_to(Path.cwd())]
ts = ["Skin", "Thyroid", "Adrenal Gland"]
priors = ["npmle", "unimodal"]


def context(name):
    path = base / (name+".csv")
    inputs.append(path)
    return pd.read_csv(path)


def snps(row):
    return set(row.members.split(";")) if row is not None else set()


def run():
    data = review.read_run(source, "66277124")
    with ZipFile(source) as z:
        for key in z.namelist():
            assert z.read(key)==(base/key).read_bytes()
    review.inputs_ok(data)
    changes = review.compare(data)
    fits, comps, tags, raw, filters = [data[k] for k in ("fits","components","tags","unfiltered","filters")]
    assert (fits[fits.stage!="replay"].converged).all()
    assert changes.leads_changed.sum()==0 and changes.members_changed.sum()==8
    assert changes.n_cs_change.abs().max()==0
    assert (changes.s_tag_replay==changes.s_tag_extended).all()
    def purity(name):
        return filters[filters["filter"]==name].drop(columns="filter").set_index(review.T).sort_index()
    for name in ("common_dosage","checked_native"):
        pd.testing.assert_frame_equal(purity(name),purity("native"))
    # There is a single gene per tissue here. Match on actual variants, never L numbers.
    assert fits.groupby("tissue").gene.nunique().eq(1).all()
    key = ["tissue","prior","model","stage"]
    sets, sets_s = {}, {}
    for k, group in comps[comps.hp].groupby(key):
        rows = list(group.itertuples())
        sets[k] = {(r.lead,frozenset(snps(r))) for r in rows}
        assert all(len(snps(r))==r.size and r.lead in snps(r) for r in rows)
        assert len(rows)==len(sets[k])
        hits = [r for r in rows if r.secondary_tag]
        assert len(hits)<=1
        if hits:
            sets_s[k] = hits[0]
    def k(tissue,prior,model="full"):
        return (tissue,prior,model,"extended")
    for tissue in ts:
        for pr in priors:
            assert sets[k(tissue,pr)]==sets[k(tissue,pr,"primary_only")]
            assert sets[k(tissue,pr,"all_fixed")]==sets[tissue,"standalone","susie_1_0","no_null_check"]
        assert sets[tissue,"standalone","susie_1_0","matched"]==sets[tissue,"standalone","susie_1_0","extended"]

    records, edges, mapped = [], [], []
    for r in fits.itertuples():
        at = (r.tissue,r.prior,r.model,r.stage)
        s = sets_s.get(at)
        if r.stage=="replay":
            continue
        mask = r.stage if r.prior=="standalone" else r.model
        ref = snps(sets_s[k(r.tissue,"npmle" if r.prior=="standalone" else r.prior)])
        key_tag = tags[(tags.tissue==r.tissue) & (tags.prior==r.prior) &
                       (tags.stage==r.stage) & (tags.model==r.model)].set_index("tag")
        assert r.s_tag==(s is not None)
        if s is not None:
            assert s.lead==key_tag.at["secondary","snp"] and not s.primary_tag
            assert r.s_cs_size==len(snps(s)) and not s.tied
        rejected = raw[(raw.tissue==r.tissue)&(raw.prior==r.prior)&(raw.stage==r.stage)&
                       (raw.model==r.model)&(~raw.native_pass)&raw.secondary_tag]
        m = dict(gene=r.gene,tissue=r.tissue,n=r.n,prior=r.prior,fit=mask,iterations=r.iterations,
                 total=r.n_cs,p_pip=r.primary_pip,p_delta=key_tag.at["primary","delta"],
                 p_lfsr=key_tag.at["primary","lfsr"],s_pip=r.secondary_pip,
                 s_delta=key_tag.at["secondary","delta"],s_lfsr=key_tag.at["secondary","lfsr"],
                 s_size=r.s_cs_size,s_purity=r.s_cs_purity,s_lbf=r.s_cs_lbf,
                 s_overlap_full=len(ref & snps(s)),s_added=len(snps(s)-ref),s_dropped=len(ref-snps(s)),
                 s_rejected_min=rejected["size"].min(),s_rejected_max=rejected["size"].max(),
                 s_rejected_all_with_p=(rejected.primary_tag.all() if len(rejected) else None),
                 pair_mass=(r.s_cs_tag_mass if r.gene=="CYP4F11" else None),
                 residual_variance=r.residual_variance,n_active=r.n_active,elbo=r.elbo)
        if r.gene=="CYP4F11":
            for site in ("proxy1","proxy2","partner"):
                m[site+"_pip"]=key_tag.at[site,"pip"]
                m[site+"_r2"]=key_tag.at[site,"primary_r2"]
        records.append(m)
        if r.stage!="extended" or r.prior=="standalone":
            continue
        before = sets_s.get((r.tissue,r.prior,r.model,"replay"))
        if snps(s)!=snps(before):
            lost=snps(before)-snps(s)
            assert len(lost)==1 and not snps(s)-snps(before) and r.tissue=="Adrenal Gland"
            edges.append(dict(tissue=r.tissue,prior=r.prior,model=r.model,
                              before=before.size,after=s.size,dropped=next(iter(lost))))
        for lead, ids in sorted(sets[at]):
            for snp in sorted(ids):
                mapped.append(dict(tissue=r.tissue,prior=r.prior,model=r.model,
                    lead_bp=int(lead.split("_")[1]),bp=int(snp.split("_")[1]),snp=snp,
                    is_lead=snp==lead,has_s=key_tag.at["secondary","snp"] in ids))
    summary = pd.DataFrame(records)
    assert len(summary)==58 and len(edges)==8
    pairs = []
    for (tissue,pr),block in summary[summary.prior!="standalone"].groupby(["tissue","prior"]):
        frame = block.set_index("fit")
        for target in ["primary","secondary"]:
            for background,start,end in [("additive","all_fixed",target+"_only"),
                                         ("flexible",target+"_fixed","full")]:
                a,b=frame.loc[start],frame.loc[end]
                pairs.append(dict(tissue=tissue,prior=pr,target=target,background=background,
                    start=start,end=end,s_initial=a.s_pip,s_final=b.s_pip,change=b.s_pip-a.s_pip,
                    size_initial=a.s_size,size_final=b.s_size,n_initial=a.total,n_final=b.total,
                    residual_variance_pct_drop=100*(1-b.residual_variance/a.residual_variance)))
    cross=[]
    for pr in priors:
        for model in ["full","primary_fixed","primary_only","primary_ld_fixed","all_fixed","secondary_fixed"]:
            t=snps(sets_s.get(k("Thyroid",pr,model)))
            a=snps(sets_s.get(k("Adrenal Gland",pr,model)))
            cross.append(dict(prior=pr,model=model,thyroid=len(t),adrenal=len(a),
                              common=len(t&a),shared_members=";".join(sorted(t&a))))
    # Earlier 100-iteration tissue scans are context, separate from the extended refits.
    old=context("gtex_case_extensions_65958480_02/components")
    old=old[(old.gene=="TSKS") & old.retained & old.lead_position.isin([49762292,49761973])].copy()
    old["tag"]=old.lead_position.map({49762292:"primary",49761973:"secondary"})
    sec=old[(old.model=="additive") & (old.tag=="secondary")]
    assert sec.tissue.nunique()==7 and sec.n_snps.eq(1).sum()==6
    assert set(old[(old.model=="additive")&(old.tissue=="Blood")].tag)=={"primary","secondary"}
    thy=context("cyp_manu_65958480_01/tag_profile")
    primary=thy[(thy.role=="primary") & (thy.snp==thy.lead) & thy.model.isin(priors) & (thy.retained==True)]
    assert primary.tissue.nunique()==20 and len(primary)==40 and (primary.delta<0).all()
    assert all(primary.groupby("model").lfsr.apply(lambda s:(s<.05).sum()).values==[13,14])
    # Include the independent sources of the historical comparisons in the audit.
    for name in ["gtex_critical_65958480_01/audit","gtex_portfolio_65958480_02/models",
                 "cyp27_review_66213724_01/tissues","cyp27_v1_66213724/all/reference",
                 "primary_subsample_review_66197944_01/checks","cyp_manu_65958480_01/sets"]:
        inputs.append(base/(name+".csv"))
    return dict(fits=summary,contrasts=pd.DataFrame(pairs),boundaries=pd.DataFrame(edges),
                shared=pd.DataFrame(cross),mapping=pd.DataFrame(mapped),tsks_history=old)


if __name__=="__main__":
    suffix=int(sys.argv[1])
    tables=run()
    out=base/f"cyp_tsks_66277124_{suffix:02d}"
    out.mkdir(exist_ok=False)
    for k,v in tables.items():
        v.to_csv(out/(k+".csv"),index=False,lineterminator="\n")
    with (out/"SHA256SUMS").open("x",encoding="utf8",newline="\n") as stream:
        for path in inputs+sorted(out.glob("*.csv")):
            print(hashlib.sha256(path.read_bytes()).hexdigest(),path.as_posix(),sep="  ",file=stream)
    print("Verified both priors in each case.",{k:len(v) for k,v in tables.items()})
