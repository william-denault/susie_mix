"""Cross-check the archived scans against public ITGAD results. Run at the project root."""
import hashlib
import io
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

BASE=Path("summary/analysis")
ROOT=Path("slider_fit_npmle_unimod/summaries")
CO=ROOT/"followup/both/94cfcce881b98d68571164dbf11a29c1"
RUN="e1997c7d83caa2c6e82a0fcef191cbf6"
FOUR=Path("enrichment/comparison/mix18_followup")/RUN/"20261225T224609_2437963/tables"
MASK=Path("enrichment/comparison/mix18_segdup")/RUN/"tables/cs_mask.csv"
MIX=Path("summary/susie_mix/iteration_018_snp")/RUN/"tables/snps.csv"
PUB=BASE/"itg_public_65958480_01"
ID="chr16_31393250_T_C_b38"
TAG=ID+"_T"  # PLINK label predates the global allele flip.
PRIORS=("npmle","unimodal")
K=["gene","tissue"]
SCRIPTS=Path("script/analysis/case_studies")
sources={SCRIPTS/name for name in ("itg_gtex.ps1","itg_contrasts.R","itg_review.py","switch_portal.ps1")}
sources.update([ROOT.parent/"runtime/scan/scan_core.R",ROOT.parent/"runtime/scan/worker.R",
                Path("script/analysis_slider_npmle_unimod/followup_coloc.R"),CO/"gwas.csv",CO/"settings.csv"])


def load(path,*terms):
    sources.add(path)
    if not terms:
        return pd.read_csv(path)
    with path.open("r",encoding="utf-8-sig") as f:
        return pd.read_csv(io.StringIO(next(f)+"".join(s for s in f if any(t in s for t in terms))))


def hashes(paths):
    rows=[]
    for path in sorted(paths):
        with path.open("rb") as f:
            rows.append((path.as_posix(),hashlib.file_digest(f,"sha256").hexdigest()))
    return pd.DataFrame(rows,columns=["path","sha256"])


def public(tables,portal):
    sources.update(p for p in PUB.iterdir() if p.is_file())
    sources.update([portal/"aggregates.csv",portal/"significant.csv"])
    d=load(portal/"contrasts.csv")
    assert d.variant.eq(ID).all() and not d.duplicated(["release","tissue"]).any()
    for rel,n,h in [("gtex_v8",49,13),("gtex_v10",50,18),("gtex_v11",54,18)]:
        t=d[d.release.eq(rel)]
        z=t[t.http==200]
        assert len(t)==n and len(z)==34 and z.significant.sum()==h
        assert (z.n_TT+z.n_TC+z.n_CC==z.n_site).all()
        assert np.allclose(z.gap_mean,z.mean_TC-(z.mean_TT+z.mean_CC)/2)
        assert z[z.tissue.eq("Liver")].gap_rank.item()==2
        assert z[z.tissue.eq("Liver")].gap_holm.item()<.05
    tables["portal"]=d
    ot=json.loads((PUB/"open_targets.json").read_text())["data"]
    liver=ot["liver"]
    assert liver["leadVariantId"]=="16_31393250_T_C" and liver["locusView"]["count"]==1
    assert liver["locusView"]["rows"][0]["posteriorProbability"]==1
    def view(k):
        x=ot[k]["colocalisationView"]
        assert x["count"]==len(x["rows"])
        return pd.DataFrame(x["rows"])
    rows=view("liver")
    hits=rows[rows.traitFromSource.str.lower().str.startswith("platelet count")]
    assert len(hits)==13 and hits.leadVariantId.eq(liver["leadVariantId"]).all()
    assert hits.h4.min()>.9994 and hits.clpp.min()>.625
    tables["liver_platelets"]=hits
    targets=[]
    for study in ["chen","vuckovic","verma"]:
        r=view(study)
        rev=r[r.otherCredibleSetId==liver["credibleSetId"]]
        orig=hits[hits.otherCredibleSetId==ot[study]["credibleSetId"]]
        for f in ["h4","clpp"]:
            assert orig[f].item()==rev[f].item()
        assert set(r[r.clpp>=.8].targetId)=={"ENSG00000156886","ENSG00000260757"}
        assert len(r[(r.projectId=="GTEx_v10") & (r.targetApprovedSymbol=="ITGAD")])==11
        targets.append(r.assign(platelet_study=ot[study]["studyId"]))
    tables["other_targets"]=pd.concat(targets,ignore_index=True)
    catalog=json.loads((PUB/"gwas_catalog.json").read_text())["_embedded"]["associations"]
    tables["catalog"]=pd.DataFrame(catalog).loc[lambda x:x.association_id.isin(
        [64342015,62747483,228337922,191888600]),["association_id","accession_id","first_author",
        "reported_trait","snp_effect_allele","beta","p_value","pubmed_id"]]
    assert len(tables["catalog"])==4
    x=load(BASE/"switch_portal_01/aggregates.csv")
    assert len(x)==36 and x.http.eq(200).all() and x.listed.all()
    assert list(x[x.n!=x.n_display].rsid)==["rs8051930"]*2
    for _,group in x[x.gene.eq("TPSD1")].groupby("release"):
        lead=group[group.rsid.eq("rs8051930")].iloc[0]
        assert lead.pValue==group.pValue.max() and lead.trim_gap_min>group[group.rsid.ne(lead.rsid)].midpoint_gap.max()


def screen(tables):
    mask=load(MASK)
    audit=load(BASE/"gtex_critical_65958480_01/audit.csv")
    called=audit[audit.called]
    moved=called[called.matched.eq(True) & called.lead_tied.eq(False) &
                 called.add_tied.eq(False) & called.gap_bp.gt(0)]
    assert len(called)==1307 and len(moved)==66 and moved.slider_lead_in_additive.sum()==65
    assert set(moved[moved.n_snps==1].gene)=={"TPSD1","CYP4F11"}
    assert moved[moved.n_snps==1].large.all() and moved.large.sum()==12
    tables["matched_switches"]=moved.sort_values("gap_bp",ascending=False)
    single=[]
    for prior,expected in zip(PRIORS,[1720,1722]):
        def one(model):
            group=mask[mask.model.eq(model) & mask.purity.gt(.5)]
            return group[~group.duplicated(K,keep=False) & group.n_snps.eq(1)]
        pairs=one("additive").merge(one(prior),on=K,validate="1:1",suffixes=("_susie","_slider"))
        pairs["changed"]=pairs.lead_susie.ne(pairs.lead_slider)
        diff=pairs[pairs.changed]
        assert len(pairs)==expected and len(diff)==2 and diff.lead_dup_susie.all() and diff.lead_dup_slider.all()
        assert set(diff.gene)=={"TRIM43B","TMEM191B"}
        single.append(pairs)
    tables["singletons"]=pd.concat(single,ignore_index=True)
    return audit


def coloc(tables):
    allpairs=load(CO/"all_reported/coloc_pairs.csv","ITGAD",ID)
    high=load(CO/"purity_gt_0.5/coloc_pairs.csv","ITGAD",ID)
    for frame,expected in [(allpairs,6),(high,2)]:
        ok=frame[frame.trait.eq("platelet_count") & frame.top_snp.eq(ID) &
                 frame.status.eq("ok") & frame.H4.ge(.8)]
        assert set(ok.gene)=={"ITGAD"}
        for prior in PRIORS:
            assert ok[ok.method.eq(prior)].groupby("model").size().to_dict()=={"slider":4,"additive":expected}
    d=allpairs[allpairs.gene.eq("ITGAD") & allpairs.trait.eq("platelet_count")].copy()
    assert d[d.signal.eq(2)].status.eq("low_gwas_mass").all()
    assert set(d[d.signal.eq(1) & d.status.ne("ok")].tissue)=={"Pituitary"}
    assert np.allclose(d[d.status.eq("ok")][["H0","H1","H2","H3","H4"]].sum(axis=1),1)
    d["high_purity"]=d.purity.gt(.5)
    d["method_id"]=np.where(d.model.eq("slider"),d.method,"additive")
    keys=["tissue","method_id","cs","signal"]
    a=d[d.model.eq("additive")]
    assert a.groupby(keys).H4.nunique(dropna=False).eq(1).all()
    d=d.drop_duplicates(keys).copy()
    for e in range(5,10):
        scale=10**(5-e)
        d["H4_p12_1e"+str(e)]=scale*d.H4/(1-d.H4+scale*d.H4)
    idx=d.lead_snp.eq(ID)&d.signal.eq(1)
    z=d.loc[idx]
    assert np.allclose(z.alpha_mass,z.eqtl_bf_mass,rtol=1e-8)
    gwas_share=z.top_pp/(1+1000*z.H3/z.H4)/(z.lead_alpha/z.alpha_mass)
    assert z.top_snp.eq(ID).all() and gwas_share.max()-gwas_share.min()<1e-8
    d.loc[idx,"gwas_lead_bf_fraction_common"]=gwas_share
    tables["components"]=d
    return d[d.signal.eq(1)].set_index(["tissue","method_id","cs"])



def local(tables,links,audit):
    genes=["ITGAD","MDGA1","HLA-DOB","TPSD1","FAM118A","CYP4F11","TMEM191B","KIAA0930","KIAA1549L"]
    mix=load(MIX,*genes).set_index(K+["snp"])
    meta=load(FOUR/"cs/cs_membership.csv",*genes).set_index(K+["method","cs"])
    exp=load(BASE/"slider_expression/npmle/gene_tissue.csv","ITGAD").set_index("tissue")
    sets,fits,members=[],{},{}
    for p in PRIORS:
        path=ROOT/p/"vs_susie1.0"
        fits[p]=load(path/"agreement_likelihood_audit.csv","ITGAD","MDGA1").set_index(K)
        f=fits[p]
        assert f.index.is_unique and len(f)==54 and f.n_slider.eq(f.n_additive).all()
        assert f.n_common_snps.eq(f.n_snps_slider).all() and f.n_common_snps.eq(f.n_snps_additive).all()
        a=load(path/"agreement_cs.csv",*genes)
        if p=="unimodal":
            a=a[a.model.eq("slider")].copy()
        a.loc[a.model.eq("slider"),"model"]=p
        sets.append(a)
        members[p]=load(path/"plot/multi_tissue_slider/high_purity_members.csv",*genes).set_index(K+["snp"])
    allsets=pd.concat(sets,ignore_index=True)
    sets=allsets.set_index(K+["model","cs"])
    assert sets.index.is_unique
    target=allsets[allsets.gene.eq("ITGAD")].copy()
    target["contains_snp"]=target.members.str.split(";").map(lambda l:TAG in l)
    tables["itg_sets"]=target
    bundle=BASE/"itg_export_65958480_01/itg_export.zip"
    sources.add(bundle)
    with ZipFile(bundle) as zipfile:
        checks=pd.read_csv(zipfile.open("itg_export/checks.csv")).set_index("tissue")
    itg=[]
    for t,info in fits["npmle"].loc["ITGAD"].iterrows():
        r=dict(tissue=t,n=info.n_slider,markers=info.n_common_snps,zero_fraction=exp.at[t,"zero_fraction"],
               median_cpm=exp.at[t,"median_cpm"])
        assert r["markers"]==checks.at[t,"p"] and r["n"]==exp.at[t,"n"]==checks.at[t,"n"]
        for model in ["additive",*PRIORS]:
            c=target[(target.tissue==t)&(target.model==model)]
            r[model+"_reported"]=len(c)
            r[model+"_retained"]=sum(c.purity>.5)
            rec=fits["npmle" if model=="additive" else model].loc[("ITGAD",t)]
            name="additive" if model=="additive" else "slider"
            assert len(c)==rec["reported_n_cs_"+name] and sum(c.purity>.5)==rec["n_cs_"+name]
            if name=="slider":
                r[model+"_2deltaELL"]=rec.likelihood_difference
            focus=c[c.contains_snp]
            role="no set" if c.empty else "outside"
            assert len(focus)==checks.at[t,model+"_memberships"]
            if len(focus):
                assert len(focus)==1
                f=focus.iloc[0]
                role="singleton" if f.n_snps==1 else ("lead" if f.lead_snp==TAG else "member")
                if f.purity<=.5: role+=" (low purity)"
                r[model+"_size"]=f.n_snps
                r[model+"_purity"]=f.purity
                if f.lead_snp==TAG: r[model+"_pip"]=f.lead_pip
                z=links.loc[(t,model,f.cs)]
                r[model+"_H4"]=z.H4
                r[model+"_H4_p12_1e8"]=z.H4_p12_1e8
                if name=="slider":
                    m=members[model].loc[("ITGAD",t,TAG)]
                    assert m.lead and f.n_snps==1 and np.isclose(m.pip,f.lead_pip)
                    assert m.n0+m.n1+m.n2==r["n"]
                    for k in ("n0","n1","n2","delta_mean","delta_lo","delta_hi","lfsr"):
                        r[model+"_"+k]=m[k]
                    assert np.isclose(meta.loc[("ITGAD",t,model,f.cs)].cs_lfsr,m.lfsr)
            r[model+"_role"]=role
        if ("ITGAD",t,TAG) in mix.index:
            v=mix.loc[("ITGAD",t,TAG)]
            r.update(mix18_snp_pip=v.pip,mix18_dominant_share=v.dominant_share,additive_pip=v.additive_pip)
        itg.append(r)
    tables["tissues"]=pd.DataFrame(itg).sort_values("npmle_delta_mean",ascending=False)
    assert len(itg)==27 and tables["tissues"].npmle_pip.notna().sum()==4

    # Match MDGA1 by membership overlap, verified against archived pairs.
    md=[]
    matches=load(ROOT/"npmle/vs_susie1.0/agreement_matches.csv","MDGA1")
    for t,info in fits["npmle"].loc["MDGA1"].iterrows():
        r=dict(tissue=t,n=info.n_slider,retained=info.n_cs_slider)
        assert info.n_cs_slider==info.n_cs_additive==fits["unimodal"].at[("MDGA1",t),"n_cs_slider"]
        pairs=matches[matches.tissue.eq(t)]
        assert len(pairs)==r["retained"]
        if pairs.empty:
            md.append(dict(**r,change="no retained set"))
        for x in pairs.itertuples():
            a=sets.loc[("MDGA1",t,"additive",x.additive_cs)]
            b=sets.loc[("MDGA1",t,"npmle",x.slider_cs)]
            u=sets.loc[("MDGA1",t,"unimodal",x.slider_cs)]
            assert min(a.purity,b.purity,u.purity)>.5 and b.lead_snp==u.lead_snp
            assert set(b.members.split(";"))==set(u.members.split(";"))
            assert (x.exact_cs or x.same_lead) and (b.lead_snp==a.lead_snp)==x.same_lead
            z=dict(**r,change="lead" if not x.same_lead else ("members" if not x.exact_cs else "same"),
                   cs=x.slider_cs,add_cs=x.additive_cs,add_lead=a.lead_snp,lead=b.lead_snp,
                   add_members=a.members,members=b.members,add_size=a.n_snps,size=b.n_snps,
                   add_lead_pip=a.lead_pip,lead_pip=b.lead_pip)
            for model in PRIORS:
                calls=meta.loc[("MDGA1",t,model,x.slider_cs)]
                z[model+"_cs_lfsr"]=calls.cs_lfsr
                z[model+"_cs_delta"]=calls.cs_delta_mean
                for key,snp in [("old",a.lead_snp),("lead",b.lead_snp)]:
                    k=("MDGA1",t,snp)
                    if k in members[model].index:
                        m=members[model].loc[k]
                        for field in ["pip","delta_mean","lfsr"]:
                            z[model+"_"+key+"_"+field]=m[field]
                    if k in mix.index:
                        z["additive_"+key+"_pip"]=mix.loc[k].additive_pip
                        z["mix18_"+key+"_pip"]=mix.loc[k].pip
            md.append(z)
    tables["mdga1"]=pd.DataFrame(md)
    assert tables["mdga1"].change.value_counts().to_dict()=={"same":13,"members":5,"lead":3,"no retained set":8}
    highlight=[]
    for gene,t,cs in [("TPSD1","Small Intestine","L1"),("FAM118A","Thyroid","L1"),("HLA-DOB","Nerve","L2"),
            ("CYP4F11","Thyroid","L2"),("MDGA1","Skin","L1"),("TMEM191B","Breast","L1"),
            ("KIAA0930","Muscle","L1"),("KIAA1549L","Heart","L1")]:
        r=audit.set_index(K+["cs"]).loc[(gene,t,cs)].to_dict()
        z=dict(gene=gene,tissue=t,cs=cs,**r)
        for label,snp in [("old",r["add_snp"]),("new",r["lead_snp"])]:
            key=(gene,t,snp)
            if key in mix.index:
                z["additive_at_"+label]=mix.loc[key].additive_pip
                z["mix18_at_"+label]=mix.loc[key].pip
            if key in members["npmle"].index:
                z["npmle_at_"+label]=members["npmle"].loc[key].pip
        highlight.append(z)
    tables["highlights"]=pd.DataFrame(highlight)


if __name__=="__main__":
    _,portal,run=sys.argv
    assert portal.isdigit() and run.isdigit() and __debug__
    out=BASE/("itg_review_65958480_"+run)
    if out.exists(): raise FileExistsError(out)
    results={}
    public(results,BASE/("itg_portal_"+portal))
    local(results,coloc(results),screen(results))
    results["inputs"]=hashes(sources)
    out.mkdir()
    for name,table in results.items():
        table.to_csv(out/(name+".csv"),index=False)
        print(name,len(table))
    hashes(out.glob("*.csv")).to_csv(out/"manifest.csv",index=False)

