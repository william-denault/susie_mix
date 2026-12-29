"""Evidence for the GTEx editorial selection, from a specific critical_review run."""
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from critical_review import BASE, ROOT, E, L, MASK, S, inputs, key, manifest, rows, save
from case_evidence import component_bfs, sources, MIX, CO
from gtex_model_table import annotate, SOURCES

# One focal CS per gene. The report shows the other components and priors too.
FOCUS = [
    ("TSKS","Skin","L1"), ("MDGA1","Esophagus","L1"),
    ("KIAA0930","Muscle","L1"), ("TPSD1","Small Intestine","L1"),
    ("CKS1B","Liver","L1"), ("RGS11","Blood Vessel","L1"),
    ("STAP2","Nerve","L1"), ("KIAA1549L","Heart","L1"),
    ("ITGAD","Liver","L1"), ("RNF207","Colon","L1"),
    ("FAM83D","Colon","L1"), ("PAX8","Adipose Tissue","L1"),
    ("CYP4F11","Thyroid","L2"), ("TEKT3","Prostate","L2"),
    ("FAM118A","Thyroid","L1")]
PROFILE = {"MDGA1":["Blood","Small Intestine","Adrenal Gland","Esophagus","Thyroid"],
           "CYP4F11":["Small Intestine","Thyroid","Adrenal Gland","Nerve"],
           "PAX8":["Adipose Tissue","Blood","Esophagus"]}
WANTED = {(g,t) for g,t,c in FOCUS} | {(g,t) for g,tt in PROFILE.items() for t in tt}
EXTRA = {("RGS11","Muscle"),("FAM118A","Lung"),("ITGAD","Colon"),("NMRK1","Nerve")}
P = ("npmle","unimodal")
FOLLOW = Path("enrichment/comparison/mix18_followup/e1997c7d83caa2c6e82a0fcef191cbf6/20261225T224609_2437963/tables")


def itgad(out):
    """Hold GWAS signal, lead and tissue fixed. Use only QC-passing paired results."""
    calls={(r["method"],*key(r),r["cs"],r["lead_snp"]):float(r["cs_lfsr"])
           for r in rows(FOLLOW/"cs/cs_membership.csv")}
    per={m:{} for m in P}
    evidence=[]
    for r in rows(CO/"purity_gt_0.5/coloc_pairs.csv"):
        if r["status"]!="ok":
            continue
        if r["gene"]=="ITGAD" and r["trait"]=="platelet_count" and r["signal"]=="1":
            evidence.append(r)
        if r["model"]!="slider" or float(r["H4"])<.8:
            continue
        v=(r["method"],*key(r),r["cs"],r["lead_snp"])
        if v in calls:
            k=(*key(r),r["trait"],r["signal"],r["lead_snp"])
            assert k not in per[r["method"]]
            per[r["method"]][k]=calls[v]
    joint=sorted(per["npmle"].keys() & per["unimodal"].keys())
    same=[dict(zip(["gene","tissue","trait","signal","lead"],k),**{m+"_cs_lfsr":per[m][k] for m in P}) for k in joint]
    assert len(same)==114 and [k[:2] for k in joint if max(per[m][k] for m in P)<.05]==[("ITGAD","Liver")]
    save(out/"paired_h4.csv",same)
    for file in ("coloc_pairs.csv","no_segdup_coloc_pairs.csv"):
        for r in rows(FOLLOW/"coloc"/file):
            if (r["model"]=="mix" and r["scope"]=="purity_gt_0.5" and r["status"]=="ok" and
                    key(r)==("ITGAD","Liver") and r["trait"]=="platelet_count" and r["signal"]=="1"):
                evidence.append(dict(r,mask=file.startswith("no_")))
    for r in evidence:
        h=float(r["H4"])
        r["H4_p12_1e7_inverse"]=.01*h/(1-h+.01*h)
    save(out/"itgad.csv",evidence)


def check_screens(audit):
    c=[r for r in audit if r["called"]=="True"]
    assert len(c)==1307 and len({key(r) for r in c})==1277
    masks={(*key(r),r["cs"]):r for r in rows(MASK) if r["model"]=="additive"}
    a=[r for r in c if r["additive"]==r["slider"]=="1"]
    b=[r for r in a if r["matched"]=="TRUE" and r["lead_tied"]==r["add_tied"]=="FALSE" and int(r["gap_bp"])>0]
    d=[r for r in b if r["n_dup"]==masks[*key(r),r["add_cs"]]["n_dup"]=="0"]
    e=[r for r in d if r["large"]=="True"]
    assert list(map(len,(a,b,d,e)))==[828,42,28,5] and all(float(r["zero_fraction"])>0 for r in e)
    low=[r for r in c if r["low_prior_large_n"]==r["large"]=="True"]
    assert len(low)==9 and [r["gene"] for r in low if r["lead_tied"]=="FALSE" and r["n_dup"]=="0"
                            and int(r["min_group"])>=10 and float(r["zero_fraction"])==0]==["RNF207"]
    gains=[r for r in rows(BASE/"gtex_gain_examples_65958480_01/gain_regions.csv")
           if r["method"]=="npmle" and float(r["threshold"])==.05]
    assert len(gains)==2279 and sum(int(r["susie_hp"])>0 for r in gains)==469
    assert sum(r["called_sets"]=="neither" for r in gains)==2059
    assert {key(r) for r in gains if r["called_sets"]!="neither"}=={
        key(r) for r in c if int(r["slider"])>int(r["additive"])}
    gain=[r for r in c if int(r["slider"])>int(r["additive"])>0]
    assert len({key(r) for r in gain})==107
    strong=[r for r in gain if r["large"]=="True" and r["lead_tied"]=="FALSE" and r["n_dup"]=="0" and
            int(r["lead_n2"])>=10 and float(r["zero_fraction"])<.05]
    assert len(strong)==3 and {r["gene"] for r in strong if r["prior_agrees"]=="True"}=={"TSKS","CYP4F11"}
    assert sum(r["display_pass"]=="True" for r in c)==698
    strict=[r for r in c if r["strict"]=="True"]
    assert len(strict)==12 and all(r["display_pass"]==r["display_median_agrees"]==
          r["display_drop_one_agrees"]==r["prior_agrees"]=="True" for r in strict)


def build(audit, out):
    inputs.update({Path(__file__).relative_to(Path.cwd()),Path("script/analysis/case_studies/case_evidence.py")})
    csv.field_size_limit(2**24)
    data=list(rows(audit/"audit.csv"))
    check_screens(data)
    bycs={(*key(r),r["cs"]):r for r in data}
    targets=WANTED|EXTRA
    oriented={g:bycs[g,t,c]["lead_snp"] for g,t,c in FOCUS}
    assert len(oriented)==len(FOCUS)
    assert all(bycs[g,t,c]["prior_agrees"]=="True" and bycs[g,t,c]["lead_tied"]=="FALSE"
               and bycs[g,t,c]["u_tied"]=="FALSE" and bycs[g,t,c]["n_dup"]=="0" for g,t,c in FOCUS)
    metadata={(*key(r),r["method"],r["cs"]):r for r in rows(L/"lead_distances.csv") if key(r) in targets}
    masks={(*key(r),r["model"],r["cs"]):r for r in rows(MASK) if key(r) in targets}
    native={(*key(r),r["model"],r["cs"]):r for r in rows(E/"sets.csv") if key(r) in targets}
    recon,_=component_bfs(targets)
    inputs.update(sources)
    records=defaultdict(list)
    members={}
    leads=defaultdict(list)
    profiles=[]
    scores={}
    prior={r["tissue"]:r for r in rows(Path("output/figure_manuscript/priors/prior_ranked.csv"))}
    for m in P:
        path=ROOT/m/"vs_susie1.0"
        for r in rows(path/"agreement_likelihood_audit.csv"):
            if key(r) in targets:
                assert r["n_slider"]==r["n_additive"] and r["n_snps_additive"]==r["n_snps_slider"]==r["n_common_snps"]
                scores[key(r),m]=r
        meta={(*key(r),r["cs"]):r for r in rows(path/"plot/slider_case_credible_sets.csv") if key(r) in targets}
        for r in rows(path/"plot/multi_tissue_slider/high_purity_members.csv"):
            g,t=key(r)
            if g not in oriented:
                continue
            if key(r) in targets:
                members[g,t,m,r["snp"]]=r
            if r["snp"]==oriented[g]:
                profiles.append({f:r[f] for f in
                   "gene tissue snp method cs status lead pip n0 n1 n2 delta_mean delta_lo delta_hi lfsr".split()} |
                   dict(npmle_pct=prior[t]["npmle_pct"],donors=prior[t]["donors"]))
        for r in rows(path/"agreement_cs.csv"):
            g,t=key(r)
            if g not in oriented and g!="NMRK1":
                continue
            model="additive" if r["model"]=="additive" else m
            if m=="unimodal" and model=="additive":
                continue
            group=set(r["members"].split(";"))
            assert len(group)==int(r["n_snps"]) and r["lead_snp"] in group
            retained=float(r["purity"])>.5
            if model=="additive" and retained:
                for snp in group:
                    leads[g,snp].append((t,len(group)==1))
            if (g,t) not in targets:
                continue
            k=(g,t,model,r["cs"])
            z={f:r[f] for f in "gene tissue cs component n_snps purity lead_snp lead_pip".split()}
            z.update(model=model,retained=str(retained),members=group)
            if k in masks:
                mask=masks[k]
                assert mask["lead"]==z["lead_snp"]
                z.update(n_dup=mask["n_dup"],lead_tied=mask["lead_tied"])
            if k in native:
                v=native[k]
                assert all(v[f]==z[f] for f in ("lead_snp","component","n_snps")) and abs(float(v["lead_pip"])-float(z["lead_pip"]))<1e-7
                z.update(component_lbf=v["component_lbf"],lead_lbf=v["lead_lbf"])
            elif k in recon:
                lb,comp,n,snp=recon[k]
                assert comp==z["component"] and n==z["n_snps"] and (z["lead_snp"]==snp or z["lead_snp"].startswith(snp+"_"))
                # component_bfs returns log SUM of eQTL BFs. Average over the
                # full tested SNP universe, including SNPs outside the CS.
                z["component_logbf_uniform"]=lb-math.log(int(scores[(g,t),m]["n_common_snps"]))
            if model!="additive":
                s=meta.get((g,t,z["cs"]))
                if s:
                    assert s["lead_snp"]==z["lead_snp"]
                    for f in "lead_n0 lead_n1 lead_n2 lead_delta_mean lead_delta_forced lead_lfsr cs_delta_mean cs_lfsr cs_forced_mass".split():
                        z[f]=s[f]
                if k in metadata:
                    d=metadata[k]
                    for f in "tss matched add_cs gap_bp slider_tss_bp".split():
                        z[f]=d[f]
            records[g,t,model].append(z)
    annotate(z for group in records.values() for z in group)
    inputs.update(SOURCES)
    mix={(*key(r),r["snp"]):r for r in rows(MIX) if key(r) in targets}
    counts={key(r):r for r in rows(MIX.parent/"regions.csv") if key(r) in targets}
    table=[]
    for pair in sorted(targets):
        g,t=pair
        add=records[g,t,"additive"]
        for model in ("additive",*P):
            rr=records[g,t,model]
            score=scores[pair,"npmle" if model=="additive" else model]
            assert sum(z["retained"]=="True" for z in rr)==int(score["n_cs_"+("additive" if model=="additive" else "slider")])
            for z in rr:
                for keep,suffix in [("True","hp"),("False","low")]:
                    z["overlap_"+suffix]=",".join(a["cs"] for a in add if a["retained"]==keep and z["members"] & a["members"])
                z["in_any_additive"]=len(z["members"] & set().union(*(a["members"] for a in add)))
                lead=z["lead_snp"]
                for single,label in [(False,"other_additive_tissues"),(True,"other_additive_singletons")]:
                    z[label]="|".join(sorted({u for u,b in leads[g,lead] if t!=u and (not single or b)}))
                z["mix_sets"]=counts[pair]["n_mix"]
                for f in ("pip","n_cs","additive_pip"):
                    z["mix_"+f]=mix.get((g,t,lead),{}).get(f,"")
                for m in P:
                    z[m+"_D"]=scores[pair,m]["likelihood_difference"]
                    z[m+"_member_pip"]=members.get((g,t,m,lead),{}).get("pip","")
                    z[m+"_member_lfsr"]=members.get((g,t,m,lead),{}).get("lfsr","")
                z["sample_check"]=score["sample_check"]
                table.append(z)
    for z in table:
        z["members"]=";".join(sorted(z["members"]))
    original={(*key(r),r["model"],r["cs"]):r for r in rows(BASE/"gtex_case_extensions_65958480_02/components.csv") if key(r) in targets}
    for z in table:
        old=original.get((*key(z),z["model"],z["cs"]),{})
        if "component_logbf_uniform" in z and old:
            assert abs(z["component_logbf_uniform"]-float(old["component_logbf_uniform"]))<1e-7
    save(out/"models.csv", table)
    save(out/"profiles.csv",sorted(profiles,key=lambda r:(r["gene"],r["tissue"],r["method"])))
    selected=[]
    for i,(g,t,c) in enumerate(FOCUS,1):
        r=bycs[g,t,c]
        z,=[a for a in records[g,t,"npmle"] if a["cs"]==c]
        v,=[a for a in records[g,t,"unimodal"] if a["lead_snp"]==r["lead_snp"] and a["retained"]=="True"]
        assert z["lead_snp"]==r["lead_snp"] and abs(float(z["npmle_D"])-float(r["D"]))<1e-6
        assert r["display_drop_one_agrees"]==r["display_median_agrees"]=="True"
        assert float(r["lead_lfsr"])<.05 and float(v["lead_lfsr"])<.05
        main={f:r[f] for f in ("gene tissue cs lead_snp donors prior_pct additive slider lead_n0 lead_n1 lead_n2 lead_pip n_snps "
              "lead_delta_mean cs_delta_mean lead_lfsr cs_lfsr u_lead_pip u_n_snps u_lead_delta_mean u_lead_lfsr u_cs_delta_mean u_cs_lfsr "
              "zero_fraction strict display_pass stack min_markers max_gap_fraction display_mean_gap display_median_gap display_min_oriented_gap").split()}
        selected.append(dict(rank=i,**main,**{f:z.get(f,"") for f in
            "component_lbf lead_lbf component_logbf_uniform npmle_D unimodal_D mix_sets mix_pip mix_additive_pip lead_dnase other_additive_tissues".split()},
            u_component_lbf=v.get("component_lbf",""), u_lead_lbf=v.get("lead_lbf",""),
            same_members=z["members"]==v["members"]))
    save(out/"selection.csv",selected)
    coloc=[r for r in rows(CO/"all_reported/coloc_pairs.csv") if key(r) in targets]
    save(out/"coloc.csv",coloc)
    itgad(out)
    save(out/"inputs.csv",manifest(inputs))


if __name__=="__main__":
    src,tag=sys.argv[1:]
    assert all(re.fullmatch("[a-z0-9_]+", s) for s in (src,tag))
    if (BASE/tag).exists():
        raise FileExistsError(tag)
    with TemporaryDirectory(dir=BASE) as tmp:
        stage=Path(tmp)/tag
        stage.mkdir()
        build(BASE/src,stage)
        stage.rename(BASE/tag)
