
"""Publish the illustrated GTEx review from archived numerical tables and R plots.

python -B script/plot/analysis/gtex_visual_cases.py gtex_cases_65958480_01 \
    gtex_leads_65958480_01 gtex_cases_visual_66127123_02
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from pypdf import PdfReader
from reportlab.pdfgen import canvas
from gtex_case_pdfs import read_csv, check_page, key
from gtex_case_inputs import fit_scores, AUDITS, SAVED, EVIDENCE, N_COMPONENTS
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'functions'))
from gtex_case_graphics import (W,H,INK,SUB,TEAL,BLUE,PALE,PLUM,WARM,GRID,fonts,
    text,line,rect,circle,parse_page,plot_pip,genotype,pos,pval,sign,guide,
    tissue_profile,tsks_locus,case_colours,pip_key,snp_colour,target_mark)
from gtex_lbf_graphics import BAND, evidence_band
from gtex_model_table import annotate, model_table, score_label, SOURCES as TABLE_INPUTS

# Each gap in component order is checked against the numerical comparison.
# Keep contrasts with ambiguous ranking alongside changes in follow-up targets.
PANELS = [
 ("TSKS","Skin",(0,319),"Two singleton sets, 319 bp apart",
  "A large departure at L1 and an additional signal at L2",
  "Both priors select the same SNPs. The unimodal estimates are +0.457 at L1 and +0.008 at L2.",
  "In seven other tissues both methods select the L2 SNP as a lead. The two SNPs both lead sets in blood.",
  "Only L1 shows clear non-additivity in skin. Nearby variants can be linked and tissues can share donors."),
 ("ZNF205","Blood",(42327,), "A different SNP for follow-up",
  "Two nearly tied candidates separate",
  "SuSiE assigned PIPs of 0.203 and 0.201 to the two leads. Slider gives the second SNP a PIP of 0.720.",
  "The Slider lead overlaps a pooled DNase peak. Posterior mass in these peaks rises from 42.0% to 79.6%.",
  "Both leads remain in the seven-SNP Slider set. The unimodal fit selects the same new lead with CS lfsr 0.055."),
 ("C2orf74","Muscle",(10039,), "From 10 kb to 95 bp from the TSS",
  "A candidate close to the transcription start site",
  "The lead moves from 10,134 bp to 95 bp downstream of the TSS and now overlaps a pooled DNase peak.",
  "The original lead falls from PIP 0.214 to 0.041. The new lead rises from 0.153 to 0.218.",
  "All 11 original SNPs remain in the 14-SNP set. This changes the ranking, with considerable uncertainty."),
 ("CEP192","Colon",(107204,), "A lead far from the TSS",
  "A large shift within two overlapping sets",
  "The lead was 32 bp downstream of the TSS. Slider prioritizes a SNP 107,236 bp downstream.",
  "Both lead SNPs occur in both sets. The original lead falls from PIP 0.089 to 0.025 under Slider.",
  "The new lead has PIP 0.092. The overlap gives little support for a distinct signal."),
 ("TRIM37","Blood",(168948,), "Long distance, little resolution",
  "A large shift with little change in annotation support",
  "The lead moves 168,948 bp and no longer overlaps a pooled DNase peak. Both lead PIPs are below 0.04.",
  "The sets share 128 SNPs. Posterior mass in DNase peaks changes very little, from 16.5% to 16.2%.",
  "A single lead would suggest a different region. The two models still support many of the same candidates."),
 ("APIP","Testis",(43968,85697), "The original lead drops out",
  "One candidate region becomes two",
  "Slider L1 retains 23 of 26 SNPs. Its lead moves across the TSS. Neither Slider set contains the SuSiE lead.",
  "L2 shares no SNPs with the original set. It lies 41,729 bp from L1 and its lead overlaps a pooled DNase peak.",
  "Only L1 meets the CS lfsr threshold. Both Slider lead PIPs are below 0.05 and L2 has seven two-copy donors."),
 ("YBEY","Skin",(0,20659), "A second set close to the TSS",
  "The primary lead stays fixed and a second set passes the purity filter",
  "L2 lies 583 bp upstream of the TSS and overlaps a pooled DNase peak. L1 lies 20,076 bp downstream.",
  "The same L2 lead was already in a 59-SNP SuSiE set. Its purity rises from 0.267 to 0.944 with 44 SNPs.",
  "The non-additivity call is at L1. The second set has a small estimated departure and CS lfsr 0.528."),
 ("MYLK4","Lung",(0,112591), "A change in purity",
  "Two stable leads, a different number of retained sets",
  "The second lead is 112,591 bp from the high-purity SuSiE lead and 0 bp from the low-purity SuSiE lead.",
  "The second set shrinks from three SNPs to two. Its purity rises from 0.350 to 0.863.",
  "Only L1 meets the CS lfsr threshold. This comparison alone cannot identify why the second set changed."),
 ("SLC37A3","Colon",(None,), "A new set",
  "No SuSiE credible set at any purity",
  "Slider retains a 14-SNP set. Expression falls mainly among the six donors who carry two copies.",
  "Neither SuSiE 1.0 nor Slider with the unimodal prior reports a credible set at any purity.",
  "The NPMLE set just clears the purity cutoff (0.519). The small two-copy group and prior sensitivity warrant caution."),
 ("STAP2","Nerve",(0,), "Same lead, different genetic model",
  "The first allele copy accounts for most of the expression increase",
  "Both models prioritize the same SNP. Slider estimates a departure close to complete dominance.",
  "All three genotype classes contain at least 43 donors. The unimodal lead estimate is also large at +0.893.",
  "Three SNPs remain plausible. The shape of the genotype response is clearer than the causal SNP identity."),
 ("MDGA1","Esophagus",(0,0), "Two non-additive signals",
  "Opposite signs of δ, the same direction relative to the midpoint",
  "Both signals retain their lead SNPs. Each heterozygote mean lies above the corresponding midpoint.",
  "The slope changes direction between the two SNPs, as does δ. The heterozygote deviation depends on βδ.",
  "Both sets have CS lfsr below 0.05 under both priors. Each genotype class contains at least 86 donors.")
]
SHARED = [
 ("ERAP2","chr5_96916728_G_A_b38_G",["Lung","Colon","Esophagus","Heart"],25,16,14,
  "All 16 calls have positive δ",
  "Colon and esophagus show the same direction even with less than 4% prior mass at |δ| > 0.3."),
 ("RGS11","chr16_276040_A_T_b38_A",["Blood Vessel","Muscle"],4,2,2,
  "A negative departure in blood vessel and muscle",
  "Both tissues have 87 two-copy donors. The second copy shows the larger drop in mean expression."),
 ("SPTBN5","chr15_41899321_G_A_b38_G",["Colon","Lung","Pancreas"],17,3,3,
  "Three nearly identical estimates",
  "Each highlighted tissue has a one-SNP set with PIP above 0.98. The three estimates of δ range from −0.221 to −0.204."),
 ("MIF","chr22_23924767_A_C_b38_A",["Colon","Pancreas","Heart","Blood Vessel"],18,7,7,
  "Seven negative calls at one lead SNP",
  "The SNP leads all seven called sets. Its PIP varies from 0.378 in heart to 0.972 in colon."),
 ("NPIPB2","chr16_11976565_T_C_b38_T",["Spleen","Breast","Pituitary","Thyroid"],27,21,21,
  "The same lead has positive δ in 21 tissues",
  "The four highlighted sets are singletons outside the duplication mask. Some nearby sets overlap duplications."),
 ("MDGA1","chr6_37695848_T_C_b38_T",["Thyroid","Esophagus","Adrenal Gland","Small Intestine"],18,5,5,
  "One of two esophageal signals recurs",
  "This is the positive lead in esophagus. The esophageal panel adjusts for the second lead 56,819 bp away."),
 ("CLHC1","chr2_55232237_T_G_b38_T",["Nerve","Adipose Tissue","Blood Vessel"],15,3,3,
  "Three well-localized positive calls",
  "The lead has PIP above 0.99 in all three tissues. Only 12–15 donors carry two copies in each tissue.")
]
SHORTLIST=["SLC37A3","ZNF205","TSKS","ERAP2","RGS11"]
ORDER=[*SHORTLIST,"SPTBN5","MIF","NPIPB2","MDGA1 shared","CLHC1","MDGA1","MYLK4","YBEY",
       "APIP","CEP192","TRIM37","C2orf74","STAP2"]
cases={case[0]:case for case in PANELS}
cases.update({case[0]+(" shared" if case[0] in cases else ""):case for case in SHARED})
assert set(ORDER)==set(cases) and len(ORDER)==len(PANELS)+len(SHARED)
BOOK=[cases[g] for g in ORDER]
N=len(BOOK)+1
RUN_KEY="e1997c7d83caa2c6e82a0fcef191cbf6"
HP=Path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/plot/multi_tissue_slider/high_purity_members.csv")
DNASE=Path("enrichment/comparison/mix18_segdup")/RUN_KEY/"tables/all/cs_scores.csv"
SNPS=Path("summary/susie_mix/iteration_018_snp")/RUN_KEY/"tables/snps.csv"
OUT=Path("html_reports/cases")


def screen(r):
    return r["n_dup"]=="0" and r["lead_tied"]=="FALSE" and float(r["zero_fraction"])==0


def read_data(run,gaps):
    source=Path("summary/analysis")/run
    sets=read_csv(source/"sets.csv")
    data=defaultdict(list)
    distances=Path("summary/analysis")/gaps/"lead_distances.csv"
    gap={(r["method"],r["case_id"],r["cs"]):r for r in read_csv(distances)}
    assert len(gap)==len(sets)==4245
    for r in sets:
        d=gap[r['method'],r['case_id'],r['cs']]
        assert d['lead_snp']==r['lead_snp'] and d['gene']==r['gene'] and d['tissue']==r['tissue']
        if r['gap_bp']:
            assert r['gap_bp']==d['gap_bp']
        data[key(r)].append({**r,**d})
    wanted={(g,t) for g,t,*_ in PANELS}|{(g,t) for g,s,tt,*_ in SHARED for t in tt}
    cs={(g,t):data["npmle",g,t] for g,t in wanted}
    assert all(all(map(screen,rs)) and any(float(r['cs_lfsr'])<.05 for r in rs)
               and all(r['add_tied']!='TRUE' for r in rs) for rs in cs.values())
    for g,t,dist,*_ in PANELS:
        assert tuple(int(d['gap_bp']) if d['gap_bp'] else None for d in cs[g,t])==dist
    # DNase annotations are pooled across samples. Only reported HP sets get labels.
    dn={}
    with DNASE.open() as f:
        for r in csv.DictReader(f):
            if ((r["gene"],r["tissue"]) in wanted and r["model"] in ("npmle","additive")
                and r["annotation"]=="dnase_cluster_pooled"):
                dn[r["gene"],r["tissue"],r["model"],r["cs"]]=(r["lead_A"]=="1",float(r["full_A"]))
    # Cross-method PIPs at the very same SNP are available for a subset.
    # A missing SNP in the archived subset provides no estimate of its PIP.
    shared=defaultdict(list)
    tsks=[]
    slider_pip={}
    with HP.open() as f:
        for r in csv.DictReader(f):
            if r["gene"]=="TSKS" and r["lead"]=="TRUE":
                tsks.append(r)
            if (r['gene'],r['snp']) in selected_shared and r['status']=='ok':
                shared[r["gene"]].append(r)
            if (r['gene'],r['tissue']) in wanted|{('CBS','Lung'),('FBLL1','Lung')}:
                slider_pip[r['gene'],r['tissue'],r['snp']]=float(r['pip'])
    additive_pip={}
    with SNPS.open() as f:
        for r in csv.DictReader(f):
            if (r['gene'],r['tissue']) in wanted|{('CBS','Lung'),('FBLL1','Lung')} and r['additive_pip'] not in ('','NA'):
                additive_pip[r['gene'],r['tissue'],r['snp']]=float(r['additive_pip'])
    for g,t,old,new in [('ZNF205','Blood',None,.201),('CEP192','Colon',.025,.066),('C2orf74','Muscle',.041,.153)]:
        d=cs[g,t][0]
        assert round(additive_pip[g,t,d["lead_snp"]],3)==new
        if old is not None:
            assert round(slider_pip[g,t,d["add_snp"]],3)==old
    for g,t,a,b in [('ZNF205','Blood',42.0,79.6),('TRIM37','Blood',16.5,16.2)]:
        assert [round(100*dn[g,t,model,'L1'][1],1) for model in ('additive','npmle')]==[a,b]
    assert all(r["additive_lead_in_slider"]=="FALSE" for r in cs['APIP','Testis'])
    assert all(d['low_gap_bp']=='0' for g,t in [('YBEY','Skin'),('MYLK4','Lung')] for d in cs[g,t][1:])
    assert cs['ZNF205','Blood'][0]['additive_lead_in_slider']=='TRUE'
    for g,t in [('ZNF205','Blood'),('C2orf74','Muscle'),('MYLK4','Lung'),('YBEY','Skin'),('TSKS','Skin'),('MDGA1','Esophagus')]:
        assert [r['lead_snp'] for r in data["unimodal",g,t]]==[r['lead_snp'] for r in cs[g,t]]
    assert all(float(r['cs_lfsr'])<.05 for m in ('npmle','unimodal') for r in data[m,'MDGA1','Esophagus'])
    prior=Path('output/figure_manuscript/priors/prior_ranked.csv')
    tissues={r['tissue']:r for r in read_csv(prior)}
    assert len(tissues)==27
    for g,s,tt,nt,nc,nl,*_ in SHARED:
        calls=[d for d in shared[g] if float(d["lfsr"])<.05]
        assert (len(shared[g]),len(calls),sum(r['lead']=='TRUE' for r in calls))==(nt,nc,nl)
        assert len({r['tissue'] for r in shared[g]})==nt
        assert len({r['direction'] for r in calls})==1
        for t in tt:
            d,=[d for d in cs[g,t] if d['lead_snp']==s]
            member,=[r for r in calls if r['tissue']==t]
            assert d['gap_bp']=='0' and d['matched']=='TRUE' and member['lead']=='TRUE'
            for name in ('pip','delta_mean','lfsr'):
                assert abs(float(d['lead_'+name])-float(member[name]))<1e-9
        # Keep all estimable tissues, including non-leads. Use unrounded NPMLE
        # magnitudes so negative departures and near ties are ordered correctly.
        shared[g].sort(key=lambda r:(-abs(float(r["delta_mean"])),r["tissue"]))
    alt=HP.parents[4]/'unimodal'/'vs_susie1.0'
    counts=alt/'agreement_counts_by_gene_tissue.csv'
    with counts.open() as f:
        row,=[d for d in csv.DictReader(f) if d['gene']=='SLC37A3' and d['tissue']=='Colon']
        assert row['status']=='comparable' and row['n_cs_additive']==row['n_cs_slider']=='0'
    alt_members=alt/'plot/multi_tissue_slider/high_purity_members.csv'
    compare_priors(shared,alt_members)
    check=[source/'sets.csv',distances,HP,SNPS,DNASE,prior,counts,alt_members]
    verify_tsks(data,cs,tsks,check,dn)
    scores=fit_scores(wanted | {(g,t) for g,t,_ in SWITCHES} |
                      {(g,r['tissue']) for g,records in shared.items() for r in records})
    check.extend([*AUDITS.values(),SAVED/'regions.csv',Path("script/plot/analysis/gtex_case_inputs.py")])
    for g,records in shared.items():
        for r in records:
            r["fit_scores"]=scores[g,r["tissue"]]
    for (g,t),rs in sorted(cs.items()):
        r=rs[0]
        pdf=Path(r['pdf'])
        with pdf.open('rb') as f:
            page=PdfReader(f).pages[int(r['page'])-1]
            check_page(page,r,rs)
            tracks,boxes=parse_page(page,rs)
        check.append(pdf)
        for z in rs:
            z['fit_scores']=scores[g,t]
            z['boxes']=boxes[z['cs']]
            z['tracks']=tracks
            z['dnase']=dn[g,t,'npmle',z['cs']]
            if z['add_cs']:
                z['dnase_add']=dn[g,t,'additive',z["add_cs"]]
    comparisons=[]
    for g,t,_ in SWITCHES:
        d,=[r for r in data["npmle",g,t] if r['matched']=='TRUE']
        assert float(d['cs_lfsr'])<.05 and d["add_tied"]==d["lead_tied"]=="FALSE"
        a,b=d['add_snp'],d['lead_snp']
        z={k:d[k] for k in "gene tissue add_snp lead_snp n_intersection add_size n_snps cs_lfsr".split()}
        z.update(gap_bp=int(d["gap_bp"]),aa=additive_pip[g,t,a],ab=additive_pip[g,t,b],
                 sa=slider_pip[g,t,a],sb=slider_pip[g,t,b])
        assert abs(float(d['add_pip'])-z['aa'])<1e-9 and abs(float(d['lead_pip'])-z['sb'])<1e-9
        assert z['aa']>z['ab'] and z['sb']>z['sa']
        z.update({k:d[k] for k in ("cs","matched","add_cs","lead_pip")})
        z.update({m+"_D":v for m,v in scores[g,t].items()})
        comparisons.append(z)
    return cs,shared,tissues,check,comparisons


def compare_priors(shared,alt_members):
    """Pair the same oriented marker in the same gene and tissue, including noncalls."""
    lookup={(g,d["snp"],d["tissue"]):d for g,rows in shared.items() for d in rows}
    assert len(lookup)==sum(case[3] for case in SHARED)
    seen=set()
    with alt_members.open() as f:
        for r in csv.DictReader(f):
            if (r["gene"],r["snp"]) not in selected_shared or r['status']!='ok':
                continue
            k=(r["gene"],r["snp"],r["tissue"])
            assert k not in seen and k in lookup
            seen.add(k)
            d=lookup[k]
            assert all(r[col]==d[col] for col in ('n0','n1','n2'))
            for col in ('pip','delta_mean','lfsr','lead'):
                d['unimodal_'+col]=r[col]
            if max(float(d['lfsr']),float(r['lfsr']))<.05:
                assert d['direction']==r['direction']
    assert seen==lookup.keys()


def verify_tsks(data,cs,tsks,check,dn):
    first,second=cs['TSKS','Skin']
    assert (first['paper_class'],second['paper_class'])==('shared','additional')
    assert second['n_low_overlaps']=='0'
    assert (pos(first['lead_snp']),pos(second['lead_snp']))==(49762292,49761973)
    assert all(d['n_snps']=='1' and float(d['lead_pip'])>.9997 for d in (first,second))
    assert [round(float(d['cs_delta_mean']),3) for d in data['unimodal','TSKS','Skin']]==[.457,.008]
    assert dn['TSKS','Skin','npmle','L2'][0] and not dn['TSKS','Skin','npmle','L1'][0]
    for z in (first,second):
        m,=[r for r in tsks if r['snp']==z['lead_snp'] and r['tissue']=='Skin']
        z['interval']=(float(m['delta_lo']),float(m['delta_hi']))
    for pr in ('npmle','unimodal'):
        p=HP.parents[4]/pr/'vs_susie1.0/agreement_all_cs_tss_leads.csv'
        check.append(p)
        gene_rows=[r for r in read_csv(p) if r['gene']=='TSKS']
        assert sum(r['model']=='additive' and r['tissue']=='Skin' for r in gene_rows)==1
        hits=[r for r in gene_rows if r['purity_pass']=='TRUE']
        def support(snp):
            return {t for t in {r['tissue'] for r in hits} if
                    {r['model'] for r in hits if r['tissue']==t and r['lead_snp']==snp}=={'additive','slider'}}
        assert support(second['lead_snp'])=={'Adipose Tissue','Blood','Breast','Lung','Nerve','Small Intestine','Spleen'}
        assert 'Blood' in support(first['lead_snp'])
    # Select on the CS posterior mean, including a call on either signal.
    two=[rs for (pr,g,t),rs in data.items() if pr=='npmle' and rs[0]['additive']=='1'
         and rs[0]['slider']=='2' and int(rs[0]['cs_calls'])>0]
    eligible=[r for rs in two if all(screen(z) and z['add_tied']=='FALSE' and
              min(int(z[f'lead_n{k}']) for k in range(3))>=5 for z in rs)
              for r in rs if float(r['cs_lfsr'])<.05]
    assert len(two)==67 and max(eligible,key=lambda z:abs(float(z['cs_delta_mean']))) is first
    large=[rs for rs in two if any(abs(float(z['cs_delta_mean']))>.5 and float(z['cs_lfsr'])<.05 for z in rs)]
    assert len(large)==5 and all(any(z['lead_n2']=='0' for z in rs) for rs in large)

selected_shared={(g,s) for g,s,*_ in SHARED}


def header(cv,i,title,tagline,detail):
    cv.bookmarkPage(str(i))
    cv.addOutlineEntry(title,str(i))
    text(cv,30,987,"GTEx v8     /     SLIDER NPMLE     /     CASE STUDIES",10,TEAL,True)
    text(cv,W-30,987,f"{i:02d}   /   {cv.page_total:02d}",11,SUB,True,"right")
    text(cv,30,950,title,26,INK,True,limit=395)
    text(cv,W-30,952,tagline,15,TEAL,True,"right",limit=421)
    text(cv,30,923,detail,12,SUB,limit=W-60)
    line(cv,30,907,W-30,907)


def format_bp(v):
    return f"{int(v):,}" if v!='' else "—"


def table_rows(cs,saved):
    """Include reported low-purity additive sets as context for changes in purity."""
    by_region=defaultdict(list)
    for z in saved.values():
        if z['model']=='additive':
            by_region[z['gene'],z['tissue']].append(dict(z,retained=str(float(z['purity'])>.5)))
    result={}
    for g,t,*_ in PANELS:
        a=sorted(by_region[g,t],key=lambda z:int(z['component']))
        b=[]
        assert sum(z['retained']=='True' for z in a)==int(cs[g,t][0]['additive'])
        for z in cs[g,t]:
            native=saved[g,t,'npmle',z['cs']]
            assert native['lead_snp']==z['lead_snp'] and native['n_snps']==z['n_snps']
            assert abs(float(native['lead_pip'])-float(z['lead_pip']))<1e-7
            assert abs(float(native['purity'])-float(z['purity']))<1e-7
            b.append(dict(z,model="npmle",retained="True",component_lbf=native['component_lbf'],
                          lead_lbf=native['lead_lbf'],overlap_hp=z['add_cs'] if z['overlap']=='TRUE' else '',
                          overlap_low=z['low_cs'] if z['low_n_intersection'] and int(z['low_n_intersection']) else ''))
        result[g,t]=a,b
    annotate(z for pair in result.values() for group in pair for z in group)
    return result


def locus(cv,i,case,rows,table):
    g,t,dist,title,takeaway,*notes=case
    r=rows[0]
    chrom=r['lead_snp'].split('_')[0][3:]
    header(cv,i,f"{g}   /   {t}",title,
        f"{r['donors']} donors   |   Prior mass at |δ| > 0.3   {float(r['prior_pct']):.2f}%   |   "
        f"High-purity sets   {r['additive']} → {r['slider']}   |   "+score_label(r['fit_scores']))
    text(cv,30,883,'A    Regional posterior inclusion probabilities',14,INK,True)
    pip_key(cv,883)
    additive={z['add_cs']:z for z in rows if z['add_cs']}
    leads=([(cs,z['add_snp'],float(z['add_pip'])) for cs,z in additive.items()],
           [(z['cs'],z['lead_snp'],float(z['lead_pip'])) for z in rows])
    colours=case_colours(rows)
    plot_pip(cv,r['tracks'],leads,r['tss'],chrom,colours,rows,base=652,height=166)
    bottom=model_table(cv,*table,colours,top=600)
    if g=='TSKS':
        cv.saveState()
        cv.translate(0,-187)
        tsks_locus(cv,rows)
        cv.restoreState()
    else:
        if len(rows)==2 and len(additive)==1:
            info=f"The two Slider leads are {abs(pos(rows[0]['lead_snp'])-pos(rows[1]['lead_snp'])):,} bp apart."
        elif additive:
            info='    /    '.join(f"{z['cs']} shares {z['n_intersection']} SNPs with SuSiE {z['add_cs']}  (Jaccard {float(z['jaccard']):.2f})" for z in rows)
        else:
            info="Slider reports the only credible set. A lead-to-lead gap is undefined."
        text(cv,30,bottom-24,info,11,SUB,True)
        tss=f"TSS   chr{chrom}:{int(r['tss']):,}  ({r['strand']} strand)"
        gaps="     /     ".join(f"{z['cs']}   {format_bp(z['slider_tss_bp'])} bp" for z in rows)
        orig="     /     ".join(f"{k}   {format_bp(z['add_tss_bp'])} bp" for k,z in additive.items())
        text(cv,30,bottom-43,tss+"     |     Slider to TSS    "+gaps+("     |     SuSiE to TSS    "+orig if orig else ""),10.4,SUB,limit=804)
    # Single-locus pages place the evidence in the main table. Reuse the
    # remaining height for the genotype plots and retain HTML guide coordinates.
    cv.saveState()
    cv.translate(0,-BAND)
    extra=-36 if g=='TSKS' else min(78,bottom-76+BAND-478)
    cv.saveState()
    cv.translate(0,extra)
    text(cv,30,478,'B    '+('Conditional normalized expression' if len(rows)>1 else 'Normalized expression')+' by Slider lead genotype',14,INK,True)
    text(cv,834,478,'Copies of the globally minor allele',10,SUB,align="right")
    cv.restoreState()
    guides=[]
    for k,z in enumerate(rows):
        cv.saveState()
        cv.translate(0,extra)
        x,w=(30+414*k,390) if len(rows)>1 else (171,522)
        col=colours[1][z['cs']]
        target_mark(cv,x+6,456,col,snp_colour(z),5)
        text(cv,x+19,452,z['cs']+'    '+z['lead_snp'],12,col,True)
        if g=='TSKS':
            lo,hi=z['interval']
            text(cv,x,434,f"δ  {sign(z['lead_delta_mean'])}      95% CrI  [{lo:g}, {hi:g}]      CS lfsr  {float(z['cs_lfsr']):.3g}",11,SUB,limit=w)
        else:
            text(cv,x,434,f"Lead δ   {sign(z['lead_delta_mean'])}    lfsr   {pval(z['lead_lfsr'])}       |       CS δ   {sign(z['cs_delta_mean'])}    lfsr   {pval(z['cs_lfsr'])}",10.5,SUB,limit=w)
        cv.restoreState()
        a,b,u,v=genotype(cv,z['boxes'],x,173,w,250+extra,col=col)
        guides.append((a,b-BAND,u,v-BAND))
    text(cv,432,129,'Orange diamonds mark group means. The open circle is the midpoint between homozygote means.',10,WARM,align='center')
    rect(cv,30,32,804,84,PALE)
    text(cv,41,98,takeaway,13,TEAL,True)
    for j,note in enumerate(notes):
        text(cv,41,80-17*j,note,11,limit=780)
    text(cv,30,15,"GRCh38    /    High purity requires min |r| > 0.50.    /    2ΔELL = twice the change in expected log likelihood versus SuSiE 1.0.    /    Natural log BFs.",9,SUB)
    cv.restoreState()
    return guides

# Numerical contrasts also allow selected diagnostics for two regions whose
# original genotype/PIP displays fail the stricter visual shortlist rules.
SWITCHES=[
    ("C2orf74","Muscle","A lead 95 bp from the TSS replaces a more distant lead. Both candidates remain in both sets."),
    ("CEP192","Colon","The rank switches, although neither model puts even 10% probability on either SNP."),
    ("TRIM37","Blood","A move of nearly 169 kb leaves the two candidates separated by only 0.002 in Slider PIP."),
    ("CBS","Lung","All three candidate SNPs are unchanged. The SNP favoured for follow-up switches within that set."),
    ("FBLL1","Lung","Within the same two-SNP set, the new lead overlaps a pooled DNase peak. The old lead does not.")
]


def switches(cv,comparisons):
    header(cv,N,"Which SNP comes first?","Ranking within overlapping sets",
           "Each row follows one SNP across models. Position refers to GRCh38. The lead gap is the absolute distance between rows.")
    text(cv,30,880,"SuSiE 1.0",12,BLUE,True)
    text(cv,119,880,"Slider NPMLE",12,TEAL,True)
    text(cv,834,880,"Each pair has a matched CS with Slider δ lfsr < 0.05.",11,SUB,align="right")
    for j,z in enumerate(comparisons):
        g,t,detail=SWITCHES[j]
        y=836-140*j-(38 if j>=3 else 0)
        if j==3:
            text(cv,30,y+33,"Two informative changes outside the visual shortlist",14,WARM,True)
        rect(cv,30,y-6,804,26,PALE if j<3 else "#faf1ed")
        text(cv,40,y+2,f"{g}  /  {t}",13,INK,True)
        text(cv,204,y+2,f"{z['gap_bp']:,} bp between leads",10.5,INK,True)
        text(cv,379,y+2,f"2ΔELL  {z['npmle_D']:+.2f}",10.5,INK,True)
        text(cv,824,y+2,f"{z['n_intersection']} SNPs in common    /    {z['add_size']} SuSiE    /    {z['n_snps']} Slider",11,SUB,align="right")
        for k,(name,x,align) in enumerate([("Lead under",38,"left"),("Position",272,"right"),("SuSiE PIP",710,"right"),("Slider PIP",815,"right")]):
            text(cv,x,y-22,name,10,SUB,True,align)
        for tick in [0,.25,.5,.75,1]:
            x=318+295*tick
            text(cv,x,y-22,f"{tick:g}",9,SUB,False,"center")
            line(cv,x,y-81,x,y-27)
        for k,(nm,snp,p,q) in enumerate([("SuSiE 1.0",z["add_snp"],z["aa"],z["sa"]),("Slider",z["lead_snp"],z["ab"],z["sb"])]):
            yy=y-45-30*k
            text(cv,38,yy,nm,11,[BLUE,TEAL][k],True)
            text(cv,272,yy,f"{snp.split('_')[0]}:{pos(snp):,}",11,INK,False,"right")
            for model,value in enumerate((p,q)):
                rect(cv,318,yy+4-7*model,295*value,5.6,[BLUE,TEAL][model])
                text(cv,[710,815][model],yy,f"{value:.3f}",11.5,[BLUE,TEAL][model],k==model,"right")
        text(cv,38,y-101,detail,11,INK,limit=790)
    text(cv,30,96,"Why the last two examples are shown separately",12,WARM,True)
    text(cv,30,76,"CBS has a gap in regional SNP coverage. FBLL1 shows rows of tied expression values and 10.8% zero counts.",11)
    text(cv,30,58,"The extra FBLL1 set has a tied lead and overlaps a segmental duplication. Only its matched primary set is shown here.",11)
    text(cv,30,25,"2ΔELL is twice the change in expected log likelihood for Slider NPMLE versus SuSiE 1.0.",10,SUB)
    return []


def profile_panels(case,cs,shared):
    """The plots, BF rows and source table all follow the selected tissues in B."""
    gene,snp,selected=case[:3]
    entries=[]
    for member in shared[gene]:
        t=member["tissue"]
        if t in selected:
            lead,=[r for r in cs[gene,t] if r["lead_snp"]==snp]
            assert lead["fit_scores"]==member["fit_scores"]
            entries.append(lead)
    assert len(entries)==len(selected)
    assert {r["tissue"] for r in entries}==set(selected)
    magnitudes=[abs(float(r['lead_delta_mean'])) for r in entries]
    assert magnitudes==sorted(magnitudes,reverse=True)
    return entries


def recurrent(cv,i,case,entries,shared,prior):
    g,s,tt,nt,nc,nl,title,remark=case
    header(cv,i,f"{g}   /   Across tissues",title,
           f"{s}     |     SNP lfsr < 0.05 in {nc}/{nt} tissues     |     Lead in {nl}/{nc} calls     |     Tissues ordered by decreasing |δ|")
    return tissue_profile(cv,case,entries,shared[g],prior)


def fingerprint(path):
    with open(path,"rb") as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def build(run,gaps,visual):
    if not __debug__ or not all(re.fullmatch("[a-z0-9_]+",v) for v in (run,gaps,visual)):
        raise ValueError('Use fresh review names and enable assertions')
    fonts()
    dest=Path('plot/analysis')/visual
    if dest.exists():
        raise FileExistsError('Choose a fresh visual review identifier')
    cs,shared,tissues,inputs,comparisons=read_data(run,gaps)
    source=EVIDENCE
    inputs += [Path('script/plot/functions/gtex_lbf_graphics.py'),source]
    saved={(r["gene"],r["tissue"],r["model"],r["cs"]):r for r in read_csv(source)}
    assert len(saved)==N_COMPONENTS
    tables=table_rows(cs,saved)
    inputs.extend(TABLE_INPUTS)
    inputs += [Path(__file__).resolve().relative_to(Path.cwd()),Path('script/plot/functions/gtex_case_graphics.py'),
               Path('script/plot/analysis/gtex_case_pdfs.py'),Path('script/analysis_slider_npmle_unimod/case_panels.R')]
    OUT.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as temp:
        stage=Path(temp)/visual
        stage.mkdir()
        previews=[]
        for show,short in ((True,True),(True,False),(False,False)):
            target=stage/('selected_cases.pdf' if short else 'visual_cases.pdf') if show else Path(temp)/'preview.pdf'
            cv=canvas.Canvas(str(target),pagesize=(W,H+BAND),invariant=True,pageCompression=1)
            cv.page_total=len(SHORTLIST) if short else N
            cv.setTitle('GTEx | Lead changes and cross-tissue expression')
            cv.setSubject(' / '.join([run,gaps,visual]))
            for i,case in enumerate(BOOK+[('Rank changes','')],1):
                if i>cv.page_total:
                    break
                g,t=case[:2]
                cv.saveState()
                cv.translate(0,BAND)
                if i==N:
                    entries=comparisons
                    guides=switches(cv,comparisons)
                    heading='Which SNP comes first?'
                    msg='Five SNP pairs compared under both models'
                    category='PIP comparison'
                elif case in PANELS:
                    entries=cs[g,t]
                    guides=locus(cv,i,case,cs[g,t],tables[g,t])
                    heading=f"{g} · {t}"
                    msg=case[3]
                    category=f"{cs[g,t][0]['additive']} → {cs[g,t][0]['slider']}"
                else:
                    entries=profile_panels(case,cs,shared)
                    guides=recurrent(cv,i,case,entries,shared,tissues)
                    heading=g
                    msg=case[-2]
                    category="Across tissues"
                if show:
                    for xy in guides:
                        guide(cv,xy)
                    if not short:
                        previews.append(dict(title=heading,label=msg,kind=category,lines=guides))
                else:
                    assert guides==previews[i-1]['lines']
                cv.restoreState()
                if case not in PANELS:
                    evidence_band(cv,entries,saved,i==N)
                cv.showPage()
            cv.save()
        book=PdfReader(stage/'visual_cases.pdf')
        assert len(book.pages)==len(book.outline)==N
        for n,(page,entry) in enumerate(zip(book.pages,previews),1):
            body=page.extract_text()
            assert entry['title'].split(' · ')[0] in body
            assert book.get_destination_page_number(book.outline[n-1])==n-1
            if n<N and BOOK[n-1] in PANELS:
                g,t=BOOK[n-1][:2]
                assert "Model and CS" in body and "2ΔELL" in body and "DNase" in body
                for r in cs[g,t]:
                    assert r['lead_snp'] in body and format_bp(r['gap_bp']) in body
            elif n<N:
                assert BOOK[n-1][1] in body
        selected=PdfReader(stage/'selected_cases.pdf')
        assert len(selected.pages)==len(selected.outline)==len(SHORTLIST)
        for i,g in enumerate(SHORTLIST):
            assert g in selected.pages[i].extract_text()
        subprocess.run(['pdftoppm','-scale-to','2040','-png',str(target),str(stage/'locus')],check=True)
        assert len(list(stage.glob("locus-*.png")))==N
        for p in previews:
            p['lines']=[[x,y+BAND,u,v+BAND] for x,y,u,v in p['lines']]
        (stage/'pages.json').write_text(json.dumps(dict(run=run,gaps=gaps,visual=visual,
                    width=W,height=H+BAND,pages=previews),ensure_ascii=False,indent=1),encoding='utf-8')
        # Preserve the table-to-plot mapping without exporting any individual data.
        with (stage/'pip_comparisons.csv').open('w',newline='',encoding='utf-8') as f:
            writer=csv.DictWriter(f,fieldnames=list(comparisons[0]))
            writer.writeheader()
            writer.writerows(comparisons)
        with (stage/'panels.csv').open('w',newline='',encoding='utf-8') as f:
            cols='gene tissue case_id cs lead_snp add_snp gap_bp matched low_gap_bp add_tss_bp slider_tss_bp lead_pip lead_delta_mean cs_lfsr pdf page'.split()
            writer=csv.writer(f)
            writer.writerow(['review_page',*cols,'dnase_lead','dnase_mass','dnase_susie_lead','dnase_susie_mass'])
            for i,case in enumerate(BOOK,1):
                g,t=case[:2]
                for tissue in [t] if case in PANELS else [r["tissue"] for r in profile_panels(case,cs,shared)]:
                    for r in cs[g,tissue]:
                        if case in SHARED and r['lead_snp']!=t:
                            continue
                        writer.writerow([i,*[r[c] for c in cols],*r['dnase'],*r.get('dnase_add',('',''))])
        with (stage/'shared_snp_profiles.csv').open('w',newline='',encoding='utf-8') as f:
            cols=('gene snp tissue lead pip delta_mean delta_lo delta_hi lfsr n0 n1 n2 '
                  'unimodal_lead unimodal_pip unimodal_delta_mean unimodal_lfsr').split()
            writer=csv.writer(f)
            writer.writerow(['review_page','in_panel_A',*cols,'npmle_2dell','unimodal_2dell'])
            for i,case in enumerate(BOOK,1):
                if case in SHARED:
                    for r in shared[case[0]]:
                        writer.writerow([i,r['tissue'] in case[2],*[r[c] for c in cols],
                                         r['fit_scores']['npmle'],r['fit_scores']['unimodal']])
        with (stage/'manifest.csv').open('w',newline='') as f:
            writer=csv.writer(f)
            writer.writerow(['source','sha256'])
            for p in sorted(set(inputs)):
                writer.writerow([p.as_posix(),fingerprint(p)])
            for p in sorted(stage.iterdir()):
                if p.name!='manifest.csv':
                    writer.writerow([(dest/p.name).as_posix(),fingerprint(p)])
        stage.rename(dest)
    for name in ('selected_cases.pdf','visual_cases.pdf'):
        shutil.copyfile(dest/name,OUT/name)
    print(f"Verified {N} pages and {len(cs)} archived gene-tissue plots. Published {dest}.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['run','gaps','visual']:
        parser.add_argument(name)
    build(**vars(parser.parse_args()))
