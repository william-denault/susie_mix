"""Eight-page ITGAD and localization review, using only validated aggregate tables."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from pypdf import PdfReader
from reportlab.pdfgen.canvas import Canvas

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"functions"))
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"analysis/case_studies"))
from itg_review import hashes, BASE
from gtex_case_graphics import W,H,INK,SUB,TEAL,PALE,WARM,BLUE,fonts,rect,text,line,sign,pos
from gtex_portfolio_graphics import para
from itg_graphics import title,end,block,table,url,curves,forest


def num(v,k=3):
    if pd.isna(v): return "—"
    if 0<v<10**(-k): return "<"+format(10**(-k),f".{k}f")
    if 1-.5*10**(-k)<v<1: return ">"+format(1-10**(-k),f".{k}f")
    return f"{v:.{k}f}"


def lead(c,d,t):
    title(c,"01    /    Main finding","Slider recovers a known platelet-count signal at ITGAD",
        "rs8050500    /    chr16:31,393,250 T>C    /    85 bp upstream of the ITGAD start site in GENCODE v39")
    para(c,32,858,796,"In the 140-donor scan, Slider isolates a single SNP where SuSiE 1.0 reports no credible set. Larger public GTEx analyses already identify this association. The question for Slider is how expression changes across genotypes.",15,20,INK,True)
    text(c,32,776,"Most of the observed increase in liver expression occurs between TT and TC",16,TEAL,True)
    v8=d[d.release=="gtex_v8"].set_index("tissue")
    tissues=["Liver","Colon_Sigmoid","Adipose_Subcutaneous"]
    curves(c,[v8.loc[s] for s in tissues],509,["Liver","Sigmoid colon","Subcutaneous adipose"],
           [f"Midpoint gap   {sign(v8.loc[s,'gap_mean'])}" for s in tissues],low=-1.05,high=1.05)
    para(c,32,485,798,"Public GTEx v8 normalized expression. Points show genotype means with ±1.96 standard errors. The dashed line connects homozygote means. The open circle marks the heterozygote mean expected under additivity.",11.7,15,SUB)
    text(c,32,426,"What changes across liver analyses?",16,TEAL,True)
    rows=[]
    for rel in ["gtex_v8","gtex_v10","gtex_v11"]:
        r=d[(d.release==rel)&(d.tissue=="Liver")].iloc[0]
        rows.append([rel[5:],int(r.n_site),*[sign(r["mean_"+k]) for k in ("TT","TC","CC")],
                     f"{sign(r.gap_mean)}   [{r.gap_lo:.3f}, {r.gap_hi:.3f}]",num(r.gap_holm,4),f"{r.pValue:.2g}"])
    table(c,392,["Portal","n","TT","TC","CC","Gap and 95% interval","Holm P","Additive P"],
          [88,62,83,83,83,195,93,113],rows,height=25.5,focus=[0])
    para(c,32,280,796,"The v8 mean increases by 0.995 from TT to TC and by 0.111 from TC to CC. The second step is imprecise (95% interval −0.249 to +0.471). A smaller second step is plausible. Complete dominance remains uncertain.",12.9,17.6)
    block(c,205,"What this case can support",
          "Liver has the second-largest midpoint gap among 34 assessable sites in each release. The pattern persists in overlapping samples with different processing. The public tests for the main eQTL, the contrast above and the local Slider sign probabilities address separate questions.")
    rect(c,32,62,800,54,PALE)
    para(c,44,93,773,"Use this example for recovery of a known signal in a smaller analysis. Use TPSD1 and FAM118A for changes in SNP priority. Pages 2–5 cover the evidence at ITGAD. Pages 6–8 compare the other candidates.",12.6,16,TEAL,True)
    end(c,"GTEx Portal dynamic eQTL data    /    See page 3 for the contrast and correction. Releases share donors.")


def literature(c,ot):
    title(c,"02    /    Prior work","The same lead was reported in Kupffer cells and liver",
          "Two kinds of prior evidence connect rs8050500 to platelet count. The paper and database use different criteria.")
    block(c,850,"A direct precedent in the literature",
          "Alkhawaja et al. profiled 39 human livers. In their analysis of six cell types, the ITGAD eQTL was detected in Kupffer cells. Figure 4 links rs8050500 to the bulk GTEx liver eQTL and to platelet and reticulocyte counts. CC samples show greater promoter accessibility in Kupffer cells.")
    table(c,735,["Data S1","Comparison","Finding"],[136,271,393],[
        ["S7, row 49","Kupffer cell eQTL","C allele β +1.059, P = 6.41e−8, q = 0.035"],
        ["S8, row 23","GTEx bulk liver","Same lead as the Kupffer cell signal"],
        ["S13, row 4789","Platelet count, Chen et al.","Same lead, r² = 1"],
        ["S13, row 4788","Reticulocyte count, Vuckovic et al.","Same lead, r² = 1"]],height=24)
    para(c,32,605,798,"The paper matched leads using linkage disequilibrium (r² ≥ 0.5). Here the SNPs coincide exactly. That is direct prior evidence of sharing. It does not supply the five-hypothesis posterior on page 5.",12.5,16.5)
    x=url(c,32,555,"Alkhawaja et al.  /  AJHG 2026, Figure 4","https://pubmed.ncbi.nlm.nih.gov/41338218/#figures")
    url(c,x,555,"Supplementary tables S7, S8 and S13","https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx")
    block(c,512,"A formal colocalization already exists",
          "Open Targets 26.12 reports a GTEx v10 liver SuSiE singleton. Thirteen platelet-count records share the same lead. COLOC-PIP H4 ranges from 0.999459 to 1. Several records reuse cohorts. The three examples below separate the curated GWAS effects from the Open Targets probabilities.")
    rows=[]
    for study,name,effect,p in [("GCST90002357","Chen 2020","C increases","1e−21"),
           ("GCST90002402","Vuckovic 2020","C increases","2e−14"),("GCST90480651","Verma 2024","T decreases","5e−12")]:
        r=ot[ot.studyId==study].iloc[0]
        rows.append([name,study,effect,p,f"{r.h4:.6f}",f"{r.clpp:.4f}"])
    table(c,395,["Study","GWAS Catalog","Count effect","Catalog P","COLOC-PIP H4","CLPP"],
          [142,145,147,120,140,106],rows)
    para(c,32,285,798,"COLOC-PIP compares shared and distinct variants assuming two associations. CLPP sums products of SNP probabilities. Open Targets reports 269 samples in the study metadata. The GTEx v10 Portal uses 261 in liver. These are separately processed analyses.",12.4,16)
    x=url(c,32,222,"Open Targets liver set","https://platform.opentargets.org/credible-set/e89ec13e8becc6dba21838a65bee695e")
    x=url(c,x,222,"Methods","https://platform-docs.opentargets.org/gentropy/colocalisation")
    for pm,author in [(32888493,"Chen"),(32888494,"Vuckovic"),(39024449,"Verma")]:
        x=url(c,x,222,author,f"https://pubmed.ncbi.nlm.nih.gov/{pm}/")
    block(c,180,"A liver hypothesis with an unresolved mechanism",
          "Mouse studies connect Kupffer cells to platelet clearance and thrombopoietin regulation. Neither establishes an ITGAD mechanism. The C allele raises ITGAD expression and platelet count. Faster clearance alone would predict fewer circulating platelets if production stayed constant.",12.9,17)
    x=url(c,32,70,"Kupffer cells and platelet clearance","https://pmc.ncbi.nlm.nih.gov/articles/PMC7144524/")
    url(c,x,70,"Kupffer cells and thrombopoietin","https://pubmed.ncbi.nlm.nih.gov/40961144/")
    end(c,"Open Targets, GWAS Catalog and GTEx snapshots    /    Exact queries, supplementary row numbers and links in provenance.md")


def cross(c,d):
    title(c,"03    /    Public GTEx","The expression pattern extends beyond liver",
          "rs8050500 and ITGAD    /    All 34 assessable v8 sites, sorted by the heterozygote mean minus the homozygote midpoint")
    para(c,32,865,798,"GTEx lists 13 significant v8 ITGAD associations at this SNP. All 13 have a positive normalized effect size (NES) for C and a positive midpoint gap. Teal rows pass a separate Holm correction across 34 gap comparisons.",12.8,17)
    forest(c,d)
    para(c,32,119,798,"Gap = TC − (TT + CC)/2 in Portal plot units. Bars are pointwise Welch intervals using group SDs. This exploratory calculation cannot adjust for covariates or selection of the locus. It differs from the official additive eQTL test. Insufficient expression precluded testing in 15 of 49 v8 sites.",11.9,15.5)
    x=url(c,32,58,"GTEx v8 significant pairs","https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId=chr16_31393250_T_C_b38&datasetId=gtex_v8")
    url(c,x,58,"Liver plot data",d[(d.tissue=="Liver")&(d.release=="gtex_v8")].source.item())
    end(c,"Portal v10 and v11 each report 18 significant pairs. Brain cortex has a negative NES in both. All site statuses are in portal.csv.")


def scan(c,t):
    title(c,"04    /    Project scan","Four tissue groups share the Slider singleton",
          "All 27 project tissue groups    /    SuSiE 1.0 and fixed-prior Slider    /    Only credible sets containing rs8050500 are scored")
    para(c,32,858,798,"Both Slider priors select this singleton in the same four groups. Only liver passes the local false sign rate (lfsr) cutoff of 0.05 under both. Colon passes under NPMLE alone. Breast already has a four-SNP SuSiE set led by rs8050500 before the purity filter.",13.1,17.8)
    rows=[]
    for r in t.itertuples():
        rows.append([r.tissue,r.n,r.additive_role.replace(" (low purity)",", low purity"),num(r.additive_pip),
                     num(r.additive_H4,6),r.npmle_role,num(r.npmle_pip),num(r.npmle_H4,6)])
    table(c,775,["Tissue group","n","SuSiE role","PIP","H4","Slider role","PIP","H4"],
          [142,46,145,79,106,99,77,106],rows,height=18.5,size=10.9,focus=[0])
    para(c,32,252,798,"Slider columns use NPMLE. H4 uses platelet signal 1, including low-purity SuSiE sets here for context. “Outside” means a reported set excludes this SNP. A dash indicates no exported estimate for this comparison. SuSiE liver PIP is recorded as zero in the paired SNP-first MIX export.",11.8,15.5,SUB)
    text(c,32,178,"Dosage evidence at the four singletons",15,TEAL,True)
    rows=[]
    for r in t.head(4).itertuples():
        rows.append([r.tissue,f"{int(r.npmle_n0)} / {int(r.npmle_n1)} / {int(r.npmle_n2)}",round(r.n*r.zero_fraction),
          sign(r.npmle_delta_mean),num(r.npmle_lfsr,4),sign(r.unimodal_delta_mean),num(r.unimodal_lfsr,4)])
    table(c,150,["Group","n0 / n1 / n2","Zeros","NPMLE δ","CS lfsr","Unimodal δ","CS lfsr"],
          [148,147,76,107,99,127,96],rows,height=20.8,size=11.3,focus=[0])
    end(c,"0, 1 and 2 count the globally minor allele. The PLINK suffix alone cannot establish its identity after the scan’s allele flip.")


def weight(c,comp):
    title(c,"05    /    Statistical interpretation","What the platelet-count posterior establishes",
        "ITGAD    /    Project liver group    /    140 donors    /    1,436 candidate SNPs    /    1,200 shared with GWAS signal 1")
    block(c,850,"Association, dosage and sharing answer three questions",
        "SuSiE 1.0 returns no liver CS before filtering. Both Slider priors recover the same singleton. SNP-first MIX 018 also selects it, with 0.985 of the SNP’s coding mass on the dominant model. That share and the Slider sign probabilities have different definitions.")
    table(c,732,["Model","CS size","PIP","δ","CS lfsr","2ΔELL","H4"],[186,84,101,90,101,103,135],[
      ["SuSiE 1.0","No CS","0","—","—","Reference","—"],
      ["Slider NPMLE","1","0.9827","+0.360","0.0325","29.92","0.999922"],
      ["Slider unimodal","1","0.9830","+0.364","0.0251","30.00","0.999924"],
      ["MIX 018, SNP-first","1","0.9959","—","—","—","0.999985"]],height=23.5,focus=[1])
    para(c,32,607,798,"The change in expected log likelihood describes regional in-sample fit. The NPMLE δ implies a first step of 68% of the fitted endpoint contrast. The displayed heterozygote mean slightly exceeds the upper homozygote mean. The estimate falls below the |δ| > 0.42 screen and the liver prior has 12.1% mass above |δ| = 0.3.",12.5,17)
    text(c,32,513,"Sensitivity to the prior probability of sharing",16,TEAL,True)
    rows=[]
    for method in ["npmle","unimodal"]:
        z=comp[(comp.tissue=="Liver") & (comp.signal==1) & (comp.method_id==method)].iloc[0]
        rows.append(["NPMLE" if method=="npmle" else "Unimodal"]+[f"{z['H4_p12_1e'+str(i)]:.6f}" for i in range(5,10)])
    table(c,478,["Slider prior","1e−5","1e−6","1e−7","1e−8","1e−9"],[155,129,129,129,129,129],rows,height=25)
    para(c,32,394,798,"Holding p1 = p2 = 0.0001 fixed, H4 stays above 0.92 at p12 = 1e−8. Conditional on sharing, rs8050500 receives 0.999999 of the SNP probability. The GWAS component alone concentrates about 99.67% of its common-variant BF weight on this SNP. GWAS signal 2 fails the retained-mass check.",12.8,17)
    block(c,303,"The evidence does not identify the tissue of action",
        "Open Targets links the Vuckovic signal to ITGAD in 11 GTEx v10 sites. In spleen, an overlapping RNA (ENSG00000260757) has CLPP 0.9651 versus 0.9653 for ITGAD. Only ITGAD was returned for liver. The pooled DNase track covers rs8050500 but none of 22 adult tissue tracks do, including bulk liver. A rare cell type’s signal may be hard to detect in bulk tissue.",12.7,17)
    x=url(c,32,188,"Vuckovic platelet set","https://platform.opentargets.org/credible-set/fd30b9149c56ce18a456738d41154d66")
    url(c,x,188,"Overlapping RNA annotation","https://rest.ensembl.org/lookup/id/ENSG00000260757?content-type=application/json")
    block(c,145,"How to describe the result",
        "Slider recovers a known liver eQTL with strong evidence of sharing a platelet-count signal in this project subset. Establishing why the additive fit lacks a set would require a matched model with δ fixed at zero. A GWAS test of dominance would require separate evidence.",12.8,17)
    end(c,"The five-hypothesis calculation uses component Bayes factors. With no SuSiE CS, there is no paired H4 for liver.")


def mdga(c,m):
    title(c,"06    /    MDGA1","Two tissues narrow an MDGA1 set to one SNP",
          "Across 27 groups each model retains 21 sets in 19 groups. Both Slider priors agree on every lead and member.")
    para(c,32,856,798,"Five sets change membership and three others change lead. No set changes both. Blood and small intestine narrow different two-SNP sets to rs9349050, the existing SuSiE lead. In skin the favored SNP becomes the esophageal L2 lead.",13.2,17.9)
    z=m[m.retained>0].sort_values(["tissue","cs"])
    rows=[]
    for r in z.itertuples():
        rows.append([r.tissue+"  "+r.cs,r.n,f"{int(r.add_size)} → {int(r.size)}",f"{pos(r.add_lead):,}",f"{pos(r.lead):,}",
           num(r.lead_pip),sign(r.npmle_lead_delta_mean) if pd.notna(r.npmle_lead_delta_mean) else "—",
           num(r.npmle_cs_lfsr,4),num(r.unimodal_cs_lfsr,4)])
    table(c,773,["Tissue and CS","n","SNPs","SuSiE bp","Slider bp","PIP","Lead δ","N lfsr","U lfsr"],
          [149,44,66,111,111,72,77,85,85],rows,height=20.6,size=11.15,
          focus=[i for i,r in enumerate(z.itertuples()) if r.tissue in ("Skin","Small Intestine","Blood")])
    para(c,32,307,798,"All positions are on chromosome 6. PIP and δ refer to the Slider NPMLE lead. N and U give CS lfsr under the NPMLE and unimodal priors. The recurrent-member export lacks the spleen L2 lead δ. Eight groups have no retained set.",11.7,15.3,SUB)
    block(c,240,"Blood and small intestine sharpen a lead already favored by SuSiE",
        "At 37,695,848, PIP rises from 0.904 to 0.999 in blood and from 0.937 to 0.991 in small intestine. The discarded SNPs had SuSiE PIPs of 0.048 and 0.018. Crossing the 95% set threshold changes the list more than the underlying ranking.",12.6,16.7)
    block(c,140,"Skin changes the ranking within the same three SNPs",
        "The lead moves 2,197 bp from rs7748388 to rs10947686. Their PIPs change from 0.494 and 0.306 to 0.338 and 0.494. Only the new lead hits the pooled DNase track. Neither hits the skin track. MIX keeps the old lead. The two CS lfsrs barely clear 0.05.",12.6,16.7)
    end(c,"MDGA1 is strongest as a shared-signal example. The case for a change of lead is weaker than in TPSD1 or FAM118A.")


def changes(c,h):
    title(c,"07    /    Which SNP gets priority?","TPSD1 narrows the set. FAM118A changes the ranking.",
          "SuSiE 1.0 versus Slider NPMLE    /    Separate lead switches, membership changes and departures from additivity")
    para(c,32,857,797,"Of 1,307 paired Slider CS calls, 66 have matched sets and a change between untied leads. In 65, the Slider lead was already in the SuSiE set. Only TPSD1 and CYP4F11 end in a singleton. Both have |δ| > 0.42.",13.6,18.5,INK,True)
    rows=[]
    for r in h.itertuples():
        rows.append([r.gene+"  /  "+r.tissue,f"{int(r.add_size)} → {r.n_snps}",f"{int(r.gap_bp):,}",
            num(r.additive_at_new),num(r.lead_pip),sign(r.lead_delta_mean),num(r.cs_lfsr,4)])
    table(c,770,["Focal comparison","SNPs","Shift, bp","SuSiE PIP","Slider PIP","Lead δ","CS lfsr"],
          [226,73,96,105,105,87,108],rows,height=23.8,size=11.8,focus=[0,1])
    para(c,32,543,798,"Both PIPs refer to the Slider lead. The arrow compares the sizes of the two focal sets. TMEM191B is disjoint. The two KIAA rows illustrate unchanged singletons. The latter three rows are outside the 66 matched switches.",11.7,15.6,SUB)
    block(c,481,"TPSD1   /   rs4984779 to rs8051930",
        "Both Slider priors drop the old lead. MIX gives the selected SNP PIP 0.998. Three of four SuSiE candidates overlap segmental duplications. Only the new lead hits a pooled DNase peak. Neither hits the small-intestine track. Across all four SNPs, the new lead has the largest midpoint gap and largest additive P value in both public releases.",12.4,16.6)
    para(c,32,394,798,"The portal shows six excess reference-group marks in v8 and three in v10. Even deleting the most influential excess marks leaves gaps of at least 0.439 and 0.465 versus other candidates at most 0.365 and 0.423. This sensitivity check leaves the count discrepancy unresolved.",11.6,15.2,WARM)
    block(c,319,"FAM118A   /   rs62231146 to rs2350629",
        "The two SNPs remain together. The old lead falls from 0.852 to 0.119. Only the new lead overlaps a thyroid DNase peak. It lies 26,201 bp from the TSS versus 102,689 bp. Its public midpoint gap is larger in v8 (0.547 vs 0.418) and v10 (0.530 vs 0.423). Only seven local donors carry two copies.",12.45,16.7)
    block(c,219,"No clean, long-distance replacement between two singletons",
        "Among 1,720 regions with exactly one retained singleton per model, only TMEM191B and TRIM43B switch. Both ends of both switches overlap segmental duplications. TMEM191B already has the Slider SNP in a low-purity SuSiE set. TRIM43B has δ = 0. HLA-DOB offers a less decisive change in a complex region. In CYP4F11, MIX strongly disagrees with Slider (PIP 0.010).",12.45,16.7)
    para(c,32,94,798,"KIAA0930 and KIAA1549L retain the identical singleton. Their fitted first steps are 75% and 17% of the endpoint contrast, respectively. Neither changes which SNP would be taken forward.",12.7,17,TEAL,True)
    end(c,"Thresholds use purity > 0.50 and NPMLE CS lfsr < 0.05 for calls. Public marginal checks reuse GTEx donors.")


def public_leads(c,s):
    title(c,"08    /    Public checks on the two lead switches","How the two candidate genotypes compare",
        "Public GTEx v8 means and ±1.96 standard errors    /    Same scale within each row    /    Dashed lines show additivity")
    for y,g,head,low,high in [(580,"TPSD1","TPSD1    /    Terminal ileum", -1.37,1.3),
                              (213,"FAM118A","FAM118A    /    Thyroid",-.8,2.65)]:
        text(c,32,y+272,head,16,TEAL,True)
        sets=s[(s.gene==g)&s.local_role.isin(["Slider lead","SuSiE lead"])]
        rec,labels,info,tags=[],[],[],[]
        for role in ["Slider lead","SuSiE lead"]:
            v=sets[sets.local_role==role].set_index("release")
            r=v.loc["gtex_v8"]
            labels.append(role+"    /    "+r.rsid)
            info.append(f"Midpoint gap     v8   {sign(r.midpoint_gap)}       v10   {sign(v.loc['gtex_v10','midpoint_gap'])}")
            # Align the higher homozygote mean on the right for each public pair.
            a,b=("ref","alt") if r.mean_ref<r.mean_alt else ("alt","ref")
            tags.append([r[a]*2,r[a]+r[b],r[b]*2])
            rec.append({stat+"_"+str(i):r[("display_" if stat=="n" else "")+stat+"_"+f]
                        for i,f in enumerate([a,"het",b]) for stat in ("n","mean","sd")})
        curves(c,rec,y,labels,info,fields=("0","1","2"),low=low,high=high,group_tags=tags)
    para(c,32,548,795,"The public display has 58 TT marks for rs8051930. Its eQTL summary counts 52. The graphic uses displayed counts. Page 7 gives a sensitivity analysis. The other three SNPs all have smaller midpoint gaps.",12.1,16.5,WARM)
    para(c,32,176,795,"The rare homozygote groups number 10 and 8 in v8 and 13 and 11 in v10. The smaller additive P value switches sides. The new lead overlaps a thyroid DNase peak also seen at this position in 11 other tissue tracks.",12.6,17)
    para(c,32,114,795,"Homozygotes are ordered by increasing group mean within each panel. The pairs use overlapping samples and correlated genotypes. These marginal contrasts cannot establish which variant drives the conditional signal.",12.6,17,TEAL,True)
    end(c,"GTEx Portal dynamic eQTL plots    /    Public display genotypes use reference and alternate alleles. Project coding differs.")


def main(analysis,identifier):
    assert analysis.isdigit() and identifier.isdigit() and __debug__
    src=BASE/("itg_review_65958480_"+analysis)
    out=Path("plot/analysis")/("itg_review_65958480_"+identifier)
    if out.exists(): raise FileExistsError(out)
    paths={Path(__file__).relative_to(Path.cwd()),src/"manifest.csv"}
    paths.update(Path("script/plot/functions")/f for f in ("itg_graphics.py","gtex_portfolio_graphics.py","gtex_case_graphics.py"))
    def load(file):
        path=src/(file+".csv")
        paths.add(path)
        return pd.read_csv(path)
    fonts()
    with TemporaryDirectory() as tmp:
        file=Path(tmp)/"ITGAD_and_SNP_priority.pdf"
        cv=Canvas(str(file),pagesize=(W,H),invariant=1,pageCompression=1)
        cv.setTitle("ITGAD, platelet count and changes in SNP priority")
        cv.setAuthor("GTEx case study review")
        d=load("portal")
        lead(cv,d,load("tissues"))
        literature(cv,load("liver_platelets"))
        cross(cv,d)
        scan(cv,load("tissues"))
        weight(cv,load("components"))
        mdga(cv,load("mdga1"))
        changes(cv,load("highlights"))
        switch=BASE/"switch_portal_01/aggregates.csv"
        paths.add(switch)
        peaks=BASE/"itg_dnase_65958480_01/peaks.csv"
        paths.add(peaks)
        p=pd.read_csv(peaks)
        for gene in ["ITGAD","TPSD1","FAM118A","MDGA1"]:
            z=p[p.gene==gene]
            if gene=="ITGAD":
                assert list(z[z.overlap.eq(True)].tissue)==["Pooled"]
            if gene=="FAM118A":
                assert z.overlap.eq(True).sum()==13
                assert z[z.tissue.eq("Thyroid") & z.overlap.eq(True)].variant.item()=="chr22_45335169_A_G_b38"
            if gene in ("TPSD1","MDGA1"):
                assert not z[z.tissue.eq("Skin" if gene=="MDGA1" else "Small Intestine")].overlap.eq(True).any()
        public_leads(cv,pd.read_csv(switch))
        cv.save()
        doc=PdfReader(file)
        assert len(doc.pages)==len(doc.outline)==8
        for page,word in zip(doc.pages,["0.0167","0.9654","terminal ileum","0.0325","0.927657","37,695,848","76,488","rs8051930"]):
            assert word in page.extract_text(),word
        out.mkdir()
        dest=out/file.name
        dest.write_bytes(file.read_bytes())
    hashes(paths|{dest}).to_csv(out/"manifest.csv",index=False)
    print(dest)


if __name__=="__main__":
    main(*sys.argv[1:])

