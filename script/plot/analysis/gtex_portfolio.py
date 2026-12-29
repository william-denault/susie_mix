"""Publish a read-only critical GTEx casebook using critical_review and portfolio."""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from pypdf import PdfReader
from reportlab.pdfgen.canvas import Canvas
from gtex_case_pdfs import check_page

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"analysis/case_studies"))
from critical_review import BASE, ROOT, S, inputs, key, manifest, rows, save
from portfolio import PROFILE, WANTED, CO, MIX
from gtex_case_graphics import (fonts, W, H, INK, TEAL, SUB, PALE, WARM, GRID, PLUM,
                                text, rect, line, sign, NEG, POS)
from gtex_extension_graphics import marks, lf
from gtex_portfolio_graphics import header, footer, para, case_page, profile_page, fmt

NOTES={
"TSKS":("Additional singleton","One of two nearby singletons departs from additivity",
   "SuSiE reports only L1. Slider adds a singleton 319 bp away. Its SNP is a SuSiE singleton in six other tissues. In skin the L2 midpoint gap is about −0.006 and its CS lfsr is 0.635.",
   "The two SNPs may be linked. A constrained refit is needed to determine whether the L1 shape explains the extra L2 set. The L2 log BF measures conditional association."),
"MDGA1":("Two signs in one tissue","Both heterozygote means lie above the midpoint",
   "The two leads are 56,819 bp apart. The homozygote contrast rises at L1 and falls at L2, so the two fitted δ values have opposite signs. Both CSs pass under both priors.",
   "Neither esophageal |δ| exceeds 0.42. The strength here is the joint pattern under a 3.39% prior tail. The next page follows L1 across tissues."),
"KIAA0930":("Positive departure","The first allele copy accounts for about 75% of the fitted change",
   "All three fine-mapping approaches put nearly all the inclusion probability on the same SNP. With 477 donors and 34 in the two-copy group, the first step is visibly larger than the second.",
   "This changes the interpretation of dosage, with no gain in CS count or localization. The same lead in esophagus has NPMLE δ +0.035 and SNP lfsr 0.550."),
"TPSD1":("Lead change","A four-SNP set narrows to one SNP, 1,992 bp from the original lead",
   "The new lead rises from SuSiE PIP 0.242 to 0.971. The old lead leaves the CS. Both Slider priors select this singleton in a pooled DNase peak. SNP-first MIX gives it PIP 0.998.",
   "Three of four SuSiE candidates overlap segmental duplications. The retained SNP is outside the mask. With 115 donors, use this as a ranking example and flag mapping uncertainty."),
"CKS1B":("New singleton","Expression rises mainly in the two-copy group",
   "SuSiE reports no CS even before filtering. Both Slider priors and SNP-first MIX isolate the same SNP. The fitted first step is only about 6% of the full change under NPMLE.",
   "Twelve donors determine the two-copy mean. The lead LBF of 9.74 is much larger than the component LBF of 2.56. The association evidence is modest after averaging over SNPs."),
"RGS11":("Negative departure","A well-populated two-copy group makes the second step easy to see",
   "With 87 two-copy donors, the fitted first step is about 21% of the total drop. Both models give PIP above 0.99 to this SNP, 96 bp from the transcription start site.",
   "Muscle also has 87 two-copy donors and a smaller negative estimate. Its SNP lfsr moves from 0.036 to 0.064. Adipose tissue has no call under either prior."),
"STAP2":("Boundary estimate","The one-copy group has the highest observed mean",
   "The model places almost the entire change at the first copy. The plotted means are about −0.52, +0.48 and +0.28. A straight dosage trend misses this pattern.",
   "The fitted curve has an upper limit at δ = 1. The observed middle group overshoots the two-copy mean. Neither complete dominance nor overdominance follows from this fit."),
"KIAA1549L":("Negative departure","A large second step at a single, unchanged heart eQTL",
   "The fitted first step is about 17% of the homozygote contrast. The two priors agree closely. All 67 two-copy donors contribute to the visible drop, with both models selecting the same SNP.",
   "Two donors have zero counts. The vessel estimate is also negative, but SNP lfsr is 0.106 there. The heart data support a dosage interpretation, with no new localization."),
"ITGAD":("New singleton and GWAS","The liver singleton coincides with a platelet-count signal",
   "SuSiE has no liver CS at any purity. Both Slider priors and SNP-first MIX prioritize this SNP, 85 bp from the TSS. It is also the top shared variant in the platelet-count comparison.",
   "The lead δ falls below 0.42. The plotted means roughly plateau after one copy. The GWAS result says little about that shape or the relevant tissue. See the next page."),
"RNF207":("Low prior mass","A large negative departure despite little prior weight in the tails",
   "Of nine large calls in the two preferred tissues, this alone has no zeros, no CS duplication, a unique lead and at least ten per genotype. The lead lies in a pooled DNase peak, 83 bp from the TSS.",
   "The nine candidates divide the posterior. The same lead has PIP 0.891 in muscle, but its SNP lfsr there is 0.034 versus 0.061. Emphasize the colon shape over the exact SNP."),
"FAM83D":("Purity threshold","The same lead survives a much stricter purity threshold",
   "All 26 NPMLE candidates were among the 111 SuSiE candidates. Minimum |r| rises from 0.466 to 0.923. Unimodal keeps 27 SNPs, 26 of them in the original set.",
   "Only nine donors carry two copies. The lead PIP remains 0.133. This is an existing association crossing the purity filter and gives no evidence for a second signal."),
"PAX8":("Repeated direction","A smaller departure at the same lead in three large tissues",
   "The adipose lead PIP rises from 0.444 to 0.752. Esophagus gives a consistent negative estimate despite a 3.39% prior tail, with the CS narrowing from nine SNPs to two.",
   "No highlighted |δ| exceeds 0.42. In blood the lead PIP is only 0.112 and the SuSiE ranking is tied. The next page includes noncalls and other CS members."),
"CYP4F11":("Multiple signals","A near-certain L2 singleton and a separate two-SNP L3",
   "L2 moves 901 bp and narrows from five SNPs to one. Both L3 candidates lie outside both SuSiE sets and inside adrenal Slider L2. The two thyroid leads are 17,892 bp apart.",
   "L3 has CS lfsr 0.174. Five tissues share at least one L3 member, but only thyroid and adrenal share its lead. L1 contains one duplicated SNP. MIX gives the L2 SNP only 0.010 PIP."),
"TEKT3":("Resolution of a diffuse set","Both Slider sets fit inside one low-purity SuSiE set",
   "All 15 and four candidates, respectively, were in the same 965-SNP set. Their leads are 170,142 bp apart. L2 has a pronounced two-copy drop and a higher middle mean than either endpoint.",
   "Thirteen L1 SNPs overlap duplications. L2 is outside the mask and has PIP 0.463 at its lead. Treat this as changed resolution. The near-boundary δ compresses a more complex shape."),
"FAM118A":("Long-range rank reversal","Two candidates trade places across 76,488 bp",
   "At the original and new L1 leads, SuSiE PIPs of 0.852 and 0.141 become 0.119 and 0.882. The new lead is closer to the TSS and overlaps a pooled DNase peak. L1 membership stays fixed.",
   "Only seven donors carry two copies. L1 purity exceeds 0.94 and L2 has a tied lead. Lung repeats the shift with five two-copy donors, but CS lfsr is 0.258 there despite SNP lfsr 0.011.")}

CAPTIONS={
"MDGA1":"The same five tissues pass under both priors, including esophagus. The SNP leads in 15 of 18 tissues. Small intestine supplies the large, zero-free singleton. The other 13 member tissues illustrate how often the sign remains uncertain.",
"PAX8":"The SNP leads in nine tissues. The same three leads pass under both priors. The fourth unimodal SNP call is a nonlead in vagina. The low PIP in blood makes the adipose and esophageal examples more useful for localization.",
"CYP4F11":"All 20 NPMLE estimates are negative. The extra unimodal call is salivary gland. In small intestine, SuSiE already had a 27-SNP set at purity 0.497. Slider keeps six of those SNPs. These data cannot isolate the role of sample size."}


def read(p):
    return list(rows(p))


def overview(cv,selection,pages):
    header(cv,"start","Fifteen GTEx case studies","Which conclusions change when the model allows a non-additive response?","Selection guide")
    y=para(cv,30,872,798,"For a four-panel figure, use KIAA0930 for dosage, TSKS for a second signal, MDGA1 for tissue sharing and ITGAD for the platelet-count comparison. Use TPSD1 when the question is which SNP to prioritize.",14.4,20,INK,True)
    text(cv,30,795,"Select any row to open the case. Credible set counts use minimum |r| > 0.50.",11.5,SUB)
    dims=[(36,"Page"),(83,"Gene"),(171,"Tissue"),(292,"CSs"),(340,"n"),(383,"n2"),(441,"PIP"),(503,"δ N"),(566,"δ U"),(590,"Main contrast")]
    rect(cv,30,748,804,28,TEAL)
    for j,(x,label) in enumerate(dims):
        text(cv,x,757,label,10.5,"#ffffff",True,"right" if 3<=j<=8 else "left")
    for j,r in enumerate(selection):
        y=724-j*35
        g=r["gene"]
        if j%2==0:rect(cv,30,y-11,804,35,"#f1f6f7")
        vals=[str(pages[g]).zfill(2),g,r["tissue"],r["additive"]+" → "+r["slider"],r["donors"],r["lead_n2"],
              fmt(r["lead_pip"]),sign(r["lead_delta_mean"]),sign(r["u_lead_delta_mean"]),NOTES[g][0]]
        for i,((x,_),v) in enumerate(zip(dims,vals)):
            col=(NEG if float(r["lead_delta_mean"])<0 else POS) if i in [7,8] else TEAL if i<2 else INK
            text(cv,x,y,v,11.3,col,i in [1,7],"right" if 3<=i<=8 else "left")
        cv.linkRect("",g,(30,y-10,834,y+21),relative=0,thickness=0)
    line(cv,30,221,834,221)
    text(cv,30,199,"What survives the checks",14,TEAL,True)
    y=para(cv,30,178,803,"All 15 focal leads are unique, have no segmental duplication in their Slider CS and pass both SNP and CS lfsr < 0.05 under both priors. Eleven exceed |δ| = 0.42 under NPMLE. The two priors give identical focal membership in 13 cases.",12,16)
    para(cv,30,y-6,802,"N and U denote NPMLE and unimodal lead δ. PIP and two-copy counts (n2) refer to the focal SNP. The first nine are my main choices. RNF207, FAM83D and PAX8 address low prior mass. The final three require extra care with mapping, interpretation or small groups.",12,16)
    text(cv,30,59,"Read the selection audit on page 2 and the comparison with earlier favorites on the last page.",11.8,TEAL,True)
    footer(cv,"GTEx v8   /   SuSiE 1.0, Slider NPMLE, Slider unimodal and SNP-first SuSiE-MIX iteration 018")


def audit_page(cv):
    header(cv,"screen","How the cases were chosen","The strict screen evaluates a single focal credible set. The editorial selection also considers the question each case can answer.","Selection audit")
    blocks=[
    ("398,256","Comparable gene–tissue pairs","Of 31,895 retained NPMLE sets in the full scan, 25,875 were comparable to SuSiE 1.0. The full scan had 1,612 CS calls, including 305 without a paired comparison. Missing fits never count as zero sets."),
    ("1,277","Pairs with at least one CS lfsr below 0.05","These contain 1,307 called sets in 631 genes. I checked the archived genotype counts and plotted means for all 1,307. Of these, 698 pass the regional density and printed tie checks."),
    ("223","Pairs with a large departure at a called set","There are 230 such sets. The absolute posterior mean δ must exceed 0.42 at the lead of the same called set. A strong call on one effect cannot qualify a different lead."),
    ("12","Pairs passing all strict focal criteria","Require a unique lead, PIP ≥ 0.50, at least ten donors per genotype, no zero counts and no duplicated CS member. All 12 pass the display checks and retain the called lead direction under the unimodal prior."),
    ("0","Strict cases also meeting both tissue preferences","Only colon and esophagus combine at least 300 donors with NPMLE mass below 5% at |δ| > 0.3. Nine large calls occur there. RNF207 clears the other strict criteria except PIP. The preferences cannot all be imposed at once.")]
    for i,(n,title,body) in enumerate(blocks):
        y=863-88*i
        text(cv,30,y-7,n,23,TEAL,True)
        text(cv,169,y,title,13.1,INK,True)
        para(cv,169,y-19,656,body,11.7,15)
        line(cv,30,y-65,834,y-65)
    text(cv,30,420,"Three comparisons that prevent overstatement",16,INK,True)
    y=393
    for h,b in [
       ("A different lead","Of 828 called one-to-one regions, 42 have a matched switch with untied leads. Among 28 without duplicated members on either side, five exceed |δ| = 0.42. All five have zero counts in some donors. No example meets every preference."),
       ("An extra set","Of 2,279 increases, 2,059 have no CS call. Among 469 increases from at least one SuSiE set, 107 have a call. Requiring a large, unique lead, at least ten two-copy donors, no duplication in that CS and <5% zeros leaves three. Only TSKS and CYP4F11 retain a called lead with the same sign under both priors."),
       ("A shared SNP","Among 3,049 gene–SNP pairs with an estimable NPMLE lead in two or more tissues, 180 have two or more SNP calls. All 180 agree in sign at 0.05. At 0.10, four of 283 disagree. Tissues may share donors, so the comparisons are dependent.")]:
        text(cv,30,y,h,12,TEAL,True)
        y=para(cv,169,y,654,b,11.9,15.7)-18
    assert y>=151,y
    rect(cv,30,51,804,91,PALE)
    text(cv,43,122,"Seven strict cases appear, including MDGA1 in the cross-tissue panels",12.5,TEAL,True)
    para(cv,43,102,780,"The remaining five are useful alternates. PRPH2 and TUBB2A repeat a positive shape. PRUNE2 shares the high blood prior tail. ZGRF1 has borderline CS support. HLA-DOB has an additional lead with one two-copy donor. The selection favors distinct interpretations over repeated examples of the same pattern.",11.7,15)
    footer(cv,"These are selected illustrations. The scan is unchanged. Real-data CS differences do not measure power or coverage.")


def coloc_page(cv,d):
    header(cv,"platelet","ITGAD   /   Platelet count","GWAS signal 1     |     Top shared SNP   chr16:31,393,250     |     All comparisons use the same GWAS component","Case 09     /     Colocalization")
    text(cv,30,868,"Liver adds a tissue to an already supported locus",18,TEAL,True)
    para(cv,30,839,795,"The liver singleton points to the same variant as the platelet-count signal. Adipose tissue and colon already support sharing under additive SuSiE. The liver result expands the observed tissue pattern without identifying which tissue mediates the trait.",13.5,19)
    rect(cv,30,728,804,32,TEAL)
    for x,lab in [(41,"Tissue"),(340,"SuSiE H4"),(492,"NPMLE H4"),(647,"Unimodal H4"),(814,"NPMLE SNP lfsr")]:
        text(cv,x,740,lab,11.5,"#ffffff",True,"left" if x==41 else "right")
    for j,t in enumerate(["Liver","Adipose Tissue","Colon","Breast"]):
        y=697-j*41
        if j%2==0:rect(cv,30,y-13,804,40,PALE)
        text(cv,41,y,t,12.8,INK,True)
        for x,model,m in [(340,"additive","npmle"),(492,"slider","npmle"),(647,"slider","unimodal")]:
            hit=[r for r in d if r["tissue"]==t and r["model"]==model and r["method"]==m and float(r["H4"])>=.8]
            assert len(hit)<=1 and all(r["top_snp"]=="chr16_31393250_T_C_b38" for r in hit)
            text(cv,x,y,f'{float(hit[0]["H4"]):.6f}' if hit else "—",12.5,TEAL if j==0 else INK,True,"right")
        text(cv,814,y,["0.0325","0.6101","0.0405","0.2115"][j],12.5,INK,False,"right")
    para(cv,30,538,802,"The table shows high-purity components with H4 ≥ 0.80. A dash means none qualified. Liver has no additive set at any purity. A zero H4 cannot be assigned. The second platelet signal failed the GWAS mass check in liver.",11.5,15,SUB)
    y=478
    for title,body in [
        ("How sensitive is the result to the sharing prior?",
        "The liver comparison retains 1,200 common SNPs, 99.7% of eQTL BF mass and over 99.99% of GWAS BF mass. Reducing p12 from 10⁻⁵ to 10⁻⁷ at fixed p1 = p2 = 0.0001 gives H4 of 0.9923 and 0.9924 under the two Slider priors. Only the H4 weight changes."),
        ("What does the alternative model say?",
        "SNP-first MIX gives H4 of 0.999985. Removing duplicated variants leaves 946 common SNPs and H4 of 0.999985. The models use the same expression data. Their agreement does not provide independent replication."),
        ("How unusual is this combination?",
        "Across the three archived traits, 135 gene, tissue, trait, GWAS component and eQTL lead combinations have H4 ≥ 0.80 under both Slider priors. Two also have both CS lfsrs below 0.05. Of 114 combinations in the comparable four-model subset, only ITGAD liver qualifies. The second, SPATA32 blood, lacks a usable additive comparison."),
        ("What remains unresolved?",
        "H4 is posterior support for a shared variant under the specified colocalization model. The δ lfsr addresses expression in liver. The analysis does not establish a non-additive platelet effect, tissue mediation or a new GWAS locus.")]:
        text(cv,30,y,title,14,TEAL,True)
        y=para(cv,30,y-22,799,body.replace("10⁻⁵","0.00001").replace("10⁻⁷","0.0000001"),12.4,16.8)-26
    assert y>=15,y
    footer(cv,"Archived GTEx follow-up   /   94cfcce8 and MIX 018   /   H4 quantifies sharing. Reported GWAS priors are per variant.")


def switches(cv,dest,models):
    folder=Path("enrichment/comparison/lead_dnase_65958480_02")
    changed={(r["gene"],r["tissue"]):r for r in rows(folder/"changed.csv") if r["method"]=="npmle" and r["untied"]=="TRUE"}
    summary=[r for r in rows(folder/"summary.csv") if r["scope"]=="primary" and r["method"]=="npmle"]
    earlier={key(r):r for r in rows(Path("plot/analysis/gtex_cases_visual_66173564_04/pip_comparisons.csv"))}
    pairs=[("FAM118A","Thyroid"),("FAM118A","Lung"),("TPSD1","Small Intestine"),("ZNF205","Blood"),
           ("C2orf74","Muscle"),("CEP192","Colon"),("TRIM37","Blood")]
    leads={key(r):r for r in rows(S/"sets.csv") if r["method"]=="npmle" and key(r) in pairs and r["cs"]==changed[key(r)]["slider_cs"]}
    header(cv,"switches","When a different SNP leads","A long distance can accompany a small change in rank. The table follows both candidates across the same two fits.","Comparison     /     Matched lead changes")
    text(cv,30,865,"A    Posterior inclusion probability at each candidate",15,INK,True)
    para(cv,30,840,795,"A is the SuSiE lead and B is the NPMLE lead. Compare the same letter across models. A dash means the archived member data do not supply that SNP’s PIP.",12.3,16)
    rect(cv,30,766,804,37,TEAL)
    for x,lab in [(39,"Gene"),(123,"Tissue"),(298,"Gap (bp)"),(361,"A"),(421,"B"),(490,"A"),(550,"B"),(649,"CS sizes"),(733,"Shared"),(820,"CS lfsr")]:
        text(cv,x,776,lab,10.5,"#ffffff",True,"left" if x<200 else "right")
    for x,lab in [(377,"SuSiE"),(504,"Slider")]:
        text(cv,x,790,lab,10.3,"#ffffff",True,"center")
    table=[]
    for i,k in enumerate(pairs):
        d=changed[k]
        z=leads[k]
        assert z["lead_snp"]==d["slider_lead"]
        if k in earlier:
            v=earlier[k]
            assert v["lead_snp"]==d["slider_lead"] and v["add_snp"]==d["additive_lead"]
            aa,ab,sa,sb=(v[c] for c in ("aa","ab","sa","sb"))
        elif k==("ZNF205","Blood"):
            pips={r["snp"]:r["additive_pip"] for r in rows(MIX) if key(r)==k}
            aa,ab,sa,sb=pips[d["additive_lead"]],pips[d["slider_lead"]],"",z["lead_pip"]
        else:
            a,=[r for r in models if key(r)==k and r["model"]=="additive" and r["cs"]==d["additive_cs"]]
            b,=[r for r in models if key(r)==k and r["model"]=="npmle" and r["cs"]==d["slider_cs"]]
            aa,ab,sa,sb=a["lead_pip"],b["mix_additive_pip"],a["npmle_member_pip"],b["lead_pip"]
        assert float(aa)>float(ab) and abs(float(sb)-float(z["lead_pip"]))<1e-7
        table.append(dict(**d,susie_A=aa,susie_B=ab,slider_A=sa,slider_B=sb))
        y=744-32*i
        if i%2==0:rect(cv,30,y-10,804,31,PALE)
        for x,label in [(39,k[0]),(123,k[1]),(298,f'{int(d["lead_distance_bp"]):,}'),(361,fmt(aa)),(421,fmt(ab)),(490,fmt(sa)),(550,fmt(sb)),
                 (649,d["additive_size"]+" → "+d["slider_size"]),(733,d["n_intersection"]),(820,lf(d["cs_lfsr"]))]:
            text(cv,x,y,label,11.4,TEAL if x in (361,550) else INK,x in (39,361,550),"left" if x<200 else "right")
    save(dest/"lead_comparison.csv",table)
    text(cv,30,514,"B    Do these changes generally favor pooled DNase peaks?",15,INK,True)
    para(cv,30,489,796,"The selected illustrations favor compelling changes. Across all 875 untied switches, 155 gain a pooled peak and 143 lose one. In the 66 pairs with a CS call, 15 gain one and eight lose one.",12.5,17)
    axis=lambda p:445+8*p
    for v in range(-10,31,10):
        x=axis(v)
        line(cv,x,427,x,331,GRID if v else SUB)
        text(cv,x,315,str(v),10,SUB,align="center")
    for y,label,scope in [(405,"All 875 switches","all"),(361,"66 with CS lfsr < 0.05","lfsr05")]:
        q,=[r for r in summary if r["stratum"]==scope]
        m,l,h=(float(q[f]) for f in ("delta_pp","lo","hi"))
        text(cv,30,y-4,label,12,INK,True)
        line(cv,axis(l),y,axis(h),y,TEAL,2.2)
        rect(cv,axis(m)-4,y-4,8,8,TEAL)
        text(cv,828,y-4,f"{m:+.1f}  [{l:.1f}, {h:.1f}]",11.6,INK,True,"right")
    text(cv,525,293,"Slider minus SuSiE, percentage points",10.7,SUB,align="center")
    para(cv,30,265,800,"The 95% intervals use the archived TSS-block clustered calculation. Both include zero. The genome-wide comparison does not establish a general gain in peak overlap. A pooled peak cannot establish activity in the tissue at hand.",12.4,17)
    rect(cv,30,75,804,115,PALE)
    text(cv,43,166,"Distance to the transcription start site is a different question",13,TEAL,True)
    para(cv,43,143,775,"Of 873 switches with measured distance, 485 (55.6%) move closer. C2orf74 moves from 10,134 to 95 bp away. ZNF205 gains a peak but moves from 4,026 to 46,353 bp away. FAM118A gains a peak and moves closer in two tissues, both with few two-copy donors.",12.3,17)
    footer(cv,"Matched high-purity sets with untied leads   /   Primary Slider NPMLE comparison   /   DNase follow-up 65958480")


def end_page(cv,methods):
    if methods:
        title="Reading the evidence"
        subtitle="The screens are descriptive. None of these examples estimates the population frequency of a genetic mechanism."
        blocks=[
        ("How the plotted points were checked","I used each archived NPMLE lead plot with the saved counts, axes and mean diamonds. Each regional track must have over 1,000 background marks with no gap reaching 5.3% of the span. The preferred maximum is four points at one printed height per genotype panel. CYP4F11 thyroid is the exception, with five at L2 and six at L3."),
        ("A direct check on the visible shape","The gap is the heterozygote mean minus the average of the two homozygote means. I recalculated it with medians and by deleting each plotted observation in turn, holding the fitted adjustment fixed. All 15 focal contrasts keep their direction. Values are approximate display diagnostics. They do not replace donor-level jackknife refits."),
        ("Why the sign can look reversed","For the counted allele, the fitted first step is (1 + δ) / 2 of the homozygote contrast. A negative δ places the heterozygote closer to the zero-copy endpoint, even when that endpoint has higher expression. Multi-lead plots subtract the contributions of the other distinct Slider leads. The displayed means need not lie on the fitted curve."),
        ("What the probabilities mean","PIP summarizes variant inclusion. The lead and CS δ summaries condition on different units. We call the direction at local false sign rate (lfsr) < 0.05. A natural log Bayes factor (LBF) measures association conditional on other fitted components. It does not test δ. Component LBF averages on the BF scale over all tested SNPs. A dagger marks a reconstruction under equal SNP weights."),
        ("What was compared","All regions keep their original inclusion rules. Sample counts and tested SNP counts match. Donor identifiers were unavailable for direct matching. 2ΔELL compares regional expected log likelihood in sample, Slider minus SuSiE 1.0, with no calibrated test here. SNP-first MIX 018 is a separate comparison. A missing PIP or LBF stays blank."),
        ("Sensitivity and sources","The two Slider fits reuse the donors. Six focal pairs reached the iteration cap under both priors, including TSKS, MDGA1 esophagus, CKS1B, RNF207, CYP4F11 thyroid and FAM118A. No fit was excluded by status. Check longer fits before relying on their exact rankings. Sources include the fixed-prior scan, reports 65958473 and 65958480, and LBF exports 66127123 and 66173564.")]
    else:
        title="Cases I would keep in reserve"
        subtitle="The strongest counterexamples separate changes in association, localization, shape and credible-set counts."
        blocks=[
        ("ZNF205 and C2orf74    /    Long lead shifts","ZNF205 blood moves 42,327 bp, but the two original PIPs were 0.203 and 0.201. Its CS lfsr is 0.0494 versus 0.0551. C2orf74 muscle moves from 10,134 to 95 bp from the TSS, yet the new lead reaches only 0.218 PIP and all 11 old candidates remain. FAM118A shows a clearer rank reversal with fewer two-copy donors."),
        ("NMRK1 and L1TD1    /    Extra sets without a decisive δ call","NMRK1 nerve is the best control. A second singleton 53,861 bp away has component LBF 30.67 and CS lfsr 0.415. Neither set passes. Both Slider priors recover the four-SNP L1TD1 breast set in seven tissues, versus four for SuSiE. Neither observation shows that a nonlinear primary signal caused a gain."),
        ("KANK3 and LGALS7    /    Uncertain localization","The matched KANK3 testis refit is separate from the original comparison. Its tied Slider L1 lead has PIP 0.110. The CS lfsr changes from 0.043 to 0.076 and L2 has lfsr 0.321. At LGALS7 in salivary gland, δ reaches +0.914 but seven CS members overlap duplications and the lead PIP is 0.086."),
        ("SLC37A3 and HLA-DQA2    /    Large estimates alone","SLC37A3 colon has six two-copy donors, purity 0.519 and no unimodal set. HLA-DQA2 prostate passes a large-effect screen, but its 109-SNP L2 has lead PIP 0.011 and the other prior changes the lead. Prefer CKS1B for a new set and FAM83D for a change in purity."),
        ("ERAP2 and PWP2    /    Other tissue profiles","ERAP2 is an excellent low-prior comparison with lead δ +0.205 in colon and +0.251 in esophagus. MDGA1 adds two opposite signs in one tissue. PWP2 thyroid has a strong negative singleton and a second positive association, but no usable additive fit. It cannot support a comparison of methods."),
        ("What would change my recommendation?","For TSKS and CYP4F11, constrain the primary signal to additivity with the same donors, SNPs, effect budget and starts. Compare the second component across fits. For FAM118A, inspect the donors discordant at the two leads. For TPSD1 and TEKT3, repeat the ranking with duplicated candidates masked. These checks remain open.")]
    header(cv,"methods" if methods else "reserve",title,subtitle,"Methods and scope" if methods else "Editorial decisions")
    y=866
    for i,(head,body) in enumerate(blocks):
        text(cv,30,y,head,15,TEAL if i<5 else WARM,True,limit=802)
        after=para(cv,30,y-23,795,body,12.6,17)
        assert after>y-128,(head,after,y)
        if i<5:line(cv,30,y-107,834,y-107)
        y-=136
    footer(cv,"Local evidence tables and source hashes accompany this casebook. The original scans, figures and manuscript are unchanged.")


def audit_coloc(dest,paired):
    # The four-model comparison excludes some valid Slider-only observations.
    d={(r["method"],*key(r),r["cs"],r["lead_snp"].rsplit("_",1)[0]):float(r["cs_lfsr"])
       for r in rows(S/"sets.csv")}
    a,b={},{}
    for r in rows(CO/"purity_gt_0.5/coloc_pairs.csv"):
        if r["model"]!="slider" or r["status"]!="ok" or float(r["H4"])<.8:
            continue
        k=(*key(r),r["trait"],r["signal"],r["lead_snp"])
        item=(r["method"],*key(r),r["cs"],r["lead_snp"])
        source=a if r["method"]=="npmle" else b
        assert k not in source
        source[k]=dict(cs=r["cs"],h4=r["H4"],called=d.get(item,1)<.05)
    common=sorted(a.keys()&b.keys())
    assert (len(a),len(b),len(common))==(136,136,135)
    subset={(*key(r),r["trait"],r["signal"],r["lead"]) for r in paired}
    assert len(subset)==114 and subset<=set(common)
    assert [k[:2] for k in common if a[k]["called"] and b[k]["called"]]==[("ITGAD","Liver"),("SPATA32","Blood")]
    save(dest/"coloc_scope.csv",[dict(zip(["gene","tissue","trait","signal","lead"],k),
          in_four_model=k in subset,**{prefix+f:v for prefix,src in [("npmle_",a),("unimodal_",b)] for f,v in src[k].items()}) for k in common])


def draw(src,num,dest):
    fonts()
    inputs.update(Path(p) for p in ["script/plot/analysis/gtex_portfolio.py","script/plot/analysis/gtex_case_pdfs.py",
        "script/analysis/case_studies/portfolio.py","script/analysis/case_studies/critical_review.py",
        "script/plot/functions/gtex_portfolio_graphics.py","script/plot/functions/gtex_extension_graphics.py",
        "script/plot/functions/gtex_model_table.py","script/plot/functions/gtex_case_graphics.py",
        "html_reports/cases/KANK3_L1TD1.csv","script/analysis/case_studies/README_gtex_case_review.md",
        "enrichment/comparison/lead_dnase_65958480_02/changed.csv", "enrichment/comparison/lead_dnase_65958480_02/summary.csv",
        "enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables/gene_eligibility.csv",
        "slider_fit_npmle_unimod/runtime/scan/worker.R"])
    inputs.update({src/"inputs.csv",num/"inputs.csv",src/"counts.csv",S/"concordance.csv"})
    secondary=read(BASE/"cyp4f11_concordance_65958480_01/secondary.csv")
    for m in ["npmle","unimodal"]:
        hits=[r for r in secondary if r["model"]==m]
        assert len(hits)==5 and all(float(r["cs_lfsr"])>.1 for r in hits)
        assert {r["tissue"] for r in hits if r["lead"]=="chr19_15917047_A_T_b38_A"}=={"Adrenal Gland","Thyroid"}
    selection=read(num/"selection.csv")
    profiles=read(num/"profiles.csv")
    comp=read(num/"models.csv")
    audit_coloc(dest,read(num/"paired_h4.csv"))
    assert len(selection)==len(NOTES)==15 and sum(abs(float(r["lead_delta_mean"]))>.42 for r in selection)==11
    assert sum(r["same_members"]=="True" for r in selection)==13
    assert [r["gene"] for r in selection if r["display_pass"]!="True"]==["CYP4F11"]
    for m in ("npmle","unimodal"):
        flags={key(r):r["fit_status"] for r in rows(ROOT/m/"vs_susie1.0/plot/slider_case_credible_sets.csv")}
        assert {r["gene"] for r in selection if flags[key(r)]=="iteration_cap"}=={"TSKS","MDGA1","CKS1B","RNF207","CYP4F11","FAM118A"}
    cases=defaultdict(list)
    for r in rows(src/"audit.csv"):
        if key(r) in WANTED:
            cases[key(r)].append(r)
    art={}
    crosswalk=[]
    for path in sorted({group[0]["pdf"] for group in cases.values()}):
        inputs.add(Path(path))
        with open(path,"rb") as f:
            doc=PdfReader(f)
            for pair,group in cases.items():
                r=group[0]
                if r["pdf"]!=path:
                    continue
                page=doc.pages[int(r["page"])-1]
                check_page(page,r,group)
                art[pair]=marks(page,group)
                assert art[pair][2]==max(int(q["stack"]) for q in group)
                crosswalk.append(dict(gene=pair[0],tissue=pair[1],source=path,page=r["page"]))
    assert set(art)==WANTED
    pdf=dest/"GTEx_cases.pdf"
    cv=Canvas(str(pdf),pagesize=(W,H),invariant=True,pageCompression=1)
    cv.setTitle("Fifteen GTEx case studies | SuSiE Slider")
    cv.setAuthor("GTEx analysis")
    index={}
    i=3
    for z in selection:
        index[z["gene"]]=i
        i+=1+int(z["gene"] in (*PROFILE,"ITGAD"))
    cv.total=i+2
    overview(cv,selection,index)
    audit_page(cv)
    for z in selection:
        gene=z["gene"]
        assert cv.getPageNumber()==index[gene]
        rr=cases[key(z)]
        info,=[r for r in rr if r["cs"]==z["cs"]]
        print(index[gene],gene,flush=True)
        case_page(cv,z,info,[d.copy() for d in comp if key(d)==key(z)],art[key(z)],NOTES[gene])
        if gene in PROFILE:
            panes=[]
            for t in PROFILE[gene]:
                r,=[r for r in cases[gene,t] if r["lead_snp"]==z["lead_snp"]]
                panes.append((r,art[gene,t][1][r["cs"]]))
            profile_page(cv,z,panes,[r for r in profiles if r["gene"]==gene],CAPTIONS[gene])
        if gene=="ITGAD":
            coloc_page(cv,read(num/"itgad.csv"))
    switches(cv,dest,comp)
    end_page(cv,True)
    end_page(cv,False)
    cv.save()
    doc=PdfReader(pdf)
    assert len(doc.pages)==len(doc.outline)==cv.total==24
    assert all(doc.get_destination_page_number(v)==i for i,v in enumerate(doc.outline))
    for r in selection:
        pg=index[r["gene"]]
        content=doc.pages[pg-1].extract_text()
        assert r["lead_snp"] in content and "2ΔELL" in content and "DNase" in content
        assert lf(r["u_cs_lfsr"]) in content
        r["casebook_page"]=pg
    save(dest/"case_index.csv",selection)
    save(dest/"source_pages.csv",crosswalk)
    save(dest/"manifest.csv",manifest(inputs)+[dict(path=r["path"].split("/")[-1],sha256=r["sha256"]) for r in manifest(dest.iterdir())])


if __name__=="__main__":
    a,b,c=sys.argv[1:]
    assert all(re.fullmatch("[a-z0-9_]+",x) for x in (a,b,c))
    out=Path("plot/analysis")/c
    if out.exists():
        raise FileExistsError(out)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage=Path(tmp)/c
        stage.mkdir()
        draw(BASE/a,BASE/b,stage)
        stage.rename(out)
