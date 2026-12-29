"""Overview for the GTEx credible-set examples."""
from gtex_case_graphics import TEAL, PLUM, INK, SUB, GRID, BLUE, PALE, GOLD, text, rect, line
from gtex_extension_graphics import top, note


def overview(cv, counts):
    top(cv,1,"When Slider reports more credible sets",
        "SuSiE 1.0 versus Slider    /    27 GTEx tissues    /    Minimum absolute correlation > 0.50",
        "Credible-set yield")
    def number(m,c,g):
        return counts[m,c,g]
    def ratio(m,c):
        n=number(m,c,'no_call')
        d=number(m,c,'all_gains')
        return f"{n:,} / {d:,}   ({100*n/d:.1f}%)"
    text(cv,30,871,"A    How often does any retained set show a departure from additivity?",16,INK,True)
    text(cv,30,846,"Each gene–tissue pair counts once if Slider reports more high-purity credible sets (CSs) than SuSiE 1.0.",12)
    text(cv,30,827,"A call requires CS-level δ lfsr below the stated threshold in any retained Slider set, including a matched set.",12)
    rect(cv,30,780,804,26,PALE)
    for x,s in zip([43,353,600,820],["Slider prior","No call at 0.05","No call at 0.10","At least one call at 0.05"]):
        text(cv,x,789,s,12,INK,True,"left" if x==43 else "right")
    for i,(m,label) in enumerate([('npmle','NPMLE'),('unimodal','Unimodal')]):
        y=754-i*34
        text(cv,43,y,label,13,INK,True)
        text(cv,353,y,ratio(m,.05),13,TEAL,True,"right")
        text(cv,600,y,ratio(m,.10),13,INK,align="right")
        text(cv,820,y,f"{number(m,.05,'all_gains')-number(m,.05,'no_call'):,}",13,INK,align="right")
        line(cv,30,y-10,834,y-10)
    text(cv,30,681,"In 90 of the 220 NPMLE pairs with a call, only sets matched to SuSiE passed. In 128, only unmatched sets passed.",11,SUB)
    text(cv,30,664,"Both types passed in two pairs. Matching is one-to-one, so an unmatched set can still share a SNP with a SuSiE set.",11,SUB)
    text(cv,30,617,"B    Was δ free to vary in the 2,059 NPMLE pairs with no call at 0.05?",16,INK,True)
    text(cv,30,591,"For each set we checked how much of its posterior weight fell on SNPs where sparse genotypes forced δ to zero.",12)
    bands=[('none',TEAL,'No weight fixed','Every set had zero recorded weight on SNPs with fixed δ.'),
           ('mixed',BLUE,'Some weight fixed','The pair contained both fixed and estimable contributions.'),
           ('all',PLUM,'All weight fixed','All weight in every retained set fell on SNPs with fixed δ.')]
    x=30
    total=number('npmle',.05,'no_call')
    for j,(s,c,title,desc) in enumerate(bands):
        n=number('npmle',.05,'no_call_forced_'+s)
        width=804*n/total
        rect(cv,x,525,width-1,44,c)
        text(cv,x+width/2,541,f"{n:,}    ({100*n/total:.1f}%)",13,"#ffffff",True,"center")
        x+=width
        y=493-28*j
        rect(cv,30,y,9,9,c)
        text(cv,50,y,title,12,c,True)
        text(cv,209,y,desc,12)
    text(cv,30,404,"The classification uses within-CS weights. SNPs outside the retained sets can still influence the fit.",11,SUB)
    text(cv,30,359,"C    Four comparisons to look at first",16,INK,True)
    for j,(page,label,desc) in enumerate([
        (7,"NMRK1   /   Nerve","One set becomes two singletons. Both δ estimates are small and all genotypes are common."),
        (2,"L1TD1   /   Blood vessel","The shared lead has a credible departure. The added set has little evidence for one."),
        (4,"L1TD1   /   Lung","A smaller set passes the purity filter. All four SNPs have δ fixed at zero."),
        (5,"LGALS7   /   Salivary gland","The lead has a large δ and lies in a segmental duplication.")]):
        y=319-j*46
        text(cv,30,y,f"0{page}",13,TEAL,True)
        text(cv,68,y,label,12,INK,True)
        text(cv,264,y,desc,11,INK,limit=570)
        cv.linkRect("",str(page),(30,y-8,834,y+16),relative=0,thickness=0)
        line(cv,30,y-15,834,y-15)
    note(cv,"What the count difference can tell us",
         ["The 2,279 NPMLE pairs contribute 2,491 extra sets. Losses elsewhere reduce the net difference to 1,980 (25,875 versus 23,895).",
          "A higher CS count can reflect a narrower set or a different fitted signal. The true causal variants in GTEx are unknown.",
          "The absence of a δ call leaves the inheritance pattern unresolved. Power and coverage require a known truth."])


def recurrence(cv,agg,regional,scores):
    def contrasts(tissue):
        return " / ".join(f"{scores['NMRK1',tissue][m]:+.2f}" for m in ("npmle","unimodal"))
    top(cv,10,"Does the extra lead recur in other tissues?",
        "NMRK1    |    2ΔELL (NPMLE / unimodal)     "+"     ·     ".join(t+"  "+contrasts(t) for t in ("Nerve","Thyroid","Ovary")),
        "Cross-tissue evidence")
    text(cv,30,866,"A    NMRK1    /    The additional nerve lead is a singleton in thyroid and ovary",16,INK,True)
    text(cv,30,839,"The two Slider leads in nerve are 53,861 bp apart. Here we follow the second SNP, chr9:75,069,774 A>C (GRCh38).",12)
    text(cv,30,817,"This SNP also leads a high-purity SuSiE 1.0 set in skin, testis and salivary gland.",12)
    rect(cv,30,760,804,29,PALE)
    cols=[42,358,584,815]
    for i,(x,s) in enumerate(zip(cols,["Tissue","SuSiE 1.0","Slider NPMLE","Slider unimodal"])):
        text(cv,x,770,s,12,INK,True,"left" if not i else "right")
    for i,t in enumerate(['Nerve','Thyroid','Ovary']):
        y=728-i*39
        text(cv,42,y,t,13,INK,True)
        for x,(m,fit) in zip(cols[1:],[('npmle','additive'),('npmle','slider'),('unimodal','slider')]):
            hits=[r for r in regional if r['tissue']==t and r['prior']==m and r['model']==fit and r['lead_snp']=='chr9_75069774_A_C_b38_A']
            assert len(hits)==int(t!='Nerve' or fit!='additive')
            if hits:
                p=float(hits[0]['lead_pip'])
                value="Singleton    "+(">0.999" if p>.999 else f"{p:.3f}")
            else:value="Absent from the CS"
            text(cv,x,y,value,12,TEAL if hits else SUB,True,'right')
        line(cv,30,y-12,834,y-12)
    text(cv,30,609,"Numbers are lead PIPs. A SNP absent from the reported CS can still have a nonzero PIP. See page 7 for nerve.",11,SUB)
    text(cv,30,555,"B    How typical is this change?",16,INK,True)
    text(cv,30,528,"Consider gene–tissue pairs with more high-purity sets under Slider, no retained CS with δ lfsr < 0.05 and zero",12)
    text(cv,30,509,"recorded weight on forced-additive SNPs in every retained Slider set. For overlap we use all SuSiE sets, at any purity.",12)
    rect(cv,30,454,804,28,PALE)
    for x,s in [(42,"Gene–tissue pairs"),(682,"NPMLE"),(816,"Unimodal")]:
        text(cv,x,464,s,12,INK,True,'left' if x==42 else 'right')
    labels=["Meet all three conditions","0 → 1 and the Slider set overlaps a low-purity SuSiE set",
            "1 → 2 and exactly one Slider set shares no SNP with any SuSiE set",
            "Of these, the disjoint lead also leads a SuSiE set in another tissue",
            "Of these, the lead is a SuSiE singleton in another tissue"]
    for i,s in enumerate(labels):
        y=422-i*36
        c=TEAL if i>=2 else INK
        text(cv,42+max(0,i-2)*16,y,s,12,c,i==2)
        for x,m in [(682,'npmle'),(816,'unimodal')]:
            text(cv,x,y,f"{agg[m][i]:,}",13,c,True,"right")
        line(cv,30,y-12,834,y-12)
    text(cv,30,237,"The table highlights two patterns. Other changes in set count are included in the first row.",11,SUB)
    text(cv,30,198,"The commonest change was a set crossing the purity threshold.",15,INK,True)
    text(cv,30,173,"Among 1,072 NPMLE pairs, 901 (84.0%) went from zero to one high-purity set with overlap at lower purity.",12)
    text(cv,30,151,"NMRK1 illustrates a smaller group. Its disjoint lead recurs elsewhere, as do 21 of the other 46 leads.",12)
    note(cv,"What cross-tissue recurrence adds",
         ["Another tissue can support prioritizing the same gene and SNP. The association or mechanism may still differ across tissues.",
          "GTEx tissues can share donors. The other tissues were screened after selection and differ in sample size.",
          "These descriptive counts cannot measure replication rates, isolate the effect of modelling δ or establish causality."])
