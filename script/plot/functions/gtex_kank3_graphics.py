"""Companion page for the matched testis comparison. Draw only verified summaries."""
from gtex_case_graphics import INK, SUB, PALE, TEAL, BLUE, CS_PALETTE, text, line, rect


def refit_page(cv, data):
    purple = CS_PALETTE[1]
    names = {"additive":"SuSiE 1.0", "npmle":"Slider NPMLE", "unimodal":"Slider unimodal"}
    models = list(names)
    text(cv,30,988,"GTEx v8     /     KANK3 IN TESTIS     /     MATCHED ADDITIVE REFIT",10,TEAL,True)
    text(cv,834,988,"02   /   02",11,SUB,True,"right")
    text(cv,30,951,"Where did the second signal come from?",24,INK,True)
    text(cv,30,925,"The three fits use the same 211 donors and 2,491 SNPs. Both Slider priors return the same two sets.",13,SUB)
    line(cv,30,907,834,907)

    text(cv,30,876,"A    The second set contains five SNPs absent from the additive set",15,INK,True)
    text(cv,30,852,"Each bar gives the marginal PIP of one L2 candidate. All three columns use the same scale from 0 to 0.5.",12,SUB)
    rect(cv,30,803,804,31,PALE)
    text(cv,41,814,"Chr19 position (bp)",11,INK,True)
    x0 = [199,414,629]
    for m,x in zip(models,x0):
        text(cv,x,814,names[m],11,INK,True)
    for j,snp in enumerate(data.second):
        y=781-j*37
        coord=int(data.tracks["additive"][snp]["position"])
        lead=coord==8309181
        if lead:
            rect(cv,30,y-13,804,35,"#f7f2fa")
        text(cv,41,y,f"{coord:,}"+("   •  Lead" if lead else ""),12,purple if lead else INK,lead)
        for m,x in zip(models,x0):
            p=float(data.tracks[m][snp]["pip"])
            assert 0 <= p <= .5
            rect(cv,x,y,134,8,"#e6edef")
            if p>.0001:
                rect(cv,x,y,134*p/.5,8,BLUE if m=="additive" else purple)
            text(cv,x+194,y,f"{p:.3f}" if p>=.0001 else "<0.0001",11,INK,lead,"right")
        line(cv,30,y-13,834,y-13)
    text(cv,30,596,"The lead at 8,309,181 bp has PIP 0.408 under either Slider prior. Two nearby SNPs each have PIP above 0.22.",11.5,INK)
    text(cv,30,575,"The L2 association is better localized than L1, although no single L2 candidate accounts for half the posterior mass.",11.5,SUB)

    text(cv,30,531,"B    Association evidence and evidence for non-additivity",15,INK,True)
    text(cv,30,508,"The component LBF measures conditional association. The CS lfsr measures uncertainty about the sign of δ.",12,SUB)
    left=[41,208,285,361,440,523,603,693,817]
    headers=["Model","CS","SNPs","Purity","Lead PIP","CS δ","CS lfsr","Lead LBF","Component LBF"]
    rect(cv,30,462,804,29,PALE)
    for j,(x,s) in enumerate(zip(left,headers)):
        text(cv,x,472,s,10.5,INK,True,"right" if j else "left")
    order=sorted(data.components,key=lambda z:(z["cs"],models.index(z["model"])))
    for i,r in enumerate(order):
        y=440-32*i-(8 if i>=3 else 0)
        slider = r["model"]!="additive"
        values=[names[r["model"]],r["cs"],r["n_snps"],f'{float(r["purity"]):.3f}',f'{float(r["lead_pip"]):.3f}',
                f'{float(r["cs_delta_mean"]):+.3f}' if slider else "—",f'{float(r["cs_lfsr"]):.4f}' if slider else "—",
                f'{float(r["lead_lbf"]):.2f}',f'{float(r["component_lbf"]):.2f}']
        col=TEAL if r["cs"]=="L1" else purple
        for j,(x,s) in enumerate(zip(left,values)):
            text(cv,x,y,s,11.5,col if j==1 else INK,j==1,"right" if j else "left")
        line(cv,30,y-10,834,y-10)
    text(cv,30,272,"Only NPMLE L1 meets CS lfsr < 0.05. Its two highest-PIP SNPs tie, and only eight donors carry two copies at the displayed lead.",11,SUB)
    text(cv,30,253,"The displayed leads are 22,001 bp apart. The distance depends on which tied L1 SNP represents the set.",11,SUB)

    rect(cv,30,88,804,139,PALE)
    text(cv,43,201,"What changes in the matched analysis?",14,TEAL,True)
    d=[float(data.scores[m]["likelihood_difference"]) for m in models[1:]]
    text(cv,43,176,f"Regional 2ΔELL favours Slider under both priors (NPMLE {d[0]:+.2f}, unimodal {d[1]:+.2f}). SuSiE reports one set at any purity.",11.5)
    text(cv,43,155,"Slider retains 25 of the 27 original SNPs in L1 and reports a separate L2. Both L2 lfsrs exceed 0.3.",11.5)
    text(cv,43,134,"The extra set therefore survives a change of prior and removal of the purity threshold. The fits alone cannot tell us",11.5)
    text(cv,43,113,"whether allowing non-additivity at L1 was necessary to detect L2.",11.5)
    text(cv,30,63,"2ΔELL is twice the difference in expected log likelihood for the full region. It describes in-sample fit and has no calibrated test threshold here.",10,SUB)
    text(cv,30,44,"LBFs use natural logs. Each component averages over all candidate SNPs on the Bayes factor scale, conditional on the other fitted effects.",10,SUB)
    text(cv,30,18,"GRCh38    /    Targeted SuSiE refit 66191108    /    Archived Slider fits checked against 66173564    /    Original scan totals unchanged",9.5,SUB,True)
    cv.showPage()
