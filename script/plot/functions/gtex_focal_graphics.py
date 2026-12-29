"""L1TD1 cross-tissue review, drawn from focal_loci.py and archived log BFs."""
import csv
import math

from gtex_case_graphics import (
    BLUE, CS_PALETTE, GRID, INK, PALE, POS, SUB, TEAL, W, H,
    circle, fonts, line, pos, pval, rect, sign, text,
)


def _read(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        return [r for r in csv.DictReader(fp) if r["gene"] == "L1TD1"]


def _key(r):
    return r["model"], r["tissue"], r["cs"]


def _index(rows):
    result = {_key(r): r for r in rows}
    if len(result) != len(rows):
        raise ValueError("Repeated L1TD1 model, tissue and component")
    return result


def _log_bfs(z, saved):
    r = saved.get(_key(z))
    if r is None:
        return ["—", "—"]
    if (any(z[k] != r[k] for k in ("component", "lead_snp", "n_snps"))
            or any(abs(float(r[k])-float(z[k])) > 1e-7 for k in ("lead_pip", "purity"))):
        raise ValueError(f"Inconsistent saved component at {_key(z)}")
    out = []
    for k in ("component_lbf", "lead_lbf"):
        v = r[k]
        if v in ("", "NA"):
            out.append("—")
        elif math.isfinite(float(v)):
            out.append(f"{float(v):.2f}")
        else:
            raise ValueError(f"Non-finite {k} at {_key(z)}")
    return out


def _primary(cv, profile, saved, scores):
    pairs = _index(profile)
    main = sorted((r for r in profile if r["model"] == "npmle"),
                  key=lambda z: -float(z["lead_delta_mean"]))
    assert len(main) == 9 and len(profile) == 18
    assert all(z["n_snps"] == "1" and z["lead_snp"] == "chr1_62195833_G_A_b38_G"
               and float(z["lead_delta_mean"]) > 0 for z in profile)
    has_bf = any(_log_bfs(z,saved)[0] != "—" for z in main)
    text(cv, 30, 880, "A    The same SNP leads a singleton set in nine tissues", 15, INK, True)
    text(cv, 30, 858, "Both priors identify a positive departure in skin, blood vessel, adipose tissue and breast at SNP lfsr < 0.05.", 11.6)
    text(cv, 30, 839, "Each genotype group in these four tissues contains at least 60 donors. Tissue samples may share donors.", 11.6)
    rect(cv, 30, 782, 804, 41, PALE)
    for x, label, color in [(338, "Posterior mean δ", INK), (503, "NPMLE", TEAL),
                            (624, "Unimodal", BLUE), (752, "Slider NPMLE", INK)]:
        text(cv, x, 808, label, 10.5, color, True, "center")
    cols = [38, 171, 218, 489, 543, 607, 657, 747, 823]
    for i, (x, label) in enumerate(zip(cols, ["Tissue", "n", "n2", "δ", "lfsr", "δ", "lfsr", "Comp. LBF" if has_bf else "Zero reads", "2ΔELL"])):
        color = TEAL if i in (3,4) else BLUE if i in (5,6) else INK
        text(cv, x, 789, label, 10.5, color, True, "right" if i else "left")

    def scale(v):
        if not 0 <= v <= .35:
            raise ValueError("L1TD1 estimate outside the plotted range")
        return 241 + v * 558

    for j in range(9):
        y = 765 - 25*j
        if j < 4:
            rect(cv, 30, y-9, 804, 25, "#f4f9f8")
        line(cv, 30, y-9, 834, y-9)
    for tick in (0, .1, .2, .3):
        x = scale(tick)
        text(cv, x, 789, f"{tick:.1f}", 10, SUB, False, "center")
        line(cv, x, 556, x, 782, GRID)
    for j, z in enumerate(main):
        y = 765 - 25*j
        unimodal = pairs["unimodal", z["tissue"], z["cs"]]
        assert all(z[k] == unimodal[k] for k in ("lead_n0", "lead_n1", "lead_n2"))
        for i, key in enumerate(("tissue", "n", "lead_n2")):
            text(cv, cols[i], y, z[key], 11, INK, i == 0 and j < 4, "right" if i else "left")
        for k, (row, col) in enumerate(((z,TEAL), (unimodal,BLUE))):
            d, f = float(row["lead_delta_mean"]), float(row["lead_lfsr"])
            call = f < .05
            assert call == (j < 4)
            yy = y + 7.5 - 8*k
            line(cv, scale(0), yy, scale(d), yy, col, 1.1)
            circle(cv, scale(d), yy, 2.9, col if call else "#ffffff", col, 1.15)
            text(cv, cols[3+2*k], y, sign(d), 11, col, call, "right")
            text(cv, cols[4+2*k], y, pval(f), 11, col, call, "right")
        value = _log_bfs(z, saved)[0] if has_bf else f"{100*float(z['zero_fraction']):.1f}%"
        text(cv, 747, y, value, 11, INK, False, "right")
        score=scores["L1TD1",z["tissue"]]["npmle"]
        text(cv, 823, y, f"{score:+.2f}".replace("-","−"), 11, INK, False, "right")
    text(cv, 30, 537, "Filled circles indicate SNP lfsr < 0.05. Open circles show the other estimates. n2 counts donors with two copies of G.", 10.5, SUB)


def _overlap(r, additive):
    own = set(r["members"].split(";"))
    for a in additive:
        if a["tissue"] != r["tissue"]:
            continue
        other = set(a["members"].split(";"))
        if own == other and a["high_purity"] == "TRUE":
            return "Identical"
        if own & other:
            assert r["tissue"] == "Lung" and own < other and a["high_purity"] == "FALSE"
            return "Low purity"
    return "None"


def _sets(cv, components, saved):
    tissues = [("Blood Vessel",3), ("Breast",3), ("Salivary Gland",2), ("Lung",1)]
    sets = [z for z in components if z["model"] == "npmle" and z["high_purity"] == "TRUE"
            and z["tissue"] in dict(tissues)]
    has_bf = any(_log_bfs(z, saved) != ["—","—"] for z in sets)
    text(cv, 30, 500, "B    Which sets account for the increase in each tissue?", 15, INK, True)
    text(cv, 30, 479, "Each row is a high-purity NPMLE set. Overlap compares its SNPs with all reported SuSiE 1.0 sets in that tissue.", 11.3)
    if has_bf:
        detail = "The two LBF columns measure conditional association. CS δ and its lfsr describe the departure from additivity."
        cols = [38, 161, 249, 296, 342, 389, 473, 542, 628, 702, 823]
        heads = ["Tissue", "CS", "Lead (bp)", "SNPs", "n2", "PIP", "CS δ", "CS lfsr", "Comp. LBF", "Lead LBF", "Overlap"]
        note = "A dash marks an unavailable log BF. Component BFs average over candidate variants. Lead BFs refer to the displayed SNP."
    else:
        detail = "The columns n0, n1 and n2 count donors by genotype at each lead. CS δ and its lfsr describe the departure from additivity."
        cols = [38, 161, 249, 296, 347, 398, 449, 508, 596, 681, 823]
        heads = ["Tissue", "CS", "Lead (bp)", "SNPs", "n0", "n1", "n2", "PIP", "CS δ", "CS lfsr", "Overlap"]
        note = "Log Bayes factors were unavailable for these sets. PIP gives the posterior inclusion probability of the displayed lead."
    text(cv, 30, 460, detail, 11.3)
    rect(cv, 30, 420, 804, 23, PALE)
    for i, label in enumerate(heads):
        text(cv, cols[i], 427, label, 10.4, INK, True, "right" if i else "left")
    additive = [z for z in components if z["model"] == "additive"]
    y = 401
    for tissue, n in tissues:
        items = sorted((z for z in sets if z["tissue"] == tissue),
                       key=lambda z:int(z["component"]))
        assert len(items) == n
        for j, z in enumerate(items):
            forced = float(z["cs_forced_mass"]) == 1
            call = float(z["cs_lfsr"]) < .05
            overlap = _overlap(z, additive)
            assert not call or overlap == "Identical"
            if call:
                rect(cv, 30, y-8, 804, 23, "#f4f9f8")
            values = [tissue if not j else "", z["cs"],
                      f"{pos(z['lead_snp']):,}" + ("*" if z["lead_tied"]=="TRUE" else ""),
                      z["n_snps"], *([] if has_bf else [z["lead_n0"],z["lead_n1"]]),
                      z["lead_n2"], f"{float(z['lead_pip']):.3f}",
                      "Fixed 0" if forced else sign(z["cs_delta_mean"]),
                      "n/a" if forced else pval(z["cs_lfsr"]),
                      *(_log_bfs(z,saved) if has_bf else []), overlap]
            for i, v in enumerate(values):
                col = INK
                if i == 1:
                    col = CS_PALETTE[j]
                elif heads[i] in ("CS δ","CS lfsr"):
                    col = SUB if forced else POS if call else INK
                elif i == 10 and overlap == "Identical":
                    col = TEAL
                text(cv, cols[i], y, v, 10.8, col, i in (0,1) or (heads[i] in ("CS δ","CS lfsr") and call),
                     "right" if i else "left")
            line(cv, 30, y-8, 834, y-8, GRID if j+1 < n else "#a6bec2")
            y -= 23
        y -= 5
    text(cv, 30, 166, "* Tied lead. Here n2 counts two-copy donors at the displayed lead. Fixed 0 means δ was fixed throughout the set.", 10.5, SUB)
    text(cv, 30, 148, "Identical sets contain the same SNPs. The lung set is a subset of a low-purity SuSiE set. None means there is no shared SNP.", 10.5, SUB)
    text(cv, 30, 130, note, 10.5, SUB)


def l1td1_page(cv, focal, evidence, scores):
    """Draw and advance one page on a reportlab 864 × 1020 pt canvas."""
    assert tuple(cv._pagesize) == (W,H)
    fonts()
    profile = _read(focal / "l1td1_shared.csv")
    components = _read(focal / "components.csv")
    saved = _index(_read(evidence))
    title = "L1TD1   /   Across tissues"
    n = cv.getPageNumber()
    bookmark = f"l1td1-profile-{n}"
    cv.bookmarkPage(bookmark)
    cv.addOutlineEntry(title, bookmark)
    text(cv, 30, 988, "GTEx v8     /     SLIDER     /     CROSS-TISSUE COMPARISON", 10, TEAL, True)
    text(cv, 834, 988, f"{n:02d}   /   {getattr(cv,'total',n):02d}", 11, SUB, True, "right")
    text(cv, 30, 951, title, 24, INK, True)
    text(cv, 30, 925, "chr1:62,195,833     /     Counted allele G     /     9 singleton leads     /     4 tissues with SNP lfsr < 0.05 under both priors", 12, SUB)
    line(cv, 30, 907, 834, 907)
    _primary(cv, profile, saved, scores)
    _sets(cv, components, saved)
    vessel = {z["cs"]:z for z in components if z["model"]=="npmle" and z["tissue"]=="Blood Vessel"}
    gap = abs(pos(vessel["L1"]["lead_snp"]) - pos(vessel["L3"]["lead_snp"]))
    assert gap == 75620 and vessel["L3"]["lead_n2"] == "5" and pval(vessel["L3"]["cs_lfsr"]) == "0.517"
    rect(cv, 30, 32, 804, 83, PALE)
    text(cv, 41, 95, "Two tissues gain one set in different ways", 13, TEAL, True)
    text(cv, 41, 76, "In blood vessel, Slider retains both SuSiE sets and adds a third set 75,620 bp from the primary lead.", 11)
    text(cv, 41, 59, "In breast, Slider retains the primary singleton and replaces the second singleton with two disjoint sets.", 11)
    text(cv, 41, 42, "In both tissues, only the shared primary singleton shows a detectable departure from additivity at CS lfsr < 0.05.", 11)
    scale = "LBF uses natural logs." if saved else "Zero reads refers to raw counts."
    text(cv, 30, 14, f"GRCh38    /    Purity > 0.50    /    {scale}    /    2ΔELL = twice the change in expected log likelihood versus SuSiE 1.0 for the full region.", 9, SUB)
    cv.showPage()


def breast_page(cv, focal, evidence, scores):
    """Show the exact members of the breast sets, then track the recurrent set."""
    rows = _read(focal / "components.csv")
    saved = _index(_read(evidence))
    breast = {(z["model"],z["cs"]):z for z in rows if z["tissue"]=="Breast"}
    models = ("additive","npmle","unimodal")
    names = ("SuSiE 1.0","Slider NPMLE","Slider unimodal")
    def members(z):
        return frozenset(z["members"].split(";"))
    order = [(m,c) for m in models for c in ("L1","L2","L3") if (m,c) in breast]
    assert len(breast)==len(order)==8
    assert all(z["n"]=="269" and z["high_purity"]=="TRUE" for z in breast.values())
    assert all(members(breast["npmle",c])==members(breast["unimodal",c]) for c in ("L1","L2","L3"))
    primary, second, third = [members(breast["npmle",c]) for c in ("L1","L2","L3")]
    assert primary==members(breast["additive","L1"])
    unique = sorted(set.union(*(set(members(z)) for z in breast.values())),key=pos)
    assert (len(primary),len(second),len(third),len(unique))==(1,3,4,9)
    assert len(members(breast["additive","L2"]))==1
    assert all(breast[m,"L2"]["cs_forced_mass"]=="1" and breast[m,"L2"]["lead_n2"]=="0"
               and float(breast[m,"L1"]["cs_lfsr"]) < .05 for m in models[1:])
    text(cv,30,988,"GTEx v8     /     SLIDER     /     CREDIBLE SET MEMBERSHIP",10,TEAL,True)
    text(cv,834,988,f"03   /   {cv.total:02d}",11,SUB,True,"right")
    text(cv,30,951,"L1TD1   /   Breast",24,INK,True)
    from gtex_model_table import score_label
    text(cv,30,925,"269 donors    |    High-purity sets    2 → 3 under both priors    |    "+score_label(scores["L1TD1","Breast"]),12,SUB)
    line(cv,30,907,834,907)
    text(cv,30,879,"A    Both Slider priors retain the first singleton and replace the second",15,INK,True)
    text(cv,30,855,"Each column is a distinct SNP, ordered by position on chromosome 1. Spacing is uniform. Circles indicate membership.",11.5)
    text(cv,30,834,"A filled circle marks the reported lead. The asterisk indicates a tie. The three Slider L2 SNPs all have δ fixed at zero.",11.5)
    rect(cv,30,767,804,48,PALE)
    text(cv,344,797,"Position in bp after 62,000,000  (GRCh38)",10.5,SUB,True,"center")
    xs = [176+i*42 for i in range(len(unique))]
    for x,s in zip(xs,unique):
        text(cv,x,775,f"{pos(s)-62000000:,}",9.3,INK,True,"center")
        line(cv,x,767,x,522)
    for x,label in [(38,"Fit"),(131,"CS"),(568,"PIP"),(630,"LBF"),(694,"LBF"),(754,"n2"),(821,"lfsr")]:
        text(cv,x,775,label,10.5,INK,True,"left" if x<160 else "right")
    for x,label in [(568,"Lead"),(630,"Comp."),(694,"Lead"),(821,"CS δ")]:
        text(cv,x,797,label,10.5,SUB,True,"right")
    for j,(m,c) in enumerate(order):
        z=breast[m,c]
        colour = SUB if (m,c)==("additive","L2") else CS_PALETTE[int(c[1])-1]
        y=746-j*30
        if c=="L1":
            text(cv,38,y,names[models.index(m)],10.8,INK,True)
        text(cv,131,y,c+("*" if z["lead_tied"]=="TRUE" else ""),11,colour,True)
        for x,s in zip(xs,unique):
            if s in members(z):
                circle(cv,x,y+4,5.2,colour if s==z["lead_snp"] else "#ffffff",colour,1.6)
        bf=_log_bfs(z,saved)
        assert "—" not in bf
        lf="—" if m=="additive" else "Fixed" if z["cs_forced_mass"]=="1" else pval(z["cs_lfsr"])
        for x,v in zip((568,630,694,754,821),(f"{float(z['lead_pip']):.3f}",*bf,z["lead_n2"] or "—",lf)):
            text(cv,x,y,v,11,colour if x==821 and c=="L1" and m!="additive" else INK,x==630,"right")
        line(cv,30,y-10,834,y-10,"#a6bec2" if j in (1,4,7) else GRID)
    text(cv,30,500,"Component LBF averages the Bayes factor over candidate SNPs before taking the natural log. The lead LBF uses one SNP.",10.7,SUB)
    text(cv,30,481,"n2 counts two-copy donors at the displayed Slider lead. The additive model has no δ parameter.",10.7,SUB)
    text(cv,30,443,"B    The same four SNPs form a Slider set in seven tissues",15,INK,True)
    text(cv,30,420,"Rows follow the four SNPs in breast L3. A set label indicates an exact match. The lead and its PIP can differ by tissue.",11.3)
    matched = {(r["tissue"],r["model"]):r for r in rows if members(r)==third and r["high_purity"]=="TRUE"}
    tissues = ["Breast","Blood","Esophagus","Heart","Muscle","Lung","Salivary Gland"]
    assert set(matched)=={(t,m) for t in tissues for m in models if m!="additive" or t in tissues[1:5]}
    rect(cv,30,362,804,42,PALE)
    cols = (38,185,290,374,460,588,668,745,820)
    text(cv,330,388,"Exact four-SNP set",10,SUB,True,"center")
    text(cv,675,388,"Slider NPMLE",10,SUB,True,"center")
    for x,v in zip(cols,("Tissue","Donors","SuSiE 1.0","NPMLE","Unimodal","Lead (bp)","Lead PIP","n2","CS lfsr")):
        text(cv,x,369,v,10.5,INK,True,"left" if x==38 else "right")
    for j,t in enumerate(tissues):
        z=matched[t,"npmle"]
        y=341-j*27
        lf="Fixed" if z["cs_forced_mass"]=="1" else pval(z["cs_lfsr"])
        values=(t,z["n"],*(matched.get((t,m),{}).get("cs","—") for m in models),
                f"{pos(z['lead_snp']):,}"+("*" if z["lead_tied"]=="TRUE" else ""),
                f"{float(z['lead_pip']):.3f}",z["lead_n2"],lf)
        for x,v in zip(cols,values):
            text(cv,x,y,v,11,CS_PALETTE[2] if x in cols[2:5] and v!="—" else INK,j==0,"left" if x==38 else "right")
        line(cv,30,y-8,834,y-8)
    text(cv,30,149,"A dash in the SuSiE column means no identical high-purity set. In lung, a low-purity SuSiE set contains all four SNPs.",10.5,SUB)
    rect(cv,30,32,804,96,PALE)
    text(cv,41,104,"The recurring association and the departure from additivity involve different sets",13,TEAL,True)
    text(cv,41,82,"In breast, both priors support association at L3, but neither resolves the sign of δ. Only the shared L1 passes CS lfsr < 0.05.",11)
    text(cv,41,61,"Four other tissues recover the exact L3 set even under additive SuSiE. Donors can contribute to more than one tissue.",11)
    text(cv,41,42,"These comparisons do not establish that modelling δ at L1 caused the change in the other sets.",11)
    text(cv,30,14,"GRCh38    /    Purity > 0.50    /    2ΔELL = twice the change in expected log likelihood versus SuSiE 1.0.    /    Component labels are specific to each fit.",9,SUB)
    cv.showPage()
