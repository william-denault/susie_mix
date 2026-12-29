"""CYP4F11. Two summary pages for the existing regional casebook."""
from gtex_case_graphics import INK, SUB, PALE, TEAL, BLUE, PLUM, GOLD, GRID, line, rect, text, circle
from reportlab.lib.colors import HexColor

A,B,C=15934939,15917047,15941423
def bp(snp):return int(snp.split("_")[1])
def pip(p): return ">0.999" if float(p)>.9995 else f"{float(p):.3f}"
def lfsr(p):return "<0.001" if float(p)<.001 else f"{float(p):.3f}"
def val(p):return f"{float(p):+.3f}".replace("-","−")

def heading(cv,page,title,desc):
    text(cv,30,986,"GTEx v8     /     CYP4F11     /     CHROMOSOME 19     /     GRCh38",10,TEAL,True)
    text(cv,834,986,f"0{page}   /   05",11,SUB,True,"right")
    text(cv,30,945,title,23,INK,True,limit=804)
    text(cv,30,917,desc,12.5,SUB,limit=804)
    line(cv,30,899,834,899)

def membership(cv,focus,pips,overlap,score):
    heading(cv,1,"Two signals recur across tissues at CYP4F11",
        "One SNP shows a consistent departure from additivity. Another leads an extra set in thyroid and adrenal gland.")
    text(cv,30,870,"A    Which variants are shared?",15,INK,True)
    text(cv,834,870,"Circle   Member      /      Diamond   Lead",10.5,SUB,False,"right")
    rows={(v['tissue'],v['model'],v['cs']):v for v in focus}
    t,h,s="Thyroid","Adrenal Gland","Small Intestine"
    # All members across plotted sets on one physical axis. No span imputation.
    coords=lambda i: 240+466*(i-15880000)/90000
    for j in range(5):
        x=coords(15880000+j*20000)
        line(cv,x,503,x,810,GRID)
        text(cv,x,450,f"{15.88+.02*j:.2f}",10,SUB,False,"center")
    text(cv,710,450,"Mb",10,SUB,False,"right")
    text(cv,766,833,"SNPs",10,SUB,True,"right")
    text(cv,831,833,"Lead PIP",10,SUB,True,"right")
    for pos,col,tag in [(A,TEAL,"15,934,939"),(B,PLUM,"15,917,047"),(C,PLUM,"15,941,423")]:
        x=coords(pos)
        line(cv,x,503,x,818,col,.8,[3,3])
        shift={A:-24,B:-10,C:18}[pos]
        line(cv,x,818,x+shift,828,col,.8)
        text(cv,x+shift,833,tag,10,col,True,"center")
    def points(tissue,y,models):
        text(cv,30,y+19,tissue,11.8,INK,True)
        for i,(m,c,col) in enumerate(models):
            r=rows[tissue,m,c]
            yy=y-22*i
            text(cv,45,yy-3.5,{"additive":"SuSiE 1.0","npmle":"Slider NPMLE","mix":"Collapsed MIX"}[m],11,SUB)
            text(cv,176,yy-3.5,c,11,col,True)
            line(cv,239,yy,710,yy,"#e7eef1",.7)
            for snp in r["members"].split(";"):
                x=coords(bp(snp))
                assert 239<=x<=710
                circle(cv,x,yy,3.1,"#ffffff",col,1.2)
            x=coords(bp(r["lead_snp"]))
            cv.saveState()
            cv.translate(x,yy)
            cv.rotate(45)
            rect(cv,-4,-4,8,8,col)
            cv.restoreState()
            text(cv,766,yy-3.7,r["n_snps"],11,INK,False,"right")
            text(cv,831,yy-3.7,pip(r["lead_pip"]),11,INK,False,"right")
    points(t,790,[("additive","L1",SUB),("additive","L2",BLUE),
                   ("npmle","L1",SUB),("npmle","L2",TEAL),("npmle","L3",PLUM)])
    points(h,661,[("additive","L1",BLUE),("npmle","L1",TEAL),("npmle","L2",PLUM),("mix","L2",GOLD)])
    points(s,555,[("additive","L1",BLUE),("npmle","L1",TEAL)])
    text(cv,30,475,"Only L2 is shown for adrenal MIX.",9.5,SUB)
    assert all(any(z["tissue"]==tissue and z["model"]=="additive" and z["adrenal_model"]=="npmle" and
                   z["contains_15917047"]==z["contains_15941423"]=="TRUE" for z in overlap)
               for tissue in ("Lung","Skin"))
    text(cv,239,475,"Both thyroid Slider L3 SNPs also occur together in SuSiE 1.0 sets in lung and skin.",10,INK)
    text(cv,30,430,"All SuSiE 1.0 and Slider NPMLE sets are shown. Labels and colours are local to each panel. Positions can coincide at this scale.",10,SUB)
    text(cv,30,393,"B    Adrenal Slider L2 contains both thyroid Slider L3 variants",15,INK,True)
    text(cv,30,370,"Adrenal L2 has 25 SNPs under NPMLE and 27 under the unimodal prior. The same two thyroid SNPs occur in both sets.",12,SUB)
    rect(cv,30,325,804,29,PALE)
    for x,label in [(42,"Thyroid comparator"),(327,"Set size"),(511,"Shared with adrenal L2"),(700,"Same lead"),(822,"Jaccard")]:
        text(cv,x,335,label,11,INK,True,"left" if x==42 else "right")
    for j,(model,c) in enumerate([("additive","L1"),("additive","L2"),("npmle","L3")]):
        r,=[z for z in overlap if z["adrenal_model"]=="npmle" and z["tissue"]==t and z["model"]==model and z["cs"]==c]
        y=305-j*25
        col=PLUM if model=="npmle" else INK
        text(cv,42,y,("Slider NPMLE   " if model=="npmle" else "SuSiE 1.0   ")+c,11.5,col,True)
        for x,v in zip((327,511,700,822),[r["n_snps"],r["common"],"Yes" if r["same_lead"]=="TRUE" else "No",f'{float(r["jaccard"]):.2f}']):
            text(cv,x,y,v,11.5,col,False,"right")
        line(cv,30,y-8,834,y-8)
    text(cv,30,224,"The two thyroid variants are a strict subset of adrenal L2. Its broader membership explains the low Jaccard index.",11.3,INK)
    text(cv,30,204,"Adrenal collapsed MIX L2 instead contains all ten SNPs from thyroid SuSiE L1 and shares its lead at 15,912,306 bp.",11.3,INK)
    assert [round(float(next(r["likelihood_difference"] for r in score if r["method"]=="npmle" and
                         r["tissue"]==tissue)),2) for tissue in (t,h,s)]==[95.42,51.22,13.88]
    # These contrasts guard the interpretation of the two signals.
    a,=[z for z in pips if z["tissue"]==t and bp(z["snp"])==A]
    assert pip(a["additive_pip"])=="0.300" and pip(a["pip"])=="0.010"
    assert rows[h,"npmle","L2"]["lead_n2"]=="4" and rows[h,"npmle","L2"]["lead_delta_forced"]=="TRUE"
    assert rows[t,"npmle","L1"]["n_dup"]=="1"
    rect(cv,30,61,804,124,PALE)
    text(cv,42,161,"15,934,939 bp    /    Non-additivity and a shift in SNP priority",12.5,TEAL,True)
    text(cv,42,141,"In thyroid this SNP has PIP 0.300 under SuSiE 1.0, 0.010 under collapsed MIX and >0.999 under Slider NPMLE.",11.5)
    text(cv,42,123,"In small intestine, 6 of 27 candidates remain. Minimum |r| rises from 0.497 to 0.838, crossing the 0.50 threshold.",11.5)
    text(cv,42,98,"15,917,047 bp    /    Additional association",12.5,PLUM,True)
    text(cv,42,79,"Thyroid lead δ is +0.166 (lfsr 0.175). Adrenal δ was fixed at zero because only four donors carried two copies.",11.5)
    text(cv,30,39,"Neither focal Slider set overlaps segmental duplications. Thyroid L1 expands from 10 to 23 SNPs, one in a duplication.",10,SUB)
    text(cv,30,20,"Exact SNP overlap does not establish shared causality. Regional fit comparisons use matching sample counts, with donor IDs unavailable.",10,SUB)
    cv.showPage()

def sharing(cv,rows):
    heading(cv,2,"The same lead has negative δ in all 20 tissues",
            "CYP4F11    /    chr19:15,934,939 G>A    /    G counted throughout    /    High-purity sets with this lead under both priors")
    s=sorted([r for r in rows if r["method"]=="npmle"],key=lambda r:float(r["delta_mean"]))
    u={r["tissue"]:r for r in rows if r["method"]=="unimodal"}
    assert len(s)==len(u)==20 and {r['tissue'] for r in s}==set(u)
    for x,number,cap in [(30,"20 / 20","Negative β and δ under NPMLE"),(310,"13 / 20","NPMLE SNP lfsr < 0.05"),(584,"14 / 20","Unimodal SNP lfsr < 0.05")]:
        text(cv,x,858,number,20,TEAL,True)
        text(cv,x,836,cap,11,SUB)
    rect(cv,30,781,804,36,PALE)
    for x,v in [(38,"Tissue"),(168,"n"),(228,"PIP"),(284,"β"),(440,"NPMLE δ and 95% interval"),(613,"δ"),(683,"lfsr"),(762,"δ"),(827,"lfsr")]:
        text(cv,x,792,v,10.6,INK,True,"left" if x==38 else "center" if x==440 else "right")
    text(cv,647,807,"NPMLE",9,TEAL,True,"center")
    text(cv,781,807,"Unimodal",9,BLUE,True,"center")
    x=lambda d:305+(float(d)+1)*212
    for i,r in enumerate(s):
        yy=761-28*i
        v=u[r["tissue"]]
        if r["tissue"] in ("Thyroid","Adrenal Gland","Small Intestine"):
            rect(cv,30,yy-10,804,27,"#edf6f6")
        line(cv,30,yy-10,834,yy-10,"#e7eef1")
        text(cv,38,yy-1,r["tissue"],11,INK,True)
        for xx,n in [(168,r["donors"]),(228,pip(r["pip"])),(284,val(r["npmle_beta"]))]:
            text(cv,xx,yy-1,n,10.7,INK,False,"right")
        for xx,row,col in [(613,r,TEAL),(762,v,BLUE)]:
            hit=float(row["lfsr"])<.05
            text(cv,xx,yy-1,val(row["delta_mean"]),11,col,hit,"right")
            text(cv,xx+70 if xx==613 else xx+65,yy-1,lfsr(row["lfsr"]),10.8,col if hit else SUB,hit,"right")
        line(cv,x(r["delta_lo"]),yy+3,x(r["delta_hi"]),yy+3,TEAL,1.25)
        for key in ["delta_lo","delta_hi"]:
            xx=x(r[key])
            line(cv,xx,yy,xx,yy+6,TEAL,1.1)
        circle(cv,x(r["delta_mean"]),yy+3,3.6,TEAL if float(r["lfsr"])<.05 else "#ffffff",TEAL,1.2)
    for d in [-1,-.75,-.5,-.25,0,.25]:
        xx=x(d)
        line(cv,xx,219,xx,781,SUB if d==0 else "#cbdadb",.75 if d==0 else .35,[2,3])
        text(cv,xx,201,str(d).replace("-","−"),10,SUB,False,"center")
    text(cv,30,175,"PIP and β use NPMLE. Filled points and bold values mark SNP lfsr < 0.05. Shading identifies the tissues shown on pages 3–5.",10.8,SUB)
    rect(cv,30,59,804,95,PALE)
    text(cv,42,131,"The direction has an allele-invariant interpretation",13,TEAL,True)
    text(cv,42,109,"When β and δ are both negative, the fitted heterozygote mean lies above the midpoint of the homozygote means.",11.6)
    text(cv,42,90,"The product βδ gives this departure on the normalized scale. Either allele coding gives the same sign for the product.",11.6)
    text(cv,42,71,"These estimates are conditional on the same SNP leading a set. Tissues may share donors.",11.6)
    text(cv,30,34,"Intervals summarize the SNP posterior. Tissue counts describe recurrence within GTEx and cannot be interpreted as independent replications.",10,SUB)
    cv.showPage()
