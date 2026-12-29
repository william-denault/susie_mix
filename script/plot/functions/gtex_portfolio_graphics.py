"""Print layouts for paired GTEx case studies. Coordinates are in points."""
from reportlab.lib.utils import simpleSplit
from gtex_case_graphics import (INK, SUB, GRID, TEAL, WARM, PALE, BLUE, PLUM, NEG, POS,
    rect, text, line, circle, genotype, guide, sign, plot_pip, case_colours, pip_key,
    target_mark, snp_colour)
from gtex_extension_graphics import lf
from gtex_model_table import model_table, score_label


def para(cv,x,y,w,body,size=12,leading=16,col=INK,bold=False):
    for s in simpleSplit(body,"Bold" if bold else "Regular",size,w):
        text(cv,x,y,s,size,col,bold,limit=w+.1)
        y-=leading
    return y


def header(cv,tag,title,subtitle,section):
    n=cv.getPageNumber()
    cv.bookmarkPage(tag)
    cv.addOutlineEntry(title,tag)
    rect(cv,0,1011,864,9,TEAL)
    text(cv,30,982,"GTEx v8      /      SuSiE Slider                              "+section.upper(),11,TEAL,True)
    text(cv,834,982,f"{n:02}    /    {cv.total}",11,SUB,True,"right")
    text(cv,30,944,title,25,INK,True,limit=800)
    text(cv,30,919,subtitle,12,SUB,limit=804)
    line(cv,30,904,834,904)


def footer(cv,label):
    line(cv,30,36,834,36)
    text(cv,30,17,label,9.7,SUB,limit=700)
    text(cv,834,17,"GRCh38",9.5,SUB,True,"right")
    cv.showPage()


def note(cv,y,label,detail,tint=TEAL):
    text(cv,30,y,label,11.5,tint,True,limit=131)
    return para(cv,170,y,660,detail,12.2,16)-11


def fmt(x):
    return "—" if not x else (">0.999" if float(x)>.9995 else f"{float(x):.3f}")


def case_page(cv,z,info,models,art,entry):
    gene,t=z["gene"],z["tissue"]
    tag,short,claim,caution=entry
    a=sorted([r for r in models if r["model"]=="additive"],key=lambda r:r["cs"])
    b=sorted([r for r in models if r["model"]=="npmle" and r["retained"]=="True"],key=lambda r:r["cs"])
    u=[r for r in models if r["model"]=="unimodal" and r["retained"]=="True"]
    for r in a+b:
        r["lead_dnase"]=r["lead_dnase"]=="True"
    n=z["rank"]
    score=score_label({m:z[m+"_D"] for m in ("npmle","unimodal")})
    header(cv,gene,f"{gene}   /   {t}",f'{z["donors"]} donors     |     NPMLE mass at |δ| > 0.3     {float(z["prior_pct"]):.2f}%     |     High-purity CSs   {z["additive"]} → {z["slider"]}     |     '+score,
           f"Case {int(n):02d}     /     {tag}")
    text(cv,30,879,"A    Regional PIPs",14,INK,True)
    pip_key(cv,879)
    tracks,boxes,stack=art
    colours=case_colours(b)
    hits=[[(r["cs"],r["lead_snp"],float(r["lead_pip"])) for r in part if r["retained"]=="True"] for part in (a,b)]
    plot_pip(cv,tracks,hits,info["tss"],z["lead_snp"].split("_")[0][3:],colours,b,base=725,height=94)
    bottom=model_table(cv,a,b,colours,top=677,max_depth=127)
    identical="same focal set" if z["same_members"]=="True" else f'{z["u_n_snps"]} SNPs in the focal set'
    line1=(f'Unimodal    /    {len(u)} high-purity CS'+('s' if len(u)!=1 else '')+
           f'    /    {identical}    /    same lead as NPMLE {z["cs"]}    /    PIP {fmt(z["u_lead_pip"])}     δ {sign(z["u_lead_delta_mean"])}     CS lfsr {lf(z["u_cs_lfsr"])}')
    text(cv,30,bottom-20,line1,11,TEAL,True,limit=804)
    text(cv,30,bottom-39,f'SNP-first MIX 018    /    {z["mix_sets"]} retained    /    PIP at focal SNP {fmt(z["mix_pip"])}',10.8,SUB)
    zeros=round(float(z["zero_fraction"])*int(z["donors"]))
    text(cv,834,bottom-39,f'{zeros} zero counts    /    largest printed stack {stack}    /    {int(z["min_markers"]):,} regional marks',10.8,SUB,align="right")
    title="Conditional normalized expression" if len(b)>1 else "Normalized expression"
    y=bottom-72
    text(cv,30,y,"B    "+title+" by Slider lead genotype",14,INK,True)
    text(cv,834,y,"Copies of the globally minor allele",10.5,SUB,align="right")
    for j,r in enumerate(b):
        w=804/len(b) if len(b)>1 else 520
        x=30+w*j if len(b)>1 else 170
        col=colours[1][r["cs"]]
        target_mark(cv,x+6,y-23,col,snp_colour(r))
        text(cv,x+18,y-27,r["cs"]+"    "+r["lead_snp"],11.6,col,True,limit=w-21)
        text(cv,x,y-44,"Lead δ  "+sign(r["lead_delta_mean"])+"     /     SNP lfsr  "+lf(r["lead_lfsr"]),10.5,SUB)
        guide(cv,genotype(cv,boxes[r["cs"]],x,237,w-7,y-289,len(b)>2,col))
    text(cv,432,195,"Diamonds show group means. The open circle marks the additive midpoint."+
         (" Other Slider leads are adjusted out." if len(b)>1 else ""),10.5,SUB,align="center")
    rect(cv,30,154,804,28,PALE)
    text(cv,41,163,short,13.2,TEAL,True,limit=780)
    y=note(cv,136,"Interpretation",claim)
    y=note(cv,y,"Main limitation",caution,WARM)
    assert y>=28,(gene,y)
    footer(cv,f'Focal {z["cs"]}   /   Heterozygote minus midpoint     Mean {float(z["display_mean_gap"]):+.2f}     Median {float(z["display_median_gap"]):+.2f}     Smallest absolute mean gap after one deletion {float(z["display_min_oriented_gap"]):.2f}')


def profile_page(cv,z,panels,rows,caption):
    g=z["gene"]
    a=sorted([r for r in rows if r["method"]=="npmle"],key=lambda r:-abs(float(r["delta_mean"])))
    u={r["tissue"]:r for r in rows if r["method"]=="unimodal"}
    assert {r["tissue"] for r in a}==u.keys() and all(r["status"]=="ok" for r in rows)
    calls=lambda rr:sum(float(r["lfsr"])<.05 for r in rr)
    header(cv,g+"-profile",g+"   /   The same SNP across tissues",
           f'{z["lead_snp"]}    |    SNP lfsr < 0.05 in {calls(a)} of {len(a)} member tissues under NPMLE and {calls(u.values())} of {len(u)} under unimodal',
           "Case "+z["rank"].zfill(2)+"     /     Tissue comparison")
    text(cv,30,878,"A    Expression by copies of "+z["lead_snp"][-1],14,INK,True)
    text(cv,834,878,"Selected leading tissues in descending |NPMLE δ|",11,SUB,align="right")
    panels.sort(key=lambda x:-abs(float(x[0]["lead_delta_mean"])))
    w=804/len(panels)
    for j,(r,b) in enumerate(panels):
        x=30+w*j
        xx=x+w/2
        col=POS if float(r["lead_delta_mean"])>0 else NEG
        text(cv,xx,850,r["tissue"],12.5,INK,True,"center")
        text(cv,xx,832,"δ "+sign(r["lead_delta_mean"])+"    /    PIP "+fmt(r["lead_pip"]),10.4,col,True,"center")
        guide(cv,genotype(cv,b,x,662,w-5,163,True,col))
        text(cv,xx,620,"2ΔELL "+f'{float(r["D"]):+.2f}',10,SUB,False,"center")
    text(cv,30,593,"B    All estimable high-purity member tissues",14,INK,True)
    text(cv,834,593,"Filled points have SNP lfsr < 0.05. Bars show 95% posterior intervals.",10.5,SUB,align="right")
    def axis(v):
        return 419+155*float(v)
    top=535
    step=min(22,414/len(a))
    for x,lab in [(30,"Tissue"),(166,"n"),(211,"n₂"),(251,"Tail"),(623,"PIP"),(679,"Lead"),(747,"δ N"),(825,"δ U")]:
        text(cv,x,562,lab.replace("₂","2"),10.5,SUB,True,"left" if x==30 else "right")
    for v in [-1,-.5,0,.5,1]:
        x=axis(v)
        text(cv,x,562,f"{v:g}",10,SUB,False,"center")
        line(cv,x,554,x,top-step*(len(a)-1)-8,GRID if v else SUB,1 if not v else .5)
    for j,r in enumerate(a):
        y=top-step*j
        other=u[r["tissue"]]
        assert all(r[f]==other[f] for f in ("n0","n1","n2","snp"))
        text(cv,30,y,r["tissue"],10.3,INK,r["tissue"] in {q[0]["tissue"] for q in panels})
        for x,lab in [(166,r["donors"]),(211,r["n2"]),(251,f'{float(r["npmle_pct"]):.1f}%'),(623,fmt(r["pip"])),(679,"Yes" if r["lead"]=="TRUE" else "No")]:
            text(cv,x,y,lab,10.2,SUB,align="right")
        for h,z0,col,x in [(y+6,r,TEAL,747),(y,other,PLUM,825)]:
            sig=float(z0["lfsr"])<.05
            line(cv,axis(z0["delta_lo"]),h,axis(z0["delta_hi"]),h,col,1.25)
            circle(cv,axis(z0["delta_mean"]),h,2.6,col if sig else "#ffffff",col,.9)
            text(cv,x,y,sign(z0["delta_mean"]),10.5,col,sig,"right")
    text(cv,30,112,"NPMLE appears above in teal (N), unimodal below in purple (U). Tail, PIP and lead status use NPMLE. n2 counts two-copy donors.",10.3,SUB)
    y=para(cv,30,88,804,caption,12,16)
    assert y>=38,(g,y)
    footer(cv,"Tissues may share donors. Regional 2ΔELL compares NPMLE with SuSiE 1.0. Intervals condition on the indicated SNP.")
