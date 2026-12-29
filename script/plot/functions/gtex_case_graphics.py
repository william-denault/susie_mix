"""Replot the marks in the fixed 12 x 11 inch GTEx R export on shared axes.

Use printed axes to rescale vector marks for display only. Genomic distances,
probabilities, counts and all inference come from numerical tables.
"""
import re
from collections import Counter
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path

INK, SUB, GRID = "#142f42", "#455f70", "#d9e4e7"
TEAL, BLUE, PLUM, GOLD = "#00776d", "#275887", "#80418c", "#ae591c"
WARM, PALE = "#9c3a52", "#eff7f6"
W,H=864,1020

# The archived R plot assigns rings in printed CS order (not L-number
# order). The original centres encode SNP-level posterior sign calls.
NEG,POS,UNCALLED="#2166AC","#C33F28","#183247"
SNP_RGB={b"0.129 0.400 0.675":NEG,b"0.765 0.247 0.157":POS,b"0.094 0.196 0.278":UNCALLED}
CS_PALETTE=(TEAL,"#923797","#AE6600","#3955A6","#5A7717","#AC4569","#487D91")
RGB=re.compile(rb"([\d.]+ [\d.]+ [\d.]+) (scn|SCN)\b")
CS_LABEL=re.compile(rb"\((L\d+)\) Tj")

def snp_colour(r):
    if r.get("lead_delta_forced")=="TRUE" or float(r["lead_lfsr"])>=.05:
        return UNCALLED
    return POS if float(r["lead_delta_mean"])>0 else NEG

def case_colours(rows):
    """Connect only assigned high-purity pairs, never merely nearby leads."""
    slider={r['cs']:CS_PALETTE[j] for j,r in enumerate(sorted(rows,key=lambda z:int(z['cs'][1:])))}
    baseline={r['add_cs']:slider[r['cs']] for r in rows if r.get('matched')=='TRUE'}
    assert len(baseline)==sum(r.get('matched')=='TRUE' for r in rows)
    return baseline,slider

def pip_key(cv,y):
    text(cv,352,y,"TSS dotted    /    Ring = CS    /    SNP δ lfsr < 0.05",10,SUB)
    for x,c,lab in [(585,NEG,"Negative"),(659,POS,"Positive"),(727,UNCALLED,"Other / SuSiE")]:
        circle(cv,x,y+3,3.25,c)
        text(cv,x+8,y,lab,10,SUB)

def target_mark(cv,x,y,col,centre,r=4.7):
    circle(cv,x,y,r,"#ffffff",col,1.55)
    circle(cv,x,y,r*.69,centre)

def mix_white(col,fraction):
    return "#"+''.join(f"{round(255*(1-fraction)+int(col[i:i+2],16)*fraction):02x}" for i in (1,3,5))


def fonts():
    for name,bold in [('Regular',False),('Bold',True)]:
        for path in [Path("C:/Windows/Fonts")/("arialbd.ttf" if bold else "arial.ttf"),
                     Path("/usr/share/fonts/truetype/dejavu")/("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf")]:
            if path.is_file():
                pdfmetrics.registerFont(TTFont(name,str(path)))
                break
        else:
            raise RuntimeError("Arial or DejaVu Sans required")


def text(cv,x,y,s,size=11,color=INK,bold=False,align="left",limit=None):
    face="Bold" if bold else "Regular"
    width=cv.stringWidth(s,face,size)
    if (limit and width>limit) or width>W-50:
        raise ValueError(f"Text too long ({width:.1f}): {s}")
    cv.setFont(face,size)
    cv.setFillColor(HexColor(color))
    {"left":cv.drawString,"right":cv.drawRightString,"center":cv.drawCentredString}[align](x,y,s)


def rect(cv,x,y,w,h,color):
    cv.setFillColor(HexColor(color))
    cv.rect(x,y,w,h,fill=1,stroke=0)


def line(cv,x,y,u,v,color=GRID,weight=.7,dashes=None):
    cv.setStrokeColor(HexColor(color))
    cv.setLineWidth(weight)
    if dashes:
        cv.setDash(dashes)
    cv.line(x,y,u,v)
    if dashes:
        cv.setDash()


def circle(cv,x,y,r,fill,outline=None,lw=.8):
    cv.setFillColor(HexColor(fill))
    if outline:
        cv.setLineWidth(lw)
        cv.setStrokeColor(HexColor(outline))
    cv.circle(x,y,r,fill=1,stroke=int(bool(outline)))


def pval(x):
    x=float(x)
    return "<0.001" if x<.001 else f"{x:.3f}"


def sign(x):
    return f"{float(x):+.3f}".replace("-", "−")


def pos(snp):
    return int(snp.split("_")[1])


def calibrate(ticks):
    """Linear map from source plotting units to the labels on that axis."""
    assert len(ticks)>=2
    x0,y0=ticks[0]
    x1,y1=ticks[-1]
    m=(y1-y0)/(x1-x0)
    assert m>0 and all(abs(x0+(y-y0)/m-x)<.04 for x,y in ticks)
    return lambda x:y0+(x-x0)*m


# R PDF circle paths begin at the left edge. First Bezier ends at the top.
CIRCLES=re.compile(rb"\n  ([\d.]+) ([\d.]+) m\n  [\d.]+ [\d.]+ [\d.]+ [\d.]+ ([\d.]+) [\d.]+ c")
HORIZ=re.compile(rb"([\d.]+) ([\d.]+) m ([\d.]+) [\d.]+ l  S")
TICKS=re.compile(rb" Tm \(([-\d.]+)\) Tj")
DIAMONDS=re.compile(rb"0\.965 0\.592 0\.184 scn\n.{0,90}?\n([\d.]+) [\d.]+ m\n[\d.]+ ([\d.]+) l\n",re.S)


def pip_marks(d):
    grid=[float(y) for a,y,b in HORIZ.findall(d) if float(b)-float(a)>300 and 536<float(y)<665]
    xticks=list(map(float,re.findall(rb"([\d.]+) 532\.80 m",d)))
    numbers=list(map(float,TICKS.findall(d)))
    assert len(grid)+len(xticks)==len(numbers)
    pip=calibrate(list(zip(grid,numbers[:len(grid)])))
    mb=calibrate(list(zip(xticks,numbers[len(grid):])))
    points=[]
    # Restore the source colour state at each circle. This also retains
    # member calls outside the lead table, including in overlapping CSs.
    commands=list(RGB.finditer(d))
    names={}
    for lab in CS_LABEL.finditer(d):
        chosen=next(c[1] for c in reversed(commands) if c.start()<lab.start() and c[2]==b"scn")
        names[chosen]=lab[1].decode()
    assert len(names)==len(CS_LABEL.findall(d))
    cursor=0
    state={}
    for match in CIRCLES.finditer(d):
        start,y,x=match.groups()
        x,y=float(x),float(y)
        radius=x-float(start)
        if y<530 or radius>3:
            continue
        while cursor<len(commands) and commands[cursor].start()<match.start():
            c=commands[cursor]
            state[c[2]]=c[1]
            cursor+=1
        mark=(names[state[b'SCN']],SNP_RGB[state[b'scn']]) if radius>2 else None
        points.append((mb(x),pip(y),mark))
    xs=sorted(x for x,y,ring in points if not ring)
    assert len(xs)>1000 and max(b-a for a,b in zip(xs,xs[1:])) < .053*(max(xs)-min(xs))
    assert all(-.0002<=p<=1.0002 for _,p,_ in points)
    return points


def parse_page(page,sets):
    assert tuple(page.mediabox)==(0,0,864,792)
    d=page.get_contents().get_data()
    i=d.index(b"(SuSiE Slider")
    j=d.index(b"Marginal PIPs")
    tracks=(pip_marks(d[:i]),pip_marks(d[i:j]))
    expr=d[j:]
    order=sorted(sets,key=lambda r:expr.index(r['lead_snp'].split('chr',1)[-1].encode()))
    diamonds=[(float(x),float(y)) for x,y in DIAMONDS.findall(expr)]
    assert len(diamonds)==3*len(sets)
    bands=Counter(y for x,y,_ in CIRCLES.findall(expr) if 64<float(y)<400)
    assert bands and max(bands.values())<=4
    output={}
    for k,r in enumerate(order):
        centers=diamonds[k*3:k*3+3]
        mid=centers[1][0]
        grid=[float(y) for l,y,h in HORIZ.findall(expr)
              if float(l)<mid<float(h) and float(h)-float(l)>300 and 80<float(y)<400]
        numbers=[float(z) for x,z in re.findall(rb'([\d.]+) [\d.]+ Tm \(([-\d.]+)\) Tj',expr)
                 if (len(sets)==1 or (float(x)>432)==bool(k))]
        assert len(grid)==len(numbers)
        val=calibrate(list(zip(grid,numbers)))
        boxes=[]
        for idx,(x,y) in enumerate(centers):
            obs=[((float(h)-x)/18,val(float(v))) for _,v,h in CIRCLES.findall(expr)
                 if abs(float(h)-x)<18 and 80<float(v)<400]
            assert len(obs)==int(r[f'lead_n{idx}'])
            assert abs(sum(v for _,v in obs)/len(obs)-val(y))<.001
            assert max(abs(v) for _,v in obs)<3.6
            # Preserve the original R hinges, median, whiskers and all points.
            whiskers=[(float(lo),float(hi)) for cx,lo,u,hi in
                      re.findall(rb"([\d.]+) ([\d.]+) m ([\d.]+) ([\d.]+) l  S",expr)
                      if abs(float(cx)-x)<.02 and cx==u]
            hinges=[(float(b),float(b)+float(h)) for a,b,h in
                    re.findall(rb"([\d.]+) ([\d.]+) 36.00 ([\d.]+) re",expr)
                    if abs(float(a)+18-x)<.02]
            med=[float(v) for l,v,h in HORIZ.findall(expr)
                 if abs(float(l)+18-x)<.02 and abs(float(h)-18-x)<.02]
            (lo,hi),=whiskers
            (q1,q3),=hinges
            assert len(med)==1 and lo<=q1<=med[0]<=q3<=hi
            boxes.append((obs,tuple(map(val,(lo,q1,med[0],q3,hi,y)))))
        output[r["cs"]]=boxes
    return tracks,output


def guide(cv,xy):
    x,y,a,b=xy
    line(cv,x,y,a,b,WARM,1.2,[4,3])
    circle(cv,(x+a)/2,(y+b)/2,3,"#ffffff",WARM,1.35)


def genotype(cv,boxes,x,y,w,h,small=False,col=TEAL):
    """Identical expression limits in every panel, including cross-tissue views."""
    xx=x+24
    ww=w-30
    yy=lambda v:y+h*(v+3.6)/7.2
    for tick in range(-3,4):
        line(cv,xx,yy(tick),xx+ww,yy(tick),GRID if tick else "#a6bbc5",.7 if tick else 1)
        text(cv,xx-6,yy(tick)-3,str(tick),9 if small else 10,SUB,align="right")
    means=[]
    for k,(obs,(lo,q1,med,q3,hi,mean)) in enumerate(boxes):
        jx=xx+ww*(k+.5)/3
        bw=min(20,ww*.086)
        line(cv,jx,yy(lo),jx,yy(hi),col,1)
        for v in lo,hi:
            line(cv,jx-bw*.45,yy(v),jx+bw*.45,yy(v),col,1)
        cv.setFillColor(HexColor(mix_white(col,[.13,.33,.55][k])))
        cv.rect(jx-bw,yy(q1),2*bw,yy(q3)-yy(q1),fill=1,stroke=1)
        cv.saveState()
        cv.setFillAlpha(.65)
        cv.setStrokeAlpha(.5)
        for j,v in obs:
            circle(cv,jx+j*bw,yy(v),1.05 if small else 1.48,"#ffffff",INK,.38)
        cv.restoreState()
        line(cv,jx-bw,yy(med),jx+bw,yy(med),INK,1.1)
        text(cv,jx,y-10,str(k),10 if small else 12,INK,True,"center")
        text(cv,jx,y-23,f"n={len(obs)}",9 if small else 10,SUB,align="center")
        means.append((jx,yy(mean)))
    for a,b in means:
        cv.saveState()
        cv.translate(a,b)
        cv.rotate(45)
        cv.setFillColor(HexColor("#ffa43d"))
        cv.setStrokeColor(HexColor("#79390a"))
        cv.setLineWidth(.7)
        cv.rect(-2.65,-2.65,5.3,5.3,fill=1,stroke=1)
        cv.restoreState()
    return (*means[0],*means[2])


def plot_pip(cv,tracks,leads,tss,chr_name,colours,rows,base=680,height=125):
    """Side-by-side tracks with common limits and TSS. Keep all background SNPs."""
    all_x=[v for track in tracks for v,_,_ in track]
    xlo,xhi=min(all_x),max(all_x)
    top=max(p for track in tracks for v,p,r in track)
    cap=next(m for m in [.04,.08,.12,.20,.30,.40,.60,.80,1.0] if m+0.0002>=top)
    yy=lambda p:base+height*p/cap
    for k,(track,hits) in enumerate(zip(tracks,leads)):
        x=63+k*417
        width=347
        palette=colours[k].copy()
        for name in sorted({ring[0] for _,_,ring in track if ring}-set(palette)):
            palette[name]=next(c for c in ("#687787","#937250","#50604c","#705675",*CS_PALETTE)
                               if c not in palette.values() and c not in colours[1].values())
        assert len(set(palette.values()))==len(palette)
        xx=lambda v:x+5+(v-xlo)/(xhi-xlo)*(width-10)
        text(cv,x,base+height+35,["SuSiE 1.0","Slider NPMLE"][k],14,INK,True)
        if not track:
            assert k==0 and not hits
            rect(cv,x,base,width,height,PALE)
            text(cv,x+14,base+height*.54,"Additive fit unavailable",13,INK,True)
            text(cv,x+14,base+height*.29,"No paired count or likelihood comparison",10.5,SUB)
            continue
        text(cv,x+width,base+height+35,f"{len(hits)} high-purity "+("set" if len(hits)==1 else "sets"),10,SUB,align="right")
        for i in range(5):
            p=cap*i/4
            line(cv,x,yy(p),x+width,yy(p))
            text(cv,x-6,yy(p)-3,f"{p:.3f}".rstrip('0').rstrip('.') if i else "0",9.5,SUB,align="right")
        step=.2 if xhi-xlo>.75 else .1
        for i in range(int(xlo/step)+1,int(xhi/step)+1):
            v=i*step
            line(cv,xx(v),base-2,xx(v),base-5,SUB)
            text(cv,xx(v),base-17,f"{v:.1f}",10,SUB,align="center")
        text(cv,x+width/2,base-35,f"Chromosome {chr_name} (Mb)",10,SUB,align="center")
        if tss:
            t=xx(int(tss)/1e6)
            assert x-1<=t<=x+width+1
            line(cv,t,base,t,base+height,"#a37942",1,[2,2])
        for v,p,ring in sorted(track,key=lambda t:0 if not t[2] else 1+(t[2][1]!=UNCALLED)):
            if ring:
                name,centre=ring
                assert k or centre==UNCALLED
                target_mark(cv,xx(v),yy(p),palette[name],centre,3.55)
            else:
                circle(cv,xx(v),yy(p),1.08,"#7690a0")
        ordered=sorted(hits,key=lambda h:pos(h[1]))
        labels=[xx(pos(snp)/1e6) for lab,snp,pip in ordered]
        for i in range(len(labels)-1,-1,-1):
            labels[i]=min(labels[i],x+width-25 if i==len(labels)-1 else labels[i+1]-67)
        last=x+32-67
        for i,(lab,snp,pip) in enumerate(ordered):
            a=xx(pos(snp)/1e6)
            b=yy(pip)
            col=palette[lab]
            centre=snp_colour(next(z for z in rows if z['cs']==lab)) if k else UNCALLED
            assert any(ring and ring[1]==centre and abs(xx(v)-a)<.08 and abs(yy(p)-b)<.06
                       for v,p,ring in track), (lab,snp,pip,centre)
            lx=max(labels[i],last+67)
            last=lx
            line(cv,a,b+5,lx,base+height+7,col,.85)
            label=">0.999" if .9995<=pip<1 else f"{pip:.3f}"
            text(cv,lx,base+height+11,f"{lab}  {label}",9,col,True,"center")
            # Repeat each lead in its label even when two peaks coincide.
            target_mark(cv,lx-28,base+height+14,col,centre,4.3)
            target_mark(cv,a,b,col,centre)


def tsks_locus(cv,rows):
    """Magnify the positions, without implying a measured PIP at an unreported lead."""
    first,second=rows
    a,b=pos(second['lead_snp']),pos(first['lead_snp'])
    tss=int(first['tss'])
    assert a<b<tss and b-a==319 and first['gap_bp']=='0'
    xx=lambda v:211+551*(v-a)/(tss-a)
    rect(cv,30,617,804,22,PALE)
    text(cv,40,624,"CS leads near the transcription start site",11,INK,True)
    text(cv,824,624,"Chromosome 19   /   GRCh38   /   One SNP per set",10,SUB,align="right")
    for v,s in [(a,"L2"),(b,"L1"),(tss,"TSS")]:
        text(cv,xx(v),598,f"{s}    {v:,}",10.7,{"L1":TEAL,"L2":CS_PALETTE[1],"TSS":GOLD}[s],True,"center")
        line(cv,xx(v),533,xx(v),592,GRID if v!=tss else GOLD,.9,[2,2])
    for yy,col,name in [(581,BLUE,"SuSiE 1.0"),(550,TEAL,"Slider NPMLE")]:
        text(cv,39,yy-4,name,11.5,col,True)
        line(cv,154,yy,817,yy,GRID,1.2)
        target_mark(cv,xx(b),yy,TEAL,UNCALLED if yy==581 else snp_colour(first),5.5)
    target_mark(cv,xx(a),550,CS_PALETTE[1],snp_colour(second),5.5)
    line(cv,xx(a),532,xx(b),532,INK,.8)
    for p in (a,b):
        line(cv,xx(p),530,xx(p),535,INK)
    text(cv,(xx(a)+xx(b))/2,518,"319 bp",11,INK,True,"center")
    text(cv,411,563,"Same L1 lead in both models    /    0 bp shift",11,INK,True)
    text(cv,411,531,f"Slider L2    PIP {float(second['lead_pip']):.5f}    /    Pooled DNase peak",11,PLUM,True)
    text(cv,30,498,"Only CS leads are marked. SuSiE reports a single set even before the purity filter.",10,SUB)


def tissue_profile(cv,case,entries,srows,prior):
    """Show selected genotype distributions and the full estimable member denominator."""
    gene,snp,tt,nt,nc,nl,title,remark=case
    def score(row,method="npmle"):
        d=row["fit_scores"][method]
        return "—" if d is None else f"{d:+.2f}".replace("-","−")
    y=530 if nt<=5 else (650 if nt>=24 else 602)
    w=804/len(tt)
    text(cv,30,882,"A    Normalized expression by genotype",14,INK,True)
    text(cv,834,882,f"Copies of {snp.split('_')[-1]}     /     Both models select this SNP in each panel (0 bp gap)",10,SUB,align="right")
    guides=[]
    for j,r in enumerate(entries):
        t=r["tissue"]
        x=30+w*j
        mid=x+w/2
        d=float(r["lead_delta_mean"])
        col=POS if d>0 else NEG
        text(cv,mid,853,t,13,INK,True,"center")
        text(cv,mid,836,f"δ  {sign(d)}     /     n = {r['donors']}",11,col,True,"center")
        text(cv,mid,819,f"2ΔELL  {score(r)}   (unimodal {score(r,'unimodal')})",10.4,SUB,False,"center",limit=w-8)
        guides.append(genotype(cv,r["boxes"],x,y,w-4,808-y,len(tt)>2))
        # Fraction of the fitted zero- to two-copy contrast reached at one copy.
        # Show posterior δ on this scale separately from the plotted empirical means.
        left,right=mid-min(82,w*.37),mid+min(82,w*.37)
        at=left+(1+d)*(right-left)/2
        yy=y-46
        line(cv,left,yy,right,yy,"#b3c6cd",1.8)
        line(cv,mid,yy-6,mid,yy+6,SUB,1.1)
        line(cv,mid,yy,at,yy,col,2.8)
        circle(cv,at,yy,3.8,col,"#ffffff")
        text(cv,mid,yy-17,f"{50*(1+d):.1f}% at one copy",10.7,col,True,"center")
    text(cv,432,y-83,"Diamonds mark observed means. The open circle marks the midpoint between the two homozygote means.",10.6,WARM,align="center")
    text(cv,432,y-99,"The scale below each plot shows the fitted fraction of the two-copy effect at one copy, (1 + δ) / 2. The centre tick marks 50% (additive).",10,SUB,align="center")
    text(cv,432,y-115,"2ΔELL is twice the change in expected log likelihood versus SuSiE 1.0 for the whole region. Values use NPMLE unless marked unimodal.",10,SUB,align="center")
    text(cv,30,y-138,"B    SNP posterior mean δ and 95% credible interval",14,INK,True)
    text(cv,834,y-138,"Filled    lfsr < 0.05      /      Open    lfsr ≥ 0.05",10,SUB,align="right")
    top=y-164
    rect(cv,30,top-5,804,23,PALE)
    cols=[39,185,241,580,674,716,774,824]
    for x,name in zip(cols,["Tissue","Donors","Prior (%)","δ","PIP","Lead","SNP lfsr","2ΔELL"]):
        text(cv,x,top+2,name,10,INK,True,"left" if x==39 else "right")
    cap=.5 if all(max(abs(float(r[v])) for v in ('delta_lo','delta_hi','delta_mean'))<=.5 for r in srows) else 1.
    xx=lambda v:399+125*v/cap
    step=min(35,(top-103)/nt)
    bottom=top-10-step*nt
    for p in (-cap,-cap/2,0,cap/2,cap):
        text(cv,xx(p),top+2,f"{p:g}",10,INK,True,"center")
        line(cv,xx(p),bottom,xx(p),top-5,GRID if p else '#91a7b0',.7 if p else 1.2,[3,2] if not p else None)
    for j,d in enumerate(srows):
        cy=top-10-step*(j+.5)
        t=d["tissue"]
        tissue=prior[t]
        assert int(tissue['donors'])==sum(int(d['n'+str(k)]) for k in range(3))
        call=float(d["lfsr"])<.05
        col=(POS if float(d["delta_mean"])>0 else NEG) if call else SUB
        if t in tt:
            rect(cv,30,cy-step*.43,3,step*.86,col)
        rect(cv,595,cy-2,45,4,"#e6edf1")
        rect(cv,595,cy-2,45*float(d['pip']),4,"#779da9")
        labels=[t,tissue['donors'],f"{float(tissue['npmle_pct']):.2f}",sign(d['delta_mean']),
                f"{float(d['pip']):.3f}",'Yes' if d["lead"]=="TRUE" else "No",pval(d['lfsr']),score(d)]
        for k,(x,value) in enumerate(zip(cols,labels)):
            text(cv,x,cy-3.5,value,10 if nt>=24 else 10.8,
                 col if k in (3,6) or (k==0 and t in tt) else INK,(k==0 and t in tt) or (call and k==3),
                 "left" if not k else "right")
        lo,mid,hi=[xx(float(d[k])) for k in ("delta_lo","delta_mean","delta_hi")]
        line(cv,lo,cy,hi,cy,col,1.35)
        for p in (lo,hi):
            line(cv,p,cy-2.5,p,cy+2.5,col,1)
        circle(cv,mid,cy,3.1,col if call else "#ffffff",col,1.1)
    text(cv,30,bottom-14,"Prior is the tissue mass at |δ| > 0.3. Lead includes tied SNPs. Bold tissues appear in A. Intervals use the discrete posterior.",10,SUB)
    rect(cv,30,bottom-65,804,42,PALE)
    text(cv,40,bottom-39,remark,11,TEAL,True,limit=784)
    calls={r['tissue'] for r in srows if float(r['lfsr'])<.05}
    alt={r['tissue'] for r in srows if float(r['unimodal_lfsr'])<.05}
    detail=f"Unimodal prior    {len(alt)}/{nt} at SNP lfsr < 0.05. Both priors agree on the sign in {len(alt & calls)} shared "+("call." if len(alt & calls)==1 else "calls.")
    if calls!=alt:
        diff=', '.join(sorted(calls^alt))
        detail+=f" Calls differ in {diff.lower()}."
    text(cv,40,bottom-55,detail,10.6,INK,limit=784)
    if gene=="RGS11":
        text(cv,30,131,"How to read a negative δ",13,INK,True)
        text(cv,30,107,"Expression falls with each copy of A. At one copy, less than half of the fitted decrease has occurred.",11)
        text(cv,30,87,"The heterozygote is therefore above the homozygote midpoint, as in ERAP2, where expression rises with allele count.",11)
        text(cv,30,63,"The sign of βδ determines this direction and is unchanged by reversing the counted allele.",11,TEAL,True)
        d,=[r for r in srows if r['tissue']=='Muscle']
        text(cv,30,39,f"Muscle under the unimodal prior    δ {sign(d['unimodal_delta_mean'])}    /    SNP lfsr {float(d['unimodal_lfsr']):.5f}",11,SUB)
    note="The other esophageal lead is adjusted out." if gene=="MDGA1" else "Estimates condition on the selected component."
    text(cv,30,13,f"GRCh38   /   All tissues with estimable SNP δ in sets of purity > 0.50   /   Tissues can share donors.   /   {note}",9,SUB)
    return guides
