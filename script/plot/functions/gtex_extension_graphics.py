from gtex_model_table import model_table, score_label
"""Shared axes and case evidence for the second GTEx review."""
import re
import math
from collections import Counter
from gtex_case_graphics import (INK, SUB, TEAL, PLUM, BLUE, GRID, PALE, WARM, GOLD,
    rect, text, line, circle, genotype, guide, sign, plot_pip, calibrate, pip_marks,
    DIAMONDS, CIRCLES, HORIZ, TICKS, case_colours, pip_key, snp_colour, target_mark, CS_PALETTE)

def marks(page,rows,*,baseline=True):
    """Read each vector facet separately, including three- and four-lead displays.
    Do not drop tied dots. Report the largest stack as a display diagnostic.
    """
    raw=page.get_contents().get_data()
    i=raw.index(b'(SuSiE Slider')
    j=raw.index(b'Marginal PIPs')
    if not baseline:
        assert 'Baseline unavailable' in page.extract_text().split('SuSiE Slider')[0]
    tracks=(pip_marks(raw[:i]) if baseline else []),pip_marks(raw[i:j])
    d=raw[j:]
    parts=sorted((d.index(z['lead_snp'][3:].encode()),z['cs']) for z in rows)
    assert len(DIAMONDS.findall(d))==3*len(parts)
    boxes={}
    stacks=[]
    for k,(start,name) in enumerate(parts):
        u=d[start:parts[k+1][0] if k+1<len(parts) else None]
        ticks=list(map(float,TICKS.findall(u)))
        grid=[float(y) for l,y,h in HORIZ.findall(u) if float(h)-float(l)>200 and 80<float(y)<400]
        assert len(grid)==len(ticks),(name,grid,ticks)
        val=calibrate(list(zip(grid,ticks)))
        r,=[v for v in rows if v["cs"]==name]
        box=[]
        stacks.append(max(Counter(y for _,y,_ in CIRCLES.findall(u)).values()))
        for index,(cx,cy) in enumerate(DIAMONDS.findall(u)):
            x=float(cx)
            obs=[((float(a)-x)/18,val(float(b))) for _,b,a in CIRCLES.findall(u)
                 if abs(float(a)-x)<18]
            assert len(obs)==int(r['lead_n'+str(index)]) and len(obs)>0
            mean=val(float(cy))
            assert abs(sum(v for _,v in obs)/len(obs)-mean)<.001
            assert max(abs(v) for _,v in obs)<3.6
            (lo,hi),=[(float(a),float(b)) for c,a,h,b in
                re.findall(rb"([\d.]+) ([\d.]+) m ([\d.]+) ([\d.]+) l  S",u)
                if abs(float(c)-x)<.02 and c==h]
            (q1,q3),=[(float(b),float(b)+float(h)) for a,b,h in
                re.findall(rb"([\d.]+) ([\d.]+) 36.00 ([\d.]+) re",u) if abs(float(a)+18-x)<.02]
            med,=[float(y) for a,y,b in HORIZ.findall(u) if abs(float(a)+18-x)<.02 and abs(float(b)-18-x)<.02]
            assert lo<=q1<=med<=q3<=hi
            box.append((obs,(*map(val,(lo,q1,med,q3,hi)),mean)))
        boxes[name]=box
    return tracks,boxes,max(stacks)

def dec(x,n=3):
    return f"{float(x):.{n}f}" if x!='' else "—"

def attach_lbf(rows,saved):
    """Attach archived conditional evidence to matching model components in place.

    Keep reconstructed estimates in component_logbf_uniform for separate checks.
    In particular, a matching lead alone cannot identify the fitted component.
    """
    key=lambda z:tuple(z[k] for k in ('gene','tissue','model','cs'))
    lookup={}
    for row in saved:
        k=key(row)
        if k in lookup:
            raise ValueError(f"Repeated log BF export for {k}")
        lookup[k]=row
    matched=0
    for z in rows:
        k=key(z)
        s=lookup.get(k)
        if s is None:continue
        if (z['lead_snp']!=s['lead_snp'] or int(z['component'])!=int(s['component'])
            or int(z['n_snps'])!=int(s['n_snps']) or
            any(abs(float(z[f])-float(s[f]))>1e-7 for f in ('purity','lead_pip'))):
            raise ValueError(f"Log BF component or lead differs for {k}")
        for f in ('component_lbf','lead_lbf'):
            if s[f] and not math.isfinite(float(s[f])):
                raise ValueError(f"Invalid {f} for {k}")
            z[f]=s[f]
        z['lbf_status']=s['lbf_status']
        matched+=1
    return matched

def component_bf(z):
    if z.get('component_lbf'):return dec(z['component_lbf'],2)
    value=z.get('component_logbf_uniform')
    return dec(value,2)+'†' if value else '—'

def lead_bf(z):
    return dec(z.get('lead_lbf',''),2)

def lf(x):
    if x=='':return "—"
    return f"{float(x):.2g}" if float(x)<.001 else dec(x,4)

def top(cv,n,title,subtitle,section):
    cv.bookmarkPage(str(n))
    cv.addOutlineEntry(title,str(n))
    text(cv,30,988,"GTEx v8     /     SLIDER NPMLE     /     "+section.upper(),10,TEAL,True)
    text(cv,834,988,f"{n:02d}   /   {cv.total:02d}",11,SUB,True,"right")
    text(cv,30,951,title,24,INK,True,limit=800)
    text(cv,30,925,subtitle,12,SUB,limit=800)
    line(cv,30,907,834,907)

def note(cv,heading,body,tint=TEAL):
    rect(cv,30,32,804,83,PALE)
    text(cv,41,96,heading,13,tint,True,limit=780)
    for j,v in enumerate(body):text(cv,41,77-17*j,v,11,INK,limit=780)
    text(cv,30,14,"GRCh38   /   High purity requires min |r| > 0.50.   /   D or 2ΔELL = twice the change in expected log likelihood versus SuSiE 1.0.   /   Natural log BFs.",9,SUB)

def case_page(cv,n,case,r,zs,art,prior,tss):
    g,t,tag,heading,*details=case
    tracks,boxes,stack=art
    a=[z for z in zs if z['model']=='additive']
    b=sorted([z for z in zs if z['model']=='npmle' and z['retained']=='True'],key=lambda z:z['cs'])
    assert set(boxes)=={z['cs'] for z in b}
    comparable=r.get('sample_check')!='unavailable'
    counts=(f"High-purity sets   {r['susie_hp']} → {r['npmle_hp']}" if comparable else
            f"{r['npmle_hp']} Slider sets   |   Paired SuSiE fit unavailable")
    score=score_label({m:r[m+"_D"] for m in ("npmle","unimodal")})
    top(cv,n,g+"   /   "+t,f"{r['n']} donors   |   Prior mass at |δ| > 0.3   {float(prior):.2f}%   |   {counts}   |   {score}",tag)
    text(cv,30,882,"A    Regional PIPs",14,INK,True)
    pip_key(cv,882)
    leads=[[(z['cs'],z['lead_snp'],float(z['lead_pip'])) for z in part if z['retained']=='True'] for part in (a,b)]
    colours=case_colours(b)
    plot_pip(cv,tracks,leads,tss,b[0]['lead_snp'].split('_')[0][3:],colours,b,base=728,height=90)
    model_table(cv,a,b,colours,top=680,max_depth=142 if len(a+b)>5 else 112,paired=comparable)
    if len(a)+len(b)<=5:
        if not comparable:
            info=f"Slider leads    {abs(int(b[0]['lead_position'])-int(b[1]['lead_position'])):,} bp apart"
        elif len(b)==1 and a:
            gap=abs(int(b[0]['lead_position'])-int(a[0]['lead_position']))
            info=f"Lead shift from SuSiE    {gap:,} bp"
        elif len(b)>1:
            info=f"Nearest pair of Slider leads    {int(r['gap_min_bp']):,} bp apart"
        else:
            info="No SuSiE lead at any purity"
        if tss:
            info+=f"      /      TSS    {int(tss):,} bp"
        if comparable:
            info+=f"      /      Unimodal    {r['unimodal_hp']} high-purity "+("set" if r['unimodal_hp']=='1' else "sets")
            if r.get('mix_hp'):info+=f"      /      Collapsed MIX    {r['mix_hp']}"
        text(cv,30,515,info,11,SUB,True)
    text(cv,30,482,"B    "+("Conditional normalized" if len(b)>1 else "Normalized")+" expression by Slider lead genotype",14,INK,True)
    text(cv,834,482,"Copies of the globally minor allele",10,SUB,align="right")
    for j,z in enumerate(b):
        if len(b)==4:
            x=30+411*(j%2)
            y=330-169*(j//2)
            w,h=391,106
        else:
            w=804/len(b) if len(b)>1 else 530
            x=30+w*j if len(b)>1 else 167
            y,h=176,251
        col=colours[1][z['cs']]
        target_mark(cv,x+6,y+h+28,col,snp_colour(z),4.8)
        text(cv,x+18,y+h+24,z['cs']+'    '+z['lead_snp'],11.8,col,True,limit=w-23)
        estimate=("δ fixed at zero    /    sparse genotype group" if z['lead_delta_forced']=='TRUE' else
                  f"δ  {sign(z['lead_delta_mean'])}     /     SNP lfsr  {lf(z['lead_lfsr'])}")
        text(cv,x,y+h+8,estimate,10.5,SUB)
        xy=genotype(cv,boxes[z['cs']],x,y,w-7,h,len(b)>2,col)
        guide(cv,xy)
    text(cv,432,124,"Diamonds show group means. The open circle marks the homozygote midpoint."+
         (" Other Slider leads are adjusted out." if len(b)>1 else ""),10,WARM,align='center')
    note(cv,heading,details)



def tsks(cv,n,regs,components,hp):
    contrasts = [f"{float(regs['TSKS',t]['npmle_D']):+.2f}".replace('-','−') for t in ('Skin','Blood')]
    top(cv,n,"TSKS   /   Two SNPs across tissues",
        f"Chromosome 19    /    319 bp apart    /    2ΔELL in skin {contrasts[0]} and blood {contrasts[1]}    /    Decreasing |δ| within each SNP",
        "Cross-tissue comparison")
    text(cv,30,880,"Skin is the only tissue with a clear departure at either SNP",16,INK,True)
    text(cv,30,856,"Both SNPs lead singleton sets in skin and blood. SuSiE 1.0 selects only the first in skin and both in blood.",12)
    text(cv,30,837,"Ten of 27 tissues have either SNP as a high-purity lead. The other 17 have neither as a high-purity Slider lead.",12)
    xpos=[38,161,200,256,310,367,458,530,598,685,764,824]
    for i,position in enumerate([49762292,49761973]):
        col=CS_PALETTE[i]
        y=[792,530][i]
        entries=[z for z in hp if int(z['lead_position'])==position]
        entries.sort(key=lambda z:(-abs(float(z['lead_delta_mean'])),z['tissue']))
        text(cv,30,y,f"{'A' if not i else 'B'}    chr19:{position:,}     /     Counted allele {entries[0]['lead_snp'].split('_')[-1]}",14,col,True)
        text(cv,834,y,"Same SuSiE lead in "+str(len(entries)-(i==1))+" of "+str(len(entries))+" tissues",11,col,True,'right')
        y-=32
        rect(cv,30,y-6,804,22,PALE)
        for x,s in zip(xpos,["Tissue","n","n2","PIP","δ","lfsr","Comp. LBF","Lead LBF","SuSiE","Unim. δ","lfsr","2ΔELL"]):
            text(cv,x,y,s,10.5,INK,True,'left' if x==38 else 'right')
        for j,z in enumerate(entries):
            v=y-28-j*30
            tissue=z['tissue']
            k='TSKS',tissue
            un,=[q for q in components[k] if q['model']=='unimodal' and q['lead_snp']==z['lead_snp'] and q['retained']=='True']
            yes=any(q['model']=='additive' and q['retained']=='True' and q['lead_snp']==z['lead_snp'] for q in components[k])
            assert yes==(i==0 or tissue!='Skin') and int(z['n_snps'])==1
            if tissue=='Skin':rect(cv,30,v-8,804,26,"#f5f0e6")
            r=regs[k]
            items=[tissue,r['n'],z['lead_n2'],dec(z['lead_pip']),sign(z['lead_delta_mean']),lf(z['lead_lfsr']),
                   component_bf(z),lead_bf(z),"Yes" if yes else "No",sign(un['lead_delta_mean']),lf(un['lead_lfsr']),
                   f"{float(r['npmle_D']):+.2f}".replace('-','−')]
            for l,(x,s) in enumerate(zip(xpos,items)):
                c=snp_colour(z) if l in (4,5) else snp_colour(un) if l in (9,10) else INK
                text(cv,x,v,s,11,c,tissue=='Skin' or l==4,'left' if l==0 else 'right')
            line(cv,30,v-10,834,v-10)
    text(cv,30,210,"Reading the columns",13,INK,True)
    text(cv,30,187,"The first δ and lfsr columns use NPMLE. The second pair uses the unimodal prior. n2 counts two-copy donors.",11,SUB)
    text(cv,30,168,"SuSiE indicates the same high-purity lead. The two LBFs come from the NPMLE fit for the component and lead SNP.",11,SUB)
    text(cv,30,149,"2ΔELL is twice the change in expected log likelihood versus SuSiE 1.0. Skin and blood each have one fit across both sites.",11,SUB)
    note(cv,"What recurs is the association at the second site",
        ["All seven other tissues with the second lead also have that lead under SuSiE. None has SNP lfsr below 0.05.",
         "In skin, the shared SNP has a large positive δ. The second SNP has δ near zero despite strong association evidence.",
         "Donors can contribute to multiple tissues. These comparisons cannot establish that modelling the first effect revealed the second."])

def intro(cv,n,regs,cases):
    import statistics
    top(cv,n,"What changes when Slider reports more sets?",
        "GTEx v8    /    SuSiE 1.0 and Slider NPMLE    /    Matched gene–tissue fits    /    27 tissues",
        "Extension")
    def band(y,cols,head):
        rect(cv,30,y-7,804,24,PALE)
        for x,s in zip(cols,head):text(cv,x,y,s,10.7,INK,True,'left' if x==40 else 'right')
    text(cv,30,876,"A    A large departure in one set can accompany a second, nearly additive signal",15,INK,True)
    text(cv,30,854,"The two δ estimates below refer to the lead SNPs. The distance is between Slider leads within the same tissue.",11,SUB)
    cols=[40,300,389,475,557,630,716,819]
    band(817,cols,["Gene and tissue","SNP gap (bp)","Shared δ","Other δ","Other PIP","n2 min","Other CS¹","D"])
    for i,(g,t) in enumerate([('TSKS','Skin'),('SULT1C2','Breast'),('SULT1C2','Nerve'),('SULT1C2','Adipose Tissue'),('RNF182','Blood'),('ADAD2','Adipose Tissue')]):
        rr=regs[g,t]
        a,b=sorted([z for z in cases[g,t] if z['model']=='npmle' and z['retained']=='True'],key=lambda z:z['cs'])
        assert a['overlap_hp'] and not b['overlap_hp']
        y=789-i*27
        values=[g+'   /   '+t,f"{int(rr['gap_max_bp']):,}",sign(a['lead_delta_mean']),sign(b['lead_delta_mean']),
                f"{float(b['lead_pip']):.5f}",str(min(int(z['lead_n2']) for z in (a,b))),
                'Low' if b['overlap_low'] else 'None',dec(rr['npmle_D'],2)]
        for x,s in zip(cols,values):
            text(cv,x,y,s,11,TEAL if i<2 else INK,x==40,'left' if x==40 else 'right')
        line(cv,30,y-7,834,y-7)
    text(cv,30,627,"¹ Overlap with a SuSiE set below the purity threshold (Low) or no overlap at any purity (None). n2 min is the smaller two-copy count.",10.4,SUB)
    text(cv,30,608,"RNF182 has a tied lead. ADAD2 falls just below the magnitude threshold. All six shared sets meet CS lfsr < 0.05.",10.5,SUB)
    text(cv,30,567,"B    How often do large departures accompany increases in CS counts?",15,INK,True)
    cols=[40,324,428,577,700,817]
    band(530,cols,["High-purity CS count","Regions","Any call","Call and |δ| > 0.42","Median D","D > 0"])
    groups=[[r for r in regs.values() if r['susie_hp']=='1' and r['npmle_hp']=='2'],
            [r for r in regs.values() if int(r['net_gain'])>=2]]
    for i,grp in enumerate(groups):
        y=500-30*i
        d=[float(r['npmle_D']) for r in grp]
        nums=[len(grp),sum(int(r['n_called'])>0 for r in grp),sum(float(r['max_called_abs_lead_delta'] or 0)>.42 for r in grp)]
        assert nums==[[311,67,8],[202,22,13]][i]
        for x,s in zip(cols,[['1 → 2','At least two extra sets'][i],*map(str,nums),f"{statistics.median(d):.2f}",str(sum(v>0 for v in d))]):
            text(cv,x,y,s,12,INK,x==40,'left' if x==40 else 'right')
        line(cv,30,y-7,834,y-7)
    text(cv,30,439,"A call requires CS δ lfsr < 0.05. The magnitude screen uses the lead of that same set. We count regions once per gene and tissue.",10.6,SUB)
    text(cv,30,419,"Among 202 gains of at least two, 139 are 0 → 2. In 91 of 202, at least one retained set shares no SNP with any SuSiE set.",10.6,SUB)
    text(cv,30,399,"Selection on extra sets favours fits with larger improvements. These are descriptive counts and do not measure fine-mapping power.",10.6,SUB)
    text(cv,30,359,"C    How to read the evidence",15,INK,True)
    for j,(label,first,second) in enumerate([
        ("Association   /   LBF","The component LBF is the log of the average BF across candidate SNPs, weighted by their prior probabilities.",
         "The lead LBF evaluates the selected SNP. Both condition on the other fitted effects."),
        ("Non-additivity   /   lfsr","The sign error rates for the lead SNP and the full set can differ. A negative δ places the fitted",
         "heterozygote closer to the zero-copy group. At δ = −1 the fitted effect is fully recessive."),
        ("Overall fit   /   D","D compares expected log likelihoods under the two fitted posteriors. It is descriptive and has",
         "no calibrated likelihood-ratio p-value. The comparison uses the same SNPs and donor counts.")]):
        y=318-67*j
        text(cv,30,y,label,12,TEAL,True)
        text(cv,209,y,first,11,INK,limit=620)
        text(cv,209,y-18,second,11,INK,limit=620)
    note(cv,"How to interpret the two log Bayes factors",
        ["The saved fits provide both natural-log BFs on pages 2–18. The four comparisons on pages 19–22 were outside this export.",
         "A strong association can have δ near zero. Neither log BF measures the evidence for non-additivity or compares the two models.",
         "Changing the set of fitted effects changes the conditioning. Differences between component LBFs can reflect this change."])
