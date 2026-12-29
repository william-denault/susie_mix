"""Shared scales and tables for the rs8050500 review."""
from math import sqrt
from gtex_case_graphics import INK, TEAL, WARM, BLUE, SUB, PALE, GRID, W, H, circle, line, text, rect, sign
from gtex_portfolio_graphics import para


def title(c,label,heading,sub):
    p=c.getPageNumber()
    c.bookmarkPage(str(p))
    c.addOutlineEntry(heading,str(p))
    rect(c,0,H-9,W,9,TEAL)
    text(c,32,978,"GTEx    /    SuSiE Slider        +        "+label.upper(),12,TEAL,True)
    text(c,832,978,f"{p:02d}    /    08",11,SUB,True,"right")
    text(c,32,932,heading,26,INK,True,limit=798)
    text(c,32,906,sub,13,SUB,limit=798)
    line(c,32,890,832,890)


def end(c,caption):
    line(c,32,38,832,38)
    text(c,32,18,caption,10,SUB,limit=723)
    text(c,832,18,"GRCh38",10,TEAL,True,"right")
    c.showPage()


def block(c,y,head,body,size=13.25,lead=18):
    text(c,32,y,head,16,TEAL,True,limit=792)
    return para(c,32,y-23,797,body,size,lead)-15


def url(c,x,y,label,link):
    text(c,x,y,label,11.7,BLUE,True)
    width=c.stringWidth(label,"Bold",11.7)
    line(c,x,y-3,x+width,y-3,BLUE,.5)
    c.linkURL(link,(x,y-4,x+width,y+12),relative=0,thickness=0)
    return x+width+24


def table(c,y,cols,widths,rows,*,height=25,size=12,focus=()):
    assert sum(widths)==800
    for i,row in enumerate([cols]+rows):
        assert len(row)==len(cols)
        hit=i-1 in focus
        if not i or hit or i%2==0:
            rect(c,32,y-(height-size)/2+1,800,height,INK if not i else PALE if hit else "#f5f7fa")
        x=32
        for k,(w,v) in enumerate(zip(widths,row)):
            text(c,x+7 if not k else x+w/2,y,str(v),size if i else min(size,11.5),
                 "#ffffff" if not i else TEAL if hit else INK,not i or not k or hit,
                 "left" if not k else "center",w-(10 if not k else 5))
            x+=w
        y-=height
    return y


def curves(c,data,base,labels,names,fields=("TT","TC","CC"),low=-1.2,high=1.2,group_tags=None):
    # Same scale and physical size for each panel. Intervals are descriptive mean +/- 1.96 SE.
    w=800/len(data)
    def gy(v): return base+35+157*(v-low)/(high-low)
    for k,(r,s,nm) in enumerate(zip(data,labels,names)):
        x=32+k*w
        text(c,x+w/2,base+231,s,14,INK,True,"center",w-10)
        text(c,x+w/2,base+212,nm,11.5,SUB,False,"center",w-5)
        xx=[x+w*i for i in [.21,.55,.89]]
        for v in (-1,-.5,0,.5,1,1.5,2,2.5):
            if low<=v<=high:
                line(c,x+.115*w,gy(v),x+.962*w,gy(v),GRID if v else "#9dafba")
                if not k: text(c,x+.096*w,gy(v)-3.5,f"{v:g}".replace("-","−"),10,SUB,False,"right")
        m=[r["mean_"+f] for f in fields]
        mid=(m[0]+m[2])/2
        line(c,xx[0],gy(m[0]),xx[-1],gy(m[2]),SUB,1.3,[4,3])
        circle(c,xx[1],gy(mid),4,"#ffffff",SUB,1.5)
        col=TEAL if k==0 else BLUE
        for i,f in enumerate(fields):
            if i: line(c,xx[i-1],gy(m[i-1]),xx[i],gy(m[i]),col,2.2)
            n=int(r["n_"+f])
            hw=1.96*r["sd_"+f]/sqrt(n)
            assert low<m[i]-hw and m[i]+hw<high
            line(c,xx[i],gy(m[i]-hw),xx[i],gy(m[i]+hw),col,1.8)
            for v in (m[i]-hw,m[i]+hw): line(c,xx[i]-4,gy(v),xx[i]+4,gy(v),col,1.4)
            circle(c,xx[i],gy(m[i]),4.7,col,"#ffffff",.9)
            text(c,xx[i],base+17,group_tags[k][i] if group_tags else f,11.5,INK,True,"center")
            text(c,xx[i],base+1,"n = "+str(n),10.5,SUB,False,"center")


def forest(c,df):
    names={"Esophagus_Gastroesophageal_Junction":"Esophagus, GE junction",
           "Brain_Spinal_cord_cervical_c-1":"Spinal cord, cervical C1",
           "Small_Intestine_Terminal_Ileum":"Small intestine, terminal ileum",
           "Skin_Not_Sun_Exposed_Suprapubic":"Skin, suprapubic",
           "Skin_Sun_Exposed_Lower_leg":"Skin, lower leg"}
    rect(c,32,800,800,25,INK)
    for x,s in [(39,"GTEx v8 site"),(258,"n"),(316,"NES"),(385,"Gap"),(560,"Gap and 95% interval"),(728,"Holm P"),(801,"v10 gap")]:
        text(c,x,809,s,11,"#ffffff",True,"left" if x==39 else "center")
    def scale(v):return 507+v*190
    v8=df[(df.release=="gtex_v8") & df.gap_rank.notna()].sort_values("gap_rank")
    v10=df[df.release=="gtex_v10"].set_index("tissue")
    for i,r in enumerate(v8.itertuples()):
        y=784-i*18.9
        if not i%2 or r.tissue=="Liver": rect(c,32,y-5,800,18.9,PALE if r.tissue=="Liver" else "#f6f8fa")
        hit=r.gap_holm<.05
        col=TEAL if hit else SUB
        text(c,39,y,names.get(r.tissue,r.tissue.replace("_"," ")),10.9,TEAL if hit else INK,hit,limit=203)
        for tick in (-.4,0,.4,.8):
            line(c,scale(tick),y-5,scale(tick),y+13.9,GRID if tick else "#8e9fa8",.6 if tick else 1.05)
        line(c,scale(r.gap_lo),y+4,scale(r.gap_hi),y+4,col,1.5 if hit else 1.1)
        circle(c,scale(r.gap_mean),y+4,3.6 if hit else 3,col)
        alt=v10.loc[r.tissue,"gap_mean"] if r.tissue in v10.index else float("nan")
        for x,v in [(258,r.n_site),(316,sign(r.nes)),(385,sign(r.gap_mean)),(728,f"{r.gap_holm:.3f}"),
                    (801,sign(alt) if alt==alt else "—")]:
            text(c,x,y,str(v),10.7,TEAL if hit else INK,hit,"center")
    for tick in (-.4,0,.4,.8): text(c,scale(tick),y-19,f"{tick:g}".replace("-","−"),10,SUB,False,"center")

