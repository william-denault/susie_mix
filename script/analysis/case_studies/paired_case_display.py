"""Audit both tracks of archived case plots for a local preview. No original estimates are inferred from box summaries."""
from pathlib import Path
import sys, hashlib
import pandas as pd, numpy as np
from pypdf import PdfReader
sys.path[:0]=['script/plot/analysis','script/plot/functions']
from gtex_case_pdfs import check_page
from gtex_extension_graphics import marks
P=Path('slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/plot')
A=Path('summary/analysis')
B=A/'manuscript_panels_66277124_01'
U=P.parents[2]/'unimodal/vs_susie1.0/plot'
run=sys.argv[1]
assert run.isdigit()
out=A/('paired_panels_66277124_'+run)
assert not out.exists()
src=set()
def read(p,**k):
    src.add(p)
    return pd.read_csv(p,**k)
cases=read(B/'sets.csv')[['gene','tissue']].drop_duplicates()
cases=cases[~((cases.gene=='MDGA1')&cases.tissue.isin(['Thyroid','Blood']))]
cases=pd.concat([cases,pd.DataFrame([['RGS11','Blood Vessel'],['RGS11','Muscle'],['KIAA1549L','Heart'],['CKS1B','Liver']],columns=cases.columns)])
keys=['gene','tissue','cs','lead_snp']
allsets=read(P/'slider_case_credible_sets.csv',dtype=str,keep_default_na=False)
z=cases.merge(allsets)
z=z[z.purity.astype(float)>.5]
stats='n_snps purity lead_pip lead_delta_mean lead_lfsr cs_lfsr lead_n0 lead_n1 lead_n2 lead_delta_forced converged'.split()
other=read(U/'slider_case_credible_sets.csv')
u=read(U/'multi_tissue_slider/high_purity_members.csv')
q,=u[(u.gene=='RGS11')&(u.tissue=='Muscle')&u.lead].itertuples()
assert q.n_cs==1 and q.purity==1 and min(q.n0,q.n1,q.n2)>=5
extra=[q.gene,q.tissue,q.cs,q.snp,1,1,q.pip,q.delta_mean,q.lfsr,q.lfsr,q.n0,q.n1,q.n2,False,q.converged]
other=pd.concat([other[keys+stats],pd.DataFrame([extra],columns=keys+stats)])
sets=z[keys+stats].merge(other.loc[other.purity>.5,keys+stats],on=keys,how='left',suffixes=('','_uni'),validate='1:1')
e=read(A/'gtex_critical_65958480_01/audit.csv')[['gene','tss']].drop_duplicates()
sets=sets.merge(e,on='gene',validate='m:1')
assert len(sets)==len(z)==27 and not sets.lead_pip_uni.isna().any(), sets[sets.lead_pip_uni.isna()]
sets['bp']=sets.lead_snp.str.split('_').str[1].astype(int)
pages=cases.merge(read(P/'slider_page_index.csv',dtype=str,keep_default_na=False))
ns=cases.merge(read(P.parent/'agreement_likelihood_audit.csv'))
cs=cases.merge(read(P.parent/'agreement_cs.csv'))
cs['model']=cs.model.replace('slider','npmle')
cs['bp']=cs.lead_snp.str.split('_').str[1].astype(int)
points,reg,memb,checks=[],[],[],[]
def select(df):return df[(df.gene==g)&(df.tissue==t)]
for g,t in cases.itertuples(index=False,name=None):
    f=select(pages).to_dict('records')
    pg=next((x for x in f if x['folder'].startswith('slider_more_cs/')), f[0])
    path=P/pg['pdf'];src.add(path)
    rows=select(z).to_dict('records')
    n=int(select(ns).n_slider.iloc[0])
    pdf=PdfReader(path);page=pdf.pages[int(pg['page'])-1]
    check_page(page,dict(**pg,method='npmle',donors=n),rows)
    tracks,groups,_=marks(page,rows)
    for row in rows:
        for gt,(obs,stats1) in enumerate(groups[row['cs']]):
            assert len(obs)==int(row['lead_n'+str(gt)])
            for _,v in sorted(obs,key=lambda q:q[1]):
                points.append([g,t,row['cs'],row['lead_snp'],gt,round(v,6)])
    for model,track in zip(['additive','npmle'],tracks):
        b=select(cs[cs.model==model])
        mask=[(round(x*1e6),round(np.clip(y,0,1),8)) for x,y,m in track if not m]
        assert len(mask)==int(select(ns).n_snps_slider.iloc[0]),(model,g,t,len(mask))
        bp=np.array([x for x,y in mask]);pip=np.array([y for x,y in mask])
        # Match lead by position and PIP jointly. Discard no observations.
        for a in b.itertuples():
            dist=abs(bp-a.bp)/100+abs(pip-a.lead_pip)/.0002
            j=int(dist.argmin())
            assert dist[j]<2,(g,t,model,a.cs,a.bp,dist[j])
            checks.append([g,t,model,a.cs,int(bp[j]-a.bp),pip[j]-a.lead_pip,str(path),pg['page']])
            bp[j]=a.bp;pip[j]=a.lead_pip
            marks1=sorted([(round(x*1e6),round(np.clip(y,0,1),8)) for x,y,m in track if m and m[0]==a.cs])
            seq=sorted([(int(s.split('_')[1]),s) for s in a.members.split(';')])
            if a.purity>.5:
                assert len(seq)==len(marks1)==a.n_snps,(g,t,model,a.cs,len(marks1),len(seq))
            # Low-purity sets without rings are indicated by lead and counts only.
            for ix,(u,snp) in enumerate(seq):
                if marks1:
                    coord,v=marks1[ix]
                    assert abs(coord-u)<90,(g,t,model,coord,u)
                else:v=None
                if snp==a.lead_snp:v=a.lead_pip
                memb.append([g,t,model,a.cs,snp,u,v,snp==a.lead_snp,a.purity,a.n_snps])
        reg.extend([g,t,model,x,y] for x,y in zip(bp,pip))
    pdf.close()
cols='tissue pip n0 n1 n2 delta_mean delta_lo delta_hi lfsr'.split()
forest=read(B/'forest.csv')
w=read(P/'multi_tissue_slider/high_purity_members.csv',usecols=cols+['gene','snp'])
w=w[(w.gene=='RGS11')&(w.snp=='chr16_276040_A_T_b38_A')]
assert len(w)==4
forest=pd.concat([forest,w[cols+['gene']]])
data=dict(sets=sets,points=pd.DataFrame(points,columns='gene tissue cs lead_snp genotype expression'.split()),
 regional=pd.DataFrame(reg,columns='gene tissue model bp pip'.split()),
 members=pd.DataFrame(memb,columns='gene tissue model cs snp bp pip lead purity n_snps'.split()),
 checks=pd.DataFrame(checks,columns='gene tissue model cs bp_deviation pip_deviation source page'.split()),
 forest=forest,refits=read(B/'refits.csv'),coloc=read(B/'coloc.csv'))
out.mkdir()
for n,d in data.items():
    print(n,len(d))
    d.to_csv(out/(n+'.csv'),index=False,float_format='%.12g')
def h(f):
    with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
src.update([Path('script/analysis/case_studies/paired_case_display.py'),Path('script/plot/functions/gtex_extension_graphics.py'),Path('script/plot/functions/gtex_case_graphics.py'),Path('script/plot/analysis/gtex_case_pdfs.py')])
pd.DataFrame([[p.as_posix(),h(p)] for p in sorted(src)+sorted(out.glob('*.csv'))],columns=['path','sha256']).to_csv(out/'manifest.csv',index=False)

