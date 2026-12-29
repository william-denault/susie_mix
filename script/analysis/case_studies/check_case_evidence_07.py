"""Run after scan_review_07.py. Pass the run suffix and the compiled manuscript source directory."""
import csv, sys, hashlib, re
from pathlib import Path

if not __debug__ or len(sys.argv)!=3 or not sys.argv[1].isdigit():
    raise SystemExit("python check_case_evidence_07.py 07 /path/to/Slider_GTeX")
A=Path('summary/analysis')
out=A/('case_review_66323625_'+sys.argv[1])
tex=Path(sys.argv[2])/'suppl_text/itg_platelet_records.tex'
sources={tex}
def rows(name):
    p=A/(name+'.csv')
    sources.add(p)
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def single(rr,**kw):
    r,=[x for x in rr if all(x[k]==v for k,v in kw.items())]
    return r

# Match each printed accession, target link, H4 and CLPP to its own record.
tab=tex.read_text(encoding='utf8')
plates=rows('itg_review_65958480_01/liver_platelets')
assert len(plates)==len(set(r['studyId'] for r in plates))==13
assert len(set(re.findall(r'\\citep\{([^}]*)\}',tab)))==9
for r in plates:
    line,=[s for s in tab.splitlines() if r['studyId'] in s]
    assert r['leadVariantId']=='16_31393250_T_C' and r['numberColocalisingVariants']=='1'
    assert (r['otherCredibleSetId']+'}{%.6f} & %.4f'%(float(r['h4']),float(r['clpp']))) in line,line
portal=rows('itg_review_65958480_01/portal')
liver=single(portal,release='gtex_v8',tissue='Liver')
assert liver['n_site']=='208' and '%.2e'%float(liver['pValue'])=='1.24e-16'
public=rows('switch_portal_01/aggregates')
for v in ['gtex_v8','gtex_v10']:
    t=[r for r in public if r['release']==v and r['gene']=='TPSD1']
    assert len(t)==4 and max(t,key=lambda r:float(r['midpoint_gap']))['rsid']=='rs8051930'
    assert min(t,key=lambda r:float(r['pValue']))['rsid']=='rs2745084'
assert all(float(r['H4'])>.9999 for r in rows('itg_review_65958480_01/components')
           if r['method']=='npmle' and r['signal']=='1' and r['lead_snp']=='chr16_31393250_T_C_b38'
           and r['tissue'] in ('Adipose Tissue','Liver','Colon','Breast'))
# Fixed SNP identities across refits. Verify actual CS membership, not just lead proximity.
raw='cyp_stability_v2_66277124/'
paired=rows(raw+'paired')
assert len(paired)==46 and sum(x['s_cs_size_extended']!=x['s_cs_size_replay'] for x in paired)==8
assert all(x['s_cs_lead_replay']==x['s_cs_lead_extended'] for x in paired)
fits=rows(raw+'fits')
cs=rows(raw+'components')
def getsets(t,pr,fit,stage='extended'):
    return {int(c['lead'].split('_')[1]):set(c['members'].split(';')) for c in cs
        if c['tissue']==t and c['prior']==pr and c['stage']==stage and c['model']==fit and c['hp']=='TRUE'}
for pr,k,l in [('npmle',19,35),('unimodal',18,34)]:
    T=getsets('Thyroid',pr,'primary_fixed')
    G=getsets('Adrenal Gland',pr,'primary_fixed')
    assert 15935840 in T and 15934939 in G
    assert len(T[15917047])==k and len(G[15917047])==l
    assert len(T[15917047]&G[15917047])==k-3
    assert 15917047 not in getsets('Thyroid',pr,'primary_ld_fixed')
    for condition,has in [('full',True),('primary_fixed',False),('secondary_fixed',True),
                          ('all_fixed',False),('primary_only',True),('secondary_only',False)]:
        skin=getsets('Skin',pr,condition)
        assert len(skin[49762292])==1 and (49761973 in skin)==has
        if has:assert len(skin[49761973])==1
G=getsets('Adrenal Gland','npmle','full')[15917047]
T=getsets('Thyroid','npmle','full')[15917047]
assert T<G and len(G)==25 and len(T)==2
assert len(G & getsets('Adrenal Gland','npmle','primary_fixed')[15917047])==24
assert len(getsets('Adrenal Gland','npmle','all_fixed')[15917047])==33
for t,n in [('Skin',1),('Thyroid',2),('Adrenal Gland',2)]:
    x=single(fits,stage='no_null_check',tissue=t)
    assert int(x['n_cs'])==n
    if t=='Adrenal Gland':
        assert getsets(t,x['prior'],x['model'],'no_null_check')==getsets(t,'npmle','all_fixed')
raw_lbf=rows('validated_lbf_66173564_01/evidence')
for pr,a,b in [('npmle',88.71,8.26),('unimodal',88.68,8.30)]:
    assert [round(float(single(raw_lbf,gene='TSKS',tissue='Skin',model=pr,cs=c)['component_lbf']),2) for c in ['L1','L2']]==[a,b]
ref=rows('cyp27_v1_66213724/all/reference')
for pr in ('npmle','unimodal'):
    r=single(ref,prior=pr,tissue='Adrenal Gland')
    assert r['shared_n_thyroid']=='121' and r['shared_secondary_n2_thyroid']=='3'
draws=rows('primary_subsample_review_66197944_01/checks')
for n,v in [('115','2'),('141','3'),('pooled','5')]:
    assert single(draws,n=n,model='npmle')['distinct_P_S']==v
    assert single(draws,n=n,model='additive')['distinct_P_S']=='0'
assert single(draws,n='pooled',model='npmle')['two_cs_without_pair']=='22'
members=rows('case_inputs_04_66323625/members')
def snps(g,m,c,t=None):
    return {int(x['bp']) for x in members if x['gene']==g and x['model']==m and x['cs']==c and (not t or x['tissue']==t)}
assert snps('TCERG1L','npmle','L4')=={131203047,131204514}
assert snps('TCERG1L','npmle','L2')=={131203144,131203040}
assert len(snps('FAM118A','npmle','L2')&snps('FAM118A','additive','L2'))==39
assert snps('FAM118A','npmle','L1')==snps('FAM118A','additive','L1')=={45411657,45335169}
assert snps('CYP4F11','npmle','L1','Small Intestine')<snps('CYP4F11','additive','L1','Small Intestine')
assert snps('TEKT3','npmle','L1')|snps('TEKT3','npmle','L2') < snps('TEKT3','additive','L1')
assert {3116586,3158913}<=snps('ZNF205','npmle','L1')
assert snps('TPSD1','npmle','L1')=={1245817}
with (out/'evidence_sha256.csv').open('x',encoding='utf8',newline='') as f:
    w=csv.writer(f)
    w.writerow(['source','sha256'])
    for p in sorted(sources):
        w.writerow([p.as_posix() if p!=tex else 'Slider_GTeX/suppl_text/'+tex.name,hashlib.sha256(p.read_bytes()).hexdigest()])
print('Platelet table, public comparisons, restriction experiments, donor overlap, subsamples and scan membership verified.')
