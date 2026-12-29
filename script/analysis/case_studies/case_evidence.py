"""GTEx case extension. Run from susie_mix and pass a fresh output ID."""
from pathlib import Path
from collections import defaultdict, Counter
import csv, math, sys, re, hashlib
from tempfile import TemporaryDirectory

BASE=Path("slider_fit_npmle_unimod/summaries")
CO=BASE/"followup/both/94cfcce881b98d68571164dbf11a29c1"
REVIEW=Path("summary/analysis/gtex_cases_65958480_01")
OLD=Path("plot/analysis/gtex_cases_visual_65958480_05")
PRIOR=Path("output/figure_manuscript/priors/prior_ranked.csv")
MIX=Path("summary/susie_mix/iteration_018_snp/e1997c7d83caa2c6e82a0fcef191cbf6/tables/snps.csv")
DNASE=Path("enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables/all/cs_scores.csv")
PRIORS=("npmle","unimodal")
sources=set()
csv.field_size_limit(16*1024*1024)
def data(path):
    sources.add(path)
    with path.open(encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)

def save(path,rows):
    rows=list(rows)
    with path.open("w",encoding='utf8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)

def key(r):return r["gene"],r["tissue"]
def root(m):return BASE/m/"vs_susie1.0"
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,'sha256').hexdigest()
def closer(a,b):return math.isclose(float(a),float(b),abs_tol=1e-7,rel_tol=1e-9)

def component_bfs(wanted):
    # Followup_coloc.R fc_posterior: H1/H0 = p1 * sum(overlap SNP BFs).
    # Divide by the fraction of BF mass retained, then average over the
    # FULL eQTL SNP universe under equal SNP weights, never over CS members.
    cfg,=data(CO/'settings.csv')
    p1=float(cfg['p1'])
    assert p1==1e-4
    for f in ('followup_coloc.R','followup_fits.R'):
        sources.add(Path('script/analysis_slider_npmle_unimod')/f)
    evidence={}
    counts=Counter()
    for x in data(CO/'all_reported/coloc_pairs.csv'):
        k=key(x)
        if k not in wanted or x['status']!='ok' or x['lbf_status']!='ok': continue
        a,b,mass=map(float,(x['H0'],x['H1'],x['eqtl_bf_mass']))
        if min(a,b)<1e-300: continue
        assert .89999999<=mass<=1.00000001
        name='additive' if x['model']=='additive' else x['method']
        assert x['model'] in ['additive','slider']
        q=(*k,name,x['cs'])
        total=math.log(b)-math.log(a)-math.log(p1)-math.log(mass)
        if q in evidence:assert closer(evidence[q][0],total)
        evidence[q]=(total,x['component'],x['n_snps'],x['lead_snp'])
        counts[q]+=1
    return evidence,counts

def build(out):
    old={key(r) for r in data(OLD/'panels.csv')}
    old.update({('PWP2','Thyroid'),('TOX2','Nerve'),('NBPF26','Blood')})
    sets={(*key(r),r['cs']):r for r in data(REVIEW/'sets.csv') if r['method']=='npmle'}
    choose={key(r) for r in sets.values() if r['additive'] and float(r['cs_lfsr'])<.05 and abs(float(r['lead_delta_mean']))>.42}
    ids={r['gene']:r['file'] for r in data(root('npmle')/'plot/slider_case_index.csv')}
    more={key(r) for r in data(root('npmle')/'plot/slider_case_index.csv') if r['slider_more']=='TRUE'}
    assert len(more)==2279
    tsks={('TSKS',r['tissue']) for r in data(PRIOR)}
    wanted=more|old|choose|tsks
    assert len(tsks)==27
    ev,counts=component_bfs(wanted)
    rows=defaultdict(list)
    meta={}
    feature='lead_n0 lead_n1 lead_n2 lead_delta_mean lead_lfsr cs_delta_mean cs_lfsr lead_delta_forced'.split()
    for m in PRIORS:
        for r in data(root(m)/'plot/slider_case_credible_sets.csv'):
            if key(r) in wanted:
                assert ids[r['gene']]==r['file']
                meta[*key(r),m,r['cs']]=r
        for r in data(root(m)/'plot/multi_tissue_slider/high_purity_members.csv'):
            if r['gene']=='TSKS' and r['lead']=='TRUE':
                assert r['status']=='ok'
                z=dict(lead_snp=r['snp'],lead_delta_mean=r['delta_mean'],lead_lfsr=r['lfsr'],
                       lead_n0=r['n0'],lead_n1=r['n1'],lead_n2=r['n2'],lead_delta_forced='FALSE')
                q=(*key(r),m,r['cs'])
                if q in meta:assert meta[q]['lead_snp']==z['lead_snp'] and closer(meta[q]['lead_delta_mean'],z['lead_delta_mean'])
                else:meta[q]=z
        for r in data(root(m)/'agreement_cs.csv'):
            k=key(r)
            if k not in wanted:continue
            name='additive' if r['model']=='additive' else m
            if m!='npmle' and name=='additive':continue
            q=(*k,name,r['cs'])
            hp=float(r['purity'])>.5
            d=meta.get(q,{})
            if d: assert d['lead_snp']==r['lead_snp']
            note=sets.get((*k,r['cs']),{}) if name=='npmle' else {}
            if note:assert note['lead_snp']==r['lead_snp']
            full=''
            if q in ev:
                full,comp,size,lead=ev[q]
                assert comp==r['component'] and size==r['n_snps'] and (r['lead_snp'].startswith(lead+'_') or r['lead_snp']==lead),q
            entry={c:r[c] for c in 'gene tissue cs component n_snps purity lead_snp lead_pip'.split()}
            entry.update(model=name,retained=hp,component_logbf_uniform=full,bf_checks=counts[q],
                         **{c:d.get(c,'') for c in feature},**{c:note.get(c,'') for c in ('n_dup','zero_fraction','lead_tied')},
                         members=set(r['members'].split(';')))
            assert len(entry['members'])==int(entry['n_snps'])
            rows[k,name].append(entry)
    # Additional evidence for the lead, reported separately from Slider lfsr.
    mix={(*key(r),r['snp']):r for r in data(MIX) if key(r) in old|choose}
    dn={(*key(r),r['cs']):r for r in data(DNASE) if r['model']=='npmle' and r['annotation']=='dnase_cluster_pooled' and key(r) in old|choose}
    audit={}
    for m in PRIORS:
        for r in data(root(m)/'agreement_likelihood_audit.csv'):
            k=key(r)
            if k not in wanted:continue
            audit[k,m]=r
    observed=[]
    details=[]
    multi=set()
    for k in sorted(wanted):
        if (k,'npmle') not in audit:
            assert k in old or k in tsks
            continue
        a=rows[k,'additive']
        nr=audit[k,'npmle']
        u=audit.get((k,'unimodal'))
        region=dict(gene=k[0],tissue=k[1],file=ids[k[0]],n=nr['n_additive'],n_snps=nr['n_common_snps'],
                    sample_check=nr['sample_check'],susie_all=len(a),susie_hp=sum(z['retained'] for z in a))
        for m,r in [('npmle',nr),('unimodal',u)]:
            if not r:raise AssertionError((k,m))
            assert r['sample_check'] in ('ids_match','counts_match_ids_unavailable')
            assert r['n_additive']==r['n_slider']==region['n']
            assert r['n_snps_additive']==r['n_snps_slider']==r['n_common_snps']==region['n_snps'],k
            assert int(r['n_cs_additive'])==region['susie_hp'] and int(r['reported_n_cs_additive'])==len(a)
            assert len(rows[k,m])==int(r['reported_n_cs_slider'])
            assert sum(z['retained'] for z in rows[k,m])==int(r['n_cs_slider'])
            region[m+'_all']=len(rows[k,m])
            region[m+'_hp']=int(r['n_cs_slider'])
            region[m+'_D']=float(r['likelihood_difference'])
        high=[z for z in rows[k,'npmle'] if z['retained']]
        calls=[z for z in high if z['cs_lfsr']!='' and float(z['cs_lfsr'])<.05]
        net=len(high)-region['susie_hp']
        if net>=2:multi.add(k)
        if net>0:
            assert k in more and all(z['cs_lfsr']!='' for z in high)
        for name in ('additive',*PRIORS):
            for z in rows[k,name]:
                z['lead_position']=int(z['lead_snp'].split('_')[1])
                z['overlap_hp']=','.join(b['cs'] for b in a if b['retained'] and b['members']&z['members']) if name!='additive' else ''
                z['overlap_low']=','.join(b['cs'] for b in a if not b['retained'] and b['members']&z['members']) if name!='additive' else ''
                if z['component_logbf_uniform']!='':z['component_logbf_uniform']-=math.log(int(region['n_snps']))
                info=mix.get((*k,z['lead_snp']),{})
                z.update({f'mix_{c}':info.get(c,'') for c in ('pip','recessive_share','dominant_share')})
                z['pooled_dnase']=dn.get((*k,z['cs']),{}).get('lead_A','') if name=='npmle' else ''
                details.append({f:v for f,v in z.items() if f!='members'})
        pos=[z['lead_position'] for z in high]
        spans=sorted(abs(x-y) for i,x in enumerate(pos) for y in pos[:i])
        region.update(net_gain=net,n_called=len(calls),
            max_called_abs_lead_delta=max((abs(float(z['lead_delta_mean'])) for z in calls),default=''),
            max_called_abs_cs_delta=max((abs(float(z['cs_delta_mean'])) for z in calls),default=''),
            n_no_overlap=sum(not(z['overlap_hp'] or z['overlap_low']) for z in high),
            n_only_low=sum(not z['overlap_hp'] and bool(z['overlap_low']) for z in high),
            gap_min_bp=min(spans,default=''),gap_max_bp=max(spans,default=''))
        observed.append(region)
    assert len(multi)==202 and sum(r['net_gain']>0 for r in observed)==2279
    save(out/'regions.csv',observed)
    save(out/'components.csv',details)
    save(out/'multi_gain.csv',[r for r in observed if r['net_gain']>=2])
    # Restrict the remote read to biological examples and comparison strata.
    shortlist=multi|old|tsks|{key(r) for r in observed if r['susie_hp']==1 and r['npmle_hp']==2 and r['n_called']}|{k for k in choose if any(z['gene']==k[0] and z['tissue']==k[1] and z['additive']=='0' for z in sets.values())}
    shortlist.update([('CYP4F11','Adrenal Gland'),('CYP4F11','Thyroid'),('TPSD1','Small Intestine')])
    save(out/'targets.csv',[dict(gene=g,tissue=t,file=ids[g]) for g,t in sorted(shortlist)])
    print('Saved',len(observed),'regions,',len(details),'components,',len(shortlist),'RCC targets')
    sources.add(Path('script/analysis/case_studies/case_evidence.py'))
    save(out/'inputs.csv',[dict(path=p.as_posix(),sha256=sha(p)) for p in sorted(sources)])

if __name__=='__main__':
    label=sys.argv[1]
    assert __debug__ and re.fullmatch('[a-z0-9_]+',label)
    path=Path('summary/analysis')/label
    if path.exists():raise FileExistsError(path)
    with TemporaryDirectory(dir=path.parent) as tmp:
        work=Path(tmp)/label
        work.mkdir()
        build(work)
        work.rename(path)
