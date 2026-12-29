"""Recount the greater-CS cells and assemble the GTEx comparison examples."""
import csv, hashlib, re, sys, zipfile
from collections import defaultdict, Counter
from pathlib import Path
from tempfile import TemporaryDirectory

SCAN=Path('slider_fit_npmle_unimod/summaries')
BASE=Path('summary/analysis/gtex_case_extensions_65958480_02')
MIX=Path('summary/susie_mix/iteration_018_snp/e1997c7d83caa2c6e82a0fcef191cbf6/tables')
SUPPORT=Path('enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables')
MEMBERS=SUPPORT.parents[2]/'mix18_followup'/SUPPORT.parent.name/'20261225T224609_2437963/tables/cs/cs_membership.csv'
KEYS=[('L1TD1','Blood Vessel'),('L1TD1','Salivary Gland'),('L1TD1','Lung'),
      ('LGALS7','Salivary Gland'),('KANK3','Testis'),('NMRK1','Nerve'),('PIGZ','Skin'),('GSTM3','Nerve')]
SOURCES={Path('script/analysis/case_studies/gain_examples.py'),Path('script/analysis_slider_npmle_unimod/slider_em_utils.R')}
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    SOURCES.add(p)
    with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def write(p,rows):
    rows=list(rows)
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def key(r):return r['gene'],r['tissue']
def folder(m):return SCAN/m/'vs_susie1.0'
def sets(m):
    return [r for r in read(folder(m)/'plot/slider_case_credible_sets.csv') if float(r['purity'])>.50]

def census(out):
    counts=[]
    detail=[]
    for method in ['npmle','unimodal']:
        gain={key(r):r for r in read(folder(method)/'plot/slider_case_index.csv') if r['slider_more']=='TRUE'}
        membership={(key(r),r['cs']):r for r in read(MEMBERS) if r['method']==method and key(r) in gain}
        found=defaultdict(list)
        for r in sets(method):
            k=key(r)
            if k not in gain:continue
            a=membership[k,r['cs']]
            assert abs(float(a['cs_lfsr'])-float(r['cs_lfsr']))<1e-9
            assert r['lead_snp'].startswith(a['lead_snp']+'_')
            found[k].append((r,a['additive_cs']!='NA'))
        assert set(gain)==set(found) and sum(map(len,found.values()))==len(membership)
        for cut in [.05,.10]:
            tally=Counter()
            for k,rr in sorted(found.items()):
                a,b=[int(gain[k]['n_cs_'+s]) for s in ('additive','slider')]
                assert len(rr)==b>a and 0<=sum(pair for r,pair in rr)<=a
                m=[float(r['cs_forced_mass']) for r,pair in rr]
                assert all(0<=v<=1 for v in m)
                support='none' if max(m)==0 else 'all' if min(m)==1 else 'mixed'
                matched=any(float(r['cs_lfsr'])<cut and pair for r,pair in rr)
                unmatched=any(float(r['cs_lfsr'])<cut and not pair for r,pair in rr)
                group=('both' if unmatched else 'matched_only') if matched else ('unmatched_only' if unmatched else 'neither')
                for label,yes in [('all_gains',True),('no_call',group=='neither'),('no_call_forced_'+support,group=='neither'),(group,group!='neither')]:
                    if yes:
                        tally[label,'n']+=1
                        tally[label,'diff']+=b-a
                detail.append(dict(method=method,threshold=cut,gene=k[0],tissue=k[1],susie_hp=a,slider_hp=b,
                                   called_sets=group,forced_mass=support,minimum_cs_lfsr=min(float(r['cs_lfsr']) for r,pair in rr)))
            for label in ['all_gains','no_call','no_call_forced_none','no_call_forced_mixed','no_call_forced_all','matched_only','unmatched_only','both']:
                counts.append(dict(method=method,threshold=cut,group=label,regions=tally[label,'n'],
                                   gross_extra_sets=tally[label,'diff'],all_gain_regions=len(gain)))
            assert sum(tally['no_call_forced_'+s,'n'] for s in ['none','mixed','all'])==tally['no_call','n']
            assert sum(tally[s,'n'] for s in ['no_call','matched_only','unmatched_only','both'])==len(gain)
            print(method,cut,'no call',tally['no_call','n'],'of',len(gain),'no forced mass',tally['no_call_forced_none','n'])
    write(out/'census.csv',counts)
    write(out/'gain_regions.csv',detail)

def export_zip(out,targets):
    write(out/'targets.csv',targets)
    contents={}
    for name,p in [('targets.csv',out/'targets.csv'),('export.R',Path('script/analysis/case_studies/lbf/export.R')),
                   ('run.sh',Path('job/analysis/case_lbf_plus.sh'))]:
        if p.parent!=out:SOURCES.add(p)
        contents['case_lbf_plus/'+name]=p.read_bytes().replace(b'\r\n',b'\n')
    contents['case_lbf_plus/SHA256SUMS']=''.join(f"{hashlib.sha256(v).hexdigest()}  {k}\n" for k,v in contents.items()).encode()
    with zipfile.ZipFile(out/'case_lbf_plus.zip','w') as z:
        for k,v in contents.items():z.writestr(zipfile.ZipInfo(k),v,compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(out/'case_lbf_plus.zip') as z:
        assert z.testzip() is None and all(z.read(k)==v for k,v in contents.items())

def cases(out):
    src=folder('npmle')/'plot'
    covered={key(r) for r in read(BASE/'targets.csv')}
    fit_index={key(r):r for r in read(src/'slider_case_index.csv')}
    want=set(KEYS)|{k for k in fit_index if k[0] in {'KANK3','L1TD1','LGALS7'}}
    targets=[dict(gene=k[0],tissue=k[1],file=fit_index[k]['file']) for k in sorted(want-covered)]
    assert len(targets)==12 and len(set(t['gene'] for t in targets))==6
    export_zip(out,targets)
    comp=[r for r in read(BASE/'components.csv') if key(r) in KEYS]
    regs={key(r):r for r in read(BASE/'regions.csv') if key(r) in KEYS}
    by={(key(r),r['model'],r['cs']):r for r in comp}
    baseline={key(r):r for r in read(folder('npmle')/'agreement_summary.csv') if key(r) in KEYS}
    pages={key(r):r for r in read(src/'slider_page_index.csv') if r['status']=='ok' and r['folder']!='slider_lead_lfsr_lt_0.05'}
    e={key(r):r for r in read(Path('output/slider_expression/npmle/gene_tissue.csv')) if key(r) in KEYS}
    masks={(key(r),r['cs']):r for r in read(SUPPORT/'cs_mask.csv') if r['model']=='npmle' and key(r) in KEYS}
    mix=Counter(key(r) for r in read(MIX/'mix_cs.csv') if r['retained']=='TRUE')
    matched={(key(r),r['slider_cs']):r for r in read(folder('npmle')/'agreement_matches.csv') if min(float(r['additive_purity']),float(r['slider_purity']))>.5}
    from_scan={(key(r),r['cs']):r for r in sets('npmle') if key(r) in KEYS}
    special=('KANK3','Testis')
    assert special not in regs and baseline[special]['additive_status']=='missing_tissue'
    assert pages[special]['baseline_available']=='FALSE' and special not in mix
    r=dict.fromkeys(next(iter(regs.values())),'')
    r.update(gene=special[0],tissue=special[1],n=e[special]['n'],npmle_hp='2',sample_check='unavailable')
    regs[special]=r
    for (k,cs),x in from_scan.items():
        if k==special:
            c=dict.fromkeys(comp[0],'')
            for fld in c.keys() & x.keys():c[fld]=x[fld]
            c.update(model='npmle',retained='True',lead_position=x['lead_snp'].split('_')[1])
            comp.append(c)
            by[k,'npmle',cs]=c
    for c in comp:
        k=key(c)
        cs=c['cs']
        for f in ['matched','add_cs','cs_forced_mass','lead_dup']:c[f]=''
        if c['model']!='npmle' or c['retained']!='True':continue
        info=from_scan[k,cs]
        assert c['lead_snp']==info['lead_snp'] and c['lead_lfsr']==info['lead_lfsr']
        c['cs_forced_mass']=info['cs_forced_mass']
        q=matched.get((k,cs))
        c.update(matched='TRUE' if q else 'FALSE',add_cs=q['additive_cs'] if q else '')
        if k!=special:
            mask=masks[k,cs]
            c.update(lead_dup=mask['lead_dup'],n_dup=mask['n_dup'],lead_tied=mask['lead_tied'])
    for k in KEYS:
        r=regs[k]
        assert int(r['n'])==int(e[k]['n']) and int(r['npmle_hp'])==sum(q==k for q,cs in from_scan)
        r.update(tss=baseline[k]['tss'],zero_fraction=e[k]['zero_fraction'],mix_hp=mix[k] if k!=special else '',
                 original=(src/pages[k]['pdf']).as_posix(),page=pages[k]['page'],in_first_job=int(k in covered))
    assert by[('L1TD1','Blood Vessel'),'npmle','L3']['overlap_hp']==''
    assert by[('LGALS7','Salivary Gland'),'npmle','L1']['lead_dup']=='TRUE'
    # Verify that the exact four SNPs recur, including the counted allele.
    csv.field_size_limit(16000000)
    for m in ['npmle','unimodal']:
        checks=[set(r['members'].split(';')) for r in read(folder(m)/'agreement_cs.csv') if r['gene']=='L1TD1'
                and r['model']=='slider' and (r['tissue'],r['cs']) in [('Lung','L1'),('Salivary Gland','L2')]]
        assert len(checks)==2 and checks[0]==checks[1] and len(checks[0])==4
    write(out/'regions.csv',[regs[k] for k in KEYS])
    write(out/'components.csv',comp)
    print(len(KEYS),'illustrations,',len(targets),'new pairs for direct extraction')

if __name__=='__main__':
    name=sys.argv[1]
    assert __debug__ and re.fullmatch('[a-z0-9_]+',name)
    dest=Path('summary/analysis')/name
    if dest.exists():raise FileExistsError(dest)
    with TemporaryDirectory(dir=dest.parent) as folder_tmp:
        stage=Path(folder_tmp)/name
        stage.mkdir()
        census(stage)
        cases(stage)
        write(stage/'inputs.csv',[dict(path=p.as_posix(),sha256=sha(p)) for p in sorted(SOURCES)])
        stage.rename(dest)
