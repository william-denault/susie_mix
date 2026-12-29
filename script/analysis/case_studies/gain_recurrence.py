"""Check if a disjoint Slider set's exact lead also leads a SuSiE CS elsewhere."""
import csv,sys,re
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import defaultdict
from gain_examples import SOURCES,read,write,key,sha,folder

def analyse(src,stage):
    csv.field_size_limit(16000000)
    rows=[]
    study=[]
    calls=list(read(src/'gain_regions.csv'))
    for m in ['npmle','unimodal']:
        gain={key(r):r for r in calls if r['method']==m and float(r['threshold'])==.05}
        assert len(gain)==(2279 if m=='npmle' else 2257)
        other=defaultdict(list)
        prior=defaultdict(set)
        keep=[]
        for r in read(folder(m)/'agreement_cs.csv'):
            k=key(r)
            if r['model']=='additive':
                if k in gain:prior[k].update(r['members'].split(';'))
                if float(r['purity'])>.50:other[r['gene'],r['lead_snp']].append(r)
            elif r['model']=='slider' and float(r['purity'])>.50 and k in gain:
                keep.append(r)
            if (r['gene']=='NMRK1' and r['tissue'] in ('Nerve','Ovary','Thyroid')
                and float(r['purity'])>.50):
                study.append(dict(prior=m,**{f:r[f] for f in ['gene','tissue','model','cs','lead_snp','n_snps','lead_pip','members']}))
        assert len(keep)==sum(int(r['slider_hp']) for r in gain.values())
        for r in keep:
            k=key(r)
            if prior[k].intersection(r['members'].split(';')):continue
            rec=[z for z in other[r['gene'],r['lead_snp']] if z['tissue']!=r['tissue']]
            single=[z for z in rec if z['n_snps']=='1']
            rows.append(dict(**gain[k],cs=r['cs'],n_snps=r['n_snps'],lead_snp=r['lead_snp'],lead_pip=r['lead_pip'],
                             other_tissues='|'.join(sorted(set(z['tissue'] for z in rec))),
                             other_singletons='|'.join(sorted(set(z['tissue'] for z in single)))))
        j=[z for z in rows if z['method']==m]
        for label,keep in [('all',j),('no δ call',[z for z in j if z['called_sets']=='neither'])]:
            print(m,label,'disjoint sets',len(keep),'recurrent',sum(bool(z['other_tissues']) for z in keep),
                  'distinct pairs',len({key(z) for z in keep}),'distinct gene–leads',len({(z['gene'],z['lead_snp']) for z in keep}))
        ex,=[z for z in j if z['gene']=='NMRK1' and z['tissue']=='Nerve']
        assert ex['lead_snp']=='chr9_75069774_A_C_b38_A' and ex['called_sets']=='neither' and ex['forced_mass']=='none'
        assert {'Ovary','Thyroid'}<=set(ex['other_singletons'].split('|'))
        for t in ['Ovary','Thyroid']:
            for fit in ['additive','slider']:
                a,=[r for r in study if r['prior']==m and r['tissue']==t and r['model']==fit and r['lead_snp']==ex['lead_snp']]
                assert a['n_snps']=='1' and float(a['lead_pip'])>.95
    write(stage/'disjoint_leads.csv',rows)
    write(stage/'nmrk1.csv',study)

if __name__=='__main__':
    name,dest=sys.argv[1:]
    assert __debug__ and all(re.fullmatch('[a-z0-9_]+',x) for x in [name,dest])
    src=Path('summary/analysis')/name
    out=src.parent/dest
    if out.exists():raise FileExistsError(out)
    SOURCES.add(Path('script/analysis/case_studies/gain_recurrence.py'))
    with TemporaryDirectory(dir=out.parent) as f:
        stage=Path(f)/dest
        stage.mkdir()
        analyse(src,stage)
        write(stage/'inputs.csv',[dict(path=p.as_posix(),sha256=sha(p)) for p in sorted(SOURCES)])
        stage.rename(out)
