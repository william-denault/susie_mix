"""Aggregate completed tasks. Never infer a negative result from a missing fit."""
import csv, sys, io, os, hashlib, math
from pathlib import Path
from collections import defaultdict, Counter
from zipfile import ZipFile, ZIP_DEFLATED
import plan

B=Path(__file__).resolve().parent
def require(test,message):
    if not test: raise ValueError(message)
def flag(x):
    require(x in ('TRUE','FALSE','1','0',True,False),'Expected binary flag, found '+str(x))
    return x in ('TRUE','1',True)
def read(p):
    with p.open(encoding='utf8',newline='') as f: return list(csv.DictReader(f))
def csvbytes(rows):
    s=io.StringIO()
    names=list(dict.fromkeys(k for r in rows for k in r)) or ['id']
    w=csv.DictWriter(s,fieldnames=names,lineterminator='\n')
    w.writeheader();w.writerows(rows)
    return s.getvalue().encode()
def sha(data):return hashlib.sha256(data).hexdigest()
def pct(x,n):return round(100*x/n,6) if n else ''

def inputs(out,mode):
    tasks=plan.assign(mode)
    order=[r for t in tasks for r in t]
    require(read(out/'plan.csv')==order,'Changed task assignments')
    tabs={k:[] for k in ['regions','events','traces','benchmarks']}
    for j,block in enumerate(tasks,1):
        receipt=out/'done'/(str(j)+'.ok')
        checks={k:h for h,k in (line.split() for line in receipt.read_text().splitlines())}
        require(set(checks)==set(tabs),'Incomplete task receipt '+str(j))
        ids={r['id'] for r in block}
        for k,h in checks.items():
            p=out/'parts'/str(j)/(k+'.csv')
            require(hashlib.md5(p.read_bytes()).hexdigest()==h,'Artifact mismatch '+str(p))
            rows=read(p)
            require(all(r['id'] in ids for r in rows),'Wrong task or region')
            if k=='regions': require(len(rows)==len(ids) and {r['id'] for r in rows}==ids,'Incomplete task')
            tabs[k].extend(rows)
    return order,tabs

def classify(e,traces):
    # Re-derive the two contrasts independently from the arm-specific diagnostics.
    d={(z['prior'],z['arm']):z for z in traces}
    require(len(d)==len(traces),'Duplicate arms')
    def core(prior,scale):
        f,b,a,o=[d[prior,m] for m in ('full','primary_fixed','all_fixed','primary_only')]
        def v(r,key):return int(r[scale+'_'+key])
        ok=all(flag(z['ok']) for z in (f,b,a,o))
        need=v(f,'positive') and v(b,'negative') and v(f,'n')>v(b,'n')
        enough=v(o,'positive') and v(a,'negative') and v(o,'n')>v(a,'n')
        return ok,bool(need),bool(enough)
    ok,need,enough=core('npmle','native')
    require(ok==flag(e['core_ok']) and need==flag(e['necessary']) and enough==flag(e['sufficient'])
            and (need and enough)==flag(e['reciprocal']),'Core mismatch')
    for s in ['dosage','loose','strict']:
        require(all(core('npmle',s)[1:])==flag(e[s]),'Filter mismatch')
    hit=ok and need and enough
    if hit:
        require(all((pr,m) in d for pr,m in [('npmle','secondary_fixed'),('npmle','secondary_only'),
             ('standalone','standalone'),('standalone','no_null_check')]),'Missing controls')
        u=core('unimodal','native')
        require(u[0]==flag(e['u_ok']) and all(u[1:])==flag(e['u_reciprocal']) and
                all(core('unimodal','dosage')[1:])==flag(e['u_dosage']),'Prior mismatch')
    e['hit']=hit
    e['common_dosage']=hit and flag(e['dosage'])
    e['both_priors']=hit and flag(e['u_ok']) and flag(e['u_reciprocal'])
    e['large_shift']=hit and min(float(e['reverse_drop']),float(e['forward_gain']))>=.20
    e['specific']=hit and flag(e['secondary_ok']) and flag(e['secondary_specific'])
    e['variance_resistant']=hit and flag(e['standalone_ok']) and not flag(e['standalone_any_S'])
    e['controls_resolved']=hit and all(flag(e[k]) for k in ('u_ok','secondary_ok','standalone_ok'))
    e['robust']=all(e[k] for k in ('both_priors','common_dosage','specific','variance_resistant')) and (
           flag(e['u_dosage']) and flag(e['survives_proxy_check']) and not flag(e['s_all_forced']))
    e['not_purity_only']=hit and not flag(e['preexisting_separate']) and not flag(e['add_any_overlap'])
    e['active_negative_control']=e['specific'] and not flag(e['s_all_forced'])
    e['stable_cutoffs']=hit and flag(e['loose']) and flag(e['strict']) and flag(e['dosage'])
    e['ld_block_loss']=hit and int(e['p_ld_n'])>1 and e['ld_ok']!='' and flag(e['ld_ok']) and flag(e['ld_loss'])
    e['strict_example']=e['robust'] and e['not_purity_only'] and e['large_shift'] and e['active_negative_control']
    return e

flags=['hit','common_dosage','both_priors','large_shift','specific','variance_resistant','robust',
       'not_purity_only','active_negative_control','stable_cutoffs','ld_block_loss','strict_example']
def interpret(order,tabs,mode):
    rr={r['id']:r for r in tabs['regions']}
    require(len(order)==len(rr)==len(tabs['regions']),'Wrong region total')
    by=defaultdict(list); traces=defaultdict(list)
    for k,rows in tabs.items():
        for r in rows:
            base=rr[r['id']]
            require(all(base[l]==r[l] for l in ['gene','tissue']),'Region label mismatch')
            if k=='traces':traces[r['id'],r['i'],r['secondary']].append(r)
    if mode=='pilot':
        b=tabs['benchmarks']
        require(len(b)==24==len(set((r['gene'],r['tissue'],r['prior'],r['arm']) for r in b))
                and all(float(r['pip_error'])<1.e-6 and float(r['replay_error'])<1.e-6 for r in b),
                'Reference experiment failed')
    else:require(not tabs['benchmarks'],'Unexpected pilot rows')
    for e in tabs['events']:
        by[e['id']].append(classify(e,traces.pop((e['id'],e['i'],e['secondary']))))
    require(not traces,'Unmatched refit table')
    result=[]
    for p in order:
        row=rr[p['id']]
        require(row['gene']==p['gene'] and row['tissue']==p['tissue'] and row['P']==p['primary'],'Wrong primary')
        r=dict(p);r.update(row)
        ev=by[p['id']]
        require(len(ev)==int(r.get('targets','') or 0),'Missing secondary')
        require((r['status'] in ('tested','restricted_cap'))==bool(ev),'Incorrect test status')
        require(r['status'] in ('tested','restricted_cap','full_cap','below_two','stopped_below_two',
          'primary_forced','primary_displaced','ambiguous_anchors','no_new_target','background_displaced'),'Unknown status')
        r['failure']=r['status'] in ('full_cap','restricted_cap','ambiguous_anchors')
        r['eligible']=flag(r['p_eligible'])
        require(r['eligible']==(r['status']!='primary_forced'),'Eligibility mismatch')
        require(all(flag(e['core_ok'])==(r['status']=='tested') for e in ev),'Convergence mismatch')
        r['tested_targets']=len(ev)
        for k in flags:r[k]=any(e[k] for e in ev)
        r['necessary']=any(flag(e['core_ok']) and flag(e['necessary']) for e in ev)
        r['sufficient']=any(flag(e['core_ok']) and flag(e['sufficient']) for e in ev)
        r['primary_sign_measured']=r['hit'] and bool(r.get('p_lfsr',''))
        r['called_primary']=r['primary_sign_measured'] and float(r['p_lfsr'])<.05
        r['called_secondary']=any(e['hit'] and e.get('s_lfsr','') and float(e['s_lfsr'])<.05 for e in ev)
        r['primary_only_sign']=r['called_primary'] and any(e['hit'] and not flag(e['s_forced'])
            and float(e['s_lfsr'])>=.05 for e in ev)
        r['control_cap']=any(e['hit'] and not e['controls_resolved'] for e in ev)
        r['same_original_lead']=any(e['hit'] and flag(e['original_separate']) and e['secondary'] in p['s_leads'].split(';') for e in ev)
        r['no_ties']=any(e['hit'] and not flag(e['s_tie']) for e in ev) and not flag(r['anchor_tie'])
        r['screen_hit']=flag(p['gain']) and r['same_original_lead']
        if r['hit']:require(not r['failure'] and int(r['ext_n'])>int(r['a_n']),'Invalid gain')
        result.append(r)
    if mode=='pilot':
        require(any(x['gene']=='TSKS' and x['tissue']=='Skin' and x['hit'] for x in result),'Missing TSKS pattern')
    return result

def rates(rows):
    def tab(label,sub):
        n=len(sub);k=sum(r['hit'] for r in sub);failed=sum(r['failure'] for r in sub)
        c=sum(r['eligible'] for r in sub)
        row=dict(group=label,regions=n,genes=len(set(r['gene'] for r in sub)),eligible=c,
          evaluated=c-failed,unresolved=failed,original_gains=sum(flag(r['gain']) for r in sub),
          tested=sum(r['status']=='tested' for r in sub),reciprocal=k,hit_genes=len(set(r['gene'] for r in sub if r['hit'])),
          confirmed_pct=pct(k,n),max_if_all_unresolved_pct=pct(k+failed,n),eligible_confirmed_pct=pct(k,c),
          resolved_eligible_pct=pct(k,c-failed))
        for f in ['necessary','sufficient','screen_hit','no_ties','control_cap','primary_sign_measured','called_primary','called_secondary','primary_only_sign']+flags[1:]:
            row[f]=sum(r[f] for r in sub)
        return row
    single=[r for r in rows if r['a_n']=='1']
    groups=[('one_additive',single),('multiple_additive',[r for r in rows if r['a_n']!='1']),('all_in_run',rows),
        ('one_original_gain',[r for r in single if flag(r['gain'])]),
        ('one_original_no_gain',[r for r in single if not flag(r['gain'])]),
        ('one_no_extra_before_purity',[r for r in single if r['a_raw']=='1']),
        ('one_singleton_anchor',[r for r in single if r['a_size']=='1']),
        ('one_original_cap',[r for r in single if not flag(r['s_converged'])]),
        ('one_excluding_case_genes',[r for r in single if r['gene'] not in ('TSKS','CYP4F11')])]
    groups.extend(('one_tissue_'+t,[r for r in single if r['tissue']==t]) for t in sorted(set(r['tissue'] for r in single)))
    return [tab(k,v) for k,v in groups if v]
def publish(out):
    mode=(out/'run_mode.txt').read_text().strip()
    require(mode in ('pilot','screen','census'),'Unknown run mode')
    order,tabs=inputs(out,mode)
    rows=interpret(order,tabs,mode)
    counts=rates(rows)
    agg=[dict(status=k,n=v) for k,v in sorted(Counter(r['status'] for r in rows).items())]
    lines=['# Primary SNP restrictions in GTEx','',mode+' run. '+str(len(rows))+' gene–tissue pairs.',
           '','Count one event per region if the SAME secondary target passes both contrasts.',
           'The main analysis is the one-additive stratum. Read rates.csv with the protocol in README.md.',
           'The upper endpoint counts unresolved core comparisons as possible events. It is not a confidence interval.','']
    if mode=='pilot':
        lines+=['Pilot only. All 24 fixed-reference contrasts matched. Do not report pilot rates.','']
    if mode=='screen':
        lines+=['Original count gains only. These rates condition on selection and do not estimate the full census.',
                'For the narrower question of confirming the original screen, screen_hit tracks the same secondary SNP leading an original, separate retained set.','']
    for r in counts[:3]:
        lines+=['* {group} — {reciprocal}/{regions} confirmed ({confirmed_pct}%). '
                '{unresolved} unresolved, {robust} pass the additional controls.'.format(**r)]
    lines+=['','Secondary control and prior failures cannot support robustness. Inspect control_cap and the individual event rows.',
            'Complete-case rates exclude primary SNPs that cannot be freed and inconclusive core fits.',
            'Related tissues may reuse donors. The unit is a gene–tissue pair. All refits reuse discovery data.']
    data={'README.md':(B/'README.md').read_bytes(),'summary.md':('\n'.join(lines)+'\n').encode(),
          'rates.csv':csvbytes(counts),'flow.csv':csvbytes(agg),'regions.csv':csvbytes(rows),
          'events.csv':csvbytes(tabs['events']),'traces.csv':csvbytes(tabs['traces']),
          'benchmarks.csv':csvbytes(tabs['benchmarks']),'plan.csv':(out/'plan.csv').read_bytes(),
          'provenance.txt':(out/'provenance.txt').read_bytes(),'jobs.tsv':(out/'jobs.tsv').read_bytes(),
          'release.sha256':(B/'SHA256SUMS').read_bytes(),'source_counts.csv':(B/'counts.csv').read_bytes()}
    data['SHA256SUMS']=''.join(sha(v)+'  '+k+'\n' for k,v in sorted(data.items())).encode()
    tmp=out/('review.part.'+str(os.getpid()))
    with ZipFile(tmp,'x',ZIP_DEFLATED) as z:
        for name,buf in sorted(data.items()):z.writestr(name,buf)
    with ZipFile(tmp) as z:require(z.testzip() is None and all(z.read(k)==v for k,v in data.items()),'Bad ZIP')
    require(not (out/'review.zip').exists(),'Refusing to replace review.zip')
    for name in ('summary.md','rates.csv','flow.csv'):(out/name).write_bytes(data[name])
    tmp.rename(out/'review.zip')
    print('\n'.join(lines).encode('ascii','replace').decode('ascii'))
if __name__=='__main__':publish(Path(sys.argv[1]))
