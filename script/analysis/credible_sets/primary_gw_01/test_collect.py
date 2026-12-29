"""Simulated outcomes to test accounting and output integrity. No scheduler calls."""
from pathlib import Path
import plan,collect,hashlib,tempfile
from zipfile import ZipFile
for mode,n in [('pilot',9),('screen',469),('census',22126)]:
    t=plan.assign(mode)
    rows=[r for block in t for r in block]
    assert len(rows)==len(set(r['id'] for r in rows))==n and len(t)<=950
    assert sum(r['gene']=='TSKS' and r['tissue']=='Skin' for r in rows)==1
    if mode=='census':
        assert sum(r['a_n']=='1' for r in rows)==20477
        assert sum(r['gain']=='TRUE' and r['a_n']=='1' for r in rows)==350
    print(mode,n,len(t))

def fixture(base,secondary):
    x=dict(base,i='1',secondary=secondary)
    e=dict(x,necessary='1',sufficient='1',reciprocal='1',core_ok='TRUE',
        dosage='1',loose='1',strict='1',u_ok='TRUE',u_dosage='TRUE',u_reciprocal='TRUE',
        reverse_drop='.96',forward_gain='.95',secondary_ok='TRUE',secondary_specific='TRUE',
        standalone_ok='TRUE',standalone_any_S='FALSE',survives_proxy_check='TRUE',
        preexisting_separate='FALSE',add_any_overlap='FALSE',s_all_forced='FALSE',
        p_ld_n='1',original_separate='TRUE',s_tie='FALSE')
    trace=[]
    core=['full','primary_fixed','all_fixed','primary_only']
    for prior,arms in [('npmle',core+['secondary_fixed','secondary_only']),
                       ('unimodal',core),('standalone',['standalone','no_null_check'])]:
        for arm in arms:
            item=dict(x,arm=arm,prior=prior,ok='TRUE')
            positive=arm in ['full','primary_only','secondary_fixed']
            for f in ['native','dosage','strict','loose']:
                item[f+'_positive']=str(int(positive));item[f+'_negative']=str(int(not positive))
                item[f+'_n']='2' if positive else '1'
            trace.append(item)
    return e,trace
e,tr=fixture({},'S')
assert collect.classify(dict(e),tr)['robust']
assert not collect.classify(dict(e,s_all_forced='TRUE'),tr)['robust']
assert not collect.classify(dict(e,standalone_any_S='TRUE'),tr)['robust']
assert not collect.classify(dict(e,add_any_overlap='TRUE'),tr)['strict_example']
assert not collect.classify(dict(e,survives_proxy_check='FALSE'),tr)['robust']
tr[1]['ok']='FALSE'
assert not collect.classify(dict(e,core_ok='FALSE'),tr)['hit']
try:collect.classify(e,tr)
except ValueError:pass
else:raise AssertionError('Convergence mismatch accepted')

with tempfile.TemporaryDirectory() as root:
    path=Path(root);(path/'done').mkdir()
    tasks=plan.assign('pilot')
    (path/'plan.csv').write_bytes(collect.csvbytes([r for t in tasks for r in t]))
    for name in ['run_mode.txt','jobs.tsv','provenance.txt']:(path/name).write_text('pilot\n')
    for j,block in enumerate(tasks,1):
        r,=block
        base={k:r[k] for k in ['id','gene','tissue']}
        tsks=r['gene']=='TSKS'
        obj=dict(base,P=r['primary'],status='tested' if tsks else ('full_cap' if r['a_n']=='2' else 'below_two'),
                 p_eligible='TRUE',targets='1' if tsks else '0',anchor_tie='FALSE',ext_n='2' if tsks else '1')
        t=dict(regions=[obj],events=[],traces=[],benchmarks=[])
        if tsks:
            e,tr=fixture(base,r['s_leads'].split(';')[-1]);t['events']=[e];t['traces']=tr
        if (r['gene'],r['tissue']) in [('TSKS','Skin'),('CYP4F11','Thyroid'),('CYP4F11','Adrenal Gland')]:
            for prior in ('npmle','unimodal'):
                for arm in ('full','all_fixed','primary_only','primary_fixed'):
                    t['benchmarks'].append(dict(base,prior=prior,arm=arm,pip_error='0',replay_error='0'))
        folder=path/'parts'/str(j);folder.mkdir(parents=True)
        entries=[]
        for k,v in t.items():
            b=collect.csvbytes(v)
            (folder/(k+'.csv')).write_bytes(b)
            entries.append(hashlib.md5(b).hexdigest()+' '+k)
        receipt=path/'done'/(str(j)+'.ok')
        receipt.write_text('\n'.join(entries)+'\n')
    saved=receipt.read_bytes();receipt.write_bytes(b'')
    try:collect.publish(path)
    except ValueError:pass
    else:raise AssertionError('Published a missing task')
    assert not (path/'review.zip').exists()
    receipt.write_bytes(saved)
    collect.publish(path)
    with ZipFile(path/'review.zip') as z:assert z.testzip() is None
    allrun=next(r for r in collect.read(path/'rates.csv') if r['group']=='all_in_run')
    assert int(allrun['unresolved'])>0 and allrun['reciprocal']=='1'
print('All synthetic collector checks passed.')

