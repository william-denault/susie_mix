from pathlib import Path
import shutil
repo=Path.cwd();base=repo/'experiments/slider_smooth_prior_em'
old=base/'final002_2026-11-26';new=base/'stop001_2026-11-26'
if new.exists(): raise RuntimeError('New source exists; do not overwrite')
shutil.copytree(old,new,ignore=shutil.ignore_patterns('__pycache__','*.pyc','SHA256SUMS'))
f=new/'schedule_runtime.py';s=f.read_text()
def change(a,b):
    global s
    if a not in s: raise RuntimeError('Missing text: '+a[:80])
    s=s.replace(a,b)
change('final002_2026-11-26','stop001_2026-11-26')
change('c_final002_','c_stop001_');change('w_final002_','w_stop001_')
change('"""Resume pass 001 at rho=.3, then fit pass 002 with its final prior fixed."""',
       '"""Finish pass 001 at rho=.3 and stop; never submit pass 002 or 003."""')
change("SCHEDULE = dict(remaining_iteration_001_rho=0.3, iteration_002='fixed_final_prior',\n                iteration_003='not_run', batch_size=300, completed_updates='preserved')",
       "SCHEDULE = dict(remaining_iteration_001_rho=0.3, stop_after_iteration=1,\n                iteration_002='not_run', iteration_003='not_run', batch_size=300,\n                completed_updates='preserved')")
change('    return orders[:3]', '    return orders[:2]')
change('for it in range(3)', 'for it in range(2)')
change('it not in range(3)', 'it not in range(2)')
change('if len(allowed)!=3*cfg[','if len(allowed)!=2*cfg[')
change('remaining_001_rho=.3,final_iteration=2,','remaining_001_rho=.3,stop_after_iteration=1,')
change("if b.digest(path)!=prefix[seq-1] or c['rho']!=.8:",
       "if b.digest(path)!=prefix[seq-1] or not valid_previous_update(c):")
change("or c['rho']!=.8 or any(r.split_task(k)[0]>=2 for k in keys)",
       "or not valid_previous_update(c) or any(r.split_task(k)[0]>=2 for k in keys)")
change("scientific=r.update(state['scientific'],c['counts'],len(keys),.8)",
       "scientific=r.update(state['scientific'],c['counts'],len(keys),c['rho'])")
change("            if phase==2 and not (area(root)/'FROZEN_PRIOR.json').exists():\n                freeze(root,state,tissues,orders);changed=True\n",'')
change("if (z[0]<=1 if phase==1 else z[0]==phase)","if phase==1 and z[0]<=1")
change("mode='scheduled_finish',phase=phase,iteration=phase,\n                   rho=.3 if phase==1 else 0,prior_fixed=phase==2,",
       "mode='stop_after_001',phase=phase,iteration=1,stop_after_iteration=1,\n                   rho=.3 if phase==1 else 0,prior_fixed=False,")
change("if len(done)==len(allowed) and not active:\n                final_report(root,state,done,tissues,orders);return",
       "if phase==2 and len(done)==len(allowed) and not active:\n                final_report(root,state,done,tissues,orders);return")
change('Final fixed-prior pass is complete.','Iteration 001 is complete; no further pass will start.')
change('Reuse saved progress; remaining 001 updates at rho=.3; 002 fixed final prior; no 003.',
       'Reuse saved progress; finish remaining 001 updates at rho=.3 and stop. No 002 or 003.')
change('Remaining 001: rho=.3. Pass 002: fixed final prior, no updates. Pass 003: not run.',
       'Finish iteration 001 at rho=.3, then STOP. No iteration 002 or 003.')
change("'FROZEN_PRIOR.json','DONE.json'", "'END_PRIOR.json','DONE.json'")
a=s.index('def freeze(');b=s.index('def publish_history(',a)
s=s[:a]+'''def freeze(root,state,tissues,orders):
    """Export the learned prior after all counts through 001 are consumed."""
    if phase_for(state,orders)!=2: raise RuntimeError('Cannot finish before pass 001 counts are consumed')
    source=r.prior_path(root,state['scientific']['stage'])
    expected=dict(stage=state['scientific']['stage'],state_sha256=r.object_hash(state),
                  source_prior=str(source),prior_sha256=b.digest(source),schedule_sha256=manifest(),
                  learned_through_iteration=1,stop_after_iteration=1,common_prior_refit=False)
    path=area(root)/'END_PRIOR.json'
    if path.exists() and b.read(path)!=expected: raise RuntimeError('End-of-001 prior changed')
    for dest in (root/'learned_priors_after_001.csv',root/'iteration_001/learned_priors.csv'):
        if dest.exists() and b.digest(dest)!=expected['prior_sha256']:
            raise RuntimeError('Existing learned-prior export differs: '+str(dest))
        if not dest.exists():
            dest.parent.mkdir(parents=True,exist_ok=True)
            tmp=dest.with_name(dest.name+'.tmp.'+uuid.uuid4().hex)
            shutil.copyfile(str(source),str(tmp));os.replace(str(tmp),str(dest))
    if not path.exists(): r.atomic(path,expected)
    return expected


def bind(root,key,migration,tissues):
    if r.split_task(key)[0] not in (0,1):
        raise RuntimeError('This runtime stops after iteration 001; later worker refused')
    return BASE_BIND(root,key,migration,tissues)


'''+s[b:]
# No fixed final-pass rows in the cumulative history.
a=s.index("        if it==2 and (area(root)/'FROZEN_PRIOR.json').exists():")
b=s.index('        if rows:',a)
s=s[:a]+s[b:]
a=s.index('def final_report(');b=s.index('def collect_startup(',a)
s=s[:a]+'''def final_report(root,state,done,tissues,orders):
    learned=freeze(root,state,tissues,orders);rows=[];diagnostics=[]
    for i in orders[1]:
        key=r.task(1,i);z=done[key];binding=b.read(r.binding_path(root,key))
        # These are online-EM fits: retain EACH gene's actual bound prior.
        # They are not advertised as fits under the final common prior.
        policy=z.get('fit_controls',{})
        rows.append(dict(index=i,gene=z['gene'],result=str(r.fit_path(root,key)),
                         result_sha256=z['result_sha256'],receipt=str(r.receipt_path(root,key)),
                         prior_sha256=binding['prior_sha256'],prior_version=binding['prior_version'],
                         policy=policy.get('mode','legacy'),max_iter=policy.get('max_iter'),tol=policy.get('tol'),
                         n_converged=z.get('n_converged',0),n_iteration_cap=z.get('n_iteration_cap',0)))
    for tissue in tissues:
        audits=[a for i in orders[1] for a in done[r.task(1,i)]['audit'] if a['tissue']==tissue]
        n=collections.Counter(a['status'] for a in audits)
        diagnostics.append(dict(tissue=tissue,genes=len(audits),converged=n['ok'],iteration_cap=n['iteration_cap'],
                                qc_skipped=sum(v for k,v in n.items() if k not in ('ok','iteration_cap'))))
    r.old.writecsv(root/'iteration_001/completed_results_manifest.csv',rows)
    r.old.writecsv(root/'iteration_001/fit_diagnostics.csv',diagnostics)
    result=dict(stopped_after_iteration=1,completed_iterations=[0,1],genes_per_iteration=len(rows),
                gene_passes=len(done),prior_sha256=learned['prior_sha256'],
                prior_updates=state['scientific']['stage'],schedule_sha256=manifest(),
                common_prior_refit=False,results=str(root/'iteration_001/results'),time=time.time())
    for dest in (area(root)/'DONE.json',r.workspace(root)/'DONE.json',root/'DONE.json'): r.atomic(dest,result)


'''+s[b:]
# Avoid out-of-range keys after the stop condition has been reached.
change('    iterations = (0,1) if phase==1 else (phase,)','    iterations = (0,1) if phase==1 else ()')
f.write_text(s)
for name in ('job.sh','tests/test_spooled.sh','tests/test_receipt_audit.py'):
    f=new/name;t=f.read_text().replace('final002_2026-11-26','stop001_2026-11-26')
    t=t.replace('c_final002_','c_stop001_').replace('w_final002_','w_stop001_')
    f.write_text(t)
builder=(base/'build_final002_bundle.py').read_text()
builder=builder.replace("/'final002_2026-11-26'","/'stop001_2026-11-26'")
builder=builder.replace('slider_smooth_prior_em_final002_midway3','slider_smooth_prior_em_stop001_midway3')
builder=builder.replace("    for name,action", "    (SRC/'final002_SHA256SUMS').write_bytes((REPO/'output/slider_smooth_prior_em_final002_midway3_2026-11-26/SHA256SUMS').read_bytes())\n    for name,action")
builder=builder.replace("final_pass='No updates; all iteration_002 fits use the frozen final iteration_001 prior; iteration_003 is not run'",
                        "stop='Finish 001 and export learned prior; no worker for 002/003; completed 001 fits retain their individual online prior versions'")
(base/'build_stop001_bundle.py').write_text(builder)
print(new)
