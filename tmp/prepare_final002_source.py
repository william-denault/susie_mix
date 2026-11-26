from pathlib import Path
import shutil

repo=Path.cwd()
old=repo/'experiments/slider_smooth_prior_em/finish_v2_2026-11-24'
new=repo/'experiments/slider_smooth_prior_em/final002_2026-11-26'
if new.exists():
    assert (new/'schedule_runtime.py').read_bytes()==(old/'schedule_runtime.py').read_bytes()
else:
    shutil.copytree(old,new,ignore=shutil.ignore_patterns('__pycache__','*.pyc','SHA256SUMS'))
f=new/'schedule_runtime.py';s=f.read_text()
def change(a,b):
    global s
    if a not in s: raise RuntimeError('Missing replacement: '+a[:80])
    s=s.replace(a,b)
change('finish_v2_2026-11-24','final002_2026-11-26')
change('c_finish_v2_', 'c_final002_');change('w_finish_v2_', 'w_final002_')
change('"""Resume the smooth EM, lower rho in pass 002, and freeze the prior for pass 003."""',
       '"""Resume pass 001 at rho=.3, then fit pass 002 with its final prior fixed."""')
change("SCHEDULE = dict(learn_through_001_rho=0.8, iteration_002_rho=0.3,\n                iteration_003='fixed_final_prior', batch_size=300)",
       "SCHEDULE = dict(remaining_iteration_001_rho=0.3, iteration_002='fixed_final_prior',\n                iteration_003='not_run', batch_size=300, completed_updates='preserved')")
change('    return orders\n','    return orders[:3]\n')
change('    if not phase_keys(orders,2) <= used: return 2\n    return 3','    return 2')
change("    if phase==3: raise RuntimeError('Final pass must never update the prior')\n    return .8 if phase==1 else .3",
       "    if phase==2: raise RuntimeError('Final pass must never update the prior')\n    return .3")
change('if phase==3: return []','if phase==2: return []')
change('if phase<3 and available','if phase<2 and available')
change('or phase==3):','or phase==2):')
change('allowed = phase_keys(orders,1)|phase_keys(orders,2)','allowed = phase_keys(orders,1)')
change('if (phase==3 or c.get(', 'if (phase==2 or c.get(')
change("if phase_for(state,orders)!=3: raise RuntimeError('Cannot freeze before pass 002 is fully consumed')",
       "if phase_for(state,orders)!=2: raise RuntimeError('Cannot freeze before pass 001 is fully consumed')")
change('learned_through_iteration=2,final_iteration=3','learned_through_iteration=1,final_iteration=2')
change("root/'iteration_003/", "root/'iteration_002/")
change('            if (it==2 and phase!=2) or (it==3 and phase!=3):',
       '            if it!=2 or phase!=2:')
change('            if it==3:', '            if it==2:')
change('    if it==3:', '    if it==2:')
change("if it==3 and (area(root)/'FROZEN_PRIOR.json').exists():", "if it==2 and (area(root)/'FROZEN_PRIOR.json').exists():")
change('dict(iteration=3,batch=0', 'dict(iteration=2,batch=0')
change('for i in orders[3]', 'for i in orders[2]')
change('key=r.task(3,i)', 'key=r.task(2,i)')
change('done[r.task(3,i)]','done[r.task(2,i)]')
change('result=dict(final_iteration=3,','result=dict(final_iteration=2,')
change('if len(allowed)!=4*cfg[', 'if len(allowed)!=3*cfg[')
change('if phase==3 and not', 'if phase==2 and not')
change('rho=.8 if phase==1 else .3 if phase==2 else 0,prior_fixed=phase==3,',
       'rho=.3 if phase==1 else 0,prior_fixed=phase==2,')
change('for x in (1,2)),', 'for x in (1,)),')
change('for it in range(4):', 'for it in range(3):')
change('it not in range(4)', 'it not in range(3)')
change('Reuse saved progress; finish 001 at rho=.8; 002 at rho=.3; 003 with fixed final prior.',
       'Reuse saved progress; remaining 001 updates at rho=.3; 002 fixed final prior; no 003.')
change('Finish 001: rho=.8. Pass 002: rho=.3. Pass 003: fixed final prior, no prior updates.',
       'Remaining 001: rho=.3. Pass 002: fixed final prior, no updates. Pass 003: not run.')
# Record exactly where the new learning rate starts; earlier .8 commits remain pinned.
change('schedule_sha256=manifest(),time=time.time()))\n    if b.read(path)',
       "schedule_sha256=manifest(),switch_after_stage=state['scientific']['stage'],\n                          remaining_001_rho=.3,final_iteration=2,time=time.time()))\n    if b.read(path)")
# Cancellation-aware planning is inserted as a separate helper below.
change('r.candidate_work(orders,recovery_records(root,records),rows,done,states,first_terminal,time.time())',
       'candidate_work(root,orders,records,rows,done,states,first_terminal,time.time())')
f.write_text(s)
for name in ('job.sh','tests/test_spooled.sh','tests/test_receipt_audit.py'):
    f=new/name;t=f.read_text().replace('finish_v2_2026-11-24','final002_2026-11-26')
    t=t.replace('c_finish_v2_','c_final002_').replace('w_finish_v2_','w_final002_')
    f.write_text(t)
print(new)
