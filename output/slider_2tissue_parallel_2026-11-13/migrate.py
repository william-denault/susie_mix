"""Preserve every scientific state; migrate only the scheduler checkpoint."""
import copy,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'runtime'))
import minibatch as mb
import batch_experiment as ex
import parallel_arms as pa

ALGORITHM='minibatch_SQUAREM_method3_scheduled_damping_batch_bound'

def prepare(root,settings):
    state=mb.read(root/'state.json');cfg=mb.read(root/'config.json')
    if state.get('minibatch_version')!=1 or state.get('parallel_version') or cfg.get('algorithm')!=ALGORITHM:
        raise RuntimeError('Expected existing scheduled-damping serial minibatch workflow')
    if settings!=dict(scheduler='parallel_independent_arms_v1'):
        raise RuntimeError('Unexpected scheduler settings')
    if mb.read(root/'minibatch_config.json')['sha256']!=mb.sha(root/'config.json'):
        raise RuntimeError('Frozen minibatch configuration changed')
    if len(state['arms'])!=4 or cfg.get('workers',298)>298:
        raise RuntimeError('Unexpected arm count/worker limit')
    current=state.get('current')
    if current:
        want=pa.expected(state,cfg,current['arm'],state['stage']+1)
        if any(current.get(k)!=v for k,v in want.items()):
            raise RuntimeError('Current phase/prior/rho/batch identity changed')
        p=Path(current['directory'])/'input.json'
        if p.exists() and mb.read(p)!=current:raise RuntimeError('Current frozen input changed')
    inputs={str(root/p):mb.sha(root/p) for p in ('prior_history.csv','evaluation_history.csv','damping_schedule.json') if (root/p).exists()}
    paths=ex.protected_results(state)
    for value in paths:
        d=Path(value)
        if d.is_symlink() or d.resolve().parent!=(root/'evaluations').resolve():
            raise RuntimeError('Foreign warm-start/evaluation path')
        for name in ('input.json','input.rds','aggregate.json'):
            if (d/name).exists():inputs[str(d/name)]=mb.sha(d/name)
    ids=[state['stage']]
    for d in (root/'evaluations').glob('eval_*'):
        if d.is_symlink() or not d.is_dir() or not d.name[5:].isdigit():
            raise RuntimeError('Unexpected evaluation directory')
        ids.append(int(d.name[5:]))
    after=pa.upgrade_state(state,max(ids));new=dict(cfg,**settings)
    report=dict(settings=settings,retained_current=current,
        input_hashes=inputs,result_stamps={},
        arms={a['name']:dict(update=a['update'],phase=a['phase'],rho=ex.arm_rho(cfg,a)) for a in state['arms']})
    assert after['arms']==state['arms'] and after['history']==state['history'] and after['evaluations']==state['evaluations']
    return new,after,report
