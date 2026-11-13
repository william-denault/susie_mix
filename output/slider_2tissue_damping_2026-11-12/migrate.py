"""Plan damping boundaries without editing any fitted state or frozen batch."""
import copy, sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'runtime'))
import minibatch as mb


def prepare(root, settings):
    state=mb.read(root/'state.json');cfg=mb.read(root/'config.json')
    if state.get('minibatch_version')!=1 or cfg.get('algorithm')!='minibatch_SQUAREM_method3_undamped_batch_bound':
        raise RuntimeError('Expected the existing undamped minibatch SQUAREM workflow')
    if cfg.get('rho0')!=1 or cfg.get('rho_decay')!=0 or 'damping_start_updates' in cfg:
        raise RuntimeError('Unexpected existing rho schedule; no history rewritten')
    if mb.read(root/'minibatch_config.json')['sha256']!=mb.sha(root/'config.json'):
        raise RuntimeError('Frozen minibatch configuration changed')
    if settings!=dict(rho0=.25,rho_offset=20,rho_decay=.6):
        raise RuntimeError('Settings differ from the supplied example')
    inputs={str(root/p):mb.sha(root/p) for p in ('state.json','prior_history.csv','evaluation_history.csv')
            if (root/p).exists()}
    starts={};report={};current=state.get('current')
    if current and (current['stage']!=state['stage']+1 or
       current['arm'] not in range(len(state['arms']))):
        raise RuntimeError('Invalid current evaluation identity')
    for index,a in enumerate(state['arms']):
        if a['phase'] not in ('e0','e1','trial') or a['update']!=(a['pass_number']-1)*cfg['batches']+a['batch']:
            raise RuntimeError('Unexpected batch checkpoint: '+a['name'])
        if current and current['arm']==index:
            expected_phase='final' if a['pass_number']>cfg['passes'] else a['phase']
            if current['name']!=a['name'] or current['phase']!=expected_phase or current['rho']!=1.:
                raise RuntimeError('Current batch identity/rho mismatch')
            if expected_phase!='final' and (current['batch']!=a['batch'] or
               current['iteration']!=a['pass_number'] or current['update']!=a['update'] or
               current['genes']!=a['batch_plan'][a['batch']-1]):
                raise RuntimeError('Current batch membership changed')
        started=a['phase']!='e0' or bool(current and current['arm']==index)
        first=a['update']+int(started)
        starts[a['name']]=first
        report[a['name']]=dict(first_damped_update=first,
            first_damped_pass=(first-1)//cfg['batches']+1,
            first_damped_batch=(first-1)%cfg['batches']+1,
            preserved_started_update=a['update'] if started else None,
            remaining_damped_updates=max(0,cfg['passes']*cfg['batches']-first+1)
                if a['status']=='running' else 0)
        # Freeze active inputs and aggregates, but do not read/rewrite large fits.
        paths=[a[k] for k in ('eval0','eval1') if a.get(k)]
        if current and current['arm']==index:paths.append(current['directory'])
        for value in set(paths):
            d=Path(value)
            if d.is_symlink() or d.resolve().parent!=(root/'evaluations').resolve():
                raise RuntimeError('Foreign evaluation path')
            for name in ('input.json','input.rds','aggregate.json'):
                if (d/name).exists():inputs[str(d/name)]=mb.sha(d/name)
            if (d/'input.json').exists():
                x=mb.read(d/'input.json')
                if any(x[k]!=a[k] for k in ('name','tissue','grid')) or x['rho']!=1.:
                    raise RuntimeError('Active evaluation belongs to a different arm/grid/rho')
    if not any(r['remaining_damped_updates'] for r in report.values()):
        raise RuntimeError('No unstarted batch updates remain; no upgrade made')
    new=copy.deepcopy(cfg);new.update(settings)
    new['algorithm']='minibatch_SQUAREM_method3_scheduled_damping_batch_bound'
    new['damping_start_updates']=starts
    return new,state,dict(arms=report,settings=settings,input_hashes=inputs,result_stamps={})
