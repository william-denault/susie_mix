"""Build a restartable batch state from validated fits in the existing project."""
import copy, sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'runtime'))
import batch_experiment as ex
import minibatch as mb
import run


def prepare(root, settings):
    old=mb.read(root/'state.json');cfg=mb.read(root/'config.json')
    if old.get('minibatch_version'):
        raise RuntimeError('Already converted; do not initialize a second minibatch run')
    cfg.update(settings)
    cfg['algorithm']='minibatch_SQUAREM_method3_undamped_batch_bound'
    arms=[{k:a[k] for k in ('name','study','tissue','grid','weights','genes')} for a in old['arms']]
    state=ex.initialize(arms,cfg)
    state['history']=copy.deepcopy(old['history'])
    state['evaluations']=copy.deepcopy(old['evaluations'])
    state['stage']=old['stage']
    stamps={};counts={};inputs={}
    for d in (root/'evaluations').glob('eval_*'):
        if d.is_symlink() or d.resolve().parent!=(root/'evaluations').resolve():
            raise RuntimeError('Unsafe existing evaluation directory')
        try:state['stage']=max(state['stage'],int(d.name[5:]))
        except ValueError:raise RuntimeError('Unexpected evaluation name')
    for new,a in zip(state['arms'],old['arms']):
        new['cycle']=a['cycle'];new['evaluations']=a['evaluations']
        new['initial_weights']=list(a.get('initial_weights',a['weights']))
        paths=[a.get(k) for k in ('warm','eval0','eval1') if a.get(k)]
        current=old.get('current')
        if current and current['name']==a['name']:
            paths.append(current['directory'])
        for value in dict.fromkeys(paths):
            d=Path(value)
            if d.is_symlink() or d.resolve().parent!=(root/'evaluations').resolve():
                raise RuntimeError('Foreign warm-start directory')
            x=mb.read(d/'input.json')
            if any(x[k]!=a[k] for k in ('name','tissue','grid')):
                raise RuntimeError('Warm-start arm/grid identity changed')
            inputs[str(d/'input.json')]=mb.sha(d/'input.json')
            inputs[str(d/'input.rds')]=mb.sha(d/'input.rds')
            for gene in a['genes']:
                if not (d/'receipts'/(gene+'.json')).exists():continue
                if not run.check_receipt(root,d,gene):continue
                new['warm_by_gene'][gene]=str(d)
                receipt=mb.read(d/'receipts'/(gene+'.json'))
                for rel,item in receipt['files'].items():
                    stamps[str(d/rel)]=item['stamp']
        counts[a['name']]=dict(eligible_genes=len(a['genes']),
            saved_warm_starts=len(new['warm_by_gene']),
            batches=len(new['batch_plan']),smallest_batch=min(map(len,new['batch_plan'])),
            largest_batch=max(map(len,new['batch_plan'])))
    state['migration']=dict(source_stage=old['stage'],reserved_through_stage=state['stage'],
        abandoned_full_evaluation=old.get('current'),
        note='Accepted priors preserved; unfinished full maps are not counted as completed updates. Validated fits are reused.')
    return cfg,state,dict(arms=counts,settings=settings,input_hashes=inputs,result_stamps=stamps)
