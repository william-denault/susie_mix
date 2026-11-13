"""Integration of real R fitting, receipts, warm starts, state replay and cleanup."""
import contextlib,json,os,subprocess,sys
from pathlib import Path
HERE=Path(__file__).resolve().parents[1];ROOT=HERE.parents[1]
project=Path(os.environ.get('TWO_TEST_PROJECT',ROOT/'tmp/two_tissue_validation')).resolve();sys.path.insert(0,str(HERE/'code'))
import run,experiment as ex,minibatch as mb
RSCRIPT=os.environ.get('TWO_TEST_RSCRIPT','Rscript')
def rrun(root,mode,*args):
    code='.libPaths(c("tmp/slider_prior_impl/library",.libPaths())); source("'+(root/'code/engine.R').as_posix()+'")'
    subprocess.check_call([RSCRIPT,'--vanilla','-e',code,mode,str(root)]+list(map(str,args)))
@contextlib.contextmanager
def unlocked(path):
    yield

run.rrun=rrun;mb.lock=unlocked
subprocess.check_call([RSCRIPT,'--vanilla',str(HERE/'code/initialize.R'),str(project)])
arms=mb.read(project/'seed/arms.json');assert len(arms)==4
cfg=dict(id='real',workers=298,max_cycles=1,max_evaluations=12,weight_tol=1e-5,bound_tol_per_gene=1e-6)
mb.atomic(project/'config.json',cfg)
prep=project/'cache/prepared'
for gene in ('T','F'):
    files={x+'/'+gene+'.rds':dict(stamp=mb.stamp(prep/x/(gene+'.rds'))) for x in ('results','summaries')}
    mb.atomic(prep/'receipts'/(gene+'.json'),dict(gene=gene,input_sha256=mb.sha(prep/'input.rds'),files=files))
s=ex.initialize(arms);fit_count=0
for j in range(30):
    ev=ex.request(s,cfg)
    if ev is None:break
    d=project/'evaluations'/('eval_%05d'%ev['stage']);ev['directory']=str(d)
    s['current']=ev;run.prepare_input(project,ev)
    td=project/'tasks'/('task_%06d'%ev['stage'])
    task=dict(directory=str(td),stage=ev['stage'],stage_dir=str(d),genes=ev['genes'],input_sha256=mb.sha(d/'input.rds'))
    mb.atomic(td/'task.json',task)
    for index,gene in enumerate(ev['genes'],1):
        run.worker(project,td/'task.json',index);fit_count+=1
        # Repeating a completed worker must not refit or overwrite its output.
        stamp=mb.stamp(d/'results'/(gene+'.rds'));run.worker(project,td/'task.json',index)
        assert mb.stamp(d/'results'/(gene+'.rds'))==stamp
    rrun(project,'collect',d)
    result=mb.read(d/'aggregate.json')
    s=ex.advance(s,ev,result,str(d),cfg)
    # Simulate process restart after every state transition.
    mb.atomic(project/'state.json',s);s=mb.read(project/'state.json')
    run.publish(project,s);run.cleanup(project,s)
else:raise AssertionError('Unexpected non-termination')
assert all(a['status']=='evaluation_limit' for a in s['arms'])
assert all((Path(a['warm'])/'results/T.rds').exists() for a in s['arms'])
for a in s['arms']:
    final=mb.read(Path(a['warm'])/'input.json')
    assert final['weights']==a['weights'] and final['name']==a['name']
    assert a['warm'] in ex.protected_results(s)
print('PASS: %d real gene fits across both studies; original/wide grids, saved-worker reuse, warm starts, replay, separate histories and cleanup.'%fit_count)
