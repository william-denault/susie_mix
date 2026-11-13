"""Real individual-level R fits: adoption, warm starts, two passes, all four arms.

Uses a previously built tiny synthetic fixture, never RCC/GTEx results.
"""
import contextlib,json,os,shutil,subprocess,sys,time,uuid
from pathlib import Path
HERE=Path(__file__).resolve().parents[1];ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE/'runtime'));sys.path.insert(0,str(HERE))
import run,minibatch as mb,batch_experiment as ex,migrate
source=Path(os.environ.get('TWO_SOURCE_FIXTURE',ROOT/'tmp/two_tissue_release_validation')).resolve()
project=ROOT/'tmp'/('two_mb_real_'+uuid.uuid4().hex[:10]);project.mkdir()
RSCRIPT=os.environ.get('TWO_TEST_RSCRIPT','Rscript')
for folder in ('seed','cache','lib'):
    shutil.copytree(str(source/folder),str(project/folder))
shutil.copytree(str(HERE/'runtime'),str(project/'code'),ignore=shutil.ignore_patterns('__pycache__'))
old=mb.read(source/'state.json')
for a in old['arms']:
    original=Path(a['warm']);dest=project/'evaluations'/original.name
    shutil.copytree(str(original),str(dest))
    a['warm']=str(dest)
    for g in a['genes']:
        f=dest/'receipts'/(g+'.json');r=mb.read(f)
        for rel,v in r['files'].items():v['stamp']=mb.stamp(dest/rel)
        mb.atomic(f,r)
mb.atomic(project/'state.json',old);mb.atomic(project/'config.json',mb.read(source/'config.json'))
settings=mb.read(HERE/'settings.json');settings.update(passes=2,batches=2,batch_seed=12026)
cfg,s,report=migrate.prepare(project,settings);mb.atomic(project/'config.json',cfg)
assert all(r['saved_warm_starts']==2 for r in report['arms'].values())
prep=project/'cache/prepared'
for g in ('T','F'):
    r=mb.read(prep/'receipts'/(g+'.json'))
    for rel,v in r['files'].items():v['stamp']=mb.stamp(prep/rel)
    mb.atomic(prep/'receipts'/(g+'.json'),r)

def rrun(root,mode,*args):
    code='.libPaths(c("tmp/slider_prior_impl/library",Sys.getenv("TWO_TEST_LIBRARY"),.libPaths())); source("'+(root/'code/engine.R').as_posix()+'")'
    subprocess.check_call([RSCRIPT,'--vanilla','-e',code,mode,str(root)]+list(map(str,args)))
@contextlib.contextmanager
def unlocked(*args):yield
run.rrun=rrun;mb.lock=unlocked
evaluations=0;workers=0;adopted=0
for j in range(120):
    ev=ex.request(s,cfg)
    if ev is None:break
    d=project/'evaluations'/('eval_%05d'%ev['stage']);ev['directory']=str(d);ev['started']=time.time()
    s['current']=ev;run.prepare_input(project,ev)
    td=project/'tasks'/('task_%06d'%ev['stage'])
    task=dict(directory=str(td),stage=ev['stage'],stage_dir=str(d),genes=ev['genes'],input_sha256=mb.sha(d/'input.rds'))
    mb.atomic(td/'task.json',task)
    for index,gene in enumerate(ev['genes'],1):
        run.worker(project,td/'task.json',index);workers+=1
        stamp=mb.stamp(d/'results'/(gene+'.rds'))
        run.worker(project,td/'task.json',index)
        assert mb.stamp(d/'results'/(gene+'.rds'))==stamp
    rrun(project,'collect',d);r=mb.read(d/'aggregate.json');evaluations+=1
    assert max(abs(x-((1-ev['rho'])*p+ev['rho']*q)) for x,p,q in zip(r['weights'],ev['weights'],r['undamped_weights']))<1e-12
    audit=mb.csvrows(d/'audit.csv');adopted+=sum(row['fit_reused']=='TRUE' for row in audit)
    if ev['phase']=='e0' and ev['batch']==1 and ev['iteration']==1:
        assert all(row['fit_reused']=='TRUE' for row in audit),'First exact-prior fit was rerun'
    s=ex.advance(s,ev,r,str(d),cfg)
    mb.atomic(project/'state.json',s);s=mb.read(project/'state.json')
    run.publish(project,s);run.cleanup(project,s)
else:raise AssertionError('Unexpected nontermination')
assert all(a['status']=='pass_limit' and a['update']==5 for a in s['arms'])
for a in s['arms']:
    final=mb.read(Path(a['warm'])/'input.json')
    assert final['weights']==a['weights'] and final['phase']=='final'
    assert all((Path(a['warm'])/'results'/(g+'.rds')).exists() for g in a['genes'])
    rows=mb.csvrows(project/'studies'/a['study']/a['name']/'prior_history.csv')
    assert {(r['iteration'],r['batch']) for r in rows if r['method'].startswith('minibatch_')}=={('1','1'),('1','2'),('2','1'),('2','2')}
print('PASS: %d map evaluations, %d gene workers, %d exact-prior adoptions; all four arms, two passes, warm starts, fallback-safe cleanup, replay, final full refits.'%(evaluations,workers,adopted))
print(project)
