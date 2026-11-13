"""Real individual-level R fits: parallel-arm upgrade, damping, all four arms.

Uses a previously built tiny synthetic fixture, never RCC/GTEx results.
"""
import contextlib,json,os,shutil,subprocess,sys,time,uuid
from pathlib import Path
HERE=Path(__file__).resolve().parents[1];ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE/'runtime'));sys.path.insert(0,str(HERE))
import run,minibatch as mb,batch_experiment as ex,migrate,parallel_arms as pa
source=Path(os.environ.get('TWO_SOURCE_FIXTURE',ROOT/'tmp/two_tissue_release_validation')).resolve()
project=ROOT/'tmp'/('two_parallel_real_'+uuid.uuid4().hex[:10]);project.mkdir()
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
cfg=mb.read(source/'config.json')
cfg.update(passes=1,batches=2,batch_seed=12026,rho0=.25,rho_offset=20,rho_decay=.6,
           alpha_max=5.,max_trials=3,algorithm=migrate.ALGORITHM)
cfg['damping_start_updates']={a['name']:1 for a in old['arms']}
s=ex.initialize([{k:a[k] for k in ('name','study','tissue','grid','weights','genes')} for a in old['arms']],cfg)
s['stage']=max(int(p.name[5:]) for p in (project/'evaluations').glob('eval_*'))
for a,source_arm in zip(s['arms'],old['arms']):
    a['warm_by_gene']={g:source_arm['warm'] for g in a['genes']}
mb.atomic(project/'config.json',cfg)
mb.atomic(project/'minibatch_config.json',dict(sha256=mb.sha(project/'config.json')))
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
# Simulate a real pre-upgrade e0 whose worker has already completed.
initial=ex.request(s,cfg)
d=project/'evaluations'/('eval_%05d'%initial['stage'])
initial.update(directory=str(d),started=time.time());s['current']=initial
run.prepare_input(project,initial)
td=project/'tasks'/('task_%06d'%initial['stage'])
task=dict(directory=str(td),stage=initial['stage'],stage_dir=str(d),genes=initial['genes'],input_sha256=mb.sha(d/'input.rds'))
mb.atomic(td/'task.json',task)
for k,g in enumerate(initial['genes'],1):run.worker(project,td/'task.json',k)
rrun(project,'collect',d)
mb.atomic(project/'state.json',s)
before_state=(project/'state.json').read_bytes()
before_fit={g:mb.stamp(d/'results'/(g+'.rds')) for g in initial['genes']}
cfg,after,report=migrate.prepare(project,mb.read(HERE/'settings.json'))
assert after['arms']==s['arms'] and (project/'state.json').read_bytes()==before_state
assert after['currents']['0']==initial
s=after
mb.atomic(project/'config.json',cfg)
mb.atomic(project/'minibatch_config.json',dict(sha256=mb.sha(project/'config.json')))
evaluations=0;workers=0;adopted=0
for j in range(120):
    s=pa.reserve(s,cfg,project);available=pa.current_evaluations(s)
    if not available:break
    # Alternate completion order; newer IDs deliberately commit before older ones.
    ev=available[-1] if j%2==0 else available[0]
    d=project/'evaluations'/('eval_%05d'%ev['stage']);ev['directory']=str(d);ev.setdefault('started',time.time())
    s['currents'][str(ev['arm'])]=ev;run.prepare_input(project,ev)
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
    if ev['stage']==initial['stage']:
        assert all(mb.stamp(d/'results'/(g+'.rds'))==before_fit[g] for g in initial['genes'])
    if ev['phase']=='e0' and ev['batch']==1 and ev['iteration']==1:
        assert all(row['fit_reused']=='TRUE' for row in audit),'First exact-prior fit was rerun'
    s=pa.advance(s,ev,r,cfg)
    mb.atomic(project/'state.json',s);s=mb.read(project/'state.json')
    run.publish(project,s);run.cleanup(project,s)
else:raise AssertionError('Unexpected nontermination')
assert all(a['status']=='pass_limit' and a['update']==3 for a in s['arms'])
for a in s['arms']:
    final=mb.read(Path(a['warm'])/'input.json')
    assert final['weights']==a['weights'] and final['phase']=='final'
    assert all((Path(a['warm'])/'results'/(g+'.rds')).exists() for g in a['genes'])
    rows=mb.csvrows(project/'studies'/a['study']/a['name']/'prior_history.csv')
    assert {(r['iteration'],r['batch']) for r in rows if r['method'].startswith('minibatch_')}=={('1','1'),('1','2')}
assert any(x['stage']<y['stage'] for x,y in zip(s['evaluations'][1:],s['evaluations'])), 'Expected out-of-order completions'
for a in s['arms']:
    h=[h for h in s['history'] if h['arm']==a['name'] and h['damping_step']>0]
    assert h[0]['rho']==.25 and h[0]['damping_step']==1
    for row in h:assert row['rho']==ex.schedule_rho(cfg,row['damping_step'])
print('PASS: %d map evaluations, %d gene workers, %d exact-prior adoptions; existing e0 retained, interleaved four arms, scheduled damping, cleanup, replay, final full refits.'%(evaluations,workers,adopted))
print(project)
