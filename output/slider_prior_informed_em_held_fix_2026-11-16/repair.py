"""Repair only the waiting, not-yet-submitted informed EM launch."""
import argparse, contextlib, hashlib, importlib.util, json, os, sys, time
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
PROJECT=Path('/project2/mstephens/wdenault/susie_mix')
BUNDLE=Path('/home/wdenault/slider_prior_informed_em_2026-11-16')
TAG='held_queue_2026-11-16'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def digest(b):return hashlib.sha256(b).hexdigest()
def encode(x):return (json.dumps(x,sort_keys=True,indent=2)+'\n').encode()
def read(p):return json.loads(Path(p).read_text())
def atomic(p,data):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    temp=p.with_name(p.name+'.repair.tmp')
    with temp.open('wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    os.replace(str(temp),str(p))
def verify_manifest(folder,manifest):
    for line in manifest.decode().splitlines():
        wanted,name=line.split('  ',1);p=folder/name
        if p.is_symlink() or folder.resolve() not in p.resolve().parents or sha(p)!=wanted:
            raise RuntimeError('Unexpected or changed file: '+str(p))
def module(path):
    spec=importlib.util.spec_from_file_location('informed_held_queue_runtime',path)
    m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);return m

def prelaunch(branch,mb,queue):
    cfg=read(branch/'config.json')
    if any(r['name'] in mb.names(cfg) for r in queue):raise RuntimeError('An informed EM job is already queued/running; no live patch')
    for name in ('last_controller.json','pending_submission.json','state.rds','INITIALIZED.json',
                 'frozen_inputs.json','progress.csv','ERROR.json','DONE.json','model.rds','stages.csv'):
        if (branch/name).exists():raise RuntimeError('This repair requires the original waiting launch: '+name+' exists')
    if (branch/'tasks').exists() and list((branch/'tasks').iterdir()):raise RuntimeError('Worker task records already exist')
    root=Path(cfg['source'])/'results_slide_prior_informed_em'
    if list(root.glob('iteration_*')):raise RuntimeError('EM iteration folders already exist; no live patch')
    for name,key in [('source_model.rds','source_model_sha256'),('source_priors.csv','source_priors_sha256')]:
        if sha(branch/name)!=cfg[key]:raise RuntimeError('Frozen cohort copy changed: '+name)

def install(project,bundle,queue_reader=None):
    project=Path(project).resolve();bundle=Path(bundle).resolve()
    branch=project/'workflows/slider_prior_informed_em'
    if branch.is_symlink() or (branch/'code').is_symlink():raise RuntimeError('Symlink workflow/code directory')
    if not (branch/'config.json').is_file():raise RuntimeError('No waiting informed workflow was found')
    cfg=read(branch/'config.json')
    if Path(cfg['source']).resolve()!=project or Path(cfg['branch']).resolve()!=branch.resolve():raise RuntimeError('Workflow path mismatch')
    if any(cfg.get(k)!=v for k,v in dict(schema=1,source_iteration=-1,rho=.8,passes=10,batch_size=300,full_steps=0,seed=20261116).items()):
        raise RuntimeError('Unexpected scientific schedule')
    baseline=(HERE/'baseline_SHA256SUMS').read_bytes()
    updated=(HERE/'updated_SHA256SUMS').read_bytes()
    replacement=(HERE/'minibatch.py').read_bytes()
    old_entry=dict(line.split('  ',1)[::-1] for line in baseline.decode().splitlines())
    new_entry=dict(line.split('  ',1)[::-1] for line in updated.decode().splitlines())
    if set(old_entry)!=set(new_entry) or [n for n in old_entry if old_entry[n]!=new_entry[n]]!=['minibatch.py']:
        raise RuntimeError('Patch must change only minibatch.py')
    if digest(replacement)!=new_entry['minibatch.py']:raise RuntimeError('Replacement checksum differs')
    mb=module(HERE/'minibatch.py')
    record=branch/'repairs'/TAG;planfile=record/'plan.json'
    # The waiting launcher holds this lock. Ctrl+C must stop it first.
    with mb.lock(branch/'.launch.lock'):
        if (record/'COMPLETE.json').exists():
            verify_manifest(bundle,updated);verify_manifest(branch/'code',updated)
            if cfg['bundle_sha256']!=digest(updated):raise RuntimeError('Completed patch identity differs')
            print('Held-job repair is already installed; no files changed.');return
        rows=(queue_reader or mb.queue)()
        prelaunch(branch,mb,rows)
        targets=[bundle/'minibatch.py',bundle/'SHA256SUMS',branch/'code/minibatch.py',
                 branch/'code/SHA256SUMS',branch/'config.json']
        for p in targets:
            if p.is_symlink():raise RuntimeError('Symlink patch target: '+str(p))
        if not planfile.exists():
            if cfg['bundle_sha256']!=digest(baseline):raise RuntimeError('Original launch manifest differs')
            verify_manifest(bundle,baseline);verify_manifest(branch/'code',baseline)
            record.mkdir(parents=True,exist_ok=True)
            new_cfg=dict(cfg,bundle_sha256=digest(updated))
            after=[replacement,updated,replacement,updated,encode(new_cfg)]
            planned=[]
            for i,(p,data) in enumerate(zip(targets,after)):
                before=p.read_bytes();a=record/('%02d.before'%i);b=record/('%02d.after'%i)
                atomic(a,before);atomic(b,data)
                planned.append(dict(path=str(p),before=digest(before),after=digest(data),backup=a.name,replacement=b.name))
            atomic(planfile,encode(dict(schema=1,files=planned,created_at=time.time())))
        plan=read(planfile)
        if [r['path'] for r in plan['files']]!=[str(p) for p in targets]:raise RuntimeError('Repair journal paths differ')
        # Verify all targets before the first mutation, including interrupted repairs.
        for row in plan['files']:
            p=Path(row['path'])
            if sha(p) not in (row['before'],row['after']):raise RuntimeError('Unexpected target state: '+str(p))
            if sha(record/row['backup'])!=row['before'] or sha(record/row['replacement'])!=row['after']:
                raise RuntimeError('Repair journal payload changed')
        for row in plan['files']:
            if sha(row['path'])!=row['after']:atomic(row['path'],(record/row['replacement']).read_bytes())
        verify_manifest(bundle,updated);verify_manifest(branch/'code',updated)
        if read(branch/'config.json')['bundle_sha256']!=digest(updated):raise RuntimeError('Configuration manifest mismatch')
        atomic(record/'COMPLETE.json',encode(dict(completed_at=time.time(),changed=['minibatch.py','SHA256SUMS','bundle_sha256'])))
        held=[r['job'] for r in rows if r['state']=='PENDING' and r.get('reason')=='JobHeldUser']
        print('Repaired held-job handling. Existing user-held jobs remain held: '+', '.join(held))
        print('Preserved priors, rho, 299/300-gene batch plan and all other workflows.')
        print('Queue slots still include held jobs; no jobs were cancelled or released.')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,default=PROJECT);p.add_argument('--bundle',type=Path,default=BUNDLE)
    args=p.parse_args()
    verify_manifest(HERE,(HERE/'SHA256SUMS').read_bytes())
    install(args.project,args.bundle)

if __name__=='__main__':
    try:main()
    except BlockingIOError:
        print('STOP: the old launcher is still waiting. Press Ctrl+C in that terminal, then rerun this repair.',file=sys.stderr);sys.exit(1)
