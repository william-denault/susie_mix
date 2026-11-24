"""Stop only this informed initialization; archive it and install online-from-zero."""
import argparse, contextlib, csv, hashlib, importlib.util, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
PROJECT=Path('/project2/mstephens/wdenault/susie_mix')
TAG='online_zero_2026-11-17'

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def read(p):return json.loads(Path(p).read_text())

def atomic_bytes(p,data):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name(p.name+'.migration.tmp')
    with tmp.open('wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(p))

def atomic(p,x):atomic_bytes(p,(json.dumps(x,sort_keys=True,indent=2)+'\n').encode())

def verify(folder,manifest):
    folder=Path(folder).resolve()
    for line in manifest.decode().splitlines():
        digest,name=line.split('  ',1);p=folder/name
        if p.is_symlink() or folder not in p.resolve().parents or sha(p)!=digest:
            raise RuntimeError('Changed or unsafe bundle file: '+str(p))

def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m;spec.loader.exec_module(m);return m

@contextlib.contextmanager
def migration_lock(path):
    import fcntl
    with path.open('a') as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB);yield

def contained(project,path):
    if path.is_symlink() or project not in path.resolve().parents:
        raise RuntimeError('Path is outside the project or symlinked: '+str(path))

def copy_file(src,dst):
    if src.is_symlink() or dst.is_symlink():raise RuntimeError('Symlink copy target: '+str(dst))
    if dst.exists():
        if sha(src)!=sha(dst):raise RuntimeError('Existing installed file differs: '+str(dst))
    else:atomic_bytes(dst,src.read_bytes())

def copy_tree(src,dst):
    if src.is_symlink() or dst.is_symlink():raise RuntimeError('Symlink directory')
    for p in sorted(src.rglob('*')):
        target=dst/p.relative_to(src)
        if p.is_symlink() or target.is_symlink():raise RuntimeError('Symlink in copy tree: '+str(p))
        if p.is_dir():target.mkdir(parents=True,exist_ok=True)
        else:
            copy_file(p,target)
            shutil.copymode(str(p),str(target))

def preflight(project,mb):
    branch=project/'workflows/slider_prior_informed_em';root=project/'results_slide_prior_informed_em'
    for p in (branch,branch/'code',root):contained(project,p)
    cfg=read(branch/'config.json')
    if Path(cfg['source']).resolve()!=project or Path(cfg['branch']).resolve()!=branch:
        raise RuntimeError('Workflow identity does not match project')
    if cfg['id']!=hashlib.sha256(str(branch).encode()).hexdigest()[:6]:raise RuntimeError('Unexpected workflow job identity')
    expected=dict(schema=1,source_iteration=-1,rho=.8,passes=10,batch_size=300,full_steps=0,seed=20261116)
    if any(cfg.get(k)!=v for k,v in expected.items()):raise RuntimeError('Unexpected starting schedule')
    baseline=(HERE/'baseline_SHA256SUMS').read_bytes()
    if cfg['bundle_sha256']!=hashlib.sha256(baseline).hexdigest():raise RuntimeError('Requires the deployed held-job-fix version')
    verify(branch/'code',baseline);mb.verify_inputs(branch)
    for name in ('ERROR.json','DONE.json','pending_submission.json'):
        if (branch/name).exists():raise RuntimeError('Inspect '+str(branch/name)+' before migration')
    if int(mb.csvrows(branch/'progress.csv')[0]['stage'])!=0:raise RuntimeError('Prior updates have already committed; no automatic restart')
    stages=mb.csvrows(branch/'stages.csv')
    if len(stages)!=611 or stages[0]['phase']!='bootstrap':raise RuntimeError('Unexpected initialization plan')
    for d in root.glob('iteration_*'):
        if not re.fullmatch(r'iteration_[0-9]{3}',d.name):continue
        if not d.is_dir() or d.is_symlink():raise RuntimeError('Invalid iteration directory: '+str(d))
        if d.name!='iteration_000':raise RuntimeError('Another iteration already exists: '+str(d))
    owner=read(root/'iteration_000/ONLINE_OWNER.json')
    if owner.get('workflow_id')!=cfg['id']:raise RuntimeError('Foreign initialization results')
    return cfg

def stop_owned(mb,cfg,record,queue_reader=None,cancel=None,sleep=None):
    queue_reader=queue_reader or mb.queue;sleep=sleep or time.sleep
    cancel=cancel or (lambda ids: subprocess.run(['scancel']+ids,stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=120))
    deadline=time.monotonic()+600;empty=0
    while time.monotonic()<deadline:
        rows=queue_reader();own=[r for r in rows if r['name'] in mb.names(cfg)]
        if not own:
            empty+=1
            if empty==2:return
        else:
            empty=0;ids=[r['job'] for r in own]
            if any(not re.fullmatch(r'\d+(?:_\d+)?',jid) for jid in ids):raise RuntimeError('Unexpected Slurm job identifier')
            atomic(record/'last_cancel_request.json',dict(jobs=ids,time=time.time(),names=list(mb.names(cfg))))
            # Exact workflow names and expanded task IDs; never all user jobs.
            result=cancel(ids)
            if getattr(result,'returncode',0):print('Cancellation response: '+str(result.stderr),flush=True)
            print('Stopping %d jobs belonging only to this informed-prior initialization.'%len(ids),flush=True)
        sleep(10)
    raise RuntimeError('Owned jobs have not all disappeared; archive/install has not started')

def collect_seed(project,mb,archive_root,record):
    branch=project/'workflows/slider_prior_informed_em';root=project/'results_slide_prior_informed_em'
    d=root/'iteration_000/batches/batch_001';genes={r['gene'] for r in mb.csvrows(branch/'genes.csv')}
    rows=[]
    for receipt in sorted((d/'receipts').glob('*.json')):
        gene=receipt.stem
        if gene not in genes or not mb.is_done(branch,d,gene):raise RuntimeError('Invalid old completion receipt: '+gene)
        success=mb.csvrows(d/'success'/(gene+'.csv'))
        if len(success)!=1 or success[0]['gene']!=gene:raise RuntimeError('Invalid old success receipt')
        old=root/'iteration_000/results'/(gene+'.rds')
        if Path(success[0]['result_path']).resolve()!=old.resolve() or old.is_symlink():raise RuntimeError('Unexpected result path')
        rows.append(dict(gene=gene,path=str(archive_root/'iteration_000/results'/(gene+'.rds')),
            md5=success[0]['result_md5'],priors=str(archive_root/'iteration_000/batches/batch_001/priors.csv'),iteration=0))
    target=record/'cold_seed.csv'
    if rows:mb.writecsv(target,rows)
    else:atomic_bytes(target,b'gene,path,md5,priors,iteration\n')
    return len(rows)

def execute_moves(project,moves):
    # Every absolute source and destination is verified before any directory move.
    root=project/'results_slide_prior_informed_em'
    archive_root=root/'archive'/('fixed_initialization_'+TAG)
    allowed={str(root/name):str(archive_root/name) for name in
        ('iteration_000','prior_history.csv','prior_history_long.csv','online_latest_priors.csv','iteration_summary.csv')}
    allowed[str(project/'workflows/slider_prior_informed_em')]=str(project/'workflows'/('slider_prior_informed_fixed_archive_'+TAG))
    if len({item['source'] for item in moves})!=len(moves):raise RuntimeError('Duplicate archive source')
    for item in moves:
        if allowed.get(item['source'])!=item['destination']:raise RuntimeError('Unexpected archive move')
        for key in ('source','destination'):contained(project,Path(item[key]))
    for item in moves:
        src=Path(item['source']);dst=Path(item['destination'])
        if dst.exists():
            if src.exists():raise RuntimeError('Both archive and active path exist: '+str(src))
            continue  # Recover a completed rename after an interruption.
        if not src.exists():raise RuntimeError('Neither archive nor source exists: '+str(src))
        dst.parent.mkdir(parents=True,exist_ok=True);os.rename(str(src),str(dst))

def install(project,resume=False,queue_reader=None,cancel=None,sleep=None):
    project=Path(project).resolve();branch=project/'workflows/slider_prior_informed_em'
    root=project/'results_slide_prior_informed_em'
    record=project/'workflows'/('slider_prior_informed_migration_'+TAG)
    archive_branch=project/'workflows'/('slider_prior_informed_fixed_archive_'+TAG)
    archive_root=root/'archive'/('fixed_initialization_'+TAG)
    for p in (branch,root,record,archive_branch,archive_root):contained(project,p)
    record.mkdir(parents=True,exist_ok=True)
    mb=module(HERE/'runtime/minibatch.py','online_zero_installer_runtime')
    with migration_lock(record/'.lock'):
        if not (record/'PLAN.json').exists():
            if archive_branch.exists() or archive_root.exists():raise RuntimeError('Archive destination already exists')
            cfg=preflight(project,mb)
            atomic(record/'PLAN.json',dict(original_config=cfg,created_at=time.time(),project=str(project)))
        planned=read(record/'PLAN.json')
        if planned['project']!=str(project):raise RuntimeError('Migration journal belongs to another project')
        if not (record/'ARCHIVED.json').exists():
            if not (record/'MOVES.json').exists():
                cfg=preflight(project,mb)
                stop_owned(mb,cfg,record,queue_reader,cancel,sleep)
                # No worker/controller may still be writing when paths move.
                with mb.lock(branch/'.launch.lock'),mb.lock(branch/'.controller.lock'):
                    preflight(project,mb)
                    if any(r['name'] in mb.names(cfg) for r in (queue_reader or mb.queue)()):raise RuntimeError('Owned jobs reappeared')
                    count=collect_seed(project,mb,archive_root,record)
                    names=['iteration_000','prior_history.csv','prior_history_long.csv','online_latest_priors.csv','iteration_summary.csv']
                    moves=[dict(source=str(root/name),destination=str(archive_root/name)) for name in names if (root/name).exists()]
                    moves.append(dict(source=str(branch),destination=str(archive_branch)))
                    atomic(record/'MOVES.json',dict(moves=moves,certified_seed_genes=count))
            # MOVES is written only after all owned jobs stop and the snapshot is frozen.
            moves=read(record/'MOVES.json')
            if any(r['name'] in mb.names(planned['original_config']) for r in (queue_reader or mb.queue)()):raise RuntimeError('Owned jobs reappeared before archive')
            execute_moves(project,moves['moves'])
            atomic(record/'ARCHIVED.json',dict(time=time.time(),certified_seed_genes=moves['certified_seed_genes']))
        if not (record/'INSTALLED.json').exists():
            branch.mkdir(exist_ok=True)
            copy_tree(HERE/'runtime',branch/'code')
            for name in ('source_model.rds','source_priors.csv'):copy_file(archive_branch/name,branch/name)
            copy_file(record/'cold_seed.csv',branch/'cold_seed.csv')
            if (archive_branch/'r_library').exists():copy_tree(archive_branch/'r_library',branch/'r_library')
            cfg=dict(planned['original_config'],mode='online_from_zero',poll_seconds=60,
                passes=10,rho=.8,bundle_sha256=sha(HERE/'runtime/SHA256SUMS'),
                cold_seed_sha256=sha(branch/'cold_seed.csv'),migration=TAG)
            if (branch/'config.json').exists() and read(branch/'config.json')!=cfg:raise RuntimeError('New configuration differs')
            atomic(branch/'config.json',cfg);(branch/'logs').mkdir(exist_ok=True)
            atomic(branch/'MIGRATED_ONLINE_ZERO.json',dict(archive=str(archive_root),journal=str(record),time=time.time()))
            verify(branch/'code',(HERE/'runtime/SHA256SUMS').read_bytes())
            atomic(record/'INSTALLED.json',dict(time=time.time(),bundle_sha256=cfg['bundle_sha256']))
        print('Archived fixed-prior initialization: '+str(archive_root),flush=True)
        print('Reusable certified cold fits: '+str(read(record/'ARCHIVED.json')['certified_seed_genes']),flush=True)
        print('First minibatch is randomly selected from ALL genes, independently of completion time.',flush=True)
        # Repeated start is a no-op while jobs are present. A vanished prior
        # submission requires explicit resume, preventing accidental replay.
        args=argparse.Namespace(branch=str(branch),source=str(project),resume=resume)
        mb.launch(args)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--project',type=Path,default=PROJECT)
    p.add_argument('--resume',action='store_true');args=p.parse_args()
    verify(HERE,(HERE/'SHA256SUMS').read_bytes())
    install(args.project,args.resume)

if __name__=='__main__':
    try:main()
    except Exception as exc:print('STOP: '+str(exc),file=sys.stderr);sys.exit(1)
