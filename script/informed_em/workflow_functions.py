"""Functions installed into the established, checkpointed minibatch scheduler."""
from pathlib import Path
import hashlib, os, shutil, sys, time


def names(cfg):
    return 'slide_informed_c_'+cfg['id'], 'slide_informed_f_'+cfg['id']


def result_root(branch):
    return Path(read(branch/'config.json')['source'])/'results_slide_prior_informed_em'


def external_submitters(rows,cfg):
    own=names(cfg)
    return [r for r in rows if r['name'] not in own and
            (r['name'].startswith('slide_') or r['name'].endswith('control') or
             'launch' in r['name'] or r['name'].startswith('em_'))]


def safe_window(rows,cfg,now=None):
    """User-held pending jobs cannot submit work while their hold remains."""
    now=time.time() if now is None else now
    for r in external_submitters(rows,cfg):
        if r['state']=='PENDING' and r.get('reason')=='JobHeldUser':
            continue
        if r['state']!='PENDING' or r.get('reason')!='BeginTime':return False
        try:
            earliest=datetime.datetime.strptime(r['start'],'%Y-%m-%dT%H:%M:%S').replace(tzinfo=datetime.timezone.utc).timestamp()
        except (KeyError,ValueError):return False
        if earliest-now<SUBMIT_WINDOW_SECONDS:return False
    return True


def legacy_jobs(rows):
    return [r for r in rows if
            not (r['state']=='PENDING' and r.get('reason')=='JobHeldUser') and
            (r['name'].startswith(('slide_inplace_','slide_parallel_')) or
             r['name'] in ('slide_next_gate','slide_next_setup','em_susie_slide_prior','em_slide_prior_prepare'))]


def make_plan(branch,genes):
    cfg=read(branch/'config.json'); rows=[]
    groups=(len(genes)+cfg['batch_size']-1)//cfg['batch_size']
    for iteration in range(11):
        batches=[genes] if iteration==0 else balanced(genes,groups,cfg['seed']+iteration)
        group='../../results_slide_prior_informed_em/iteration_%03d'%iteration
        for batch,selected in enumerate(batches,1):
            phase='bootstrap' if iteration==0 else 'minibatch'
            gf='plan/iteration_%03d_batch_%03d.txt'%(iteration,batch)
            p=branch/gf;p.parent.mkdir(parents=True,exist_ok=True)
            p.write_text('\n'.join(selected)+'\n')
            rows.append(dict(stage=len(rows)+1,phase=phase,iteration=iteration,
                batch=batch,rho=0. if iteration==0 else .8,
                directory=group+'/batches/batch_%03d'%batch,genes_file=gf,
                group=group,results_dir=group+'/results',**{'pass':iteration}))
    writecsv(branch/'stages.csv',rows)
    return rows


def finish_source(branch):
    # This workflow only reads the previous cohort definition; no handoff.
    return True


def retire(branch,current,stages):
    # Preserve every iteration's results, including all full gene fits.
    return None


def seed_run(branch):
    marker=branch/'INITIALIZED.json'
    if marker.exists():
        verify_inputs(branch)
        return True
    rrun(branch,'fresh_model',branch)
    genes=[r['gene'] for r in csvrows(branch/'genes.csv')]
    if not (branch/'stages.csv').exists():make_plan(branch,genes)
    rrun(branch,'fresh_initialize',branch)
    frozen=['source_model.rds','source_priors.csv','model.rds','genes.csv','stages.csv','config.json']
    frozen += [p.relative_to(branch).as_posix() for p in sorted((branch/'plan').glob('*.txt'))]
    atomic(branch/'frozen_inputs.json',{f:sha(branch/f) for f in frozen})
    rrun(branch,'history',branch)
    atomic(marker,dict(genes=len(genes),initial_probability_at_zero=.52,
        zero_prior_is_fixed=False,initialization='cold fixed-prior scan',time=time.time()))
    return True


def launch(a):
    bundle=Path(__file__).resolve().parent;verify_code(bundle)
    source=Path(a.source).resolve();branch=Path(a.branch).resolve()
    if branch!=source/'workflows/slider_prior_informed_em':
        raise RuntimeError('Workflow must be PROJECT/workflows/slider_prior_informed_em')
    if source.is_symlink() or branch.is_symlink():raise RuntimeError('Symlink workflow paths are not supported')
    old=source/'workflows/slider_online_015_025'
    required=[old/'model.rds',old/'initial_priors.csv']
    if not all(p.is_file() for p in required):raise RuntimeError('Missing original frozen cohort model/initial tissue table')
    root=source/'results_slide_prior_informed_em'
    if root.is_symlink():raise RuntimeError('Results root must not be a symlink')
    identity=dict(schema=1,source=str(source),branch=str(branch),source_iteration=-1,
        poll_minutes=1,rho=.8,passes=10,batch_size=300,full_steps=0,
        seed=20261116,workers=a.workers,id=hashlib.sha256(str(branch).encode()).hexdigest()[:6],
        bundle_sha256=sha(bundle/'SHA256SUMS'),source_model_sha256=sha(required[0]),
        source_priors_sha256=sha(required[1]))
    if branch.exists():
        if not a.resume:raise RuntimeError('Workflow already exists; inspect status then use --resume')
        if read(branch/'config.json')!=identity:raise RuntimeError('Frozen configuration differs')
    else:
        if a.resume:raise RuntimeError('No workflow to resume')
        if root.exists() and list(root.glob('iteration_*')):raise RuntimeError('Results already contain EM iterations')
        branch.mkdir(parents=True);atomic(branch/'config.json',identity)
    root.mkdir(exist_ok=True)
    for src,name in zip(required,['source_model.rds','source_priors.csv']):
        dst=branch/name
        if not dst.exists():shutil.copy2(str(src),str(dst))
        if sha(src)!=sha(dst):raise RuntimeError('Frozen source metadata changed')
    if not (branch/'code').exists():
        shutil.copytree(str(bundle),str(branch/'code'),ignore=shutil.ignore_patterns('__pycache__'))
    verify_code(branch/'code');(branch/'logs').mkdir(exist_ok=True)
    with lock(branch/'.launch.lock'):
        if (branch/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json before retrying')
        if (branch/'DONE.json').exists():print('Already complete.');return
        if (branch/'pending_submission.json').exists():raise RuntimeError('Inspect ambiguous pending_submission.json')
        rows=queue()
        if any(r['name'] in names(identity) for r in rows):raise RuntimeError('This workflow already has queued/running jobs')
        # Coexist without editing/cancelling other workflows. Submission waits
        # while another slider experiment could independently fill the quota.
        rows=submission_queue(branch,1,600)
        submit(branch,'controller',rows)
    print('New informed-prior EM prepared in '+str(root))


def status(branch):
    cfg=read(branch/'config.json')
    print('Results: '+str(result_root(branch)))
    print('Initialization 000: cold fits, fixed 52% additive + 3% at each other grid point.')
    print('Iterations 001..010: full scans, batches <=300 genes, rho=0.8; stop after 010.')
    print('All iteration outputs retained. Worker cap: '+str(cfg['workers']))
    if (branch/'progress.csv').exists():
        stages=csvrows(branch/'stages.csv');progress=int(csvrows(branch/'progress.csv')[0]['stage'])
        print('Committed stages: %d/%d'%(progress,len(stages)))
        if progress<len(stages):
            row=stages[progress];d=branch/row['directory']
            count=len((branch/row['genes_file']).read_text().splitlines())
            print('Iteration %s batch %s: %d/%d validated outputs'%
                  (row['iteration'],row['batch'],len(list((d/'receipts').glob('*.json'))),count))
    for name in ('ERROR.json','pending_submission.json','DONE.json'):
        if (branch/name).exists():print(name+': '+(branch/name).read_text())
    rows=queue();own=[r for r in rows if r['name'] in names(cfg)]
    print('Workflow jobs: %d; user job slots occupied: %d/300'%(len(own),len(rows)))
