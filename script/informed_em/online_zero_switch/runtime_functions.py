"""Overrides for online updates from scan zero and a resident refill controller."""

def make_plan(branch,genes):
    cfg=read(branch/'config.json');rows=[]
    groups=(len(genes)+cfg['batch_size']-1)//cfg['batch_size']
    for iteration in range(cfg['passes']):
        batches=balanced(genes,groups,cfg['seed']+iteration)
        group='../../results_slide_prior_informed_em/iteration_%03d'%iteration
        for batch,selected in enumerate(batches,1):
            gf='plan/iteration_%03d_batch_%03d.txt'%(iteration,batch)
            p=branch/gf;p.parent.mkdir(parents=True,exist_ok=True)
            p.write_text('\n'.join(selected)+'\n')
            rows.append(dict(stage=len(rows)+1,phase='minibatch',iteration=iteration,
                batch=batch,rho=cfg['rho'],directory=group+'/batches/batch_%03d'%batch,
                genes_file=gf,group=group,results_dir=group+'/results',**{'pass':iteration+1}))
    writecsv(branch/'stages.csv',rows)
    return rows


def seed_run(branch):
    marker=branch/'INITIALIZED.json'
    if marker.exists():verify_inputs(branch);return True
    cfg=read(branch/'config.json')
    if sha(branch/'cold_seed.csv')!=cfg['cold_seed_sha256']:raise RuntimeError('Cold-fit seed manifest changed')
    rrun(branch,'fresh_model',branch)
    genes=[r['gene'] for r in csvrows(branch/'genes.csv')]
    if not (branch/'stages.csv').exists():make_plan(branch,genes)
    rrun(branch,'fresh_initialize',branch)
    frozen=['source_model.rds','source_priors.csv','model.rds','genes.csv',
            'cold_seed.csv','stages.csv','config.json']
    frozen += [p.relative_to(branch).as_posix() for p in sorted((branch/'plan').glob('*.txt'))]
    atomic(branch/'frozen_inputs.json',{f:sha(branch/f) for f in frozen})
    rrun(branch,'history',branch)
    atomic(marker,dict(genes=len(genes),initial_probability_at_zero=.52,
        initialization='first random minibatch initializes scale and updates with rho=0.8',time=time.time()))
    return True


def ensure_controller_successor(branch,current):
    # One successor per controller allocation, not one successor per poll.
    global SUCCESSOR_FOR
    if globals().get('SUCCESSOR_FOR')==current:return
    rows=submission_queue(branch,1,20*3600)
    submit(branch,'controller',rows,dependency=current)
    SUCCESSOR_FOR=current


def prepare_stage_once(branch,row):
    # A resident poll does not need to reload the full cohort into R or rewrite
    # every historical CSV when the batch and its frozen prior have not changed.
    global PREPARED_STAGE
    key=(str(branch),int(row['stage']))
    if globals().get('PREPARED_STAGE')==key:return
    rrun(branch,'prepare',branch)
    rrun(branch,'history',branch)
    PREPARED_STAGE=key


def control(branch):
    cfg=read(branch/'config.json')
    interval=cfg.get('poll_seconds',60)
    if interval not in (60,120):raise RuntimeError('Polling must be every 60 or 120 seconds')
    # Exit before the 23-hour allocation ends; the afterany successor continues.
    deadline=time.monotonic()+22*3600
    with wait_for_scheduler():
        while time.monotonic()<deadline:
            before=(branch/'progress.csv').read_text() if (branch/'progress.csv').exists() else ''
            control_once(branch)
            atomic(branch/'heartbeat.json',dict(time=time.time(),job=os.environ.get('SLURM_JOB_ID'),poll_seconds=interval))
            if (branch/'DONE.json').exists() or (branch/'ERROR.json').exists():return
            after=(branch/'progress.csv').read_text() if (branch/'progress.csv').exists() else ''
            if before!=after:continue  # Prepare the next prior/batch immediately after commit.
            time.sleep(interval)
    print('Controller allocation rotation; reserved successor will continue.',flush=True)


def launch(a):
    branch=Path(a.branch).resolve();source=Path(a.source).resolve()
    if branch!=source/'workflows/slider_prior_informed_em':raise RuntimeError('Unexpected workflow path')
    if not (branch/'MIGRATED_ONLINE_ZERO.json').exists():raise RuntimeError('Run the migration start.sh first')
    cfg=read(branch/'config.json')
    if cfg.get('mode')!='online_from_zero' or cfg.get('rho')!=.8:raise RuntimeError('Unexpected installed configuration')
    verify_code(branch/'code')
    if sha(branch/'code/SHA256SUMS')!=cfg['bundle_sha256']:raise RuntimeError('Installed code identity differs')
    with lock(branch/'.launch.lock'):
        if (branch/'ERROR.json').exists():raise RuntimeError('Inspect ERROR.json before resuming')
        if (branch/'DONE.json').exists():print('Online experiment complete.');return
        if (branch/'pending_submission.json').exists():raise RuntimeError('Unresolved submission: no duplicate job submitted')
        rows=queue()
        if any(r['name'] in names(cfg) for r in rows):
            print('Online workflow already has queued/running jobs; no duplicate submitted.');return
        if (branch/'last_controller.json').exists() and not a.resume:
            raise RuntimeError('A controller was already submitted. Inspect its logs, then use resume.sh if needed.')
        rows=submission_queue(branch,1,600)
        submit(branch,'controller',rows)
    print('Online EM starts with iteration 000, batch 001; rho=0.8; resident polling every 60 seconds.')


def status(branch):
    cfg=read(branch/'config.json')
    if cfg.get('mode')!='online_from_zero':raise RuntimeError('The online-from-zero switch is not installed yet')
    print('Results: '+str(result_root(branch)))
    print('Online EM: iterations 000..009, 299/300-gene batches for 18,263 genes; rho=0.8 from batch 001.')
    print('Starting prior: 52% at zero, 3% at each other point. No full-cohort initialization scan.')
    print('Resident controller polls every %s seconds; worker queue cap %s (Slurm limits still apply).'%
          (cfg['poll_seconds'],cfg['workers']))
    if (branch/'progress.csv').exists():
        stages=csvrows(branch/'stages.csv');progress=int(csvrows(branch/'progress.csv')[0]['stage'])
        print('Committed stages: %d/%d'%(progress,len(stages)))
        if progress<len(stages):
            row=stages[progress];d=branch/row['directory']
            total=len((branch/row['genes_file']).read_text().splitlines())
            print('Iteration %s batch %s: %d/%d receipt files'%
                  (row['iteration'],row['batch'],len(list((d/'receipts').glob('*.json'))),total))
    rows=queue();own=[r for r in rows if r['name'] in names(cfg)]
    workers=[r for r in own if r['name']==names(cfg)[1]]
    print('Workers: %d running; %d pending; %d other active states; all-user slots %d/300'%
          (sum(r['state']=='RUNNING' for r in workers),sum(r['state']=='PENDING' for r in workers),
           sum(r['state'] not in ('RUNNING','PENDING') for r in workers),len(rows)))
    for name in ('heartbeat.json','ERROR.json','pending_submission.json','DONE.json'):
        if (branch/name).exists():print(name+': '+(branch/name).read_text())
