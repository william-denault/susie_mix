"""Wait for the read-only plan; recover quota-failed SQUAREM without deleting fits."""
import contextlib, hashlib, importlib, json, os, re, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
ROOT=Path('/project2/mstephens/wdenault/susie_mix_2tissue')
PROJECT=Path('/project2/mstephens/wdenault/susie_mix')
CLEAN=Path('/home/wdenault/slider_cleanup_000_022_2026-11-13')
ARCHIVE=Path('/project2/mstephens/wdenault/susie_mix_archives/slider_cleanup_000_022_2026-11-13')
TAG='quota_resume_2026-11-13'
PLAN_JOB='50152381'
FAILED_REPAIR='50152725'
PREVIOUS=Path('/home/wdenault/slider_2tissue_quota_resume_2026-11-13')
# RCC's login alias points here. /software/bin/quota is a broken legacy wrapper.
QUOTA_COMMAND='/project2/rcc/rupat/bin/quota.py'
TWO_NAMES=('slide_online_c_two_tissue_20261112','slide_online_f_two_tissue_20261112')

def read(p):return json.loads(Path(p).read_text())
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def encoded(x):return (json.dumps(x,sort_keys=True,indent=2)+'\n').encode()
def write(p,data):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+'.quota_tmp')
    with tmp.open('wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(p))
def atomic(p,x):write(p,encoded(x))
def output(cmd):return subprocess.check_output(cmd,universal_newlines=True,stderr=subprocess.PIPE,timeout=120)

def scheduler_read(cmd):
    # Retrying a read is safe. Never use this wrapper for sbatch or other writes.
    if cmd[0] not in ('squeue','sacct'):raise RuntimeError('Not a scheduler read')
    for attempt in range(6):
        try:return output(cmd)
        except (OSError,subprocess.SubprocessError) as exc:
            if attempt==5:raise
            print('Scheduler read unavailable; retrying: '+str(exc),flush=True)
            time.sleep(min(60,10*(attempt+1)))

@contextlib.contextmanager
def lock(p):
    import fcntl
    with Path(p).open('a') as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield

def manifest(data):
    return dict((name,digest) for digest,name in (line.split('  ',1) for line in data.decode().splitlines()))
def sums(mapping):return ''.join('%s  %s\n'%(mapping[n],n) for n in sorted(mapping)).encode()
def verify_tree(folder,old,new=None):
    for name,digest in old.items():
        p=folder/name
        if p.is_symlink() or not p.is_file() or sha(p) not in {digest,(new or {}).get(name,digest)}:
            raise RuntimeError('Installed file differs from reviewed versions: '+str(p))
    for name,digest in (new or {}).items():
        if name not in old and (folder/name).exists() and sha(folder/name)!=digest:
            raise RuntimeError('Unexpected added runtime file: '+name)

def queue():
    text=scheduler_read(['squeue','--noheader','--array','--states=all','--user',os.environ['USER'],
                 '--format=%i|%100j|%T|%r|%Z|%o'])
    rows=[]
    for line in text.splitlines():
        if not line.strip():continue
        x=[v.strip() for v in line.split('|')]
        if len(x)!=6:raise RuntimeError('Unexpected queue output')
        rows.append(dict(zip(('job','name','state','reason','workdir','command'),x)))
    return rows

def require_idle(rows):
    own=os.environ.get('SLURM_JOB_ID','')
    for r in rows:
        if r['job']==own:continue
        if r['name'] in TWO_NAMES:
            raise RuntimeError('Two-tissue jobs are still queued/running; no repair performed')
        if r['state']=='PENDING' and r['reason']=='JobHeldUser':continue
        raise RuntimeError('Wait for the cleanup plan/other active jobs: '+r['job'])

def quota_numbers(text):
    lines=text.splitlines()
    for i,line in enumerate(lines):
        if re.match(r'^\s*mstephens\s+blocks\s+\(group\)',line):
            for value in lines[i+1:i+4]:
                m=re.search(r'files\s+\(group\)\s+(\d+)\s+(\d+)\s+(\d+)',value)
                if m:return tuple(map(int,m.groups()))
    raise RuntimeError('Cannot identify the mstephens group file quota')

def check_quota(destination):
    report=output([QUOTA_COMMAND]);write(destination/'quota.txt',report.encode())
    used,soft,hard=quota_numbers(report)
    print('Group file count: %d; soft headroom %d; hard headroom %d.'%(used,soft-used,hard-used),flush=True)
    if soft-used<100000 or hard-used<200000:
        raise RuntimeError('Insufficient file-count headroom for this restart; finish cleanup first')
    return dict(used=used,soft=soft,hard=hard)

def path_inside(root,path):
    root=root.resolve();path=Path(path)
    p=path.resolve()
    if root not in p.parents or path.is_symlink():raise RuntimeError('Path outside experiment: '+str(path))
    for parent in path.parents:
        if parent==root:break
        if parent.is_symlink():raise RuntimeError('Symlink in experiment path: '+str(path))
    return path

def task_attempts(root,e):
    d=path_inside(root,e['directory']);index=d/'task_index.json'
    found={g:[] for g in e['genes']};seen=set()
    for entry in read(index) if index.exists() else []:
        td=path_inside(root,entry)
        if td.parent.resolve()!=(root/'tasks').resolve():raise RuntimeError('Foreign task index entry')
        p=td/'submission.json'
        if not p.exists():raise RuntimeError('Unresolved unregistered task: '+str(td))
        sub=read(p);task=sub['task']
        if read(td/'task.json')!=task or task['stage']!=e['stage'] or Path(task['stage_dir'])!=d:
            raise RuntimeError('Task registration differs from frozen evaluation')
        if task['input_sha256']!=sha(d/'input.rds') or sub['job'] in seen:
            raise RuntimeError('Changed input or repeated task registration')
        seen.add(sub['job'])
        for k,g in enumerate(task['genes'],1):
            if g not in found:raise RuntimeError('Foreign gene in task')
            log=td/('worker_%s_%d.err'%(sub['job'],k))
            tail=''
            if log.exists():
                with log.open('rb') as f:
                    f.seek(max(0,log.stat().st_size-65536));tail=f.read().decode(errors='replace')
            found[g].append(dict(job='%s_%d'%(sub['job'],k),log=str(log),log_exists=log.exists(),
                                  tail=tail,registration_sha256=sha(p)))
    return found

def quota_evidence(attempts,shared):
    last=attempts[-1]['tail'] if attempts else ''
    if 'disk quota exceeded' in last.lower():return 'explicit_quota_error'
    # Missing/empty Slurm stderr is plausible when the filesystem cannot create
    # a log. Permit one attempt only within an evaluation with explicit evidence.
    if not last.strip() and shared:return 'empty_or_missing_log_in_same_quota_affected_evaluation'
    return None

def audit(root,runner,destination):
    state=read(root/'state.json');error=read(root/'ERROR.json')
    if not error.get('error','').startswith('Three attempts exhausted; no gene skipped:'):
        raise RuntimeError('The stopped error is not the reviewed exhausted-attempt failure')
    if state.get('parallel_version')!=1 or not state.get('currents'):
        raise RuntimeError('Expected parallel SQUAREM checkpoint')
    cfg=read(root/'config.json')
    if cfg.get('scheduler')!='parallel_independent_arms_v1' or runner.mb.names(cfg)!=TWO_NAMES:
        raise RuntimeError('Unexpected experiment scheduler/identity')
    if cfg.get('passes')!=6 or cfg.get('batches')!=61:
        raise RuntimeError('Experiment schedule changed; no repair applied')
    frozen=read(root/'minibatch_config.json')
    if frozen['sha256']!=sha(root/'config.json'):raise RuntimeError('Frozen configuration changed')
    guards={};allowances={};reports=[];warm=set();any_quota=False
    def guard(p):guards[str(p)]=sha(p)
    for name in ['state.json','config.json','minibatch_config.json','prior_history.csv',
                 'evaluation_history.csv','seed/model.rds','preparation.json']:
        guard(root/name)
    for arm in state['arms']:
        for g,d in arm.get('warm_by_gene',{}).items():warm.add((d,g))
    for e in state['currents'].values():
        d=path_inside(root,e['directory'])
        if read(d/'input.json')!=e:raise RuntimeError('Changed current evaluation')
        guard(d/'input.json');guard(d/'input.rds');guard(d/'task_index.json')
        attempts=task_attempts(root,e)
        shared=any('disk quota exceeded' in a['tail'].lower() for rows in attempts.values() for a in rows)
        any_quota=any_quota or shared
        done=0;todo=[]
        for g in e['genes']:
            if not runner.check_receipt(root,root/'cache/prepared',g):raise RuntimeError('Missing prepared input: '+g)
            wd=e.get('warm') or e.get('warm_paths',{}).get(g)
            if wd:warm.add((wd,g))
            if runner.check_receipt(root,d,g):done+=1;continue
            n=len(attempts[g]);todo.append(g)
            if n>=3:
                evidence=quota_evidence(attempts[g],shared)
                if evidence is None:
                    atomic(destination/'UNRESOLVED.json',dict(evaluation=str(d),gene=g,attempts=attempts[g]))
                    raise RuntimeError('Latest exhausted attempt is not explained by quota: '+g+'; see UNRESOLVED.json')
                allowances.setdefault(d.name,{})[g]=dict(previous_attempts=n,allowed_attempts=n+1,
                    input_sha256=sha(d/'input.rds'),evidence=evidence,jobs=[a['job'] for a in attempts[g]])
        reports.append(dict(arm=e['name'],evaluation=d.name,phase=e['phase'],validated=done,
                            genes=len(e['genes']),unfinished=todo,attempts=attempts))
        print('%s / %s: keeping %d/%d validated outputs; %d unfinished.'%(e['name'],e['phase'],done,len(e['genes']),len(todo)),flush=True)
    if not any_quota:raise RuntimeError('No disk-quota error found in current evaluation logs')
    for i,(d,g) in enumerate(sorted(warm),1):
        d=path_inside(root,d)
        if not runner.check_receipt(root,d,g):raise RuntimeError('Missing or changed warm-start receipt: '+g)
        if i%2000==0:print('Verified %d/%d warm-start references.'%(i,len(warm)),flush=True)
    print('Verified %d warm-start references. No fitted results or accepted updates changed.'%len(warm),flush=True)
    atomic(destination/'attempt_audit.json',reports)
    return dict(created=time.time(),guards=guards,error=error,error_sha256=sha(root/'ERROR.json'),
                allowances=allowances,warm_references=len(warm))

def check_guards(plan):
    for p,wanted in plan['guards'].items():
        if sha(p)!=wanted:raise RuntimeError('Saved checkpoint changed: '+p)

def install_cleanup():
    old=manifest((HERE/'cleanup_baseline_SHA256SUMS').read_bytes())
    new=manifest((HERE/'cleanup_update/SHA256SUMS').read_bytes())
    verify_tree(CLEAN,old,new)
    for name,wanted in new.items():
        if sha(CLEAN/name)!=wanted:write(CLEAN/name,(HERE/'cleanup_update'/name).read_bytes())
    write(CLEAN/'SHA256SUMS',(HERE/'cleanup_update/SHA256SUMS').read_bytes())
    verify_tree(CLEAN,new)
    print('Cleanup now permits only identified two-tissue jobs alongside maintenance.',flush=True)

def continue_once(destination,runner):
    marker=destination/'CONTINUED.json'
    if marker.exists():print('Already resumed: '+str(read(marker)),flush=True);return
    pending=ROOT/'pending_submission.json'
    if pending.exists():raise RuntimeError('Unacknowledged Slurm submission; inspect pending_submission.json before retrying')
    request=destination/'RESUME_REQUESTED.json';last=ROOT/'last_controller.json'
    if request.exists() and last.exists() and sha(last)!=read(request)['previous_last_sha256']:
        receipt=read(last)
        cmd=receipt.get('command',[])
        if (receipt.get('kind')!='controller' or receipt.get('task') is not None or
            not str(receipt.get('job','')).isdigit() or
            '--job-name='+TWO_NAMES[0] not in cmd or
            cmd[-2:]!=[str(ROOT/'code/controller_job'),str(ROOT)]):
            raise RuntimeError('Unexpected continuation receipt')
        atomic(marker,dict(job=receipt['job'],recovered_acknowledgement=True));return
    rows=runner.mb.queue()
    if any(r['name'] in TWO_NAMES for r in rows):raise RuntimeError('Experiment job already exists; not submitting twice')
    atomic(request,dict(time=time.time(),previous_last_sha256=sha(last) if last.exists() else None))
    job=runner.mb.submit(ROOT,'controller',rows,dependency=os.environ['SLURM_JOB_ID'])
    atomic(marker,dict(job=job,time=time.time()))
    print('Submitted SQUAREM controller '+job+'. Original 27-tissue EM remains paused.',flush=True)

def repair():
    if not os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Run this repair as the supplied Slurm job')
    if not (ARCHIVE/'PLAN.json').exists():raise RuntimeError('Cleanup plan has not completed')
    destination=ROOT/'repairs'/TAG;destination.mkdir(parents=True,exist_ok=True)
    if (destination/'CONTINUED.json').exists():print('Recovery already completed; no new jobs.');return
    with lock(destination/'repair.lock'),lock(ARCHIVE/'.cleanup.lock'),lock(ROOT/'.controller.lock'),lock(ROOT/'.launch.lock'):
        if (ROOT/'pending_submission.json').exists() or (ROOT/'COMPLETE.json').exists():
            raise RuntimeError('Unresolved submission or completed workflow; no automatic restart')
        old=manifest((HERE/'runtime_baseline_SHA256SUMS').read_bytes())
        planfile=destination/'PLAN.json'
        if not planfile.exists():
            require_idle(queue());check_quota(destination);verify_tree(ROOT/'code',old)
            sys.path.insert(0,str(ROOT/'code'));runner=importlib.import_module('run')
            plan=audit(ROOT,runner,destination)
            # Preserve originals before publishing any replacement code.
            for name in ['run.py','SHA256SUMS']:
                write(destination/('original_'+name),(ROOT/'code'/name).read_bytes())
            for name in ['state.json','config.json','ERROR.json']:
                write(destination/('original_'+name),(ROOT/name).read_bytes())
            plan['cleanup_plan_sha256']=sha(ARCHIVE/'PLAN.json')
            atomic(planfile,plan)
        plan=read(planfile)
        allowance_bytes=encoded(plan['allowances'])
        policy=encoded(dict(allowances_sha256=hashlib.sha256(allowance_bytes).hexdigest()))
        additions={'run.py':(HERE/'run_updated.py').read_bytes(),
                   'quota_retry.py':(HERE/'quota_retry.py').read_bytes(),'quota_retry_policy.json':policy}
        new=dict(old);new.update({k:hashlib.sha256(v).hexdigest() for k,v in additions.items()})
        verify_tree(ROOT/'code',old,new)
        sys.path.insert(0,str(ROOT/'code'));runner=importlib.import_module('run')
        # Recover a positive submission acknowledgement before inspecting a state
        # that the resumed controller might already have advanced.
        if (destination/'RESUME_REQUESTED.json').exists():
            continue_once(destination,runner);return
        require_idle(queue());check_guards(plan)
        if sha(ARCHIVE/'PLAN.json')!=plan['cleanup_plan_sha256']:raise RuntimeError('Cleanup plan changed')
        if (ROOT/'ERROR.json').exists() and sha(ROOT/'ERROR.json')!=plan['error_sha256']:
            raise RuntimeError('New workflow error; refusing to clear it')
        install_cleanup()
        write(destination/'allowances.json',allowance_bytes)
        for name,data in additions.items():write(ROOT/'code'/name,data)
        write(ROOT/'code/SHA256SUMS',sums(new));verify_tree(ROOT/'code',new)
        check_guards(plan)
        if (ROOT/'ERROR.json').exists():
            if not (destination/'original_ERROR.json').exists():raise RuntimeError('Error backup missing')
            os.replace(str(ROOT/'ERROR.json'),str(destination/'cleared_ERROR.json'))
        atomic(destination/'INSTALLED.json',dict(time=time.time(),changed_science=False,
            reviewed_extra_attempts=sum(len(v) for v in plan['allowances'].values())))
        continue_once(destination,runner)

def retry_failed_repair():
    if (HERE/'repair_submission.json').exists():
        print('Replacement repair already submitted: '+str(read(HERE/'repair_submission.json')));return
    if (HERE/'submission_pending.json').exists() or (PREVIOUS/'submission_pending.json').exists():
        raise RuntimeError('Unacknowledged repair submission; inspect its receipt before retrying')
    previous=read(PREVIOUS/'repair_submission.json')
    if str(previous.get('job'))!=FAILED_REPAIR:
        raise RuntimeError('Previous repair receipt is not the reviewed failed job '+FAILED_REPAIR)
    acct=scheduler_read(['sacct','-n','-X','-j',FAILED_REPAIR,
                         '--format=JobIDRaw,JobName%64,State,ExitCode','-P'])
    exact=[x.strip().split('|') for x in acct.splitlines() if x.strip() and x.strip().split('|')[0]==FAILED_REPAIR]
    if len(exact)!=1 or exact[0][1:4]!=['slide_quota_repair','FAILED','1:0']:
        raise RuntimeError('Previous repair has not been confirmed FAILED 1:0: '+str(exact))
    require_idle(queue())
    print('Using RCC quota command: '+QUOTA_COMMAND,flush=True)
    check_quota(HERE)
    # Uses the existing completed plan and a new submission receipt. The original
    # failed receipt, logs and checkpoint remain available for audit.
    wait_and_submit()

def wait_and_submit():
    with lock(HERE/'launcher.lock'):
        if (HERE/'repair_submission.json').exists():print('Repair already submitted: '+str(read(HERE/'repair_submission.json')));return
        if (HERE/'submission_pending.json').exists():raise RuntimeError('Inspect the unacknowledged repair submission; do not duplicate it')
        deadline=time.monotonic()+24*3600;last_note=0
        while True:
            rows=queue()
            live=any(r['job']==PLAN_JOB for r in rows)
            if not live:
                acct=scheduler_read(['sacct','-n','-X','-j',PLAN_JOB,'--format=JobIDRaw,State,ExitCode','-P'])
                lines=[x.strip().split('|') for x in acct.splitlines() if x.strip()]
                exact=[x for x in lines if x[0]==PLAN_JOB]
                if exact and exact[0][1]=='COMPLETED' and exact[0][2]=='0:0':
                    if not (ARCHIVE/'PLAN.json').exists():raise RuntimeError('Planning job completed without PLAN.json')
                    break
                if exact and exact[0][1] not in ('PENDING','RUNNING','COMPLETING'):
                    raise RuntimeError('Cleanup plan did not complete successfully: '+str(exact[0]))
            if time.monotonic()>=deadline:raise RuntimeError('Planning wait reached 24 hours; no jobs submitted')
            if time.monotonic()-last_note>=300:
                print('Waiting for cleanup planning job '+PLAN_JOB+'; no Slurm repair job submitted yet.',flush=True)
                last_note=time.monotonic()
            time.sleep(60)
        (HERE/'logs').mkdir(exist_ok=True)
        command=['sbatch','--parsable','--export=ALL','--exclude=midway2-0003,midway2-0011',
                 '--chdir='+str(HERE),'--output='+str(HERE/'logs/repair_%j.out'),
                 '--error='+str(HERE/'logs/repair_%j.err'),str(HERE/'repair_job'),str(HERE)]
        atomic(HERE/'submission_pending.json',dict(command=command,time=time.time()))
        response=output(command).strip().split(';')[0]
        if not response.isdigit():raise RuntimeError('Ambiguous repair submission acknowledgement')
        atomic(HERE/'repair_submission.json',dict(job=response,time=time.time()))
        (HERE/'submission_pending.json').unlink()
        print('Submitted repair '+response+'. Check logs/repair_'+response+'.out and .err.',flush=True)

if __name__=='__main__':
    try:
        if sys.argv[1:] == ['wait']:wait_and_submit()
        elif sys.argv[1:] == ['retry']:retry_failed_repair()
        elif sys.argv[1:] == ['repair']:repair()
        else:raise RuntimeError('Usage: recover.py retry|wait|repair')
    except Exception as exc:
        print('STOP: '+str(exc),file=sys.stderr,flush=True)
        detail=getattr(exc,'stderr',None)
        if detail:
            if isinstance(detail,bytes):detail=detail.decode(errors='replace')
            print(detail.strip(),file=sys.stderr,flush=True)
        sys.exit(1)
