"""Restore the frozen package environment and retry audited startup failures once.

No fitting/scheduler code changes, quota checks, archive cleanup or global R
package installation. Failed submission records remain untouched.
"""
import hashlib, importlib.util, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
BRANCH = Path('/project2/mstephens/wdenault/susie_mix/workflows/slider_online_015_025')
TAG = 'package_restore_2026-11-16'
STARTUP_ERROR = 'Wrong gene or changed R packages'
SOURCE_COMMIT = 'ef213feed2cb82419677661a8c986e1504df2c73'


def read(p): return json.loads(Path(p).read_text())
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def atomic(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+'.tmp')
    with tmp.open('w') as f:json.dump(x,f,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(str(tmp),str(p))
def state_dir(branch):return branch/'repairs'/TAG
def verify_manifest(folder,manifest):
    for line in Path(manifest).read_text().splitlines():
        wanted,name=line.split('  ',1);p=folder/name
        if p.is_symlink() or folder.resolve() not in p.resolve().parents or sha(p)!=wanted:
            raise RuntimeError('Changed/unsafe bundle file: '+str(p))
def runtime(branch):
    verify_manifest(branch/'code',HERE/'baseline_SHA256SUMS')
    sys.path.insert(0,str(branch/'code'))
    spec=importlib.util.spec_from_file_location('package_restore_runtime',branch/'code/minibatch.py')
    mb=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mb;spec.loader.exec_module(mb)
    return mb
def configure_environment(branch):
    lib=branch/'r_library/susieR_0.16.6_R4.2'
    if branch.resolve() not in lib.resolve().parents or any(p.is_symlink() for p in (lib,lib.parent)):
        raise RuntimeError('Private library path is outside the workflow or is a symlink')
    os.environ['R_LIBS']=str(lib)
    os.environ['R_LIBS_USER']=str(lib)+':/home/wdenault/R/x86_64-pc-linux-gnu-library/4.2'
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    return lib
def same_guards(plan):
    for p,wanted in plan['guards'].items():
        if sha(p)!=wanted:raise RuntimeError('Frozen analysis changed: '+p)
def quiet_controller(branch,mb):
    cfg=read(branch/'config.json');rows=mb.queue()
    if any(r['name']==mb.names(cfg)[0] for r in rows) or mb.legacy_jobs(rows):
        raise RuntimeError('An EM controller is active; no competing repair')
    return rows


def audit(branch,mb):
    """Audit attempted genes; give never-submitted genes their first attempt."""
    mb.verify_inputs(branch)
    rows=quiet_controller(branch,mb);cfg=read(branch/'config.json')
    if any(r['name']==mb.names(cfg)[1] for r in rows):raise RuntimeError('EM workers still active')
    if (branch/'pending_submission.json').exists():raise RuntimeError('Unresolved submission; inspect before repair')
    if cfg['bundle_sha256']!=sha(HERE/'baseline_SHA256SUMS'):
        raise RuntimeError('Unexpected runtime manifest')
    stages=mb.csvrows(branch/'stages.csv')
    if len(stages)!=520 or int(mb.csvrows(branch/'progress.csv')[0]['stage'])!=197:
        raise RuntimeError('Expected committed stage 197 with the installed 520-stage schedule')
    row=stages[197]
    if (int(row['stage']),int(row['iteration']),int(row['batch']),row['phase'],float(row['rho']))!=(198,25,44,'minibatch',.8):
        raise RuntimeError('Unexpected current batch')
    for i in range(26,31):
        scan=[r for r in stages if int(r['iteration'])==i]
        if len(scan)!=61 or any(r['phase']!='minibatch' or float(r['rho'])!=.8 for r in scan):
            raise RuntimeError('Future schedule changed')
    error=read(branch/'ERROR.json')
    if not error.get('error','').startswith('Three worker attempts exhausted; no genes skipped:'):
        raise RuntimeError('This repair only handles the reported exhausted startup attempts')
    d=(branch/row['directory']).resolve();root=Path(cfg['source'])/'results_slide_prior_em'
    if root.resolve() not in d.parents or d.name!='batch_44':raise RuntimeError('Unsafe stage directory')
    genes=(branch/row['genes_file']).read_text().splitlines()
    if len(genes)!=299 or len(set(genes))!=299:raise RuntimeError('Unexpected gene cohort')
    input_hash=sha(d/'input.rds');attempts={g:[] for g in genes}
    for td in sorted((branch/'tasks').glob('task_*')):
        task=read(td/'task.json')
        if int(task['stage'])!=198:continue
        if (td/'package_retry.json').exists():raise RuntimeError('Retry task already exists without a saved repair plan')
        if not (td/'submission.json').exists():
            raise RuntimeError('Unregistered batch-44 task; inspect before retrying: '+str(td))
        sub=read(td/'submission.json')
        if sub.get('task')!=task or task['input_sha256']!=input_hash or Path(task['stage_dir']).resolve()!=d:
            raise RuntimeError('Task registration/input differs: '+str(td))
        if not re.fullmatch(r'\d+',sub['job']):raise RuntimeError('Invalid array ID')
        for index,gene in enumerate(task['genes'],1):
            if gene not in attempts:raise RuntimeError('Foreign gene in failed task')
            log=td/('worker_%s_%d.err'%(sub['job'],index))
            if not log.exists():raise RuntimeError('Missing failure log for submitted gene '+gene+': '+str(log))
            text=log.read_text(errors='replace')
            if STARTUP_ERROR not in text:raise RuntimeError('Different/missing failure for '+gene+': '+str(log))
            attempts[gene].append(dict(task=str(td),job=sub['job'],index=index,log=str(log),log_sha256=sha(log)))
    todo=[g for g in genes if not mb.is_done(branch,d,g)]
    if not todo:raise RuntimeError('No unfinished genes remain; inspect the checkpoint before resuming')
    retry=[g for g in todo if attempts[g]]
    first_attempt=[g for g in todo if not attempts[g]]
    if not any(attempts.values()):raise RuntimeError('No audited package-check failure was found')
    # The controller may exhaust its first submitted subset before dispatching
    # the rest of a batch. Absence from EVERY registered task means a first
    # attempt, not an undocumented failure. Reject contradictory work records.
    result_dir=(branch/row['results_dir']).resolve()
    if root.resolve() not in result_dir.parents:raise RuntimeError('Unsafe result directory')
    for gene in first_attempt:
        artifacts=[d/'summaries'/(gene+'.rds'),d/'success'/(gene+'.csv'),
                   d/'receipts'/(gene+'.json'),result_dir/(gene+'.rds')]
        artifacts+=list((d/'attempts').glob(gene+'_*.json'))
        if any(p.exists() for p in artifacts):
            raise RuntimeError('Unregistered work exists for never-submitted gene '+gene)
    print('Batch 44 audit: %d validated; %d logged package failures to retry; %d never-submitted genes to start.'%
          (len(genes)-len(todo),len(retry),len(first_attempt)),flush=True)
    guard_paths=[branch/n for n in ('config.json','model.rds','state.rds','progress.csv','stages.csv','frozen_inputs.json')]
    guard_paths += [d/'input.rds',branch/'code/SHA256SUMS']
    return dict(branch=str(branch),stage=198,directory=str(d),genes=genes,todo=todo,
                retry_genes=retry,first_attempt_genes=first_attempt,
                input_sha256=input_hash,attempts=attempts,error=error,error_sha256=sha(branch/'ERROR.json'),
                guards={str(p):sha(p) for p in guard_paths},
                last_controller_sha256=sha(branch/'last_controller.json'),created=time.time())


def install_environment(branch,state):
    lib=configure_environment(branch);plan=state/'LIBRARY_PLAN.json'
    source=HERE/'source/susieR_0.16.6.tar.gz'
    expected=dict(path=str(lib),source_sha256=sha(source),source_commit=SOURCE_COMMIT)
    if plan.exists():
        if read(plan)!=expected:raise RuntimeError('Different private library installation')
    else:
        if lib.exists():raise RuntimeError('Unregistered private library already exists')
        atomic(plan,expected)
    manifest=state/'library_manifest.json'
    if manifest.exists():
        for p,digest in read(manifest).items():
            if sha(p)!=digest:raise RuntimeError('Private package changed: '+p)
    subprocess.check_call([os.environ.get('RSCRIPT','Rscript'),'--vanilla',str(HERE/'setup_library.R'),str(branch),str(HERE),str(state)])
    if not manifest.exists():
        atomic(manifest,{str(p):sha(p) for p in (lib/'susieR').rglob('*') if p.is_file()})
    atomic(state/'ENVIRONMENT_READY.json',dict(checked=time.time(),**expected))


def retry_tasks(branch,plan,mb):
    found=[];seen=set()
    for marker in sorted((branch/'tasks').glob('task_*/package_retry.json')):
        owner=read(marker)
        if owner.get('tag')!=TAG:continue
        td=marker.parent;task=read(td/'task.json')
        if owner.get('input_sha256')!=plan['input_sha256'] or task.get('input_sha256')!=plan['input_sha256'] or task['stage']!=198:
            raise RuntimeError('Retry input changed')
        for g in task['genes']:
            if g not in plan['todo'] or g in seen:raise RuntimeError('Duplicate/foreign retry gene')
            seen.add(g)
        sub=read(td/'submission.json') if (td/'submission.json').exists() else None
        if sub is not None and sub.get('task')!=task:raise RuntimeError('Retry registration changed')
        found.append((td,task,sub))
    return found,seen


def reconcile_pending(branch,plan,mb):
    p=branch/'pending_submission.json'
    if not p.exists():return
    pending=read(p);task=pending.get('task')
    if pending.get('kind')!='workers' or not task:raise RuntimeError('Uncertain controller submission; inspect before resubmitting')
    td=Path(task['directory'])
    if td.parent.resolve()!=(branch/'tasks').resolve() or read(td/'package_retry.json').get('tag')!=TAG:
        raise RuntimeError('Unrelated pending submission')
    import submission_receipts
    payload=submission_receipts.wait_for_receipt(branch,mb,pending)
    mb.atomic(td/'submission.json',payload);p.unlink()


def all_terminal(tasks,mb):
    if not tasks:return False
    for td,task,sub in tasks:
        if sub is None:return False
        job=sub['job'];seen={}
        out=mb.queue_output(['sacct','-n','-X','--array','-j',job,'--format=JobID%40,State%40,ExitCode','-P'],os.environ.copy())
        for line in out.splitlines():
            fields=line.strip().split('|')
            if len(fields)<3:continue
            m=re.fullmatch(re.escape(job)+r'_(\d+)',fields[0])
            if m:seen[int(m.group(1))]=fields[1].split()[0].rstrip('+')
        if set(seen)!=set(range(1,len(task['genes'])+1)) or any(v not in mb.TERMINAL for v in seen.values()):return False
    return True


def run_retries(branch,plan,mb):
    d=Path(plan['directory']);last=None;last_note=0
    while True:
        same_guards(plan);rows=quiet_controller(branch,mb)
        if sha(branch/'ERROR.json')!=plan['error_sha256']:raise RuntimeError('Workflow error changed')
        reconcile_pending(branch,plan,mb)
        rows=quiet_controller(branch,mb)
        tasks,attempted=retry_tasks(branch,plan,mb)
        active,_,nworkers=mb.active_assignments(branch,rows,198)
        done={g for g in plan['genes'] if mb.is_done(branch,d,g)}
        progress=(len(done),len(attempted),nworkers)
        if progress!=last or time.time()-last_note>300:
            print('Batch 44: %d/299 validated; %d/299 repair attempts assigned; %d active workers.'%progress,flush=True)
            last=progress;last_note=time.time()
        if len(done)==len(plan['genes']) and not active:return
        # A task saved before sbatch can be submitted once on re-entry. A pending
        # acknowledgement is reconciled above; it is never blindly replayed.
        unsubmitted=[(td,t) for td,t,s in tasks if s is None]
        if len(unsubmitted)>1:raise RuntimeError('Multiple unsubmitted retry tasks')
        if unsubmitted:
            td,task=unsubmitted[0]
            rows=mb.submission_queue(branch,len(task['genes']),20*3600)
            mb.submit(branch,'workers',rows,task=task);continue
        pending=[g for g in plan['todo'] if g not in attempted and g not in done]
        if pending:
            rows=mb.submission_queue(branch,1,20*3600)
            capacity=min(read(branch/'config.json')['workers']-nworkers,mb.submission_budget(rows,read(branch/'config.json'))-len(rows))
            if capacity>0:
                import runtime_order
                selected=runtime_order.pending_order(branch,mb,pending)[:capacity]
                td=branch/'tasks'/('task_%06d'%(len(list((branch/'tasks').glob('task_*')))+1))
                td.mkdir()
                task=dict(directory=str(td),stage=198,stage_dir=str(d),genes=selected,input_sha256=plan['input_sha256'])
                mb.atomic(td/'task.json',task)
                mb.atomic(td/'package_retry.json',dict(tag=TAG,input_sha256=plan['input_sha256']))
                mb.submit(branch,'workers',rows,task=task);continue
        elif not active and all_terminal(tasks,mb):
            missing=sorted(set(plan['genes'])-done)
            atomic(state_dir(branch)/'UNFINISHED.json',dict(genes=missing,time=time.time()))
            raise RuntimeError('One-time package retry failed for %d genes; error preserved. Inspect new worker logs.'%len(missing))
        time.sleep(30)


def adopt_continuation(branch,state,plan):
    if (state/'CONTINUED.json').exists():return True
    ready=state/'READY_TO_CONTINUE.json'
    if not ready.exists():return False
    p=branch/'last_controller.json'
    if sha(p)==plan['last_controller_sha256']:return False
    row=read(p)
    if row.get('kind')!='controller' or row.get('time',0)<read(ready)['time'] or not re.fullmatch(r'\d+',row.get('job','')):
        raise RuntimeError('Unexpected controller receipt after repair')
    expected=[str(branch/'code/controller_job'),str(branch)]
    if row['command'][-2:]!=expected:raise RuntimeError('Controller receipt belongs elsewhere')
    pending=branch/'pending_submission.json'
    if pending.exists():
        p=read(pending)
        if p.get('kind')=='controller' and all(row.get(k)==v for k,v in p.items()):
            pending.unlink()  # A durable positive receipt proves this submission.
    atomic(state/'CONTINUED.json',dict(job=row['job'],adopted=True,time=time.time()))
    return True


def continue_em(branch,state,plan,mb):
    if adopt_continuation(branch,state,plan):return
    same_guards(plan);quiet_controller(branch,mb)
    if (branch/'pending_submission.json').exists():raise RuntimeError('Uncertain submission; no duplicate controller')
    with mb.lock(branch/'.launch.lock'),mb.lock(branch/'.controller.lock'):
        if adopt_continuation(branch,state,plan):return
        if not (state/'READY_TO_CONTINUE.json').exists():atomic(state/'READY_TO_CONTINUE.json',dict(time=time.time()))
        p=branch/'ERROR.json';backup=state/'cleared_ERROR.json'
        if p.exists():
            if sha(p)!=plan['error_sha256'] or backup.exists():raise RuntimeError('Different workflow error; not clearing it')
            os.replace(str(p),str(backup))
        elif not backup.exists() or sha(backup)!=plan['error_sha256']:raise RuntimeError('Original error backup missing')
        rows=mb.submission_queue(branch,1,20*3600)
        job=mb.submit(branch,'controller',rows)
        atomic(state/'CONTINUED.json',dict(job=job,time=time.time()))
        print('Submitted EM controller '+job+' with private susieR 0.16.6; batch 44 ready to commit.',flush=True)


def repair(branch=BRANCH):
    verify_manifest(HERE,HERE/'SHA256SUMS');mb=runtime(branch)
    state=state_dir(branch);state.mkdir(parents=True,exist_ok=True)
    with mb.wait_for_scheduler(),mb.lock(state/'repair.lock'):
        if (state/'CONTINUED.json').exists():print('EM continuation already recorded: '+str(read(state/'CONTINUED.json')),flush=True);return
        if not (state/'PLAN.json').exists():
            plan=audit(branch,mb);atomic(state/'PLAN.json',plan)
            shutil.copyfile(str(branch/'ERROR.json'),str(state/'original_ERROR.json'))
        plan=read(state/'PLAN.json')
        if adopt_continuation(branch,state,plan):return
        same_guards(plan);install_environment(branch,state)
        if not (state/'READY_TO_CONTINUE.json').exists():run_retries(branch,plan,mb)
        continue_em(branch,state,plan,mb)


def launch():
    verify_manifest(HERE,HERE/'SHA256SUMS');mb=runtime(BRANCH)
    with mb.lock(HERE/'.launch.lock'):
        if (HERE/'launch.json').exists() or (HERE/'launcher_pending.json').exists():
            raise RuntimeError('Repair already submitted or acknowledgement uncertain; inspect launch.json/logs')
        rows=quiet_controller(BRANCH,mb)
        if len(rows)>298:raise RuntimeError('Two free job slots are needed')
        (HERE/'logs').mkdir(exist_ok=True)
        pending=HERE/'launcher_pending.json'
        cmd=['sbatch','--parsable','--hold','--exclude=midway2-0003,midway2-0011','--chdir='+str(HERE),
             '--output='+str(HERE/'logs/repair_%j.out'),'--error='+str(HERE/'logs/repair_%j.err'),str(HERE/'repair_job'),str(HERE)]
        atomic(pending,dict(command=cmd))
        job=subprocess.check_output(cmd,universal_newlines=True,timeout=120).strip().split(';')[0]
        if not job.isdigit():raise RuntimeError('Ambiguous repair submission')
        atomic(HERE/'launch.json',dict(repair=job));pending.unlink()
        cmd=['sbatch','--parsable','--dependency=afterany:'+job,'--exclude=midway2-0003,midway2-0011','--chdir='+str(HERE),
             '--output='+str(HERE/'logs/recover_%j.out'),'--error='+str(HERE/'logs/recover_%j.err'),str(HERE/'recover_job'),str(HERE)]
        atomic(pending,dict(command=cmd))
        recovery=subprocess.check_output(cmd,universal_newlines=True,timeout=120).strip().split(';')[0]
        if not recovery.isdigit():raise RuntimeError('Ambiguous recovery submission')
        atomic(HERE/'launch.json',dict(repair=job,recovery=recovery));pending.unlink()
        subprocess.check_call(['scontrol','release',job])
        print('Submitted package repair '+job+' and recovery '+recovery+'. Existing jobs remain untouched.',flush=True)


if __name__=='__main__':
    try:
        if sys.argv[1:] == ['launch']:launch()
        elif sys.argv[1:] == ['repair']:repair()
        else:raise RuntimeError('Usage: repair.py launch|repair')
    except Exception as exc:print('STOP: '+str(exc),file=sys.stderr,flush=True);sys.exit(1)
